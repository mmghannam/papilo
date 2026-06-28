/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                           */
/*               This file is part of the program and library                */
/*    PaPILO --- Parallel Presolve for Integer and Linear Optimization       */
/*                                                                           */
/* Copyright (C) 2020-2026 Zuse Institute Berlin (ZIB)                       */
/*                                                                           */
/* Licensed under the Apache License, Version 2.0 (the "License");           */
/* you may not use this file except in compliance with the License.          */
/* You may obtain a copy of the License at                                   */
/*                                                                           */
/*     http://www.apache.org/licenses/LICENSE-2.0                            */
/*                                                                           */
/* Unless required by applicable law or agreed to in writing, software       */
/* distributed under the License is distributed on an "AS IS" BASIS,         */
/* WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  */
/* See the License for the specific language governing permissions and       */
/* limitations under the License.                                            */
/*                                                                           */
/* You should have received a copy of the Apache-2.0 license                 */
/* along with PaPILO; see the file LICENSE. If not visit scipopt.org.        */
/*                                                                           */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include "papilopresolve.h"
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <functional>
#include <limits>
#include <new>

#include "papilo/misc/Alloc.hpp"
using namespace papilo;

namespace papilo
{
template <typename T>
struct AllocatorTraits<T>
{
   using type = std::allocator<T>;
};
} // namespace papilo

#include "papilo/core/ConstraintMatrix.hpp"
#include "papilo/core/Objective.hpp"
#include "papilo/core/Presolve.hpp"
#include "papilo/core/ProblemBuilder.hpp"
#include "papilo/core/VariableDomains.hpp"
#include "papilo/core/postsolve/Postsolve.hpp"
#include "papilo/core/postsolve/ReductionType.hpp"
#include "papilo/misc/MultiPrecision.hpp"
#include "papilo/Config.hpp"
#ifdef PAPILO_TBB
#include "papilo/misc/tbb.hpp"
#endif

/* ------------------------------------------------------------------------- */
/* Problem building                                                           */
/* ------------------------------------------------------------------------- */

struct Papilo_Problem
{
   ProblemBuilder<double> problemBuilder;
   double infinity;
};

PAPILO_PROBLEM*
papilo_problem_create( double infinity, const char* name, int nnz_hint,
                       int row_hint, int col_hint )
{
   assert( nnz_hint >= 0 );

   PAPILO_PROBLEM* prob = new( Allocator<PAPILO_PROBLEM>().allocate( 1 ) )
       PAPILO_PROBLEM{ ProblemBuilder<double>(), infinity };

   prob->problemBuilder.reserve( nnz_hint, row_hint, col_hint );

   if( name == nullptr )
      prob->problemBuilder.setProblemName( "problem" );
   else
      prob->problemBuilder.setProblemName( name );

   return prob;
}

void
papilo_problem_free( PAPILO_PROBLEM* prob )
{
   prob->~Papilo_Problem();
   Allocator<PAPILO_PROBLEM>().deallocate( prob, 1 );
}

int
papilo_problem_add_col( PAPILO_PROBLEM* problem, double lb, double ub,
                        unsigned char integral, double obj,
                        const char* colname )
{
   int ncols = problem->problemBuilder.getNumCols();

   problem->problemBuilder.setNumCols( ncols + 1 );

   int col = ncols;
   problem->problemBuilder.setObj( col, obj );

   bool isLbInf = lb <= -problem->infinity;
   bool isUbInf = ub >= problem->infinity;

   problem->problemBuilder.setColLbInf( col, isLbInf );
   problem->problemBuilder.setColUbInf( col, isUbInf );

   if( !isLbInf )
      problem->problemBuilder.setColLb( col, lb );

   if( !isUbInf )
      problem->problemBuilder.setColUb( col, ub );

   problem->problemBuilder.setColIntegral( col, integral );

   if( colname != nullptr )
      problem->problemBuilder.setColName( col, colname );
   else
      problem->problemBuilder.setColName( col,
                                          fmt::format( "x{}", col ).c_str() );

   return ncols;
}

int
papilo_problem_add_row( PAPILO_PROBLEM* problem, double lhs, double rhs,
                        const char* rowname )
{
   int nrows = problem->problemBuilder.getNumRows();

   problem->problemBuilder.setNumRows( nrows + 1 );

   int row = nrows;

   bool isLhsInf = lhs <= -problem->infinity;
   bool isRhsInf = rhs >= problem->infinity;

   if( isLhsInf )
      problem->problemBuilder.setRowLhsInf( row, true );
   else
      problem->problemBuilder.setRowLhs( row, lhs );

   if( isRhsInf )
      problem->problemBuilder.setRowRhsInf( row, true );
   else
      problem->problemBuilder.setRowRhs( row, rhs );

   if( rowname != nullptr )
      problem->problemBuilder.setRowName( row, rowname );
   else
      problem->problemBuilder.setRowName( row,
                                          fmt::format( "c{}", row ).c_str() );

   return nrows;
}

void
papilo_problem_add_nonzero( PAPILO_PROBLEM* problem, int row, int col,
                            double val )
{
   problem->problemBuilder.addEntry( row, col, val );
}

int
papilo_problem_get_num_cols( PAPILO_PROBLEM* problem )
{
   return problem->problemBuilder.getNumCols();
}

int
papilo_problem_get_num_rows( PAPILO_PROBLEM* problem )
{
   return problem->problemBuilder.getNumRows();
}

void
papilo_problem_change_col_lb( PAPILO_PROBLEM* problem, int col, double lb )
{
   problem->problemBuilder.setColLb( col, lb );
}

void
papilo_problem_change_col_ub( PAPILO_PROBLEM* problem, int col, double ub )
{
   problem->problemBuilder.setColUb( col, ub );
}

void
papilo_problem_change_col_obj( PAPILO_PROBLEM* problem, int col, double obj )
{
   problem->problemBuilder.setObj( col, obj );
}

void
papilo_problem_change_col_integral( PAPILO_PROBLEM* problem, int col,
                                    unsigned char integral )
{
   problem->problemBuilder.setColIntegral( col, integral );
}

/* ------------------------------------------------------------------------- */
/* Presolver                                                                  */
/* ------------------------------------------------------------------------- */

enum class PresolverState
{
   INIT,
   PROBLEM_LOADED,
   PROBLEM_PRESOLVED
};

struct Papilo_Presolver
{
   PresolverState state;
   Presolve<double> presolve;
   ParameterSet paramSet;
   Problem<double> problem;
   PresolveResult<double> presolveResult;
   double infinity;
   int norigcols;
   int norigrows;
};

PAPILO_PRESOLVER*
papilo_presolver_create()
{
   PAPILO_PRESOLVER* presolver =
       new( Allocator<PAPILO_PRESOLVER>().allocate( 1 ) ) PAPILO_PRESOLVER();

   presolver->presolve.addDefaultPresolvers();
   // Note: no LP/MIP solver factory is set, so presolving runs without an
   // external solver (presolvers that would need one are skipped).
   presolver->paramSet = presolver->presolve.getParameters();
   presolver->state = PresolverState::INIT;
   presolver->infinity = std::numeric_limits<double>::infinity();
   presolver->norigcols = 0;
   presolver->norigrows = 0;

   return presolver;
}

void
papilo_presolver_free( PAPILO_PRESOLVER* presolver )
{
   presolver->~Papilo_Presolver();
   Allocator<PAPILO_PRESOLVER>().deallocate( presolver, 1 );
}

static PAPILO_PARAM_RESULT
to_param_result( const std::function<void()>& set )
{
   try
   {
      set();
   }
   catch( const std::invalid_argument& )
   {
      return PAPILO_PARAM_NOT_FOUND;
   }
   catch( const std::domain_error& )
   {
      return PAPILO_PARAM_WRONG_TYPE;
   }
   catch( const std::out_of_range& )
   {
      return PAPILO_PARAM_INVALID_VALUE;
   }
   return PAPILO_PARAM_CHANGED;
}

PAPILO_PARAM_RESULT
papilo_presolver_set_param_bool( PAPILO_PRESOLVER* presolver, const char* key,
                                 unsigned int val )
{
   return to_param_result(
       [&] { presolver->paramSet.setParameter( key, static_cast<bool>( val ) ); } );
}

PAPILO_PARAM_RESULT
papilo_presolver_set_param_int( PAPILO_PRESOLVER* presolver, const char* key,
                                int val )
{
   return to_param_result(
       [&] { presolver->paramSet.setParameter( key, val ); } );
}

PAPILO_PARAM_RESULT
papilo_presolver_set_param_real( PAPILO_PRESOLVER* presolver, const char* key,
                                 double val )
{
   return to_param_result(
       [&] { presolver->paramSet.setParameter( key, val ); } );
}

PAPILO_PARAM_RESULT
papilo_presolver_set_param_string( PAPILO_PRESOLVER* presolver, const char* key,
                                   const char* val )
{
   return to_param_result(
       [&] { presolver->paramSet.setParameter( key, val ); } );
}

void
papilo_presolver_set_num_threads( PAPILO_PRESOLVER* presolver, int numthreads )
{
   presolver->presolve.getPresolveOptions().threads =
       std::max( 0, numthreads );
}

void
papilo_presolver_load_problem( PAPILO_PRESOLVER* presolver,
                               PAPILO_PROBLEM* problem )
{
   assert( presolver->state == PresolverState::INIT );

   presolver->problem = problem->problemBuilder.build();
   presolver->infinity = problem->infinity;
   presolver->norigcols = presolver->problem.getNCols();
   presolver->norigrows = presolver->problem.getNRows();
   presolver->state = PresolverState::PROBLEM_LOADED;
}

static PAPILO_PRESOLVE_STATUS
map_presolve_status( PresolveStatus status )
{
   switch( status )
   {
   case PresolveStatus::kUnchanged:
      return PAPILO_PRESOLVE_STATUS_UNCHANGED;
   case PresolveStatus::kReduced:
      return PAPILO_PRESOLVE_STATUS_REDUCED;
   case PresolveStatus::kUnbndOrInfeas:
      return PAPILO_PRESOLVE_STATUS_UNBND_OR_INFEAS;
   case PresolveStatus::kUnbounded:
      return PAPILO_PRESOLVE_STATUS_UNBOUNDED;
   case PresolveStatus::kInfeasible:
      return PAPILO_PRESOLVE_STATUS_INFEASIBLE;
   }
   return PAPILO_PRESOLVE_STATUS_UNCHANGED;
}

PAPILO_PRESOLVE_STATUS
papilo_presolver_presolve( PAPILO_PRESOLVER* presolver )
{
   if( presolver->state == PresolverState::PROBLEM_LOADED )
   {
      presolver->presolveResult = presolver->presolve.apply( presolver->problem );
      presolver->state = PresolverState::PROBLEM_PRESOLVED;
   }

   return map_presolve_status( presolver->presolveResult.status );
}

double
papilo_presolver_get_infinity( PAPILO_PRESOLVER* presolver )
{
   return presolver->infinity;
}

int
papilo_presolver_get_num_cols_original( PAPILO_PRESOLVER* presolver )
{
   return presolver->norigcols;
}

int
papilo_presolver_get_num_rows_original( PAPILO_PRESOLVER* presolver )
{
   return presolver->norigrows;
}

int
papilo_presolver_get_reduced_num_cols( PAPILO_PRESOLVER* presolver )
{
   return presolver->problem.getNCols();
}

int
papilo_presolver_get_reduced_num_rows( PAPILO_PRESOLVER* presolver )
{
   return presolver->problem.getNRows();
}

int
papilo_presolver_get_reduced_num_nonzeros( PAPILO_PRESOLVER* presolver )
{
   return presolver->problem.getConstraintMatrix().getNnz();
}

void
papilo_presolver_get_reduced_col_bounds( PAPILO_PRESOLVER* presolver, double* lb,
                                         double* ub )
{
   const Problem<double>& prob = presolver->problem;
   const Vec<double>& lower = prob.getLowerBounds();
   const Vec<double>& upper = prob.getUpperBounds();
   const Vec<ColFlags>& flags = prob.getColFlags();
   int ncols = prob.getNCols();

   for( int i = 0; i != ncols; ++i )
   {
      if( lb != nullptr )
         lb[i] = flags[i].test( ColFlag::kLbInf ) ? -presolver->infinity
                                                  : (double)lower[i];
      if( ub != nullptr )
         ub[i] = flags[i].test( ColFlag::kUbInf ) ? presolver->infinity
                                                  : (double)upper[i];
   }
}

void
papilo_presolver_get_reduced_obj( PAPILO_PRESOLVER* presolver, double* obj )
{
   const Vec<double>& coeffs = presolver->problem.getObjective().coefficients;
   for( std::size_t i = 0; i < coeffs.size(); ++i )
      obj[i] = coeffs[i];
}

double
papilo_presolver_get_reduced_obj_offset( PAPILO_PRESOLVER* presolver )
{
   return presolver->problem.getObjective().offset;
}

void
papilo_presolver_get_reduced_col_integral( PAPILO_PRESOLVER* presolver,
                                           unsigned char* integral )
{
   const Vec<ColFlags>& flags = presolver->problem.getColFlags();
   int ncols = presolver->problem.getNCols();
   for( int i = 0; i != ncols; ++i )
      integral[i] = flags[i].test( ColFlag::kIntegral ) ? 1 : 0;
}

void
papilo_presolver_get_reduced_row_sides( PAPILO_PRESOLVER* presolver,
                                        double* lhs, double* rhs )
{
   const ConstraintMatrix<double>& cm =
       presolver->problem.getConstraintMatrix();
   const Vec<double>& left = cm.getLeftHandSides();
   const Vec<double>& right = cm.getRightHandSides();
   const Vec<RowFlags>& flags = cm.getRowFlags();
   int nrows = presolver->problem.getNRows();

   for( int i = 0; i != nrows; ++i )
   {
      if( lhs != nullptr )
         lhs[i] = flags[i].test( RowFlag::kLhsInf ) ? -presolver->infinity
                                                    : (double)left[i];
      if( rhs != nullptr )
         rhs[i] = flags[i].test( RowFlag::kRhsInf ) ? presolver->infinity
                                                    : (double)right[i];
   }
}

void
papilo_presolver_get_reduced_matrix_csr( PAPILO_PRESOLVER* presolver,
                                         int* rowstart, int* cols, double* vals )
{
   const ConstraintMatrix<double>& cm =
       presolver->problem.getConstraintMatrix();
   int nrows = presolver->problem.getNRows();

   int nnz = 0;
   for( int r = 0; r != nrows; ++r )
   {
      if( rowstart != nullptr )
         rowstart[r] = nnz;

      auto rowvec = cm.getRowCoefficients( r );
      const double* rvals = rowvec.getValues();
      const int* rinds = rowvec.getIndices();
      int len = rowvec.getLength();

      for( int k = 0; k != len; ++k )
      {
         if( cols != nullptr )
            cols[nnz] = rinds[k];
         if( vals != nullptr )
            vals[nnz] = rvals[k];
         ++nnz;
      }
   }

   if( rowstart != nullptr )
      rowstart[nrows] = nnz;
}

void
papilo_presolver_get_orig_col_mapping( PAPILO_PRESOLVER* presolver,
                                       int* origcols )
{
   const Vec<int>& mapping = presolver->presolveResult.postsolve.origcol_mapping;
   for( std::size_t i = 0; i < mapping.size(); ++i )
      origcols[i] = mapping[i];
}

void
papilo_presolver_get_orig_row_mapping( PAPILO_PRESOLVER* presolver,
                                       int* origrows )
{
   const Vec<int>& mapping = presolver->presolveResult.postsolve.origrow_mapping;
   for( std::size_t i = 0; i < mapping.size(); ++i )
      origrows[i] = mapping[i];
}

PAPILO_POSTSOLVE_STATUS
papilo_presolver_postsolve( PAPILO_PRESOLVER* presolver, const double* redsol,
                            double* origsol )
{
   int nredcols = presolver->problem.getNCols();

   Solution<double> reducedSolution{ Vec<double>( redsol, redsol + nredcols ) };
   Solution<double> originalSolution;

   Postsolve<double> postsolve{ presolver->presolve.message(),
                                presolver->presolveResult.postsolve.num };

   PostsolveStatus status = postsolve.undo( reducedSolution, originalSolution,
                                            presolver->presolveResult.postsolve );

   if( status != PostsolveStatus::kOk )
      return PAPILO_POSTSOLVE_STATUS_FAILED;

   const Vec<double>& primal = originalSolution.primal;
   for( std::size_t i = 0; i < primal.size(); ++i )
      origsol[i] = primal[i];

   return PAPILO_POSTSOLVE_STATUS_OK;
}

void
papilo_presolver_transform_solution( PAPILO_PRESOLVER* presolver,
                                     const double* origsol, double* redsol )
{
   const PostsolveStorage<double>& ps = presolver->presolveResult.postsolve;
   int norig = presolver->norigcols;

   // Work in the original variable space. Replaying the presolve reductions in
   // forward order, the only reduction that turns a surviving (reduced)
   // variable into a function of several original variables is the merging of
   // parallel columns: columns col1 and col2 with col1 = scale * col2 are
   // merged into a single column (taking over col2's place) whose value is
   // col2 + scale * col1. Every other reduction either removes a column (the
   // survivors keep their values) or does not change a column's value.
   Vec<double> val( origsol, origsol + norig );

   const Vec<ReductionType>& types = ps.types;
   const Vec<int>& start = ps.start;
   const Vec<int>& indices = ps.indices;
   const Vec<double>& values = ps.values;

   for( std::size_t i = 0; i < types.size(); ++i )
   {
      if( types[i] == ReductionType::kParallelCol )
      {
         int first = start[i];
         int col1 = indices[first];     // original index of col1
         int col2 = indices[first + 2]; // original index of col2
         double scale = values[first + 4];
         val[col2] = val[col2] + scale * val[col1];
      }
   }

   // gather the surviving variables into the reduced solution
   const Vec<int>& mapping = ps.origcol_mapping;
   for( std::size_t j = 0; j < mapping.size(); ++j )
      redsol[j] = val[mapping[j]];
}
