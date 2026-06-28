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

/* A C interface to PaPILO's presolving and postsolving that depends only on
 * the header-only PaPILO core. Unlike papilolib.h it does NOT solve the
 * reduced problem and therefore does not depend on SCIP or SoPlex. The intended
 * workflow is:
 *
 *   1. build a problem with the papilo_problem_* functions,
 *   2. load it into a presolver and run papilo_presolver_presolve,
 *   3. read out the reduced problem with the papilo_presolver_get_reduced_*
 *      functions and solve it with a solver of your choice,
 *   4. map a solution of the reduced problem back to the original variable
 *      space with papilo_presolver_postsolve.
 */

#ifndef __PAPILOPRESOLVE_H__
#define __PAPILOPRESOLVE_H__

#include "papilopresolve_export.h"

#ifdef __cplusplus
extern "C"
{
#endif

#include <stddef.h>
#include <stdint.h>

   typedef struct Papilo_Problem PAPILO_PROBLEM;

   /// Create a new problem datastructure. Reserves space for the given number
   /// of nonzeros, rows, and columns to prevent unnecessary reallocation during
   /// problem creation. The given value of infinity is used to determine the
   /// finiteness of bounds and row sides. The name pointer and the space hints
   /// are optional and can be NULL/0.
   PAPILOPRESOLVE_EXPORT PAPILO_PROBLEM*
   papilo_problem_create( double infinity, const char* name, int nnz_hint,
                          int row_hint, int col_hint );

   /// Free the problem datastructure.
   PAPILOPRESOLVE_EXPORT void
   papilo_problem_free( PAPILO_PROBLEM* problem );

   /// Add a column (variable) to the problem and return its index. If colname
   /// is NULL a generic name is used.
   PAPILOPRESOLVE_EXPORT int
   papilo_problem_add_col( PAPILO_PROBLEM* problem, double lb, double ub,
                           unsigned char integral, double obj,
                           const char* colname );

   /// Add a linear constraint with the given left and right hand side and
   /// return its index. If rowname is NULL a generic name is used. The row is a
   /// ranged row if both lhs and rhs are finite.
   PAPILOPRESOLVE_EXPORT int
   papilo_problem_add_row( PAPILO_PROBLEM* problem, double lhs, double rhs,
                           const char* rowname );

   /// Add a nonzero entry for the given column to the given row.
   PAPILOPRESOLVE_EXPORT void
   papilo_problem_add_nonzero( PAPILO_PROBLEM* problem, int row, int col,
                               double val );

   /// Number of columns currently in the problem.
   PAPILOPRESOLVE_EXPORT int
   papilo_problem_get_num_cols( PAPILO_PROBLEM* problem );

   /// Number of rows currently in the problem.
   PAPILOPRESOLVE_EXPORT int
   papilo_problem_get_num_rows( PAPILO_PROBLEM* problem );

   /// Change a column's lower bound.
   PAPILOPRESOLVE_EXPORT void
   papilo_problem_change_col_lb( PAPILO_PROBLEM* problem, int col, double lb );

   /// Change a column's upper bound.
   PAPILOPRESOLVE_EXPORT void
   papilo_problem_change_col_ub( PAPILO_PROBLEM* problem, int col, double ub );

   /// Change a column's objective coefficient.
   PAPILOPRESOLVE_EXPORT void
   papilo_problem_change_col_obj( PAPILO_PROBLEM* problem, int col, double obj );

   /// Change a column's integrality restriction.
   PAPILOPRESOLVE_EXPORT void
   papilo_problem_change_col_integral( PAPILO_PROBLEM* problem, int col,
                                       unsigned char integral );

   /// The presolver datastructure.
   typedef struct Papilo_Presolver PAPILO_PRESOLVER;

   /// Create a new presolver with the default presolvers enabled.
   PAPILOPRESOLVE_EXPORT PAPILO_PRESOLVER*
   papilo_presolver_create();

   /// Free the presolver datastructure.
   PAPILOPRESOLVE_EXPORT void
   papilo_presolver_free( PAPILO_PRESOLVER* presolver );

   /// Return values for setting presolver parameters.
   typedef enum Papilo_ParamResult
   {
      /// parameter was successfully changed
      PAPILO_PARAM_CHANGED = 0,
      /// parameter does not exist
      PAPILO_PARAM_NOT_FOUND = 1,
      /// parameter is of a different type
      PAPILO_PARAM_WRONG_TYPE = 2,
      /// parameter was set to an invalid value
      PAPILO_PARAM_INVALID_VALUE = 3,
   } PAPILO_PARAM_RESULT;

   /// Set a bool parameter with the given key to the given value.
   PAPILOPRESOLVE_EXPORT PAPILO_PARAM_RESULT
   papilo_presolver_set_param_bool( PAPILO_PRESOLVER* presolver,
                                    const char* key, unsigned int val );

   /// Set an integer parameter with the given key to the given value.
   PAPILOPRESOLVE_EXPORT PAPILO_PARAM_RESULT
   papilo_presolver_set_param_int( PAPILO_PRESOLVER* presolver, const char* key,
                                   int val );

   /// Set a real parameter with the given key to the given value.
   PAPILOPRESOLVE_EXPORT PAPILO_PARAM_RESULT
   papilo_presolver_set_param_real( PAPILO_PRESOLVER* presolver,
                                    const char* key, double val );

   /// Set a string parameter with the given key to the given value.
   PAPILOPRESOLVE_EXPORT PAPILO_PARAM_RESULT
   papilo_presolver_set_param_string( PAPILO_PRESOLVER* presolver,
                                      const char* key, const char* val );

   /// Set the maximum number of threads used during presolving. -1 (the
   /// default) chooses automatically.
   PAPILOPRESOLVE_EXPORT void
   papilo_presolver_set_num_threads( PAPILO_PRESOLVER* presolver,
                                     int numthreads );

   /// Load the problem into the presolver. The problem datastructure is left
   /// empty afterwards and can be reused to build another problem.
   PAPILOPRESOLVE_EXPORT void
   papilo_presolver_load_problem( PAPILO_PRESOLVER* presolver,
                                  PAPILO_PROBLEM* problem );

   /// Result of a presolve call.
   typedef enum Papilo_PresolveStatus
   {
      /// the problem was not changed
      PAPILO_PRESOLVE_STATUS_UNCHANGED = 0,
      /// the problem was reduced
      PAPILO_PRESOLVE_STATUS_REDUCED = 1,
      /// the problem was detected to be unbounded or infeasible
      PAPILO_PRESOLVE_STATUS_UNBND_OR_INFEAS = 2,
      /// the problem was detected to be unbounded
      PAPILO_PRESOLVE_STATUS_UNBOUNDED = 3,
      /// the problem was detected to be infeasible
      PAPILO_PRESOLVE_STATUS_INFEASIBLE = 4,
   } PAPILO_PRESOLVE_STATUS;

   /// Run presolving on the loaded problem. Must be called after
   /// papilo_presolver_load_problem.
   PAPILOPRESOLVE_EXPORT PAPILO_PRESOLVE_STATUS
   papilo_presolver_presolve( PAPILO_PRESOLVER* presolver );

   /// The value of infinity the loaded problem was created with.
   PAPILOPRESOLVE_EXPORT double
   papilo_presolver_get_infinity( PAPILO_PRESOLVER* presolver );

   /// Number of columns in the original (loaded) problem. This is the length of
   /// the postsolved solution vector.
   PAPILOPRESOLVE_EXPORT int
   papilo_presolver_get_num_cols_original( PAPILO_PRESOLVER* presolver );

   /// Number of rows in the original (loaded) problem.
   PAPILOPRESOLVE_EXPORT int
   papilo_presolver_get_num_rows_original( PAPILO_PRESOLVER* presolver );

   /// Number of columns in the reduced problem (valid after presolving).
   PAPILOPRESOLVE_EXPORT int
   papilo_presolver_get_reduced_num_cols( PAPILO_PRESOLVER* presolver );

   /// Number of rows in the reduced problem (valid after presolving).
   PAPILOPRESOLVE_EXPORT int
   papilo_presolver_get_reduced_num_rows( PAPILO_PRESOLVER* presolver );

   /// Number of nonzeros in the reduced problem (valid after presolving).
   PAPILOPRESOLVE_EXPORT int
   papilo_presolver_get_reduced_num_nonzeros( PAPILO_PRESOLVER* presolver );

   /// Copy the lower and upper bounds of the reduced problem columns. Both
   /// arrays must have space for papilo_presolver_get_reduced_num_cols entries.
   /// Infinite bounds are written as -/+ the solver infinity. Either pointer
   /// may be NULL to skip it.
   PAPILOPRESOLVE_EXPORT void
   papilo_presolver_get_reduced_col_bounds( PAPILO_PRESOLVER* presolver,
                                            double* lb, double* ub );

   /// Copy the objective coefficients of the reduced problem columns. The array
   /// must have space for papilo_presolver_get_reduced_num_cols entries.
   PAPILOPRESOLVE_EXPORT void
   papilo_presolver_get_reduced_obj( PAPILO_PRESOLVER* presolver, double* obj );

   /// The constant objective offset of the reduced problem.
   PAPILOPRESOLVE_EXPORT double
   papilo_presolver_get_reduced_obj_offset( PAPILO_PRESOLVER* presolver );

   /// Copy the integrality flags (1 = integer, 0 = continuous) of the reduced
   /// problem columns. The array must have space for
   /// papilo_presolver_get_reduced_num_cols entries.
   PAPILOPRESOLVE_EXPORT void
   papilo_presolver_get_reduced_col_integral( PAPILO_PRESOLVER* presolver,
                                              unsigned char* integral );

   /// Copy the left and right hand sides of the reduced problem rows. Both
   /// arrays must have space for papilo_presolver_get_reduced_num_rows entries.
   /// Infinite sides are written as -/+ the solver infinity. Either pointer may
   /// be NULL to skip it.
   PAPILOPRESOLVE_EXPORT void
   papilo_presolver_get_reduced_row_sides( PAPILO_PRESOLVER* presolver,
                                           double* lhs, double* rhs );

   /// Copy the constraint matrix of the reduced problem in compressed sparse
   /// row (CSR) format. rowstart must have space for
   /// papilo_presolver_get_reduced_num_rows + 1 entries, and cols and vals must
   /// have space for papilo_presolver_get_reduced_num_nonzeros entries each.
   /// Any pointer may be NULL to skip it.
   PAPILOPRESOLVE_EXPORT void
   papilo_presolver_get_reduced_matrix_csr( PAPILO_PRESOLVER* presolver,
                                            int* rowstart, int* cols,
                                            double* vals );

   /// Copy, for each column of the reduced problem, the index of the
   /// corresponding column in the original problem. The array must have space
   /// for papilo_presolver_get_reduced_num_cols entries.
   PAPILOPRESOLVE_EXPORT void
   papilo_presolver_get_orig_col_mapping( PAPILO_PRESOLVER* presolver,
                                          int* origcols );

   /// Copy, for each row of the reduced problem, the index of the corresponding
   /// row in the original problem. The array must have space for
   /// papilo_presolver_get_reduced_num_rows entries.
   PAPILOPRESOLVE_EXPORT void
   papilo_presolver_get_orig_row_mapping( PAPILO_PRESOLVER* presolver,
                                          int* origrows );

   /// Result of a postsolve call.
   typedef enum Papilo_PostsolveStatus
   {
      /// postsolving succeeded
      PAPILO_POSTSOLVE_STATUS_OK = 0,
      /// postsolving failed
      PAPILO_POSTSOLVE_STATUS_FAILED = 1,
   } PAPILO_POSTSOLVE_STATUS;

   /// Map a primal solution of the reduced problem back to the original
   /// variable space. redsol must contain
   /// papilo_presolver_get_reduced_num_cols values and origsol must have space
   /// for papilo_presolver_get_num_cols_original values. Must be called after
   /// papilo_presolver_presolve.
   PAPILOPRESOLVE_EXPORT PAPILO_POSTSOLVE_STATUS
   papilo_presolver_postsolve( PAPILO_PRESOLVER* presolver, const double* redsol,
                               double* origsol );

   /// Map a primal solution of the original problem forward to the reduced
   /// problem space. origsol must contain
   /// papilo_presolver_get_num_cols_original values and redsol must have space
   /// for papilo_presolver_get_reduced_num_cols values. Must be called after
   /// papilo_presolver_presolve.
   ///
   /// The forward map is linear and is computed exactly, including for
   /// aggregating reductions (parallel-column merges, where a reduced variable
   /// is a linear combination of original variables). For a feasible solution
   /// of the original problem this reproduces the corresponding reduced
   /// solution; in particular transform(postsolve(z)) == z.
   PAPILOPRESOLVE_EXPORT void
   papilo_presolver_transform_solution( PAPILO_PRESOLVER* presolver,
                                        const double* origsol, double* redsol );

#ifdef __cplusplus
}
#endif

#endif
