// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2026 by the R3MG-C authors
//
// This file is part of the R3MG-C library.
//
// Detailed license information governing the source code
// can be found in LICENSE.md at the top level directory.
//
// -----------------------------------------------------------------------------

#ifndef r3mgc_lac_coo_matrix_h
#define r3mgc_lac_coo_matrix_h

#include <r3mgc/base/config.h>

#include <r3mgc/base/types.h>

#include <r3mgc/lac/sparse_matrix.h>

#include <ostream>
#include <vector>

R3MGC_NAMESPACE_OPEN

/**
 * A sparse matrix in coordinate (COO) format: three arrays with the row, the
 * column, and the value of every entry.
 *
 * This is the output format of the library, chosen because every framework
 * can read it: MatSetValuesCOO() in PETSc, sparse() in MATLAB,
 * scipy.sparse.coo_matrix() in Python. It is a plain collection of data, whose
 * arrays can be passed directly to these functions. The indices start from
 * zero.
 */
struct COOMatrix
{
  /**
   * The number of rows.
   */
  types::global_dof_index n_rows = 0;

  /**
   * The number of columns.
   */
  types::global_dof_index n_cols = 0;

  /**
   * The row of every entry.
   */
  std::vector<types::global_dof_index> row_indices;

  /**
   * The column of every entry.
   */
  std::vector<types::global_dof_index> col_indices;

  /**
   * The value of every entry.
   */
  std::vector<double> values;
};



/**
 * Convert @p matrix to COO format. The entries are sorted by row and then by
 * column, and no position is repeated.
 *
 * All the entries of the sparsity pattern are exported, also the ones whose
 * value is zero (e.g., because a fine support point is at a node of the coarse
 * basis). Hence the structure of the result only depends on the
 * agglomeration, and not on round-off.
 */
COOMatrix
make_coo_matrix(const SparseMatrix &matrix);



/**
 * Write @p matrix to @p out in the Matrix Market exchange format (coordinate,
 * real, general). As the format requires, the indices in the file start from
 * one.
 *
 * The values are written with 17 significant digits, so that reading them
 * back gives exactly the same numbers. The formatting flags and the locale of
 * @p out are restored at the end.
 *
 * An exception is thrown, also in release mode, if the three arrays of
 * @p matrix have different sizes, or if writing fails (e.g., because the disk
 * is full, or because the file could not be opened).
 */
void
write_matrix_market(const COOMatrix &matrix, std::ostream &out);

R3MGC_NAMESPACE_CLOSE

#endif
