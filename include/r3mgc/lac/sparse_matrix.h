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

#ifndef r3mgc_lac_sparse_matrix_h
#define r3mgc_lac_sparse_matrix_h

#include <r3mgc/base/config.h>

#include <r3mgc/base/array_view.h>
#include <r3mgc/base/exceptions.h>
#include <r3mgc/base/types.h>

#include <r3mgc/lac/full_matrix.h>
#include <r3mgc/lac/sparsity_pattern.h>

#include <vector>

R3MGC_NAMESPACE_OPEN

/**
 * A sparse matrix in compressed sparse row (CSR) format, with a fixed
 * sparsity pattern.
 *
 * The library assembles the transfer matrices in this format, and then
 * exports them (see make_coo_matrix()). It is not meant to be used in a
 * solver: that is the task of the AMG framework that receives the matrices.
 *
 * Contrary to deal.II, the matrix owns its sparsity pattern rather than
 * pointing to one, so that it has no lifetime requirement.
 */
class SparseMatrix
{
public:
  /**
   * An empty matrix, with no rows and no columns.
   */
  SparseMatrix() = default;

  /**
   * Build a matrix with the given sparsity pattern and all the entries equal
   * to zero.
   */
  explicit SparseMatrix(SparsityPattern pattern);

  /**
   * Return the number of rows.
   */
  types::global_dof_index
  m() const;

  /**
   * Return the number of columns.
   */
  types::global_dof_index
  n() const;

  /**
   * Return the number of stored entries, including those that are equal to
   * zero.
   */
  std::size_t
  n_nonzero_elements() const;

  /**
   * Return the sparsity pattern.
   */
  const SparsityPattern &
  get_sparsity_pattern() const;

  /**
   * Return the values of all the entries, in the order of the sparsity
   * pattern.
   */
  ArrayView<const double>
  get_values() const;

  /**
   * Return the value of the entry (@p row, @p col), or zero if it is not part
   * of the sparsity pattern.
   */
  double
  el(const types::global_dof_index row,
     const types::global_dof_index col) const;

  /**
   * Add @p value to the entry (@p row, @p col). If the entry is not part of
   * the sparsity pattern an exception is thrown, also in release mode:
   * otherwise a wrong pattern would silently give a wrong matrix.
   */
  void
  add(const types::global_dof_index row,
      const types::global_dof_index col,
      const double                  value);

private:
  /**
   * The positions of the entries.
   */
  SparsityPattern pattern;

  /**
   * The values of the entries.
   */
  std::vector<double> values;
};



/**
 * Add the entries of @p local_matrix to @p global_matrix: the entry (i,j) of
 * the first is added to the entry (@p row_indices[i], @p col_indices[j]) of
 * the second.
 *
 * In a transfer matrix, @p row_indices are the fine degrees of freedom owned
 * by an agglomerate, and @p col_indices its coarse ones. The name and the
 * order of the arguments are those of deal.II's AffineConstraints, but there
 * are no constraints here.
 *
 * An exception is thrown, also in release mode, if the sizes do not match or
 * if an entry is not part of the sparsity pattern of @p global_matrix.
 */
void
distribute_local_to_global(
  const FullMatrix                              &local_matrix,
  const ArrayView<const types::global_dof_index> row_indices,
  const ArrayView<const types::global_dof_index> col_indices,
  SparseMatrix                                  &global_matrix);

R3MGC_NAMESPACE_CLOSE

#endif
