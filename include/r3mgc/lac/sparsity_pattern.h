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

#ifndef r3mgc_lac_sparsity_pattern_h
#define r3mgc_lac_sparsity_pattern_h

#include <r3mgc/base/config.h>

#include <r3mgc/base/array_view.h>
#include <r3mgc/base/exceptions.h>
#include <r3mgc/base/types.h>

#include <vector>

R3MGC_NAMESPACE_OPEN

/**
 * A sparsity pattern to which entries can be added in any order.
 *
 * This is the object to use while the positions of the nonzero entries of a
 * transfer matrix are being collected. Every row is a separate sorted array,
 * which is flexible but wasteful: once all the entries are known, convert it
 * to a SparsityPattern.
 */
class DynamicSparsityPattern
{
public:
  /**
   * Build an empty pattern with @p n_rows rows and @p n_cols columns.
   */
  DynamicSparsityPattern(const types::global_dof_index n_rows,
                         const types::global_dof_index n_cols);

  /**
   * Add the entry (@p row, @p col). Nothing happens if it is already there.
   */
  void
  add(const types::global_dof_index row, const types::global_dof_index col);

  /**
   * Add the entries of row @p row in the columns @p cols, which can be in any
   * order, and already be part of the pattern. In a transfer matrix, these
   * are the coarse degrees of freedom of the agglomerate that owns the fine
   * degree of freedom @p row.
   *
   * An exception is thrown, also in release mode, if an index is out of
   * range: such an index comes from inconsistent input data, and would
   * silently corrupt the matrix.
   */
  void
  add_entries(const types::global_dof_index                  row,
              const ArrayView<const types::global_dof_index> cols);

  /**
   * Return the number of rows.
   */
  types::global_dof_index
  n_rows() const;

  /**
   * Return the number of columns.
   */
  types::global_dof_index
  n_cols() const;

  /**
   * Return the columns of the entries of row @p row, in increasing order.
   */
  ArrayView<const types::global_dof_index>
  row(const types::global_dof_index row) const;

private:
  /**
   * The number of columns.
   */
  types::global_dof_index n_columns;

  /**
   * For every row, the columns of its entries, in increasing order and
   * without repetitions.
   */
  std::vector<std::vector<types::global_dof_index>> rows;
};



/**
 * A sparsity pattern in compressed sparse row (CSR) format: the columns of all
 * the entries are stored in a single array, row by row, together with the
 * position at which every row starts.
 *
 * The columns of each row are always in increasing order. This differs from
 * deal.II, which stores the diagonal entry of square matrices first.
 */
class SparsityPattern
{
public:
  /**
   * An empty pattern, with no rows and no columns.
   */
  SparsityPattern();

  /**
   * Compress @p dynamic_pattern.
   */
  explicit SparsityPattern(const DynamicSparsityPattern &dynamic_pattern);

  /**
   * Return the number of rows.
   */
  types::global_dof_index
  n_rows() const;

  /**
   * Return the number of columns.
   */
  types::global_dof_index
  n_cols() const;

  /**
   * Return the number of entries of the pattern.
   */
  std::size_t
  n_nonzero_elements() const;

  /**
   * Return the columns of the entries of row @p row, in increasing order.
   */
  ArrayView<const types::global_dof_index>
  row(const types::global_dof_index row) const;

  /**
   * Return the position of the first entry of row @p row in the array of all
   * the entries. The argument n_rows() is allowed, and gives
   * n_nonzero_elements().
   */
  std::size_t
  row_start(const types::global_dof_index row) const;

  /**
   * Return the position of the entry (@p row, @p col) in the array of all the
   * entries, or n_nonzero_elements() if it is not part of the pattern.
   */
  std::size_t
  find(const types::global_dof_index row,
       const types::global_dof_index col) const;

private:
  /**
   * The number of columns.
   */
  types::global_dof_index n_columns;

  /**
   * An array with n_rows()+1 entries: row i is the slice
   * [row_offsets[i], row_offsets[i+1]) of column_indices.
   */
  std::vector<std::size_t> row_offsets;

  /**
   * The columns of all the entries, row by row.
   */
  std::vector<types::global_dof_index> column_indices;
};

R3MGC_NAMESPACE_CLOSE

#endif
