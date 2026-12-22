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

#include <algorithm>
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


/* ------------------------- Inline functions ------------------------------ */

inline DynamicSparsityPattern::DynamicSparsityPattern(
  const types::global_dof_index n_rows,
  const types::global_dof_index n_cols)
  : n_columns(n_cols)
  , rows(n_rows)
{}



inline void
DynamicSparsityPattern::add(const types::global_dof_index row,
                            const types::global_dof_index col)
{
  add_entries(row, ArrayView<const types::global_dof_index>(&col, 1));
}



inline void
DynamicSparsityPattern::add_entries(
  const types::global_dof_index                  row,
  const ArrayView<const types::global_dof_index> cols)
{
  R3MGC_AssertThrow(row < rows.size(), ExcIndexRange(row, 0, rows.size()));
  for (const types::global_dof_index col : cols)
    R3MGC_AssertThrow(col < n_columns, ExcIndexRange(col, 0, n_columns));

  // In a transfer matrix every row is usually filled once, with increasing
  // indices, and then no sorting is needed.
  std::vector<types::global_dof_index> &entries = rows[row];
  bool                                  sorted  = true;
  entries.reserve(entries.size() + cols.size());
  for (const types::global_dof_index col : cols)
    {
      sorted = sorted && (entries.empty() || entries.back() < col);
      entries.push_back(col);
    }

  if (!sorted)
    {
      std::sort(entries.begin(), entries.end());
      entries.erase(std::unique(entries.begin(), entries.end()), entries.end());
    }
}



inline types::global_dof_index
DynamicSparsityPattern::n_rows() const
{
  return rows.size();
}



inline types::global_dof_index
DynamicSparsityPattern::n_cols() const
{
  return n_columns;
}



inline ArrayView<const types::global_dof_index>
DynamicSparsityPattern::row(const types::global_dof_index row) const
{
  R3MGC_AssertIndexRange(row, rows.size());
  return ArrayView<const types::global_dof_index>(rows[row]);
}



inline SparsityPattern::SparsityPattern()
  : n_columns(0)
  , row_offsets(1, 0)
{}



inline SparsityPattern::SparsityPattern(
  const DynamicSparsityPattern &dynamic_pattern)
  : n_columns(dynamic_pattern.n_cols())
{
  row_offsets.reserve(dynamic_pattern.n_rows() + 1);
  row_offsets.push_back(0);
  for (types::global_dof_index i = 0; i < dynamic_pattern.n_rows(); ++i)
    row_offsets.push_back(row_offsets.back() + dynamic_pattern.row(i).size());

  column_indices.reserve(row_offsets.back());
  for (types::global_dof_index i = 0; i < dynamic_pattern.n_rows(); ++i)
    {
      const auto cols = dynamic_pattern.row(i);
      column_indices.insert(column_indices.end(), cols.begin(), cols.end());
    }
}



inline types::global_dof_index
SparsityPattern::n_rows() const
{
  return row_offsets.size() - 1;
}



inline types::global_dof_index
SparsityPattern::n_cols() const
{
  return n_columns;
}



inline std::size_t
SparsityPattern::n_nonzero_elements() const
{
  return column_indices.size();
}



inline ArrayView<const types::global_dof_index>
SparsityPattern::row(const types::global_dof_index row) const
{
  R3MGC_AssertIndexRange(row, n_rows());
  return ArrayView<const types::global_dof_index>(column_indices.data() +
                                                    row_offsets[row],
                                                  row_offsets[row + 1] -
                                                    row_offsets[row]);
}



inline std::size_t
SparsityPattern::row_start(const types::global_dof_index row) const
{
  R3MGC_AssertIndexRange(row, n_rows() + 1);
  return row_offsets[row];
}



inline std::size_t
SparsityPattern::find(const types::global_dof_index row_index,
                      const types::global_dof_index col) const
{
  const auto cols     = row(row_index);
  const auto position = std::lower_bound(cols.begin(), cols.end(), col);
  if (position == cols.end() || *position != col)
    return n_nonzero_elements();
  return row_offsets[row_index] + (position - cols.begin());
}

R3MGC_NAMESPACE_CLOSE

#endif
