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

#include <r3mgc/lac/sparsity_pattern.h>

#include <algorithm>

R3MGC_NAMESPACE_OPEN

DynamicSparsityPattern::DynamicSparsityPattern(
  const types::global_dof_index n_rows,
  const types::global_dof_index n_cols)
  : n_columns(n_cols)
  , rows(n_rows)
{}



void
DynamicSparsityPattern::add(const types::global_dof_index row,
                            const types::global_dof_index col)
{
  add_entries(row, ArrayView<const types::global_dof_index>(&col, 1));
}



void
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



types::global_dof_index
DynamicSparsityPattern::n_rows() const
{
  return rows.size();
}



types::global_dof_index
DynamicSparsityPattern::n_cols() const
{
  return n_columns;
}



ArrayView<const types::global_dof_index>
DynamicSparsityPattern::row(const types::global_dof_index row) const
{
  R3MGC_AssertIndexRange(row, rows.size());
  return ArrayView<const types::global_dof_index>(rows[row]);
}



SparsityPattern::SparsityPattern()
  : n_columns(0)
  , row_offsets(1, 0)
{}



SparsityPattern::SparsityPattern(const DynamicSparsityPattern &dynamic_pattern)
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



types::global_dof_index
SparsityPattern::n_rows() const
{
  return row_offsets.size() - 1;
}



types::global_dof_index
SparsityPattern::n_cols() const
{
  return n_columns;
}



std::size_t
SparsityPattern::n_nonzero_elements() const
{
  return column_indices.size();
}



ArrayView<const types::global_dof_index>
SparsityPattern::row(const types::global_dof_index row) const
{
  R3MGC_AssertIndexRange(row, n_rows());
  return ArrayView<const types::global_dof_index>(column_indices.data() +
                                                    row_offsets[row],
                                                  row_offsets[row + 1] -
                                                    row_offsets[row]);
}



std::size_t
SparsityPattern::row_start(const types::global_dof_index row) const
{
  R3MGC_AssertIndexRange(row, n_rows() + 1);
  return row_offsets[row];
}



std::size_t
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
