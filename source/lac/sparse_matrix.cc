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

#include <r3mgc/lac/sparse_matrix.h>

#include <string>
#include <utility>

R3MGC_NAMESPACE_OPEN

SparseMatrix::SparseMatrix(SparsityPattern sparsity_pattern)
  : pattern(std::move(sparsity_pattern))
  , values(pattern.n_nonzero_elements(), 0.)
{}



types::global_dof_index
SparseMatrix::m() const
{
  return pattern.n_rows();
}



types::global_dof_index
SparseMatrix::n() const
{
  return pattern.n_cols();
}



std::size_t
SparseMatrix::n_nonzero_elements() const
{
  return pattern.n_nonzero_elements();
}



const SparsityPattern &
SparseMatrix::get_sparsity_pattern() const
{
  return pattern;
}



ArrayView<const double>
SparseMatrix::get_values() const
{
  return ArrayView<const double>(values);
}



double
SparseMatrix::el(const types::global_dof_index row,
                 const types::global_dof_index col) const
{
  R3MGC_AssertIndexRange(row, m());
  R3MGC_AssertIndexRange(col, n());
  const std::size_t position = pattern.find(row, col);
  return (position == values.size()) ? 0. : values[position];
}



void
SparseMatrix::add(const types::global_dof_index row,
                  const types::global_dof_index col,
                  const double                  value)
{
  R3MGC_AssertThrow(row < m(), ExcIndexRange(row, 0, m()));
  const std::size_t position = pattern.find(row, col);
  R3MGC_AssertThrow(position != values.size(),
                    ExcMessage("The entry (" + std::to_string(row) + "," +
                               std::to_string(col) +
                               ") is not part of the sparsity pattern."));
  values[position] += value;
}



void
distribute_local_to_global(
  const FullMatrix                              &local_matrix,
  const ArrayView<const types::global_dof_index> row_indices,
  const ArrayView<const types::global_dof_index> col_indices,
  SparseMatrix                                  &global_matrix)
{
  R3MGC_AssertThrow(row_indices.size() == local_matrix.m(),
                    ExcDimensionMismatch(row_indices.size(), local_matrix.m()));
  R3MGC_AssertThrow(col_indices.size() == local_matrix.n(),
                    ExcDimensionMismatch(col_indices.size(), local_matrix.n()));

  for (unsigned int i = 0; i < local_matrix.m(); ++i)
    for (unsigned int j = 0; j < local_matrix.n(); ++j)
      global_matrix.add(row_indices[i], col_indices[j], local_matrix(i, j));
}

R3MGC_NAMESPACE_CLOSE
