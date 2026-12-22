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

#include <string>
#include <utility>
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

  /**
   * Compute the product @p C = A*B, where A is this matrix. The size and the
   * sparsity pattern of @p C are set by this function, and its previous
   * content is lost. The name and the order of the arguments are those of
   * deal.II.
   *
   * The pattern of @p C has an entry (i,j) if, for some k, (i,k) is in the
   * pattern of A and (k,j) in the one of B, whatever their values are.
   *
   * An exception is thrown, also in release mode, if the sizes do not match.
   */
  void
  mmult(SparseMatrix &C, const SparseMatrix &B) const;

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
inline void
distribute_local_to_global(
  const FullMatrix                              &local_matrix,
  const ArrayView<const types::global_dof_index> row_indices,
  const ArrayView<const types::global_dof_index> col_indices,
  SparseMatrix                                  &global_matrix);


/* ------------------------- Inline functions ------------------------------ */

inline SparseMatrix::SparseMatrix(SparsityPattern sparsity_pattern)
  : pattern(std::move(sparsity_pattern))
  , values(pattern.n_nonzero_elements(), 0.)
{}



inline types::global_dof_index
SparseMatrix::m() const
{
  return pattern.n_rows();
}



inline types::global_dof_index
SparseMatrix::n() const
{
  return pattern.n_cols();
}



inline std::size_t
SparseMatrix::n_nonzero_elements() const
{
  return pattern.n_nonzero_elements();
}



inline const SparsityPattern &
SparseMatrix::get_sparsity_pattern() const
{
  return pattern;
}



inline ArrayView<const double>
SparseMatrix::get_values() const
{
  return ArrayView<const double>(values);
}



inline double
SparseMatrix::el(const types::global_dof_index row,
                 const types::global_dof_index col) const
{
  R3MGC_AssertIndexRange(row, m());
  R3MGC_AssertIndexRange(col, n());
  const std::size_t position = pattern.find(row, col);
  return (position == values.size()) ? 0. : values[position];
}



inline void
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



inline void
SparseMatrix::mmult(SparseMatrix &C, const SparseMatrix &B) const
{
  R3MGC_AssertThrow(n() == B.m(), ExcDimensionMismatch(n(), B.m()));

  DynamicSparsityPattern dynamic_pattern(m(), B.n());
  for (types::global_dof_index i = 0; i < m(); ++i)
    for (const auto k : pattern.row(i))
      dynamic_pattern.add_entries(i, B.pattern.row(k));

  // Do not write into C before the end: it could be one of the two factors.
  SparseMatrix product{SparsityPattern(dynamic_pattern)};
  for (types::global_dof_index i = 0; i < m(); ++i)
    {
      const auto columns_a = pattern.row(i);
      for (std::size_t p = 0; p < columns_a.size(); ++p)
        {
          const double a         = values[pattern.row_start(i) + p];
          const auto   k         = columns_a[p];
          const auto   columns_b = B.pattern.row(k);
          for (std::size_t q = 0; q < columns_b.size(); ++q)
            product.values[product.pattern.find(i, columns_b[q])] +=
              a * B.values[B.pattern.row_start(k) + q];
        }
    }
  C = std::move(product);
}



inline void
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

#endif
