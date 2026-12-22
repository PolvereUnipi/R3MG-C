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

#ifndef r3mgc_lac_full_matrix_h
#define r3mgc_lac_full_matrix_h

#include <r3mgc/base/config.h>

#include <r3mgc/base/array_view.h>
#include <r3mgc/base/exceptions.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

R3MGC_NAMESPACE_OPEN

/**
 * A dense rectangular matrix, stored row by row.
 *
 * It holds the local interpolation matrix of one agglomerate: entry (i,j) is
 * the value of the j-th coarse basis function at the i-th fine support point
 * of the agglomerate. The library needs only two operations on it: adding it
 * to a global sparse matrix (see distribute_local_to_global()), and finding
 * out whether its columns are linearly independent (see rank()). If they are
 * not, the coarse functions are not independent on the fine space, and the
 * level matrix P^T A P is singular.
 */
class FullMatrix
{
public:
  /**
   * Build a matrix with @p n_rows rows and @p n_cols columns, with all the
   * entries equal to zero.
   */
  explicit FullMatrix(const unsigned int n_rows = 0,
                      const unsigned int n_cols = 0);

  /**
   * Change the size of the matrix, and set all the entries to zero. The memory
   * is reused if possible, so that a single object can serve all the
   * agglomerates of a level.
   */
  void
  reinit(const unsigned int n_rows, const unsigned int n_cols);

  /**
   * Return the number of rows.
   */
  unsigned int
  m() const;

  /**
   * Return the number of columns.
   */
  unsigned int
  n() const;

  /**
   * Read access to the entry in row @p i and column @p j.
   */
  const double &
  operator()(const unsigned int i, const unsigned int j) const;

  /**
   * Read and write access to the entry in row @p i and column @p j.
   */
  double &
  operator()(const unsigned int i, const unsigned int j);

  /**
   * Return a writable view of row @p i. Together with
   * LagrangeBasis::shape_values(), it fills a row without copies.
   */
  ArrayView<double>
  row(const unsigned int i);

  /**
   * Return the numerical rank of the matrix, computed with a Householder QR
   * factorization with column pivoting.
   *
   * At step k, the pivot is the norm of the longest of the remaining columns,
   * once their components along the columns already chosen are removed. The
   * rank is the number of pivots larger than @p relative_tolerance times the
   * first one. The test is therefore independent of the scaling of the
   * matrix.
   *
   * If @p relative_tolerance is negative (the default), max(m,n) times the
   * machine epsilon is used: only the columns that are dependent up to
   * round-off are discarded. A larger value also rejects matrices that are
   * just badly conditioned.
   *
   * An exception is thrown, also in release mode, if an entry is not finite,
   * since the rank would be meaningless.
   */
  unsigned int
  rank(const double relative_tolerance = -1.) const;

private:
  /**
   * The number of rows.
   */
  unsigned int n_rows;

  /**
   * The number of columns.
   */
  unsigned int n_cols;

  /**
   * The entries, row by row.
   */
  std::vector<double> values;
};



/* ------------------------- Inline functions ------------------------------ */

inline unsigned int
FullMatrix::m() const
{
  return n_rows;
}



inline unsigned int
FullMatrix::n() const
{
  return n_cols;
}



inline const double &
FullMatrix::operator()(const unsigned int i, const unsigned int j) const
{
  R3MGC_AssertIndexRange(i, n_rows);
  R3MGC_AssertIndexRange(j, n_cols);
  return values[static_cast<std::size_t>(i) * n_cols + j];
}



inline double &
FullMatrix::operator()(const unsigned int i, const unsigned int j)
{
  R3MGC_AssertIndexRange(i, n_rows);
  R3MGC_AssertIndexRange(j, n_cols);
  return values[static_cast<std::size_t>(i) * n_cols + j];
}



inline ArrayView<double>
FullMatrix::row(const unsigned int i)
{
  R3MGC_AssertIndexRange(i, n_rows);
  return ArrayView<double>(values.data() + static_cast<std::size_t>(i) * n_cols,
                           n_cols);
}



inline FullMatrix::FullMatrix(const unsigned int n_rows,
                              const unsigned int n_cols)
  : n_rows(n_rows)
  , n_cols(n_cols)
  , values(static_cast<std::size_t>(n_rows) * n_cols, 0.)
{}



inline void
FullMatrix::reinit(const unsigned int new_n_rows, const unsigned int new_n_cols)
{
  n_rows = new_n_rows;
  n_cols = new_n_cols;
  values.assign(static_cast<std::size_t>(n_rows) * n_cols, 0.);
}



inline unsigned int
FullMatrix::rank(const double relative_tolerance) const
{
  const double tolerance =
    (relative_tolerance < 0.) ?
      std::max(n_rows, n_cols) * std::numeric_limits<double>::epsilon() :
      relative_tolerance;

  // Work on a copy stored by columns, which are what the algorithm acts on.
  std::vector<std::vector<double>> columns(n_cols, std::vector<double>(n_rows));
  for (unsigned int j = 0; j < n_cols; ++j)
    for (unsigned int i = 0; i < n_rows; ++i)
      {
        columns[j][i] = (*this)(i, j);
        R3MGC_AssertThrow(std::isfinite(columns[j][i]),
                          ExcMessage("The rank of a matrix with entries that "
                                     "are not finite is not defined."));
      }

  double             first_pivot = 0.;
  const unsigned int max_rank    = std::min(n_rows, n_cols);
  for (unsigned int k = 0; k < max_rank; ++k)
    {
      // Find the longest remaining column, considering only the rows from k
      // on. The norms are computed from scratch: updating them is cheaper but
      // subject to cancellation, and these matrices are small.
      unsigned int pivot_column = k;
      double       pivot        = -1.;
      for (unsigned int j = k; j < n_cols; ++j)
        {
          double norm = 0.;
          for (unsigned int i = k; i < n_rows; ++i)
            norm = std::hypot(norm, columns[j][i]);
          if (norm > pivot)
            {
              pivot        = norm;
              pivot_column = j;
            }
        }

      if (k == 0)
        first_pivot = pivot;
      if (pivot <= tolerance * first_pivot)
        return k;

      std::swap(columns[k], columns[pivot_column]);

      // Build the Householder vector v that maps column k to a multiple of the
      // k-th unit vector. The sign avoids cancellation. The column is divided
      // by its norm, so that no product below can over- or underflow.
      std::vector<double> &v = columns[k];
      for (unsigned int i = k; i < n_rows; ++i)
        v[i] /= pivot;
      v[k] += (v[k] >= 0.) ? 1. : -1.;

      // With this scaling |v|^2 = 2 |v_k|.
      const double half_norm_square = std::abs(v[k]);
      for (unsigned int j = k + 1; j < n_cols; ++j)
        {
          double product = 0.;
          for (unsigned int i = k; i < n_rows; ++i)
            product += v[i] * columns[j][i];
          product /= half_norm_square;
          for (unsigned int i = k; i < n_rows; ++i)
            columns[j][i] -= product * v[i];
        }
    }

  return max_rank;
}

R3MGC_NAMESPACE_CLOSE

#endif
