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

R3MGC_NAMESPACE_CLOSE

#endif
