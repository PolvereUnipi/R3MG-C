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

#include <r3mgc/lac/full_matrix.h>

#include <algorithm>
#include <cmath>
#include <limits>

R3MGC_NAMESPACE_OPEN

FullMatrix::FullMatrix(const unsigned int n_rows, const unsigned int n_cols)
  : n_rows(n_rows)
  , n_cols(n_cols)
  , values(static_cast<std::size_t>(n_rows) * n_cols, 0.)
{}



void
FullMatrix::reinit(const unsigned int new_n_rows, const unsigned int new_n_cols)
{
  n_rows = new_n_rows;
  n_cols = new_n_cols;
  values.assign(static_cast<std::size_t>(n_rows) * n_cols, 0.);
}



unsigned int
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
