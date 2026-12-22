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

// Test FullMatrix: access to the entries, reinit(), and rank() on matrices
// whose rank is known: zero, empty, wide and tall matrices, products of random
// factors with a given inner size, scaled matrices, and a nearly dependent
// column, which counts or not depending on the tolerance.

#include <r3mgc/lac/full_matrix.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>

#include "../tests.h"

using namespace r3mgc;



// Return an m x n matrix of rank r (with probability one), as the product of an
// m x r and an r x n random matrix, multiplied by scaling.
FullMatrix
random_matrix(const unsigned int m,
              const unsigned int n,
              const unsigned int r,
              const double       scaling,
              std::mt19937_64   &generator)
{
  const auto random_value = [&]() {
    return 2. * ((generator() >> 11) * 0x1.0p-53) - 1.;
  };

  FullMatrix a(m, r), b(r, n), product(m, n);
  for (unsigned int i = 0; i < m; ++i)
    for (unsigned int k = 0; k < r; ++k)
      a(i, k) = random_value();
  for (unsigned int k = 0; k < r; ++k)
    for (unsigned int j = 0; j < n; ++j)
      b(k, j) = random_value();
  for (unsigned int i = 0; i < m; ++i)
    for (unsigned int j = 0; j < n; ++j)
      {
        for (unsigned int k = 0; k < r; ++k)
          product(i, j) += a(i, k) * b(k, j);
        product(i, j) *= scaling;
      }
  return product;
}



int
main()
{
  initlog();

  FullMatrix matrix(2, 3);
  matrix(0, 1)             = 5.;
  matrix.row(1)[2]         = 7.;
  const auto &const_matrix = matrix;
  r3mglog << "size " << matrix.m() << " x " << matrix.n() << ", entries";
  for (unsigned int i = 0; i < 2; ++i)
    for (unsigned int j = 0; j < 3; ++j)
      r3mglog << ' ' << const_matrix(i, j);
  r3mglog << std::endl;
  r3mglog << "rank = " << matrix.rank() << std::endl;

  matrix.reinit(3, 2);
  r3mglog << "after reinit: size " << matrix.m() << " x " << matrix.n()
          << ", rank of the zero matrix = " << matrix.rank() << std::endl;
  r3mglog << "rank of the empty matrices = " << FullMatrix().rank() << ' '
          << FullMatrix(0, 4).rank() << ' ' << FullMatrix(4, 0).rank()
          << std::endl;

  // The rank must be found for every shape, and must not depend on the
  // scaling, not even close to the limits of double precision.
  std::mt19937_64 generator(1);
  for (const double scaling : {1., 1e-150, 1e150, 1e-300})
    {
      bool all_correct = true;
      for (const unsigned int m : {1, 4, 9, 27, 40})
        for (const unsigned int n : {1, 4, 8, 27})
          for (unsigned int r = 1; r <= std::min(m, n); ++r)
            all_correct =
              all_correct &&
              random_matrix(m, n, r, scaling, generator).rank() == r;
      r3mglog << "scaling 1e" << std::lround(std::log10(scaling))
              << ": all the ranks are correct " << all_correct << std::endl;
    }

  // Two columns that differ by 1e-9.
  matrix.reinit(3, 2);
  for (unsigned int i = 0; i < 3; ++i)
    matrix(i, 0) = matrix(i, 1) = 1.;
  matrix(2, 1) += 1e-9;
  r3mglog << "nearly dependent columns: rank = " << matrix.rank()
          << ", with tolerance 1e-8 = " << matrix.rank(1e-8) << std::endl;

  matrix(0, 0) = std::numeric_limits<double>::quiet_NaN();
  check_throw(matrix.rank());
}
