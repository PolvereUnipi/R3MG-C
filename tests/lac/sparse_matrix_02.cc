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

// Test SparseMatrix::mmult(): compare the entries and the pattern of products
// of random sparse matrices, with some empty rows and some entries equal to
// zero, with the same product computed with dense matrices. The result can be
// one of the factors, and wrong sizes must throw in every build type.

#include <r3mgc/lac/full_matrix.h>
#include <r3mgc/lac/sparse_matrix.h>
#include <r3mgc/lac/sparsity_pattern.h>

#include <random>

#include "../tests.h"

using namespace r3mgc;



// The entries are small integers, so that the products are exact.
SparseMatrix
random_matrix(const unsigned int m,
              const unsigned int n,
              const unsigned int n_entries,
              std::mt19937_64   &generator)
{
  DynamicSparsityPattern pattern(m, n);
  for (unsigned int k = 0; k < n_entries; ++k)
    {
      const unsigned int row = generator() % m;
      pattern.add(row, generator() % n);
    }
  SparseMatrix matrix{SparsityPattern(pattern)};
  for (unsigned int i = 0; i < m; ++i)
    for (const auto j : matrix.get_sparsity_pattern().row(i))
      matrix.add(i, j, double(generator() % 7) - 3.);
  return matrix;
}



bool
is_product(const SparseMatrix &C, const SparseMatrix &A, const SparseMatrix &B)
{
  if (C.m() != A.m() || C.n() != B.n())
    return false;

  const auto is_stored =
    [](const SparseMatrix &matrix, const unsigned int i, const unsigned int j) {
      for (const auto k : matrix.get_sparsity_pattern().row(i))
        if (k == j)
          return true;
      return false;
    };
  for (unsigned int i = 0; i < C.m(); ++i)
    for (unsigned int j = 0; j < C.n(); ++j)
      {
        double sum    = 0.;
        bool   stored = false;
        for (unsigned int k = 0; k < A.n(); ++k)
          {
            sum += A.el(i, k) * B.el(k, j);
            stored = stored || (is_stored(A, i, k) && is_stored(B, k, j));
          }
        if (C.el(i, j) != sum || is_stored(C, i, j) != stored)
          return false;
      }
  return true;
}



int
main()
{
  initlog();

  std::mt19937_64    generator(7);
  const SparseMatrix A = random_matrix(20, 15, 50, generator);
  const SparseMatrix B = random_matrix(15, 12, 40, generator);
  const SparseMatrix D = random_matrix(15, 15, 45, generator);

  SparseMatrix C;
  A.mmult(C, B);
  r3mglog << C.m() << " x " << C.n() << ", " << C.n_nonzero_elements()
          << " entries, correct: " << is_product(C, A, B) << std::endl;

  // Overwrite a matrix of a different size.
  D.mmult(C, B);
  r3mglog << C.m() << " x " << C.n() << ", " << C.n_nonzero_elements()
          << " entries, correct: " << is_product(C, D, B) << std::endl;

  // The result is one of the factors, or both.
  C = A;
  C.mmult(C, D);
  r3mglog << "result in the left factor: " << is_product(C, A, D) << std::endl;
  C = B;
  D.mmult(C, C);
  r3mglog << "result in the right factor: " << is_product(C, D, B) << std::endl;
  C = D;
  C.mmult(C, C);
  r3mglog << "square: " << is_product(C, D, D) << std::endl;

  // The product of matrices without entries.
  SparseMatrix{SparsityPattern(DynamicSparsityPattern(3, 2))}.mmult(
    C, SparseMatrix{SparsityPattern(DynamicSparsityPattern(2, 4))});
  r3mglog << C.m() << " x " << C.n() << ", " << C.n_nonzero_elements()
          << " entries" << std::endl;

  check_throw(B.mmult(C, A));
}
