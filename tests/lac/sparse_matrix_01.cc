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

// Test SparseMatrix and distribute_local_to_global(): assemble overlapping
// local matrices, with unsorted and repeated indices, and compare every entry
// with the same sum computed in a dense matrix. Entries outside of the pattern
// and wrong sizes must throw in every build type.

#include <r3mgc/lac/full_matrix.h>
#include <r3mgc/lac/sparse_matrix.h>
#include <r3mgc/lac/sparsity_pattern.h>

#include <random>
#include <vector>

#include "../tests.h"

using namespace r3mgc;



int
main()
{
  initlog();

  using Indices = std::vector<types::global_dof_index>;

  // The entries are small integers, so that the sums are exact.
  const unsigned int n_rows = 30, n_cols = 17, n_blocks = 25;
  std::mt19937_64    generator(3);

  std::vector<Indices>    rows(n_blocks), cols(n_blocks);
  std::vector<FullMatrix> blocks;
  DynamicSparsityPattern  dynamic_pattern(n_rows, n_cols);
  FullMatrix              dense(n_rows, n_cols);
  FullMatrix              in_pattern(n_rows, n_cols);
  for (unsigned int b = 0; b < n_blocks; ++b)
    {
      for (unsigned int i = 0; i < 1 + b % 5; ++i)
        rows[b].push_back(generator() % (n_rows - 1)); // the last row is empty
      for (unsigned int j = 0; j < 1 + b % 3; ++j)
        cols[b].push_back(generator() % n_cols);

      blocks.emplace_back(rows[b].size(), cols[b].size());
      for (unsigned int i = 0; i < rows[b].size(); ++i)
        {
          dynamic_pattern.add_entries(rows[b][i], cols[b]);
          for (unsigned int j = 0; j < cols[b].size(); ++j)
            {
              blocks[b](i, j) = double(generator() % 19) - 9.;
              dense(rows[b][i], cols[b][j]) += blocks[b](i, j);
              in_pattern(rows[b][i], cols[b][j]) = 1.;
            }
        }
    }

  SparseMatrix matrix{SparsityPattern(dynamic_pattern)};
  for (unsigned int b = 0; b < n_blocks; ++b)
    distribute_local_to_global(blocks[b], rows[b], cols[b], matrix);

  bool        equal     = true;
  std::size_t n_entries = 0;
  for (unsigned int i = 0; i < n_rows; ++i)
    for (unsigned int j = 0; j < n_cols; ++j)
      {
        equal = equal && matrix.el(i, j) == dense(i, j);
        n_entries += (in_pattern(i, j) == 1.);
      }
  r3mglog << "size " << matrix.m() << " x " << matrix.n()
          << ", equal to the dense matrix: " << equal
          << ", number of entries correct: "
          << (matrix.n_nonzero_elements() == n_entries) << std::endl;

  DynamicSparsityPattern small_pattern(2, 3);
  small_pattern.add_entries(0, Indices{0, 2});
  SparseMatrix small{SparsityPattern(small_pattern)};
  small.add(0, 2, 1.5);
  small.add(0, 2, 2.);
  r3mglog << "small matrix: " << small.el(0, 0) << ' ' << small.el(0, 1) << ' '
          << small.el(0, 2) << ' ' << small.el(1, 0) << std::endl;

  check_throw(small.add(0, 1, 1.));
  check_throw(small.add(1, 0, 0.));
  check_throw(small.add(2, 0, 1.));
  check_throw(distribute_local_to_global(
    FullMatrix(2, 2), Indices{0}, Indices{0, 2}, small));
  check_throw(distribute_local_to_global(
    FullMatrix(1, 1), Indices{0}, Indices{0, 2}, small));
}
