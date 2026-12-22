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

// Test DynamicSparsityPattern and SparsityPattern: entries added in any order
// and more than once, empty rows, and conversion to CSR format. Indices out of
// range must throw in every build type.

#include <r3mgc/lac/sparsity_pattern.h>

#include <vector>

#include "../tests.h"

using namespace r3mgc;



template <typename PatternType>
void
log_pattern(const PatternType &pattern)
{
  r3mglog << pattern.n_rows() << " x " << pattern.n_cols() << std::endl;
  for (types::global_dof_index i = 0; i < pattern.n_rows(); ++i)
    {
      r3mglog << "row " << i << ":";
      for (const auto j : pattern.row(i))
        r3mglog << ' ' << j;
      r3mglog << std::endl;
    }
}



int
main()
{
  initlog();

  using Indices = std::vector<types::global_dof_index>;

  DynamicSparsityPattern dynamic_pattern(5, 8);
  dynamic_pattern.add_entries(0, Indices{4, 5, 6, 7});
  dynamic_pattern.add_entries(3, Indices{7, 2, 2, 0});
  dynamic_pattern.add_entries(3, Indices{1, 2, 3});
  dynamic_pattern.add(4, 5);
  dynamic_pattern.add(4, 1);
  dynamic_pattern.add(4, 5);
  dynamic_pattern.add_entries(1, Indices());

  r3mglog.push("dynamic");
  log_pattern(dynamic_pattern);
  r3mglog.pop();

  const SparsityPattern pattern(dynamic_pattern);
  r3mglog.push("compressed");
  log_pattern(pattern);
  r3mglog << "entries: " << pattern.n_nonzero_elements() << ", row starts:";
  for (types::global_dof_index i = 0; i <= pattern.n_rows(); ++i)
    r3mglog << ' ' << pattern.row_start(i);
  r3mglog << std::endl;
  r3mglog << "positions of (0,4) (3,0) (3,7) (4,5): " << pattern.find(0, 4)
          << ' ' << pattern.find(3, 0) << ' ' << pattern.find(3, 7) << ' '
          << pattern.find(4, 5) << std::endl;
  r3mglog << "not in the pattern, (0,3) (1,0) (3,4) (4,7): "
          << pattern.find(0, 3) << ' ' << pattern.find(1, 0) << ' '
          << pattern.find(3, 4) << ' ' << pattern.find(4, 7) << std::endl;
  r3mglog.pop();

  r3mglog.push("empty");
  log_pattern(SparsityPattern());
  log_pattern(SparsityPattern(DynamicSparsityPattern(2, 0)));
  r3mglog.pop();

  check_throw(dynamic_pattern.add(5, 0));
  check_throw(dynamic_pattern.add(0, 8));
}
