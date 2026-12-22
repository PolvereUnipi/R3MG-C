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

// Test the conversion of a SparseMatrix to COO format, and the Matrix Market
// writer: an entry equal to zero, which is not exported, and an empty row, the
// text of a small file, values that must be read back exactly, a stream with
// unusual formatting and a locale with a decimal comma, and the error cases.

#include <r3mgc/lac/coo_matrix.h>
#include <r3mgc/lac/sparse_matrix.h>
#include <r3mgc/lac/sparsity_pattern.h>

#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <vector>

#include "../tests.h"

using namespace r3mgc;



// Write numbers as, e.g., 1.234,5.
struct CommaPunctuation : public std::numpunct<char>
{
  char
  do_decimal_point() const override
  {
    return ',';
  }

  char
  do_thousands_sep() const override
  {
    return '.';
  }

  std::string
  do_grouping() const override
  {
    return "\3";
  }
};



void
log_text(const std::string &text)
{
  std::istringstream in(text);
  std::string        line;
  while (std::getline(in, line))
    r3mglog << line << std::endl;
}



int
main()
{
  initlog();

  using Indices = std::vector<types::global_dof_index>;

  DynamicSparsityPattern dynamic_pattern(3, 2000);
  dynamic_pattern.add_entries(0, Indices{1999, 0});
  dynamic_pattern.add_entries(2, Indices{1, 0, 5});
  SparseMatrix matrix{SparsityPattern(dynamic_pattern)};
  matrix.add(0, 0, 0.5);
  matrix.add(0, 1999, -0.25);
  matrix.add(2, 0, 1234.5);
  matrix.add(2, 5, 1e-20); // small, but not zero; (2,1) is zero

  const COOMatrix coo = make_coo_matrix(matrix);
  r3mglog << coo.n_rows << " x " << coo.n_cols << std::endl;
  r3mglog << "entries:";
  for (std::size_t k = 0; k < coo.values.size(); ++k)
    r3mglog << " (" << coo.row_indices[k] << ',' << coo.col_indices[k] << ')';
  r3mglog << std::endl;
  r3mglog << "values correct: "
          << (coo.values == std::vector<double>{0.5, -0.25, 1234.5, 1e-20})
          << std::endl;

  std::ostringstream plain;
  write_matrix_market(coo, plain);
  r3mglog.push("file");
  log_text(plain.str());
  r3mglog.pop();

  // The state of the stream must not change the file, and must be preserved.
  std::ostringstream unusual;
  unusual.imbue(std::locale(std::locale::classic(), new CommaPunctuation));
  unusual << std::hex << std::showpos << std::fixed << std::setprecision(2);
  write_matrix_market(coo, unusual);
  r3mglog << "same file: " << (unusual.str() == plain.str()) << std::endl;
  unusual.str("");
  unusual << 1234.567;
  r3mglog << "state of the stream: " << unusual.str() << std::endl;

  // Values that need all the digits.
  COOMatrix difficult;
  difficult.n_rows = 1;
  difficult.n_cols = 5;
  difficult.values = {0.1,
                      1. / 3.,
                      1. + std::numeric_limits<double>::epsilon(),
                      -std::numeric_limits<double>::max(),
                      std::numeric_limits<double>::min()};
  difficult.row_indices.assign(5, 0);
  difficult.col_indices = {0, 1, 2, 3, 4};
  std::stringstream stream;
  write_matrix_market(difficult, stream);
  std::string line;
  std::getline(stream, line);
  std::getline(stream, line);
  bool exact = true;
  for (const double value : difficult.values)
    {
      std::string row, col, text;
      stream >> row >> col >> text;
      exact = exact && std::stod(text) == value;
    }
  r3mglog << "values read back exactly: " << exact << std::endl;

  std::ostringstream empty;
  write_matrix_market(COOMatrix(), empty);
  r3mglog.push("empty");
  log_text(empty.str());
  r3mglog.pop();

  std::ofstream not_open;
  check_throw(write_matrix_market(coo, not_open));
  difficult.values.pop_back();
  check_throw(write_matrix_market(difficult, plain));
}
