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

#include <r3mgc/base/exceptions.h>

#include <r3mgc/lac/coo_matrix.h>

#include <ios>
#include <limits>
#include <locale>

R3MGC_NAMESPACE_OPEN

COOMatrix
make_coo_matrix(const SparseMatrix &matrix)
{
  const SparsityPattern &pattern = matrix.get_sparsity_pattern();
  const auto             values  = matrix.get_values();

  COOMatrix coo;
  coo.n_rows = matrix.m();
  coo.n_cols = matrix.n();
  coo.row_indices.reserve(matrix.n_nonzero_elements());
  coo.col_indices.reserve(matrix.n_nonzero_elements());
  coo.values.assign(values.begin(), values.end());

  for (types::global_dof_index i = 0; i < matrix.m(); ++i)
    for (const types::global_dof_index j : pattern.row(i))
      {
        coo.row_indices.push_back(i);
        coo.col_indices.push_back(j);
      }

  return coo;
}



void
write_matrix_market(const COOMatrix &matrix, std::ostream &out)
{
  R3MGC_AssertThrow(matrix.row_indices.size() == matrix.values.size(),
                    ExcDimensionMismatch(matrix.row_indices.size(),
                                         matrix.values.size()));
  R3MGC_AssertThrow(matrix.col_indices.size() == matrix.values.size(),
                    ExcDimensionMismatch(matrix.col_indices.size(),
                                         matrix.values.size()));

  // A locale can change the decimal separator or group the digits, and the
  // file would not be readable: always use the "C" one.
  const std::locale        old_locale = out.imbue(std::locale::classic());
  const std::ios::fmtflags old_flags  = out.flags(std::ios::dec);
  const std::streamsize    old_precision =
    out.precision(std::numeric_limits<double>::max_digits10);

  out << "%%MatrixMarket matrix coordinate real general\n"
      << matrix.n_rows << ' ' << matrix.n_cols << ' ' << matrix.values.size()
      << '\n';
  for (std::size_t k = 0; k < matrix.values.size(); ++k)
    out << matrix.row_indices[k] + 1 << ' ' << matrix.col_indices[k] + 1 << ' '
        << matrix.values[k] << '\n';
  out.flush();

  out.precision(old_precision);
  out.flags(old_flags);
  out.imbue(old_locale);

  R3MGC_AssertThrow(out.good(),
                    ExcMessage("Writing the matrix in Matrix Market format "
                               "failed."));
}

R3MGC_NAMESPACE_CLOSE
