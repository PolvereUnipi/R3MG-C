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

#ifndef r3mgc_lac_coo_matrix_h
#define r3mgc_lac_coo_matrix_h

#include <r3mgc/base/config.h>

#include <r3mgc/base/exceptions.h>
#include <r3mgc/base/types.h>

#include <r3mgc/lac/sparse_matrix.h>

#include <algorithm>
#include <ios>
#include <limits>
#include <locale>
#include <ostream>
#include <vector>

R3MGC_NAMESPACE_OPEN

/**
 * A sparse matrix in coordinate (COO) format: three arrays with the row, the
 * column, and the value of every entry.
 *
 * This is the output format of the library, chosen because every framework
 * can read it: MatSetValuesCOO() in PETSc, sparse() in MATLAB,
 * scipy.sparse.coo_matrix() in Python. It is a plain collection of data, whose
 * arrays can be passed directly to these functions. The indices start from
 * zero.
 */
struct COOMatrix
{
  /**
   * The number of rows.
   */
  types::global_dof_index n_rows = 0;

  /**
   * The number of columns.
   */
  types::global_dof_index n_cols = 0;

  /**
   * The row of every entry.
   */
  std::vector<types::global_dof_index> row_indices;

  /**
   * The column of every entry.
   */
  std::vector<types::global_dof_index> col_indices;

  /**
   * The value of every entry.
   */
  std::vector<double> values;
};



/**
 * Convert @p matrix to COO format. The entries are sorted by row and then by
 * column, and no position is repeated.
 *
 * The entries of the sparsity pattern whose value is exactly zero are not
 * exported. They are common: at a fine support point on the boundary of the
 * box of its agglomerate, many coarse basis functions vanish. On structured
 * meshes they can be more than half of the entries. Entries that are only
 * small are always kept, so that the matrix does not change.
 */
inline COOMatrix
make_coo_matrix(const SparseMatrix &matrix);



/**
 * Write @p matrix to @p out in the Matrix Market exchange format (coordinate,
 * real, general). As the format requires, the indices in the file start from
 * one.
 *
 * The values are written with 17 significant digits, so that reading them
 * back gives exactly the same numbers. The formatting flags and the locale of
 * @p out are restored at the end.
 *
 * An exception is thrown, also in release mode, if the three arrays of
 * @p matrix have different sizes, or if writing fails (e.g., because the disk
 * is full, or because the file could not be opened).
 */
inline void
write_matrix_market(const COOMatrix &matrix, std::ostream &out);


/* ------------------------- Inline functions ------------------------------ */

inline COOMatrix
make_coo_matrix(const SparseMatrix &matrix)
{
  const SparsityPattern &pattern = matrix.get_sparsity_pattern();
  const auto             values  = matrix.get_values();

  COOMatrix coo;
  coo.n_rows = matrix.m();
  coo.n_cols = matrix.n();

  const std::size_t n_entries =
    values.size() - std::count(values.begin(), values.end(), 0.);
  coo.row_indices.reserve(n_entries);
  coo.col_indices.reserve(n_entries);
  coo.values.reserve(n_entries);

  std::size_t position = 0;
  for (types::global_dof_index i = 0; i < matrix.m(); ++i)
    for (const types::global_dof_index j : pattern.row(i))
      {
        const double value = values[position++];
        if (value != 0.)
          {
            coo.row_indices.push_back(i);
            coo.col_indices.push_back(j);
            coo.values.push_back(value);
          }
      }

  return coo;
}



inline void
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

#endif
