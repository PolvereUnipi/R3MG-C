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

// Check build_point_based_transfers(): for seven sets of points (a grid and
// random points, in 2d and 3d, degrees 0..3, one or two coarse levels, with
// and without the leaf level), print the boxes of all the coarse levels and
// all the prolongation matrices, with all the entries of their sparsity
// patterns (zeros included). The same degree is used on all the levels.
//
// The expected output was generated with polyDEAL, branch
// continuous_agglo_implementation (commit b780c6d7b5), with
// PointsAgglo::agglomerate_and_compute_injection_matrices() on deal.II
// 9.9.0-pre (revision 20f665c7ab) and Boost 1.79, by a program which shares
// the generation of the points and the logging with this test. The boxes are
// the cells of the triangulations returned by that function.

#include <r3mgc/agglomeration/point_based.h>

#include <r3mgc/base/bounding_box.h>
#include <r3mgc/base/point.h>

#include <r3mgc/lac/sparse_matrix.h>

#include <random>
#include <string>
#include <utility>
#include <vector>

#include "../tests.h"

using namespace r3mgc;



// A transfer matrix, reduced to what is written to the log: its size and, for
// every row, the columns of the sparsity pattern (in increasing order) with
// their values.
struct LoggedMatrix
{
  unsigned long long                                              m = 0;
  unsigned long long                                              n = 0;
  std::vector<std::vector<std::pair<unsigned long long, double>>> rows;
};



// Return a uniformly distributed number in [0,1), using only the raw output of
// std::mt19937_64, which is the same for all the standard libraries.
double
random_value(std::mt19937_64 &generator)
{
  return (generator() >> 11) * 0x1.0p-53;
}



// Return n_points random points in the unit box.
template <int dim>
std::vector<Point<dim>>
random_points(const unsigned int n_points, const unsigned int seed)
{
  std::mt19937_64         generator(seed);
  std::vector<Point<dim>> points(n_points);
  for (auto &p : points)
    for (unsigned int d = 0; d < dim; ++d)
      p[d] = random_value(generator);
  return points;
}



// Return the points of a uniform n x n grid on the unit square, x running
// fastest.
std::vector<Point<2>>
grid_points(const unsigned int n)
{
  std::vector<Point<2>> points;
  for (unsigned int j = 0; j < n; ++j)
    for (unsigned int i = 0; i < n; ++i)
      points.emplace_back(i / (n - 1.), j / (n - 1.));
  return points;
}



// Log the boxes of all the coarse levels (coarsest first), and then all the
// prolongation matrices.
template <int dim>
void
log_transfers(const std::vector<std::vector<BoundingBox<dim>>> &boxes,
              const std::vector<LoggedMatrix>                  &prolongations)
{
  for (unsigned int level = 0; level < boxes.size(); ++level)
    {
      r3mglog << "coarse level " << level << ": " << boxes[level].size()
              << " boxes" << std::endl;
      for (unsigned int k = 0; k < boxes[level].size(); ++k)
        r3mglog << "  box " << k << ": " << boxes[level][k] << std::endl;
    }

  for (unsigned int l = 0; l < prolongations.size(); ++l)
    {
      const LoggedMatrix &matrix    = prolongations[l];
      std::size_t         n_entries = 0;
      for (const auto &row : matrix.rows)
        n_entries += row.size();

      r3mglog << "prolongation " << l << ": " << matrix.m << " x " << matrix.n
              << ", " << n_entries << " entries" << std::endl;
      for (std::size_t i = 0; i < matrix.rows.size(); ++i)
        {
          r3mglog << "  row " << i << ":";
          for (const auto &[column, value] : matrix.rows[i])
            r3mglog << ' ' << column << ':' << value;
          r3mglog << std::endl;
        }
    }
}



// Build the transfers of the given points with R*-tree parameters m and 2m,
// the same degree on all the levels, and log them.
template <unsigned int rtree_m, int dim>
void
run_case(const std::string             &name,
         const std::vector<Point<dim>> &points,
         const unsigned int             n_levels,
         const unsigned int             degree,
         const bool                     skip_leaf_level);



void
run_all_cases()
{
  run_case<2>("case 1", grid_points(9), 3, 1, true);
  run_case<2>("case 2", random_points<2>(100, 2), 3, 1, true);
  run_case<2>("case 3", random_points<2>(100, 3), 3, 0, true);
  run_case<4>("case 4", random_points<2>(600, 4), 2, 2, true);
  run_case<4>("case 5", random_points<2>(80, 5), 3, 1, false);
  run_case<4>("case 6", random_points<3>(600, 6), 2, 1, true);
  run_case<4>("case 7", random_points<2>(600, 8), 3, 3, true);
}



template <unsigned int rtree_m, int dim>
void
run_case(const std::string             &name,
         const std::vector<Point<dim>> &points,
         const unsigned int             n_levels,
         const unsigned int             degree,
         const bool                     skip_leaf_level)
{
  AgglomerationParameters parameters(n_levels, degree);
  parameters.skip_leaf_level = skip_leaf_level;

  const MultilevelTransfers<dim> transfers =
    build_point_based_transfers<rtree_m>(points, parameters);

  std::vector<LoggedMatrix> prolongations;
  for (const SparseMatrix &matrix : transfers.prolongations)
    {
      LoggedMatrix logged;
      logged.m = matrix.m();
      logged.n = matrix.n();
      logged.rows.resize(matrix.m());
      for (types::global_dof_index i = 0; i < matrix.m(); ++i)
        for (const auto j : matrix.get_sparsity_pattern().row(i))
          logged.rows[i].emplace_back(j, matrix.el(i, j));
      prolongations.push_back(std::move(logged));
    }

  r3mglog.push(name);
  log_transfers<dim>(transfers.boxes, prolongations);
  r3mglog.pop();
}



int
main()
{
  initlog();
  r3mglog.precision(10);

  run_all_cases();
}
