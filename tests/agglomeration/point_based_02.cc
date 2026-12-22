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

// Test the properties of the transfers with point-based agglomeration that do
// not need a reference implementation, for random points in one, two, and three
// dimensions, also with different degrees on different levels:
// - a polynomial of degree p in every variable, where p is the degree of the
//   coarsest space, is transferred exactly through all the levels to the fine
//   points;
// - with several components and an arbitrary numbering of the fine degrees of
//   freedom, the entries are the ones of the scalar matrix, and different
//   components are not coupled.

#include <r3mgc/agglomeration/point_based.h>

#include <r3mgc/lac/coo_matrix.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include "../tests.h"

using namespace r3mgc;



template <int dim>
std::vector<Point<dim>>
random_points(const unsigned int n, const unsigned int seed)
{
  std::mt19937_64         generator(seed);
  std::vector<Point<dim>> points(n);
  for (auto &p : points)
    for (unsigned int d = 0; d < dim; ++d)
      p[d] = (generator() >> 11) * 0x1.0p-53;
  return points;
}



// A polynomial of degree p in every variable.
template <int dim>
double
polynomial(const Point<dim> &x, const unsigned int p)
{
  double product = 1.;
  for (unsigned int d = 0; d < dim; ++d)
    {
      double factor = 0.;
      for (unsigned int k = 0; k <= p; ++k)
        factor = factor * x[d] + (k + d + 1.);
      product *= factor;
    }
  return product;
}



std::vector<double>
vmult(const SparseMatrix &matrix, const std::vector<double> &x)
{
  std::vector<double> y(matrix.m(), 0.);
  const COOMatrix     coo = make_coo_matrix(matrix);
  for (std::size_t k = 0; k < coo.values.size(); ++k)
    y[coo.row_indices[k]] += coo.values[k] * x[coo.col_indices[k]];
  return y;
}



template <unsigned int rtree_m, int dim>
void
test_reproduction(const unsigned int             n_points,
                  const AgglomerationParameters &parameters)
{
  const auto points = random_points<dim>(n_points, 17);
  const auto transfers =
    build_point_based_transfers<rtree_m>(points, parameters);

  const unsigned int       p = transfers.degrees[0];
  const LagrangeBasis<dim> basis(p);
  std::vector<double>      values;
  for (const auto &box : transfers.boxes[0])
    for (const auto &node : basis.get_unit_support_points())
      values.push_back(polynomial(box.unit_to_real(node), p));

  r3mglog << dim << "d, degrees";
  for (const unsigned int degree : transfers.degrees)
    r3mglog << ' ' << degree;
  r3mglog << ", sizes";
  for (const auto &prolongation : transfers.prolongations)
    {
      r3mglog << ' ' << prolongation.m() << 'x' << prolongation.n();
      values = vmult(prolongation, values);
    }

  double error = 0.;
  for (unsigned int i = 0; i < n_points; ++i)
    error = std::max(error,
                     std::abs(values[i] - polynomial(points[i], p)) /
                       std::abs(polynomial(points[i], p)));
  r3mglog << ": exact " << (error < 1e-12) << std::endl;
}



void
test_components()
{
  const unsigned int            n_points = 700, n_components = 3;
  const auto                    points = random_points<2>(n_points, 5);
  const AgglomerationParameters parameters(3, std::vector<unsigned int>{1, 2});

  // A random numbering of the fine degrees of freedom.
  std::vector<types::global_dof_index> dof_indices(n_points * n_components);
  std::iota(dof_indices.begin(), dof_indices.end(), 0);
  std::mt19937_64 generator(11);
  for (std::size_t i = dof_indices.size() - 1; i > 0; --i)
    std::swap(dof_indices[i], dof_indices[generator() % (i + 1)]);

  const auto scalar = build_point_based_transfers<4>(points, parameters);
  const auto vector = build_point_based_transfers<4>(points,
                                                     parameters,
                                                     n_components,
                                                     dof_indices);

  for (unsigned int l = 0; l < scalar.prolongations.size(); ++l)
    {
      const SparseMatrix &p = scalar.prolongations[l];
      const SparseMatrix &q = vector.prolongations[l];

      // The coarse spaces are interleaved, the fine one has its own numbering.
      const auto row_index = [&](const types::global_dof_index i,
                                 const unsigned int            c) {
        return (l + 1 == scalar.prolongations.size()) ?
                 dof_indices[i * n_components + c] :
                 i * n_components + c;
      };

      bool equal =
        q.m() == p.m() * n_components && q.n() == p.n() * n_components &&
        q.n_nonzero_elements() == p.n_nonzero_elements() * n_components;
      for (types::global_dof_index i = 0; i < p.m(); ++i)
        for (const auto j : p.get_sparsity_pattern().row(i))
          for (unsigned int c = 0; c < n_components; ++c)
            equal = equal &&
                    q.el(row_index(i, c), j * n_components + c) == p.el(i, j);
      r3mglog << "components, transfer " << l << ": " << q.m() << 'x' << q.n()
              << ", as the scalar one " << equal << std::endl;
    }
}



int
main()
{
  initlog();

  using Degrees = std::vector<unsigned int>;

  test_reproduction<2, 1>(300, AgglomerationParameters(4, 1));
  test_reproduction<4, 1>(700, AgglomerationParameters(3, Degrees{2, 4}));
  test_reproduction<2, 2>(300, AgglomerationParameters(2, 0));
  test_reproduction<2, 2>(300, AgglomerationParameters(4, 1));
  test_reproduction<4, 2>(700, AgglomerationParameters(3, Degrees{0, 2}));
  test_reproduction<4, 2>(700, AgglomerationParameters(3, Degrees{1, 2}));
  test_reproduction<5, 2>(1100, AgglomerationParameters(3, Degrees{2, 3}));
  test_reproduction<4, 3>(900, AgglomerationParameters(3, 1));
  test_reproduction<7, 3>(3000, AgglomerationParameters(3, Degrees{1, 2}));

  // All the leaf nodes contain at least 9 points.
  AgglomerationParameters with_leaves(3, 2);
  with_leaves.skip_leaf_level = false;
  test_reproduction<9, 2>(1000, with_leaves);

  test_components();
}
