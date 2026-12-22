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

// Test the LagrangeBasis class in one, two, and three dimensions for degrees
// 0 to 4: number of functions, lexicographic numbering of the support points
// (x running fastest), delta property at the nodes, partition of unity, exact
// interpolation of polynomials of degree p in every variable, and agreement
// of shape_values() with shape_value(). Every check is logged as 0 or 1.

#include <r3mgc/fe/lagrange_basis.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "../tests.h"

using namespace r3mgc;



// Round-off in the values at the nodes, which lie in the unit box.
const double delta_tolerance = 1e-13;

// The sum has terms of both signs, larger than one outside the unit box.
const double unity_tolerance = 1e-12;

// Relative to max(1, |exact value|): the interpolated polynomial and the basis
// functions grow outside the unit box.
const double reproduction_tolerance = 1e-11;

// The two functions form the same products; allow for contraction of
// floating point operations by the compiler.
const double consistency_tolerance = 1e-14;



// A polynomial of degree p in every variable which is not a single tensor
// product.
template <int dim>
double
polynomial(const Point<dim> &x, const unsigned int p)
{
  double product = 1.;
  double sum     = 0.;
  for (unsigned int d = 0; d < dim; ++d)
    {
      double factor = 0.;
      double power  = 1.;
      for (unsigned int k = 0; k <= p; ++k)
        {
          factor += (k % 2 == 0 ? 1. : -1.) * (k + d + 1.) * power;
          if (k < p)
            power *= x[d];
        }
      product *= factor;
      sum += (d + 1.) * power;
    }
  return product + sum;
}



// Fixed points: two inside the unit box, one on its boundary, and one outside.
template <int dim>
std::vector<Point<dim>>
evaluation_points()
{
  const double coordinates[4][3] = {{0.3, 0.7, 0.45},
                                    {0.91, 0.08, 0.62},
                                    {0., 1., 0.25},
                                    {1.3, -0.2, 1.1}};

  std::vector<Point<dim>> points(4);
  for (unsigned int q = 0; q < 4; ++q)
    for (unsigned int d = 0; d < dim; ++d)
      points[q][d] = coordinates[q][d];
  return points;
}



template <int dim>
void
test(const unsigned int degree)
{
  r3mglog.push(std::to_string(dim) + "d");
  r3mglog.push("p" + std::to_string(degree));

  const LagrangeBasis<dim> basis(degree);
  const LagrangeBasis<1>   basis_1d(degree);

  const unsigned int n = basis.n_dofs_per_cell();

  unsigned int expected_n = 1;
  for (unsigned int d = 0; d < dim; ++d)
    expected_n *= degree + 1;

  r3mglog << "n_dofs_per_cell = " << n << ", ok: "
          << (basis.degree() == degree && n == expected_n &&
              basis.get_unit_support_points().size() == expected_n)
          << std::endl;

  const std::vector<Point<dim>> &nodes = basis.get_unit_support_points();

  bool numbering = true;
  for (unsigned int i = 0; i < n; ++i)
    {
      unsigned int stride = 1;
      for (unsigned int d = 0; d < dim; ++d)
        {
          const unsigned int index = (i / stride) % (degree + 1);
          if (nodes[i][d] != basis_1d.get_unit_support_points()[index][0])
            numbering = false;
          stride *= degree + 1;
        }
    }
  for (unsigned int j = 0; j < degree; ++j)
    if (!(basis_1d.get_unit_support_points()[j][0] <
          basis_1d.get_unit_support_points()[j + 1][0]))
      numbering = false;
  r3mglog << "numbering: " << numbering << std::endl;

  double delta_error = 0.;
  for (unsigned int i = 0; i < n; ++i)
    for (unsigned int j = 0; j < n; ++j)
      delta_error =
        std::max(delta_error,
                 std::abs(basis.shape_value(i, nodes[j]) - (i == j ? 1. : 0.)));
  r3mglog << "delta property: " << (delta_error < delta_tolerance) << std::endl;

  double unity_error        = 0.;
  double reproduction_error = 0.;
  double consistency_error  = 0.;
  for (const Point<dim> &x : evaluation_points<dim>())
    {
      std::vector<double> values(n, -1.);
      basis.shape_values(x, values);

      double sum           = 0.;
      double interpolation = 0.;
      for (unsigned int i = 0; i < n; ++i)
        {
          const double value = basis.shape_value(i, x);
          sum += value;
          interpolation += polynomial(nodes[i], degree) * value;
          consistency_error = std::max(consistency_error,
                                       std::abs(values[i] - value) /
                                         std::max(1., std::abs(value)));
        }

      const double exact = polynomial(x, degree);
      unity_error        = std::max(unity_error, std::abs(sum - 1.));
      reproduction_error = std::max(reproduction_error,
                                    std::abs(interpolation - exact) /
                                      std::max(1., std::abs(exact)));
    }
  r3mglog << "partition of unity: " << (unity_error < unity_tolerance)
          << std::endl;
  r3mglog << "polynomial reproduction: "
          << (reproduction_error < reproduction_tolerance) << std::endl;
  r3mglog << "shape_values == shape_value: "
          << (consistency_error < consistency_tolerance) << std::endl;

  r3mglog.pop();
  r3mglog.pop();
}



int
main()
{
  initlog();

  for (unsigned int degree = 0; degree <= 4; ++degree)
    test<1>(degree);
  for (unsigned int degree = 0; degree <= 4; ++degree)
    test<2>(degree);
  for (unsigned int degree = 0; degree <= 4; ++degree)
    test<3>(degree);

  r3mglog.push("support points 2d p3");
  const LagrangeBasis<2> basis(3);
  for (unsigned int i = 0; i < basis.n_dofs_per_cell(); ++i)
    r3mglog << i << ": " << basis.get_unit_support_points()[i] << std::endl;
  r3mglog.pop();
}
