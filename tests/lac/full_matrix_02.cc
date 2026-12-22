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

// Rank of local interpolation matrices, the use FullMatrix::rank() is meant
// for: entry (i,j) is the value of the j-th function of the Q^p basis at the
// i-th point. The expected ranks are computed by hand:
// - at the nodes of the basis the matrix is the identity: full rank;
// - on the line y = x, the space Q^p in 2d is made of the polynomials of degree
//   2p in x: rank 2p+1;
// - on a line parallel to an axis, only the polynomials of degree p in one
//   variable are left: rank p+1;
// - at the midpoints of the edges of the unit square, the function
//   (x-1/2)(y-1/2) of Q^1 is zero: rank 3, although there are four points, the
//   box is not degenerate, and no basis function is zero at all the points.

#include <r3mgc/base/point.h>

#include <r3mgc/fe/lagrange_basis.h>

#include <r3mgc/lac/full_matrix.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "../tests.h"

using namespace r3mgc;



template <int dim>
void
test(const std::string             &name,
     const unsigned int             degree,
     const std::vector<Point<dim>> &points)
{
  const LagrangeBasis<dim> basis(degree);
  FullMatrix               matrix(points.size(), basis.n_dofs_per_cell());
  for (unsigned int i = 0; i < points.size(); ++i)
    basis.shape_values(points[i], matrix.row(i));

  bool zero_column = false;
  for (unsigned int j = 0; j < matrix.n(); ++j)
    {
      double max = 0.;
      for (unsigned int i = 0; i < matrix.m(); ++i)
        max = std::max(max, std::abs(matrix(i, j)));
      zero_column = zero_column || (max < 1e-14);
    }

  r3mglog << name << ", " << dim << "d, degree " << degree << ": " << matrix.m()
          << " x " << matrix.n() << ", rank " << matrix.rank()
          << ", zero column " << zero_column << std::endl;
}



int
main()
{
  initlog();

  for (unsigned int degree = 0; degree <= 4; ++degree)
    {
      test<1>("nodes",
              degree,
              LagrangeBasis<1>(degree).get_unit_support_points());
      test<2>("nodes",
              degree,
              LagrangeBasis<2>(degree).get_unit_support_points());
      test<3>("nodes",
              degree,
              LagrangeBasis<3>(degree).get_unit_support_points());
    }

  std::vector<Point<2>> diagonal, horizontal;
  for (unsigned int i = 0; i < 30; ++i)
    {
      const double x = i / 29.;
      diagonal.emplace_back(x, x);
      horizontal.emplace_back(x, 0.3);
    }
  for (unsigned int degree = 0; degree <= 4; ++degree)
    {
      test<2>("diagonal", degree, diagonal);
      test<2>("horizontal line", degree, horizontal);
    }

  test<2>("edge midpoints",
          1,
          {Point<2>(0.5, 0.),
           Point<2>(0., 0.5),
           Point<2>(1., 0.5),
           Point<2>(0.5, 1.)});
}
