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

// Check that LagrangeBasis is the same basis as deal.II's FE_DGQ: print
// n_dofs_per_cell(), the unit support points in their order, and the values of
// all the basis functions (computed with shape_value()) at three points, for
// degrees 0..7 in 1d, 0..4 in 2d, and 0..3 in 3d.
//
// The expected output was generated with FE_DGQ of deal.II 9.9.0-pre
// (revision 20f665c7ab), by a program with the same body as this test. The
// support points of FE_DGQ are the tensor products of the Gauss-Lobatto nodes,
// which differ from the equidistant ones from degree 3 on.

#include <r3mgc/base/point.h>

#include <r3mgc/fe/lagrange_basis.h>

#include <string>

#include "../tests.h"

using namespace r3mgc;



// Log the basis of degree 0 to max_degree in dim dimensions: the number of
// basis functions, the unit support points, and the values of all the basis
// functions at three points which are not support points of the tensor
// product basis (in one dimension, x = 0 is a node).
template <int dim>
void
log_basis(const unsigned int max_degree)
{
  // A generic point inside the unit box, one on its boundary, and one slightly
  // outside of it. Only the first dim coordinates are used.
  const double coordinates[3][3] = {{0.37, 0.81, 0.14},
                                    {0.0, 0.6, 1.0},
                                    {-0.1, 1.2, 0.5}};

  for (unsigned int degree = 0; degree <= max_degree; ++degree)
    {
      const LagrangeBasis<dim> basis(degree);

      r3mglog.push(std::to_string(dim) + "d");
      r3mglog.push("degree " + std::to_string(degree));
      r3mglog << "n_dofs_per_cell = " << basis.n_dofs_per_cell() << std::endl;

      const auto &support_points = basis.get_unit_support_points();
      for (unsigned int i = 0; i < support_points.size(); ++i)
        {
          r3mglog << "support point " << i << ":";
          for (unsigned int d = 0; d < dim; ++d)
            r3mglog << ' ' << support_points[i][d];
          r3mglog << std::endl;
        }

      for (unsigned int q = 0; q < 3; ++q)
        {
          Point<dim> p;
          for (unsigned int d = 0; d < dim; ++d)
            p[d] = coordinates[q][d];

          r3mglog << "values at point " << q << ":";
          for (unsigned int i = 0; i < basis.n_dofs_per_cell(); ++i)
            r3mglog << ' ' << basis.shape_value(i, p);
          r3mglog << std::endl;
        }

      r3mglog.pop();
      r3mglog.pop();
    }
}



int
main()
{
  initlog();
  r3mglog.precision(12);

  log_basis<1>(7);
  log_basis<2>(4);
  log_basis<3>(3);
}
