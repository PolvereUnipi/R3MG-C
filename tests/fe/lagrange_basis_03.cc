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

// Check LagrangeBasis for high degrees in one dimension: the values are finite,
// their sum is one, and they reproduce a polynomial of the same degree. The
// Chebyshev polynomial T_p is used, since it is bounded by one for every p.
//
// If the degree is too high, the denominators of the Lagrange polynomials
// underflow. An exception must be thrown, as in the debug mode of deal.II, and
// not a basis with infinite values.

#include <r3mgc/base/array_view.h>
#include <r3mgc/base/point.h>

#include <r3mgc/fe/lagrange_basis.h>

#include <algorithm>
#include <cmath>
#include <vector>

#include "../tests.h"

using namespace r3mgc;



double
chebyshev(const unsigned int degree, const double x)
{
  double previous = 1., value = 2. * x - 1.;
  if (degree == 0)
    return previous;
  for (unsigned int i = 1; i < degree; ++i)
    {
      const double next = 2. * (2. * x - 1.) * value - previous;
      previous          = value;
      value             = next;
    }
  return value;
}



int
main()
{
  initlog();

  for (const unsigned int degree : {1, 5, 10, 20, 50, 100, 200, 500})
    {
      const LagrangeBasis<1> basis(degree);
      std::vector<double>    values(basis.n_dofs_per_cell());
      double                 sum_error = 0., polynomial_error = 0.;
      for (const double x : {0., 0.013, 0.31, 0.5003, 0.77, 0.9991, 1.})
        {
          basis.shape_values(Point<1>(x),
                             ArrayView<double>(values.data(), values.size()));
          double sum = 0., polynomial = 0.;
          for (unsigned int i = 0; i < values.size(); ++i)
            {
              sum += values[i];
              polynomial +=
                values[i] *
                chebyshev(degree, basis.get_unit_support_points()[i][0]);
            }
          sum_error = std::max(sum_error, std::abs(sum - 1.));
          polynomial_error =
            std::max(polynomial_error,
                     std::abs(polynomial - chebyshev(degree, x)));
        }
      // A comparison with a number that is not finite is false.
      r3mglog << "degree " << degree << ": sum " << (sum_error < 1e-12)
              << ", polynomial " << (polynomial_error < 1e-9) << std::endl;
    }

  check_throw(LagrangeBasis<1>(600));
}
