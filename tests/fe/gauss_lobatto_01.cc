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

// Test gauss_lobatto_points() for 2 to 10 points: the endpoints are exactly 0
// and 1, the points are strictly increasing and symmetric about 1/2, and the
// interior points are roots of the derivative of the Legendre polynomial of
// degree n-1, evaluated here independently of the library. Up to 5 points
// they are also compared with their closed forms. Fewer than 2 points must
// throw.

#include <r3mgc/fe/gauss_lobatto.h>

#include <cmath>
#include <vector>

#include "../tests.h"

using namespace r3mgc;



// Derivative of the Legendre polynomial P_m at t in (-1,1), computed with the
// three-term recursion
//   (k+1) P_{k+1} = (2k+1) t P_k - k P_{k-1}
// and the identity (t^2-1) P_m' = m (t P_m - P_{m-1}).
double
legendre_derivative(const unsigned int m, const double t)
{
  double previous = 1.;
  double current  = t;
  for (unsigned int k = 1; k < m; ++k)
    {
      const double next =
        ((2. * k + 1.) * t * current - k * previous) / (k + 1.);
      previous = current;
      current  = next;
    }
  return m * (t * current - previous) / (t * t - 1.);
}



void
test_properties(const unsigned int n)
{
  const std::vector<double> points = gauss_lobatto_points(n);

  bool increasing = true;
  for (unsigned int i = 1; i < points.size(); ++i)
    increasing = increasing && (points[i - 1] < points[i]);

  bool symmetric = true;
  for (unsigned int i = 0; i < points.size(); ++i)
    symmetric =
      symmetric &&
      std::abs(points[i] + points[points.size() - 1 - i] - 1.) <= 1e-15;

  // For n <= 10 a point carries an error of a few 1e-16, which P_{n-1}''
  // (below 1e3 on [-1,1] for degrees up to 9) amplifies to less than 1e-12.
  // The evaluation above adds less than that, since 1-t^2 stays above 0.1 at
  // these roots.
  bool roots = true;
  for (unsigned int i = 1; i + 1 < points.size(); ++i)
    roots = roots &&
            std::abs(legendre_derivative(n - 1, 2. * points[i] - 1.)) <= 1e-12;

  r3mglog << "n = " << n << ": size " << (points.size() == n) << ", endpoints "
          << (points.front() == 0. && points.back() == 1.) << ", increasing "
          << increasing << ", symmetric " << symmetric << ", roots " << roots
          << std::endl;
}



void
test_closed_form(const std::vector<double> &exact)
{
  const std::vector<double> points = gauss_lobatto_points(exact.size());

  bool equal = (points.size() == exact.size());
  for (unsigned int i = 0; equal && i < exact.size(); ++i)
    equal = std::abs(points[i] - exact[i]) <= 1e-15;

  r3mglog << "n = " << exact.size() << ": closed form " << equal << std::endl;
}



int
main()
{
  initlog();

  for (unsigned int n = 2; n <= 10; ++n)
    test_properties(n);

  const double a = 1. / std::sqrt(5.);
  const double b = std::sqrt(3. / 7.);
  test_closed_form({0., 1.});
  test_closed_form({0., 0.5, 1.});
  test_closed_form({0., (1. - a) / 2., (1. + a) / 2., 1.});
  test_closed_form({0., (1. - b) / 2., 0.5, (1. + b) / 2., 1.});

  r3mglog.precision(12);
  for (unsigned int n = 2; n <= 6; ++n)
    {
      r3mglog << "points for n = " << n << ":";
      for (const double x : gauss_lobatto_points(n))
        r3mglog << " " << x;
      r3mglog << std::endl;
    }

  check_throw(gauss_lobatto_points(0));
  check_throw(gauss_lobatto_points(1));
}
