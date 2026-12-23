// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 1998 - 2026 by the deal.II authors
// Copyright (C) 2026 by the R3MG-C authors
//
// This file is part of the R3MG-C library.
//
// Detailed license information governing the source code
// can be found in LICENSE.md at the top level directory.
//
// -----------------------------------------------------------------------------

#ifndef r3mgc_fe_gauss_lobatto_h
#define r3mgc_fe_gauss_lobatto_h

#include <r3mgc/base/config.h>

#include <r3mgc/base/exceptions.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

/**
 * @file
 *
 * The Gauss-Lobatto points, which are the nodes of the Lagrange basis on the
 * agglomerate boxes. The algorithm is the one of deal.II (QGaussLobatto<1>
 * and Polynomials::jacobi_polynomial_roots()), so that the coarse basis is
 * the same as the one of FE_DGQ up to round-off.
 */

R3MGC_NAMESPACE_OPEN

/**
 * Return the @p n_points Gauss-Lobatto(-Legendre) points on [0,1], in
 * increasing order, endpoints included.
 *
 * These are the one dimensional support points of the coarse basis of degree
 * n_points - 1: with them the basis coincides with the one of deal.II's
 * FE_DGQ, against which the transfers of the library are validated. Only the
 * points are computed, since the library never integrates and therefore does
 * not need the quadrature weights.
 *
 * At least two points are needed, as both endpoints belong to the set;
 * otherwise an exception is thrown, also in release mode.
 */
inline std::vector<double>
gauss_lobatto_points(const unsigned int n_points);



namespace internal
{
  namespace GaussLobattoImplementation
  {
    /**
     * Evaluate the Jacobi polynomial $P_n^{(\alpha,\beta)}$ of degree
     * @p degree at the point @p x of [0,1] (which is mapped to the interval
     * [-1,1] of the usual definition), with the three-term recursion.
     *
     * The interior Gauss-Lobatto points are the roots of such a polynomial,
     * and its derivative, needed by Newton's method, is again a Jacobi
     * polynomial (with both parameters increased by one).
     */
    template <typename Number>
    Number
    jacobi_polynomial_value(const unsigned int degree,
                            const int          alpha,
                            const int          beta,
                            const Number       x);



    /**
     * Return the @p degree roots of the Jacobi polynomial
     * $P_n^{(\alpha,\beta)}$, mapped to [0,1], in increasing order. They are
     * computed with Newton's method, deflating the roots already found so
     * that the iteration cannot converge twice to the same one.
     *
     * The library only needs $\alpha=\beta=1$, whose roots are the interior
     * Gauss-Lobatto points.
     */
    template <typename Number>
    std::vector<Number>
    jacobi_polynomial_roots(const unsigned int degree,
                            const int          alpha,
                            const int          beta);
  } // namespace GaussLobattoImplementation
} // namespace internal



/* ------------------------- Inline functions ------------------------------ */

namespace internal
{
  namespace GaussLobattoImplementation
  {
    template <typename Number>
    Number
    jacobi_polynomial_value(const unsigned int degree,
                            const int          alpha,
                            const int          beta,
                            const Number       x)
    {
      // The recursion formula is defined for the interval [-1, 1], so rescale
      // to that interval here
      const Number xeval = Number(-1) + 2. * x;

      // initial values P_0(x), P_1(x):
      Number p0 = 1.0;
      if (degree == 0)
        return p0;
      Number p1 = ((alpha + beta + 2) * xeval + (alpha - beta)) / 2;
      if (degree == 1)
        return p1;

      for (unsigned int i = 1; i < degree; ++i)
        {
          const Number v  = 2 * i + (alpha + beta);
          const Number a1 = 2 * (i + 1) * (i + (alpha + beta + 1)) * v;
          const Number a2 = (v + 1) * (alpha * alpha - beta * beta);
          const Number a3 = v * (v + 1) * (v + 2);
          const Number a4 = 2 * (i + alpha) * (i + beta) * (v + 2);

          const Number pn = ((a2 + a3 * xeval) * p1 - a4 * p0) / a1;
          p0              = p1;
          p1              = pn;
        }
      return p1;
    }



    template <typename Number>
    std::vector<Number>
    jacobi_polynomial_roots(const unsigned int degree,
                            const int          alpha,
                            const int          beta)
    {
      std::vector<Number> x(degree, 0.5);

      // compute zeros with a Newton algorithm.

      // Set tolerance. For long double we might not always get the additional
      // precision in a run time environment (e.g. with valgrind), so we must
      // limit the tolerance to double. Since we do a Newton iteration, doing
      // one more iteration after the residual has indicated convergence will
      // be enough for all number types due to the quadratic convergence of
      // Newton's method
      const Number tolerance =
        4 *
        std::max(static_cast<Number>(std::numeric_limits<double>::epsilon()),
                 std::numeric_limits<Number>::epsilon());

      // Only used for the initial guess, so double precision is enough.
      constexpr double pi = 3.14159265358979323846;

      // The following implementation follows closely the one given in the
      // appendix of the book by Karniadakis and Sherwin: Spectral/hp element
      // methods for computational fluid dynamics (Oxford University Press,
      // 2005)

      // If symmetric, we only need to compute the half of points
      const unsigned int n_computed = (alpha == beta ? degree / 2 : degree);
      for (unsigned int k = 0; k < n_computed; ++k)
        {
          // we take the zeros of the Chebyshev polynomial (alpha=beta=-0.5) as
          // initial values, corrected by the initial value
          Number r = 0.5 - 0.5 * std::cos(static_cast<Number>(2 * k + 1) /
                                          (2 * degree) * pi);
          if (k > 0)
            r = (r + x[k - 1]) / 2;

          constexpr unsigned int not_converged =
            std::numeric_limits<unsigned int>::max();
          unsigned int converged = not_converged;
          for (unsigned int it = 1; it < 1000; ++it)
            {
              Number s = 0.;
              for (unsigned int i = 0; i < k; ++i)
                s += 1. / (r - x[i]);

              // derivative of P_n^{alpha,beta}, rescaled to [0, 1]
              const Number J_x =
                (alpha + beta + degree + 1) *
                jacobi_polynomial_value(degree - 1, alpha + 1, beta + 1, r);

              // value of P_n^{alpha,beta}
              const Number f = jacobi_polynomial_value(degree, alpha, beta, r);
              const Number delta = f / (f * s - J_x);
              r += delta;
              if (converged == not_converged && std::abs(delta) < tolerance)
                converged = it;

              // do one more iteration to ensure accuracy also for tighter
              // types than double (e.g. long double). As long as converged
              // is not_converged, converged + 1 wraps around to zero, which
              // it never takes.
              if (it == converged + 1)
                break;
            }

          R3MGC_AssertThrow(converged != not_converged,
                            ExcMessage(
                              "Newton iteration for zero of Jacobi polynomial "
                              "did not converge."));

          x[k] = r;
        }

      // in case we assumed symmetry, fill up the missing values. For an odd
      // degree the first of them is the middle point, which is its own mirror
      // image and still holds the value 0.5 it was initialized with.
      for (unsigned int k = n_computed; k < degree; ++k)
        x[k] = 1.0 - x[degree - k - 1];

      return x;
    }
  } // namespace GaussLobattoImplementation
} // namespace internal



inline std::vector<double>
gauss_lobatto_points(const unsigned int n_points)
{
  R3MGC_AssertThrow(n_points >= 2,
                    ExcMessage("Gauss-Lobatto points include both endpoints, "
                               "so at least two points are needed."));

  // Work in long double and round only at the end, as deal.II does.
  const std::vector<long double> roots =
    internal::GaussLobattoImplementation::jacobi_polynomial_roots<long double>(
      n_points - 2, 1, 1);

  std::vector<double> points;
  points.reserve(n_points);
  points.push_back(0.);
  for (const long double root : roots)
    points.push_back(static_cast<double>(root));
  points.push_back(1.);

  return points;
}

R3MGC_NAMESPACE_CLOSE

#endif
