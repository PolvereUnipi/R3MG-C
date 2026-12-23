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

#ifndef r3mgc_fe_lagrange_basis_h
#define r3mgc_fe_lagrange_basis_h

#include <r3mgc/base/config.h>

#include <r3mgc/base/array_view.h>
#include <r3mgc/base/exceptions.h>
#include <r3mgc/base/point.h>

#include <r3mgc/fe/gauss_lobatto.h>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

R3MGC_NAMESPACE_OPEN

/**
 * The tensor product Lagrange basis of degree p, Q^p, on the unit box
 * [0,1]^dim, with nodes at the Gauss-Lobatto points.
 *
 * This is the coarse space of the library: on every agglomerate the coarse
 * functions are these polynomials, mapped to the bounding box of the
 * agglomerate. An entry of a transfer matrix is therefore the value of one of
 * these functions at a fine support point mapped to the unit box, and the
 * class exists to compute such values, once per fine point, without depending
 * on deal.II.
 *
 * The basis is the one of deal.II's FE_DGQ<dim>(p), so that the coarse
 * degrees of freedom have the same meaning as in the reference
 * implementation:
 * - the 1D nodes are the p+1 Gauss-Lobatto points on [0,1] (they are not
 *   equidistant for p >= 3);
 * - for p = 0 the only node is the center 0.5, and the only function is the
 *   constant 1;
 * - functions and support points are numbered lexicographically, with x
 *   running fastest.
 *
 * The polynomials can be evaluated at any point: points outside the unit box
 * are legal, and the polynomials are simply extended there.
 *
 * No member is modified after construction, so one object can be used from
 * several threads at the same time.
 *
 * @tparam dim The space dimension.
 */
template <int dim>
class LagrangeBasis
{
public:
  /**
   * Build the basis of degree @p degree. The nodes and the normalization of
   * the 1D polynomials are computed here, once, so that evaluations are
   * cheap.
   *
   * An exception is thrown, also in release mode, if the degree is so high that
   * the normalization underflows. This only happens for degrees of several
   * hundreds. deal.II has the same check, but only in debug mode.
   */
  explicit LagrangeBasis(const unsigned int degree);

  /**
   * Return the polynomial degree in each variable. It is needed, e.g., to
   * check that degrees do not increase towards coarser levels.
   */
  unsigned int
  degree() const;

  /**
   * Return the number of basis functions, (degree+1)^dim, i.e., the number
   * of coarse degrees of freedom of one agglomerate (for one component).
   */
  unsigned int
  n_dofs_per_cell() const;

  /**
   * Return the nodes of the basis on the unit box, in the numbering of the
   * basis functions. They are the support points of the coarse degrees of
   * freedom, needed when a coarse space plays the role of the fine one for
   * the next transfer.
   */
  const std::vector<Point<dim>> &
  get_unit_support_points() const;

  /**
   * Return the value of the @p i-th basis function at the point @p p, given
   * in unit box coordinates (possibly outside the box). Use shape_values()
   * if all the functions are needed at the same point.
   */
  double
  shape_value(const unsigned int i, const Point<dim> &p) const;

  /**
   * Write into @p values, of size n_dofs_per_cell(), the values of all the
   * basis functions at the point @p p, given in unit box coordinates
   * (possibly outside the box). This is what is needed to fill one row of a
   * transfer matrix: the 1D polynomials are evaluated only once per
   * direction, and then combined by tensor product.
   */
  void
  shape_values(const Point<dim> &p, const ArrayView<double> &values) const;

private:
  /**
   * Return the value at @p x of the @p j-th 1D Lagrange polynomial, in
   * product form. Both evaluation functions use it, so that they give the
   * same numbers.
   */
  double
  value_1d(const unsigned int j, const double x) const;

  /**
   * The polynomial degree.
   */
  unsigned int fe_degree;

  /**
   * The 1D nodes, in increasing order.
   */
  std::vector<double> nodes;

  /**
   * For every 1D node x_j, the number 1 / prod_{k != j} (x_j - x_k), which
   * normalizes the j-th polynomial.
   */
  std::vector<double> weights;

  /**
   * The tensor product of the 1D nodes.
   */
  std::vector<Point<dim>> unit_support_points;
};



/* ------------------------- Inline functions ------------------------------ */

template <int dim>
inline LagrangeBasis<dim>::LagrangeBasis(const unsigned int degree)
  : fe_degree(degree)
  , nodes(degree == 0 ? std::vector<double>(1, 0.5) :
                        gauss_lobatto_points(degree + 1))
  , weights(degree + 1)
{
  const unsigned int n_nodes = degree + 1;
  R3MGC_AssertDimension(nodes.size(), n_nodes);

  for (unsigned int j = 0; j < n_nodes; ++j)
    {
      double denominator = 1.;
      for (unsigned int k = 0; k < n_nodes; ++k)
        if (k != j)
          denominator *= nodes[j] - nodes[k];

      // The product becomes smaller and smaller as the degree increases.
      R3MGC_AssertThrow(
        std::abs(denominator) > std::numeric_limits<double>::min(),
        ExcMessage("The polynomial degree " + std::to_string(degree) +
                   " is too high: underflow in the computation of the "
                   "denominators of the Lagrange polynomials."));
      weights[j] = 1. / denominator;
    }

  unsigned int n_points = 1;
  for (unsigned int d = 0; d < dim; ++d)
    n_points *= n_nodes;

  unit_support_points.resize(n_points);
  for (unsigned int i = 0; i < n_points; ++i)
    {
      unsigned int remainder = i;
      for (unsigned int d = 0; d < dim; ++d)
        {
          unit_support_points[i][d] = nodes[remainder % n_nodes];
          remainder /= n_nodes;
        }
    }
}



template <int dim>
inline unsigned int
LagrangeBasis<dim>::degree() const
{
  return fe_degree;
}



template <int dim>
inline unsigned int
LagrangeBasis<dim>::n_dofs_per_cell() const
{
  return unit_support_points.size();
}



template <int dim>
inline const std::vector<Point<dim>> &
LagrangeBasis<dim>::get_unit_support_points() const
{
  return unit_support_points;
}



template <int dim>
inline double
LagrangeBasis<dim>::value_1d(const unsigned int j, const double x) const
{
  double value = 1.;
  for (unsigned int k = 0; k < nodes.size(); ++k)
    if (k != j)
      value *= x - nodes[k];
  return value * weights[j];
}



template <int dim>
inline double
LagrangeBasis<dim>::shape_value(const unsigned int i, const Point<dim> &p) const
{
  R3MGC_AssertIndexRange(i, n_dofs_per_cell());

  const unsigned int n_nodes   = nodes.size();
  unsigned int       remainder = i;
  double             value     = 1.;
  for (unsigned int d = 0; d < dim; ++d)
    {
      value *= value_1d(remainder % n_nodes, p[d]);
      remainder /= n_nodes;
    }
  return value;
}



template <int dim>
inline void
LagrangeBasis<dim>::shape_values(const Point<dim>        &p,
                                 const ArrayView<double> &values) const
{
  R3MGC_AssertDimension(values.size(), n_dofs_per_cell());

  const unsigned int  n_nodes = nodes.size();
  std::vector<double> values_1d(n_nodes);

  // Build the tensor product one direction at a time: after direction d, the
  // first n_filled entries are the values of the d+1 dimensional basis. The
  // blocks are written from the last one, since the first block overwrites
  // the values of the previous direction.
  values[0]             = 1.;
  unsigned int n_filled = 1;
  for (unsigned int d = 0; d < dim; ++d)
    {
      for (unsigned int j = 0; j < n_nodes; ++j)
        values_1d[j] = value_1d(j, p[d]);

      for (unsigned int j = n_nodes; j-- > 0;)
        for (unsigned int i = 0; i < n_filled; ++i)
          values[j * n_filled + i] = values[i] * values_1d[j];
      n_filled *= n_nodes;
    }
}

R3MGC_NAMESPACE_CLOSE

#endif
