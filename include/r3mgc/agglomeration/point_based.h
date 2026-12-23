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

#ifndef r3mgc_agglomeration_point_based_h
#define r3mgc_agglomeration_point_based_h

#include <r3mgc/base/config.h>

#include <r3mgc/agglomeration/multilevel_transfers.h>
#include <r3mgc/agglomeration/parameters.h>

#include <r3mgc/base/exceptions.h>
#include <r3mgc/base/point.h>
#include <r3mgc/base/types.h>

#include <r3mgc/rtree/rtree.h>
#include <r3mgc/rtree/rtree_hierarchy.h>

#include <boost/geometry/index/parameters.hpp>

#include <cmath>
#include <vector>

R3MGC_NAMESPACE_OPEN

/**
 * Build the transfer matrices of a multilevel hierarchy with point-based
 * agglomeration: the R*-tree is built on the support points of the fine degrees
 * of freedom, so that every point belongs to exactly one agglomerate per level.
 * No information on the fine mesh is needed.
 *
 * For example, a hierarchy with three levels, including the fine one, and
 * bilinear coarse functions (Q^1 in 2d):
 * @code
 * std::vector<Point<2>> support_points = ...;
 * const auto transfers =
 *   build_point_based_transfers<2>(support_points,
 *                                  AgglomerationParameters(3, 1));
 * const COOMatrix P = make_coo_matrix(transfers.prolongations.back());
 * @endcode
 *
 * <h3>Degrees of freedom</h3>
 *
 * For a scalar space, @p dof_indices can be omitted: the degree of freedom i is
 * the one of the support point i. If @p n_components degrees of freedom share
 * each support point, @p support_points must contain every point once, and
 * entry i*n_components+c of @p dof_indices is the degree of freedom of component
 * c at the i-th point. It cannot be omitted, since there is no numbering that
 * can be safely assumed. Fields with different support points (e.g., velocity
 * and pressure with Taylor-Hood elements) need separate calls.
 *
 * The degrees of freedom must be numbered from zero without gaps, and every
 * point must have all the components. If a boundary condition only constrains
 * some of the components of a point (e.g., the normal displacement), these
 * degrees of freedom cannot be removed from the system matrix: they have to
 * stay there, with only a diagonal entry in their row. If all the components of
 * a point are removed from the matrix, the point must not be in
 * @p support_points.
 *
 * @warning This function is for continuous spaces. In discontinuous ones, the
 * degrees of freedom of different cells have the same support point, and those
 * of a single cell could end up in different agglomerates.
 *
 * <h3>Exceptions</h3>
 *
 * All the checks are also active in release mode. An exception is thrown if the
 * input is not consistent, if the tree does not have enough levels, or if the
 * hierarchy is not admissible, see build_prolongation().
 *
 * @tparam rtree_m The minimum number of children of the nodes of the R*-tree.
 * @tparam rtree_M The maximum number of children of the nodes of the R*-tree. It
 * cannot be smaller than 2*rtree_m.
 */
template <unsigned int rtree_m, unsigned int rtree_M = 2 * rtree_m, int dim>
MultilevelTransfers<dim>
build_point_based_transfers(
  const std::vector<Point<dim>>              &support_points,
  const AgglomerationParameters              &parameters,
  const unsigned int                          n_components = 1,
  const std::vector<types::global_dof_index> &dof_indices  = {});



/* ------------------------- Template functions ---------------------------- */

template <unsigned int rtree_m, unsigned int rtree_M, int dim>
MultilevelTransfers<dim>
build_point_based_transfers(
  const std::vector<Point<dim>>              &support_points,
  const AgglomerationParameters              &parameters,
  const unsigned int                          n_components,
  const std::vector<types::global_dof_index> &dof_indices)
{
  static_assert(rtree_m >= 1 && 2 * rtree_m <= rtree_M,
                "The parameters of the R-tree must satisfy 1 <= m <= M/2.");

  for (const Point<dim> &p : support_points)
    for (unsigned int d = 0; d < dim; ++d)
      R3MGC_AssertThrow(std::isfinite(p[d]),
                        ExcMessage("The coordinates of the support points must "
                                   "be finite."));

  const bool identity = dof_indices.empty();
  R3MGC_AssertThrow(!identity || n_components == 1,
                    ExcMessage("The indices of the degrees of freedom are "
                               "needed if there is more than one component."));
  if (!identity)
    R3MGC_AssertThrow(
      dof_indices.size() == support_points.size() * n_components,
      ExcDimensionMismatch(dof_indices.size(),
                           support_points.size() * n_components));

  const auto tree =
    pack_rtree_of_indices<boost::geometry::index::rstar<rtree_M, rtree_m>>(
      support_points);
  const RTreeHierarchy hierarchy(tree);

  const unsigned int finest_tree_level =
    coarsest_tree_level(hierarchy, parameters) + parameters.n_levels - 2;

  const auto get_fine_nodes =
    [&](const types::global_cell_index        k,
        std::vector<Point<dim>>              &nodes,
        std::vector<types::global_dof_index> &node_dofs) {
      for (const auto i : hierarchy.agglomerate(finest_tree_level, k))
        {
          nodes.push_back(support_points[i]);
          for (unsigned int c = 0; c < n_components; ++c)
            node_dofs.push_back(identity ? i :
                                           dof_indices[i * n_components + c]);
        }
    };

  return build_multilevel_transfers(hierarchy,
                                    parameters,
                                    support_points.size() * n_components,
                                    n_components,
                                    get_fine_nodes);
}

R3MGC_NAMESPACE_CLOSE

#endif
