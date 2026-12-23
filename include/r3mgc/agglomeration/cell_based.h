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

#ifndef r3mgc_agglomeration_cell_based_h
#define r3mgc_agglomeration_cell_based_h

#include <r3mgc/base/config.h>

#include <r3mgc/agglomeration/multilevel_transfers.h>
#include <r3mgc/agglomeration/parameters.h>

#include <r3mgc/base/bounding_box.h>
#include <r3mgc/base/exceptions.h>
#include <r3mgc/base/point.h>
#include <r3mgc/base/types.h>

#include <r3mgc/mesh/fine_mesh.h>

#include <r3mgc/rtree/rtree.h>
#include <r3mgc/rtree/rtree_hierarchy.h>

#include <boost/geometry/index/parameters.hpp>

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

R3MGC_NAMESPACE_OPEN

/**
 * Build the transfer matrices of a multilevel hierarchy with cell-based
 * agglomeration: the R*-tree is built on the boxes of the fine cells, so that
 * every cell belongs to exactly one agglomerate per level.
 *
 * For example, a hierarchy with three levels, including the fine one, and
 * bilinear coarse functions (Q^1 in 2d):
 * @code
 * FineMesh<2> mesh = ...;
 * const auto transfers =
 *   build_cell_based_transfers<2>(mesh,
 *                                 FineSpaceType::continuous,
 *                                 AgglomerationParameters(3, 1));
 * const COOMatrix P = make_coo_matrix(transfers.prolongations.back());
 * @endcode
 *
 * <h3>Ownership of the fine support points</h3>
 *
 * An agglomerate owns the support points of its cells. In continuous spaces,
 * the ones shared by cells of different agglomerates belong to the first
 * agglomerate, in the order of the tree. Only the indices in the mesh matter:
 * the positions of the points are never compared.
 *
 * In discontinuous spaces nothing is shared. The matrices are computed in the
 * same way, and @p type is only used to check the input: a support point that
 * appears in two cells means that the space is actually continuous, and an
 * exception is thrown. Different support points at the same position are what
 * is expected from a discontinuous space.
 *
 * <h3>Degrees of freedom</h3>
 *
 * The meaning of @p n_components and @p dof_indices is the same as in
 * build_point_based_transfers(): for a scalar space, the degree of freedom i is
 * by default the one of the support point i. If @p n_components degrees of
 * freedom share each support point, entry i*n_components+c of @p dof_indices is
 * the degree of freedom of component c at the i-th support point. In
 * particular, the degrees of freedom of a point can only be removed from the
 * system matrix all together, e.g., because of a boundary condition.
 *
 * The polynomial degree of the fine space is not needed. The coarse degrees
 * should not be larger than it: this cannot be checked here, and the
 * agglomerates would still be admissible if they own enough points, but the
 * coarse functions would not be represented exactly by the fine space.
 *
 * The coarse functions are the ones of Q^p' on the boxes for every type of fine
 * cells. On triangles and tetrahedra, the fine space P^p does not contain Q^p'
 * even if p' = p (e.g., xy is in Q^1 but not in P^1), unless p' = 0: there, the
 * coarse functions are replaced by their interpolants at the fine support
 * points.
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
build_cell_based_transfers(
  const FineMesh<dim>                        &mesh,
  const FineSpaceType                         type,
  const AgglomerationParameters              &parameters,
  const unsigned int                          n_components = 1,
  const std::vector<types::global_dof_index> &dof_indices  = {});



/**
 * Throw an exception, also in release mode, if the arrays of @p mesh are not
 * consistent with each other or with @p type. This function is called by
 * build_cell_based_transfers().
 */
template <int dim>
void
check_fine_mesh(const FineMesh<dim> &mesh, const FineSpaceType type);



/* ------------------------- Template functions ---------------------------- */

template <int dim>
void
check_fine_mesh(const FineMesh<dim> &mesh, const FineSpaceType type)
{
  R3MGC_AssertThrow(mesh.cell_vertices.n_cells() ==
                      mesh.cell_support_points.n_cells(),
                    ExcDimensionMismatch(mesh.cell_vertices.n_cells(),
                                         mesh.cell_support_points.n_cells()));

  const auto check_points = [](const std::vector<Point<dim>> &points,
                               const std::string             &name) {
    for (const Point<dim> &p : points)
      for (unsigned int d = 0; d < dim; ++d)
        R3MGC_AssertThrow(std::isfinite(p[d]),
                          ExcMessage("The coordinates of the " + name +
                                     " must be finite."));
  };
  check_points(mesh.vertices, "vertices");
  check_points(mesh.support_points, "support points");

  // The cell of every support point, only used if the space is discontinuous.
  std::vector<types::global_cell_index> owner(
    type == FineSpaceType::discontinuous ? mesh.support_points.size() : 0,
    numbers::invalid_cell_index);

  for (types::global_cell_index cell = 0; cell < mesh.cell_vertices.n_cells();
       ++cell)
    {
      R3MGC_AssertThrow(!mesh.cell_vertices.cell(cell).empty(),
                        ExcMessage("The cell " + std::to_string(cell) +
                                   " has no vertices."));
      for (const auto v : mesh.cell_vertices.cell(cell))
        R3MGC_AssertThrow(v < mesh.vertices.size(),
                          ExcIndexRange(v, 0, mesh.vertices.size()));

      for (const auto i : mesh.cell_support_points.cell(cell))
        {
          R3MGC_AssertThrow(i < mesh.support_points.size(),
                            ExcIndexRange(i, 0, mesh.support_points.size()));
          if (type == FineSpaceType::discontinuous)
            {
              R3MGC_AssertThrow(
                owner[i] == numbers::invalid_cell_index,
                ExcMessage(
                  "The space is declared as discontinuous, but the support "
                  "point " +
                  std::to_string(i) + " appears both in cell " +
                  std::to_string(owner[i]) + " and in cell " +
                  std::to_string(cell) +
                  ". In a discontinuous space every support point belongs to "
                  "one cell, and the points of different cells that are at the "
                  "same position have different indices."));
              owner[i] = cell;
            }
        }
    }
}



template <unsigned int rtree_m, unsigned int rtree_M, int dim>
MultilevelTransfers<dim>
build_cell_based_transfers(
  const FineMesh<dim>                        &mesh,
  const FineSpaceType                         type,
  const AgglomerationParameters              &parameters,
  const unsigned int                          n_components,
  const std::vector<types::global_dof_index> &dof_indices)
{
  static_assert(rtree_m >= 1 && 2 * rtree_m <= rtree_M,
                "The parameters of the R-tree must satisfy 1 <= m <= M/2.");

  check_fine_mesh(mesh, type);

  const types::global_dof_index n_points = mesh.support_points.size();
  const bool                    identity = dof_indices.empty();
  R3MGC_AssertThrow(!identity || n_components == 1,
                    ExcMessage("The indices of the degrees of freedom are "
                               "needed if there is more than one component."));
  if (!identity)
    R3MGC_AssertThrow(dof_indices.size() == n_points * n_components,
                      ExcDimensionMismatch(dof_indices.size(),
                                           n_points * n_components));

  // A curved cell can go beyond its vertices: with its support points, the box
  // also contains the curved part, and all the points that the agglomerate will
  // own. On cells with straight edges they only change the box by round-off,
  // which can still decide the ties between cells in the tree.
  std::vector<BoxAndIndex<dim>> cell_boxes;
  cell_boxes.reserve(mesh.cell_vertices.n_cells());
  std::vector<Point<dim>> points_of_cell;
  for (types::global_cell_index cell = 0; cell < mesh.cell_vertices.n_cells();
       ++cell)
    {
      points_of_cell.clear();
      for (const auto v : mesh.cell_vertices.cell(cell))
        points_of_cell.push_back(mesh.vertices[v]);
      for (const auto i : mesh.cell_support_points.cell(cell))
        points_of_cell.push_back(mesh.support_points[i]);
      cell_boxes.emplace_back(BoundingBox<dim>(points_of_cell), cell);
    }

  const auto tree =
    pack_rtree<boost::geometry::index::rstar<rtree_M, rtree_m>>(cell_boxes);
  const RTreeHierarchy hierarchy(tree);

  const unsigned int finest_tree_level =
    coarsest_tree_level(hierarchy, parameters) + parameters.n_levels - 2;

  // Distribute the support points among the agglomerates of the finest coarse
  // space: first come, first served. The ones of agglomerate k are the entries
  // of owned_points from offsets[k] to offsets[k+1]-1.
  std::vector<std::size_t>             offsets = {0};
  std::vector<types::global_dof_index> owned_points;
  std::vector<bool>                    is_owned(n_points, false);
  owned_points.reserve(n_points);
  for (types::global_cell_index k = 0; k < hierarchy.n_nodes(finest_tree_level);
       ++k)
    {
      for (const auto cell : hierarchy.agglomerate(finest_tree_level, k))
        for (const auto i : mesh.cell_support_points.cell(cell))
          if (!is_owned[i])
            {
              is_owned[i] = true;
              owned_points.push_back(i);
            }
      offsets.push_back(owned_points.size());
    }

  const auto get_fine_nodes =
    [&](const types::global_cell_index        k,
        std::vector<Point<dim>>              &nodes,
        std::vector<types::global_dof_index> &node_dofs) {
      for (std::size_t q = offsets[k]; q < offsets[k + 1]; ++q)
        {
          const types::global_dof_index i = owned_points[q];
          nodes.push_back(mesh.support_points[i]);
          for (unsigned int c = 0; c < n_components; ++c)
            node_dofs.push_back(identity ? i :
                                           dof_indices[i * n_components + c]);
        }
    };

  return build_multilevel_transfers(hierarchy,
                                    parameters,
                                    n_points * n_components,
                                    n_components,
                                    get_fine_nodes);
}

R3MGC_NAMESPACE_CLOSE

#endif
