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

#ifndef r3mgc_agglomeration_multilevel_transfers_h
#define r3mgc_agglomeration_multilevel_transfers_h

#include <r3mgc/base/config.h>

#include <r3mgc/agglomeration/parameters.h>
#include <r3mgc/agglomeration/prolongation.h>

#include <r3mgc/base/bounding_box.h>
#include <r3mgc/base/exceptions.h>
#include <r3mgc/base/point.h>
#include <r3mgc/base/types.h>

#include <r3mgc/fe/lagrange_basis.h>

#include <r3mgc/lac/full_matrix.h>
#include <r3mgc/lac/sparse_matrix.h>

#include <boost/geometry/index/parameters.hpp>

#include <cstddef>
#include <string>
#include <vector>

R3MGC_NAMESPACE_OPEN

/**
 * The transfer operators of a multilevel hierarchy, i.e., the result of the
 * library.
 *
 * With n_levels levels there are n_levels-1 coarse spaces, numbered from the
 * coarsest one, 0, to the finest one, n_levels-2. The level that follows is
 * the space of the user.
 */
template <int dim>
struct MultilevelTransfers
{
  /**
   * The prolongation matrices between consecutive levels: the l-th one goes
   * from the coarse space l to the next finer one. The last matrix goes to the
   * space of the user, and its rows are in the numbering of the user. The
   * restrictions are the transposes. Use make_coo_matrix() to export them, and
   * build_composite_prolongations() for the matrices that go directly from
   * each coarse space to the one of the user.
   */
  std::vector<SparseMatrix> prolongations;

  /**
   * For every coarse space, the boxes of the agglomerates.
   */
  std::vector<std::vector<BoundingBox<dim>>> boxes;

  /**
   * For every coarse space, the polynomial degree.
   */
  std::vector<unsigned int> degrees;

  /**
   * The number of components, the same on all the levels.
   */
  unsigned int n_components = 1;
};



namespace internal
{
  /**
   * Return the description of the R*-tree that Boost needs, with the numbers of
   * children in @p parameters. They are checked again, since they can be changed
   * after the construction of @p parameters.
   */
  inline boost::geometry::index::dynamic_rstar
  get_rtree_index(const AgglomerationParameters &parameters)
  {
    check_rtree_parameters(parameters.rtree_m, parameters.rtree_M);
    return boost::geometry::index::dynamic_rstar(parameters.rtree_M,
                                                 parameters.rtree_m);
  }
} // namespace internal



/**
 * Return the level of @p hierarchy (counted from the root, which is level 0)
 * on which the coarsest space described by @p parameters is defined. The next
 * coarse spaces are on the levels that follow.
 *
 * The hierarchy is built from the bottom: the finest coarse space is on the
 * level of the leaf nodes of the tree or, if they are skipped, on the one of
 * their parents. The root is never used, since a single agglomerate containing
 * everything is of little use.
 *
 * An exception is thrown, also in release mode, if the tree does not have
 * enough levels.
 */
template <typename HierarchyType>
unsigned int
coarsest_tree_level(const HierarchyType           &hierarchy,
                    const AgglomerationParameters &parameters);



/**
 * Build all the transfers of a hierarchy of agglomerates.
 *
 * The nodes of the coarse spaces are not shared by different agglomerates, so
 * the transfers between them do not depend on the fine space: every node of a
 * box belongs to the parent agglomerate. Only the last transfer depends on how
 * the fine nodes are assigned to the agglomerates, which is described by
 * @p get_fine_nodes. See build_prolongation() for its signature, and for the
 * meaning of @p n_fine_dofs and @p n_components. Its first argument is the index
 * of a node on the level of @p hierarchy where the finest coarse space is
 * defined.
 *
 * With internal::set_allow_too_few_points(), the functions of the
 * intermediate levels can be linearly dependent, and the checks on consecutive
 * levels do not guarantee anymore that the coarsest ones are independent on the
 * fine space. Hence, this is checked directly at the fine nodes.
 */
template <typename HierarchyType, typename FineNodesGetter>
MultilevelTransfers<HierarchyType::dim>
build_multilevel_transfers(const HierarchyType           &hierarchy,
                           const AgglomerationParameters &parameters,
                           const types::global_dof_index  n_fine_dofs,
                           const unsigned int             n_components,
                           const FineNodesGetter         &get_fine_nodes);



/**
 * Build the composite prolongation matrices: the l-th one goes from the coarse
 * space l directly to the space of the user. They are not needed by solvers
 * that go through the levels one by one, and they need more memory than the
 * consecutive ones, since all of them have one row per fine degree of freedom.
 *
 * They are the products of the consecutive prolongations, from the level l to
 * the finest one. The last matrix is a copy of the last consecutive one.
 *
 * Since a coarse space is contained in the next one on each agglomerate, an
 * entry is also, up to round-off, the value of a function of the space l at a
 * fine support point.
 */
template <int dim>
std::vector<SparseMatrix>
build_composite_prolongations(const MultilevelTransfers<dim> &transfers);



/* ------------------- Inline and template functions ----------------------- */

template <typename HierarchyType>
unsigned int
coarsest_tree_level(const HierarchyType           &hierarchy,
                    const AgglomerationParameters &parameters)
{
  // The level of the finest coarse space, which is also the number of levels
  // available for the coarse spaces, since the root is excluded.
  const unsigned int n_ignored_levels = parameters.skip_leaf_level ? 2 : 1;
  const unsigned int n_available = (hierarchy.n_levels() > n_ignored_levels) ?
                                     hierarchy.n_levels() - n_ignored_levels :
                                     0;
  const unsigned int n_coarse_levels = parameters.n_levels - 1;

  R3MGC_AssertThrow(n_coarse_levels <= n_available,
                    ExcMessage(
                      "The hierarchy needs " + std::to_string(n_coarse_levels) +
                      " coarse levels, but the R-tree only provides " +
                      std::to_string(n_available) +
                      (parameters.skip_leaf_level ?
                         " (its root and its leaf nodes are not used)." :
                         " (its root is not used).")));

  return n_available - n_coarse_levels + 1;
}



template <typename HierarchyType, typename FineNodesGetter>
MultilevelTransfers<HierarchyType::dim>
build_multilevel_transfers(const HierarchyType           &hierarchy,
                           const AgglomerationParameters &parameters,
                           const types::global_dof_index  n_fine_dofs,
                           const unsigned int             n_components,
                           const FineNodesGetter         &get_fine_nodes)
{
  constexpr unsigned int dim = HierarchyType::dim;

  R3MGC_AssertThrow(n_components > 0,
                    ExcMessage("At least one component is needed."));

  const unsigned int first_tree_level =
    coarsest_tree_level(hierarchy, parameters);
  const unsigned int n_coarse_levels = parameters.n_levels - 1;
  const bool         allow_too_few_points =
    internal::get_allow_too_few_points(parameters);

  MultilevelTransfers<dim> transfers;
  transfers.degrees      = parameters.coarse_degrees;
  transfers.n_components = n_components;
  transfers.boxes.resize(n_coarse_levels);
  for (unsigned int l = 0; l < n_coarse_levels; ++l)
    for (types::global_cell_index k = 0;
         k < hierarchy.n_nodes(first_tree_level + l);
         ++k)
      transfers.boxes[l].push_back(
        hierarchy.bounding_box(first_tree_level + l, k));

  for (unsigned int l = 0; l < n_coarse_levels; ++l)
    {
      const unsigned int       tree_level = first_tree_level + l;
      const LagrangeBasis<dim> basis(parameters.coarse_degrees[l]);
      const std::string level_name = "coarse level " + std::to_string(l) +
                                     " (level " + std::to_string(tree_level) +
                                     " of the R-tree)";

      const auto add_prolongation = [&](const types::global_dof_index n_dofs,
                                        const auto &nodes_getter) {
        transfers.prolongations.push_back(
          build_prolongation(basis,
                             transfers.boxes[l],
                             n_dofs,
                             n_components,
                             nodes_getter,
                             parameters.box_tolerance,
                             parameters.rank_tolerance,
                             level_name,
                             allow_too_few_points && l > 0));
      };

      if (l + 1 == n_coarse_levels)
        add_prolongation(n_fine_dofs, get_fine_nodes);
      else
        {
          // The nodes and the degrees of freedom of the finer space are the
          // ones of its own basis and boxes, whose degree can be different.
          const std::vector<BoundingBox<dim>> &fine_boxes =
            transfers.boxes[l + 1];
          const LagrangeBasis<dim> fine_basis(parameters.coarse_degrees[l + 1]);
          const unsigned int       n_fine = fine_basis.n_dofs_per_cell();

          const auto get_nodes_of_children =
            [&](const types::global_cell_index        k,
                std::vector<Point<dim>>              &nodes,
                std::vector<types::global_dof_index> &dof_indices) {
              const auto [first, last] = hierarchy.children(tree_level, k);
              for (types::global_cell_index child = first; child < last;
                   ++child)
                for (unsigned int i = 0; i < n_fine; ++i)
                  {
                    nodes.push_back(fine_boxes[child].unit_to_real(
                      fine_basis.get_unit_support_points()[i]));
                    for (unsigned int c = 0; c < n_components; ++c)
                      dof_indices.push_back(
                        (child * n_fine + i) * n_components + c);
                  }
            };

          add_prolongation(fine_boxes.size() * n_fine * n_components,
                           get_nodes_of_children);
        }
    }

  // With a single coarse level this has already been checked.
  if (allow_too_few_points && n_coarse_levels > 1)
    {
      const LagrangeBasis<dim> basis(parameters.coarse_degrees[0]);
      FullMatrix               local_matrix;
      for (types::global_cell_index k = 0; k < transfers.boxes[0].size(); ++k)
        {
          // The descendants of a node are contiguous on every level.
          types::global_cell_index first = k, last = k + 1;
          for (unsigned int l = 0; l + 1 < n_coarse_levels; ++l)
            {
              first = hierarchy.children(first_tree_level + l, first).first;
              last  = hierarchy.children(first_tree_level + l, last - 1).second;
            }

          std::vector<Point<dim>> all_nodes;
          for (types::global_cell_index j = first; j < last; ++j)
            {
              std::vector<Point<dim>>              nodes;
              std::vector<types::global_dof_index> dof_indices;
              get_fine_nodes(j, nodes, dof_indices);
              all_nodes.insert(all_nodes.end(), nodes.begin(), nodes.end());
            }

          compute_local_interpolation(basis,
                                      transfers.boxes[0][k],
                                      all_nodes,
                                      local_matrix);
          check_local_interpolation(local_matrix,
                                    parameters.rank_tolerance,
                                    "agglomerate " + std::to_string(k) +
                                      " of the coarsest level");
        }
    }

  return transfers;
}



template <int dim>
std::vector<SparseMatrix>
build_composite_prolongations(const MultilevelTransfers<dim> &transfers)
{
  std::vector<SparseMatrix> composite = transfers.prolongations;
  for (std::size_t l = composite.size(); l-- > 1;)
    composite[l].mmult(composite[l - 1], transfers.prolongations[l - 1]);
  return composite;
}

R3MGC_NAMESPACE_CLOSE

#endif
