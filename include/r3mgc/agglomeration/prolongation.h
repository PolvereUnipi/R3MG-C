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

#ifndef r3mgc_agglomeration_prolongation_h
#define r3mgc_agglomeration_prolongation_h

#include <r3mgc/base/config.h>

#include <r3mgc/base/array_view.h>
#include <r3mgc/base/bounding_box.h>
#include <r3mgc/base/exceptions.h>
#include <r3mgc/base/point.h>
#include <r3mgc/base/types.h>

#include <r3mgc/lac/full_matrix.h>
#include <r3mgc/lac/sparse_matrix.h>
#include <r3mgc/lac/sparsity_pattern.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

/**
 * @file
 *
 * The assembly of a prolongation matrix from a space of polynomials on the
 * boxes of a set of agglomerates to a finer nodal space, and the checks that
 * the agglomerates are admissible. This is common to all the transfers of the
 * library. What changes is the finer space (the one of the user, or the one of
 * another agglomerated level), and how its nodes are assigned to the
 * agglomerates.
 */

R3MGC_NAMESPACE_OPEN

/**
 * The exceptions thrown when an agglomerate cannot support a coarse space. The
 * first argument is a description of the agglomerate.
 */
namespace AdmissibilityExceptions
{
  /**
   * The box of an agglomerate is flat.
   */
  R3MGC_DeclException1(
    ExcDegenerateBox,
    std::string,
    << "The hierarchy is not admissible: the bounding box of " << arg1
    << " is degenerate. Increase the minimum number of children m of the "
       "R-tree, or skip its leaf level.");

  /**
   * An agglomerate owns fewer fine nodes than its coarse basis functions.
   */
  R3MGC_DeclException3(
    ExcTooFewPoints,
    std::string,
    unsigned int,
    unsigned int,
    << "The hierarchy is not admissible: " << arg1 << " owns " << arg2
    << " fine support points, but " << arg3
    << " are needed. Increase the minimum number of children m of the R-tree, "
       "skip its leaf level, or decrease the coarse degree.");

  /**
   * A coarse basis function is zero at all the fine nodes of its agglomerate.
   */
  R3MGC_DeclException2(ExcZeroBasisFunction,
                       std::string,
                       unsigned int,
                       << "The hierarchy is not admissible: on " << arg1
                       << ", the coarse basis function " << arg2
                       << " is zero at all the fine support points.");

  /**
   * The coarse basis functions are linearly dependent on the fine nodes.
   */
  R3MGC_DeclException3(
    ExcRankDeficient,
    std::string,
    unsigned int,
    unsigned int,
    << "The hierarchy is not admissible: on " << arg1
    << ", the local interpolation matrix has rank " << arg2 << " instead of "
    << arg3
    << ". The positions of the fine support points do not determine the "
       "coarse polynomials.");
} // namespace AdmissibilityExceptions

using namespace AdmissibilityExceptions;



/**
 * Compute the values of the functions of @p coarse_basis on @p box at the points
 * @p nodes: entry (i,j) of @p local_matrix is the value of the j-th function at
 * the i-th point.
 *
 * A basis with a single function is a constant, which has the same value
 * everywhere: the box is not used, and can be flat.
 */
template <int dim, typename BasisType>
void
compute_local_interpolation(const BasisType               &coarse_basis,
                            const BoundingBox<dim>        &box,
                            const std::vector<Point<dim>> &nodes,
                            FullMatrix                    &local_matrix);



/**
 * Throw an exception, also in release mode, if the coarse functions of an
 * agglomerate are not linearly independent on the fine space, since then the
 * level matrix P^T A P would be singular.
 *
 * Entry (i,j) of @p local_matrix is the value of the j-th coarse function at
 * the i-th fine node of the agglomerate. The checks go from the simplest to
 * the most general. The last one implies the previous ones, which are there
 * to give a more useful message.
 *
 * If @p allow_too_few_points is true, and there are fewer nodes than coarse
 * functions, only check that no function is zero at all the nodes. See
 * AgglomerationParameters::allow_too_few_points.
 *
 * @p name describes the agglomerate in the message.
 */
inline void
check_local_interpolation(const FullMatrix  &local_matrix,
                          const double       rank_tolerance,
                          const std::string &name,
                          const bool         allow_too_few_points = false);



/**
 * Build the prolongation matrix from the discontinuous space spanned by
 * @p coarse_basis on each of the boxes @p coarse_boxes to a finer nodal space.
 *
 * The value of a coarse function at a fine node is the entry of the matrix in
 * the row of the fine degree of freedom and in the column of the coarse one.
 * Each fine node belongs to a single agglomerate, and only the functions of
 * that agglomerate contribute to its row, also if the node is inside the boxes
 * of other agglomerates.
 *
 * <h3>Numbering</h3>
 *
 * All the components of a vector-valued space are interpolated in the same way,
 * independently of each other. The coarse degree of freedom of component c of
 * the j-th function of agglomerate k is
 * @code
 *   (k * n_dofs_per_cell + j) * n_components + c
 * @endcode
 * i.e., the components are interleaved. This is the ordering that PETSc
 * requires for matrices with a block size.
 *
 * <h3>Admissibility</h3>
 *
 * An exception is thrown, also in release mode, if a box is degenerate, if
 * check_local_interpolation() fails for an agglomerate, or if the assignment of
 * the fine nodes is not a partition of the fine degrees of freedom.
 *
 * Degenerate boxes are accepted if the basis has a single function, which has
 * to be constant: nothing depends on the shape of the box.
 *
 * @tparam BasisType The coarse basis on the unit box, e.g., LagrangeBasis. Only
 * n_dofs_per_cell() and shape_values() are used.
 *
 * @param coarse_basis The coarse basis on the unit box.
 * @param coarse_boxes The box of every agglomerate.
 * @param n_fine_dofs The number of fine degrees of freedom, considering all the
 * components.
 * @param n_components The number of components.
 * @param get_fine_nodes A function object with signature
 * @code
 * void(const types::global_cell_index               agglomerate,
 *      std::vector<Point<dim>>                     &nodes,
 *      std::vector<types::global_dof_index>        &dof_indices);
 * @endcode
 * that writes the positions of the fine nodes owned by an agglomerate, and
 * their degrees of freedom: the one of component c at the i-th node is entry
 * i*n_components+c. The vectors are empty when the function is called. It is
 * called twice for every agglomerate, and must return the same nodes.
 * @param box_tolerance See BoundingBox::is_degenerate().
 * @param rank_tolerance See FullMatrix::rank().
 * @param level_name A description of the coarse level, used in the messages of
 * the exceptions.
 * @param allow_too_few_points See check_local_interpolation().
 */
template <int dim, typename BasisType, typename FineNodesGetter>
SparseMatrix
build_prolongation(const BasisType                     &coarse_basis,
                   const std::vector<BoundingBox<dim>> &coarse_boxes,
                   const types::global_dof_index        n_fine_dofs,
                   const unsigned int                   n_components,
                   const FineNodesGetter               &get_fine_nodes,
                   const double                         box_tolerance,
                   const double                         rank_tolerance,
                   const std::string                   &level_name,
                   const bool allow_too_few_points = false);



/* ------------------- Inline and template functions ----------------------- */

template <int dim, typename BasisType>
void
compute_local_interpolation(const BasisType               &coarse_basis,
                            const BoundingBox<dim>        &box,
                            const std::vector<Point<dim>> &nodes,
                            FullMatrix                    &local_matrix)
{
  const unsigned int n_dofs_per_cell = coarse_basis.n_dofs_per_cell();
  const bool         is_constant     = (n_dofs_per_cell == 1);

  local_matrix.reinit(nodes.size(), n_dofs_per_cell);
  for (unsigned int i = 0; i < nodes.size(); ++i)
    coarse_basis.shape_values(is_constant ? Point<dim>() :
                                            box.real_to_unit(nodes[i]),
                              local_matrix.row(i));
}



inline void
check_local_interpolation(const FullMatrix  &local_matrix,
                          const double       rank_tolerance,
                          const std::string &name,
                          const bool         allow_too_few_points)
{
  const unsigned int n_nodes = local_matrix.m();
  const unsigned int n_dofs  = local_matrix.n();

  R3MGC_AssertThrow(n_nodes >= n_dofs || allow_too_few_points,
                    ExcTooFewPoints(name, n_nodes, n_dofs));

  double              max_entry = 0.;
  std::vector<double> column_max(n_dofs, 0.);
  for (unsigned int i = 0; i < n_nodes; ++i)
    for (unsigned int j = 0; j < n_dofs; ++j)
      {
        column_max[j] = std::max(column_max[j], std::abs(local_matrix(i, j)));
        max_entry     = std::max(max_entry, column_max[j]);
      }
  for (unsigned int j = 0; j < n_dofs; ++j)
    R3MGC_AssertThrow(column_max[j] > rank_tolerance * max_entry,
                      ExcZeroBasisFunction(name, j));

  // Here the option is on: the functions cannot be linearly independent.
  if (n_nodes < n_dofs)
    return;

  const unsigned int rank = local_matrix.rank(rank_tolerance);
  R3MGC_AssertThrow(rank == n_dofs, ExcRankDeficient(name, rank, n_dofs));
}



template <int dim, typename BasisType, typename FineNodesGetter>
SparseMatrix
build_prolongation(const BasisType                     &coarse_basis,
                   const std::vector<BoundingBox<dim>> &coarse_boxes,
                   const types::global_dof_index        n_fine_dofs,
                   const unsigned int                   n_components,
                   const FineNodesGetter               &get_fine_nodes,
                   const double                         box_tolerance,
                   const double                         rank_tolerance,
                   const std::string                   &level_name,
                   const bool                           allow_too_few_points)
{
  const unsigned int n_dofs_per_cell = coarse_basis.n_dofs_per_cell();
  const types::global_dof_index n_coarse_dofs =
    coarse_boxes.size() * n_dofs_per_cell * n_components;

  std::vector<Point<dim>>              nodes;
  std::vector<types::global_dof_index> fine_dofs;
  const auto fetch_fine_nodes = [&](const types::global_cell_index k) {
    nodes.clear();
    fine_dofs.clear();
    get_fine_nodes(k, nodes, fine_dofs);
    R3MGC_AssertThrow(fine_dofs.size() == nodes.size() * n_components,
                      ExcDimensionMismatch(fine_dofs.size(),
                                           nodes.size() * n_components));
  };

  // The coarse degrees of freedom of component c of agglomerate k.
  std::vector<types::global_dof_index> coarse_dofs(n_dofs_per_cell);
  const auto set_coarse_dofs = [&](const types::global_cell_index k,
                                   const unsigned int             c) {
    for (unsigned int j = 0; j < n_dofs_per_cell; ++j)
      coarse_dofs[j] = (k * n_dofs_per_cell + j) * n_components + c;
  };

  // First collect the sparsity pattern. A row that is already there belongs to
  // a degree of freedom assigned twice, whose values would be added up.
  DynamicSparsityPattern  dynamic_pattern(n_fine_dofs, n_coarse_dofs);
  types::global_dof_index n_assigned_dofs = 0;
  for (types::global_cell_index k = 0; k < coarse_boxes.size(); ++k)
    {
      fetch_fine_nodes(k);
      for (unsigned int c = 0; c < n_components; ++c)
        {
          set_coarse_dofs(k, c);
          for (std::size_t i = 0; i < nodes.size(); ++i)
            {
              const types::global_dof_index row =
                fine_dofs[i * n_components + c];
              R3MGC_AssertThrow(row < n_fine_dofs,
                                ExcIndexRange(row, 0, n_fine_dofs));
              R3MGC_AssertThrow(dynamic_pattern.row(row).empty(),
                                ExcMessage("The fine degree of freedom " +
                                           std::to_string(row) +
                                           " is assigned more than once."));
              dynamic_pattern.add_entries(row, coarse_dofs);
            }
        }
      n_assigned_dofs += fine_dofs.size();
    }
  R3MGC_AssertThrow(n_assigned_dofs == n_fine_dofs,
                    ExcMessage("Only " + std::to_string(n_assigned_dofs) +
                               " of the " + std::to_string(n_fine_dofs) +
                               " fine degrees of freedom are assigned to an "
                               "agglomerate."));

  SparseMatrix prolongation{SparsityPattern(dynamic_pattern)};

  // A single function per agglomerate is a constant: it has the same value
  // everywhere, and the map to the unit box, which does not exist if the box is
  // flat, is not needed.
  const bool is_constant = (n_dofs_per_cell == 1);

  // Then compute the entries. The components share the same local matrix.
  FullMatrix                           local_matrix;
  std::vector<types::global_dof_index> component_dofs;
  for (types::global_cell_index k = 0; k < coarse_boxes.size(); ++k)
    {
      const BoundingBox<dim> &box = coarse_boxes[k];
      const std::string       name =
        "agglomerate " + std::to_string(k) + " of " + level_name;
      R3MGC_AssertThrow(is_constant || !box.is_degenerate(box_tolerance),
                        ExcDegenerateBox(name));

      fetch_fine_nodes(k);
      compute_local_interpolation(coarse_basis, box, nodes, local_matrix);
      check_local_interpolation(local_matrix,
                                rank_tolerance,
                                name,
                                allow_too_few_points);

      component_dofs.resize(nodes.size());
      for (unsigned int c = 0; c < n_components; ++c)
        {
          set_coarse_dofs(k, c);
          for (std::size_t i = 0; i < nodes.size(); ++i)
            component_dofs[i] = fine_dofs[i * n_components + c];
          distribute_local_to_global(local_matrix,
                                     component_dofs,
                                     coarse_dofs,
                                     prolongation);
        }
    }

  return prolongation;
}

R3MGC_NAMESPACE_CLOSE

#endif
