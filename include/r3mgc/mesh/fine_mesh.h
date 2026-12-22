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

#ifndef r3mgc_mesh_fine_mesh_h
#define r3mgc_mesh_fine_mesh_h

#include <r3mgc/base/config.h>

#include <r3mgc/base/array_view.h>
#include <r3mgc/base/exceptions.h>
#include <r3mgc/base/point.h>
#include <r3mgc/base/types.h>

#include <algorithm>
#include <cstddef>
#include <string>
#include <vector>

/**
 * @file
 *
 * The description of the fine discretization that cell-based agglomeration
 * needs. It only consists of points and of lists of indices, so that any finite
 * element code can provide it. The library never evaluates the fine shape
 * functions or the maps of the fine cells.
 */

R3MGC_NAMESPACE_OPEN

/**
 * For every fine cell, a list of indices, e.g., the ones of its vertices. The
 * lists of all the cells are stored in one array, one after the other, as many
 * mesh formats do.
 */
class Connectivity
{
public:
  /**
   * Default constructor: no cells.
   */
  Connectivity() = default;

  /**
   * All the cells have @p n_per_cell indices: the ones of cell k start at
   * position k*n_per_cell of @p indices.
   */
  Connectivity(const std::vector<types::global_dof_index> &indices,
               const unsigned int                          n_per_cell);

  /**
   * The number of indices can change from cell to cell, e.g., for meshes with
   * both triangles and quadrilaterals: the indices of cell k are the ones at
   * the
   * positions from offsets[k] to offsets[k+1]-1 of @p indices. Hence,
   * @p offsets has one entry more than the number of cells.
   */
  Connectivity(const std::vector<std::size_t>             &offsets,
               const std::vector<types::global_dof_index> &indices);

  /**
   * Return the number of cells.
   */
  types::global_cell_index
  n_cells() const;

  /**
   * Return the indices of cell @p k.
   */
  ArrayView<const types::global_dof_index>
  cell(const types::global_cell_index k) const;

private:
  /**
   * The position in #indices of the first index of every cell, followed by the
   * size of #indices.
   */
  std::vector<std::size_t> offsets = {0};

  /**
   * The indices of all the cells.
   */
  std::vector<types::global_dof_index> indices;
};



/**
 * The fine mesh, together with the support points of the fine space.
 *
 * For example, for bilinear continuous elements on a mesh of quadrilaterals:
 * @code
 * FineMesh<2> mesh;
 * mesh.vertices            = vertices;
 * mesh.cell_vertices       = Connectivity(quadrilaterals, 4);
 * mesh.support_points      = mesh.vertices;
 * mesh.cell_support_points = mesh.cell_vertices;
 * @endcode
 */
template <int dim>
struct FineMesh
{
  /**
   * The points that define the size of the cells, in any order.
   */
  std::vector<Point<dim>> vertices;

  /**
   * For every cell, the indices of its points in #vertices, in any order. The
   * box of the cell, which is what the R*-tree works with, is the smallest one
   * that contains them.
   *
   * For cells with straight edges they are the vertices. If a cell is curved,
   * its box should also contain the part that goes beyond the vertices: add to
   * the list other points of the cell, e.g., the ones that define its map.
   */
  Connectivity cell_vertices;

  /**
   * The support points of the fine space. In discontinuous spaces, points at
   * the same position that belong to different cells are different support
   * points, and have to be repeated.
   */
  std::vector<Point<dim>> support_points;

  /**
   * For every cell, the indices of its support points in #support_points, in
   * any order.
   */
  Connectivity cell_support_points;
};



/**
 * Whether the fine space is continuous or not. This cannot be reliably deduced
 * from the mesh, and has to be declared.
 */
enum class FineSpaceType
{
  /**
   * Neighboring cells share degrees of freedom.
   */
  continuous,

  /**
   * Every degree of freedom belongs to exactly one cell.
   */
  discontinuous
};



/* ------------------------- Inline functions ------------------------------ */

inline Connectivity::Connectivity(
  const std::vector<types::global_dof_index> &indices,
  const unsigned int                          n_per_cell)
  : indices(indices)
{
  R3MGC_AssertThrow(n_per_cell > 0,
                    ExcMessage("Every cell must have at least one index."));
  R3MGC_AssertThrow(indices.size() % n_per_cell == 0,
                    ExcMessage("The number of indices, " +
                               std::to_string(indices.size()) +
                               ", is not a multiple of the number of indices "
                               "per cell, " +
                               std::to_string(n_per_cell) + "."));

  offsets.reserve(indices.size() / n_per_cell + 1);
  for (std::size_t end = n_per_cell; end <= indices.size(); end += n_per_cell)
    offsets.push_back(end);
}



inline Connectivity::Connectivity(
  const std::vector<std::size_t>             &offsets,
  const std::vector<types::global_dof_index> &indices)
  : offsets(offsets)
  , indices(indices)
{
  R3MGC_AssertThrow(!offsets.empty() && offsets.front() == 0 &&
                      offsets.back() == indices.size() &&
                      std::is_sorted(offsets.begin(), offsets.end()),
                    ExcMessage("The offsets must start from zero, must not "
                               "decrease, and the last one must be the number "
                               "of indices."));
}



inline types::global_cell_index
Connectivity::n_cells() const
{
  return offsets.size() - 1;
}



inline ArrayView<const types::global_dof_index>
Connectivity::cell(const types::global_cell_index k) const
{
  R3MGC_Assert(k < n_cells(), ExcIndexRange(k, 0, n_cells()));
  return ArrayView<const types::global_dof_index>(indices.data() + offsets[k],
                                                  offsets[k + 1] - offsets[k]);
}

R3MGC_NAMESPACE_CLOSE

#endif
