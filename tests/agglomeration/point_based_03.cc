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

// Check that hierarchies that are not admissible, and input that is not
// consistent, throw in every build type.

#include <r3mgc/agglomeration/point_based.h>

#include <limits>
#include <vector>

#include "../tests.h"

using namespace r3mgc;



// Build a prolongation from a single box, the unit square, to the given nodes.
void
prolongate(const std::vector<Point<2>>                &nodes,
           const std::vector<types::global_dof_index> &dof_indices,
           const types::global_dof_index               n_fine_dofs)
{
  const std::vector<BoundingBox<2>> boxes(
    1, BoundingBox<2>({Point<2>(0., 0.), Point<2>(1., 1.)}));
  build_prolongation(
    LagrangeBasis<2>(1),
    boxes,
    n_fine_dofs,
    1,
    [&](const types::global_cell_index,
        std::vector<Point<2>>                &points,
        std::vector<types::global_dof_index> &dofs) {
      points = nodes;
      dofs   = dof_indices;
    },
    1e-10,
    1e-10,
    "the test level");
}



int
main()
{
  initlog();

  using Degrees = std::vector<unsigned int>;
  using Indices = std::vector<types::global_dof_index>;

  r3mglog.push("parameters");
  check_throw(AgglomerationParameters(1, 1, 2));
  check_throw(AgglomerationParameters(0, 1, 2));
  check_throw(AgglomerationParameters(3, Degrees{1}, 2));
  check_throw(AgglomerationParameters(3, Degrees{2, 1}, 2));
  // The numbers of children of the nodes of the tree.
  check_throw(AgglomerationParameters(3, 1, 0));
  check_throw(AgglomerationParameters(3, 1, 4, 7));
  check_throw(AgglomerationParameters(3, 1, 0, 8));
  r3mglog.pop();

  std::vector<Point<2>> grid, line;
  for (unsigned int j = 0; j < 8; ++j)
    for (unsigned int i = 0; i < 8; ++i)
      {
        grid.emplace_back(i / 7., j / 7.);
        line.emplace_back((8 * j + i) / 63., 0.5);
      }
  const AgglomerationParameters two_levels(2, 1, 2);

  r3mglog.push("input");
  check_throw(build_point_based_transfers(grid, two_levels, 0));
  check_throw(build_point_based_transfers(grid, two_levels, 2));
  check_throw(build_point_based_transfers(grid, two_levels, 2, Indices(64)));
  check_throw(build_point_based_transfers(grid, two_levels, 1, Indices(64, 7)));
  check_throw(
    build_point_based_transfers(grid, two_levels, 1, Indices(64, 64)));
  check_throw(build_point_based_transfers(std::vector<Point<2>>(), two_levels));
  check_throw(
    build_point_based_transfers(grid, AgglomerationParameters(9, 1, 2)));
  check_throw(build_point_based_transfers(
    std::vector<Point<2>>(grid.begin(), grid.begin() + 3), two_levels));
  auto not_finite  = grid;
  not_finite[5][1] = std::numeric_limits<double>::infinity();
  check_throw(build_point_based_transfers(not_finite, two_levels));
  // The parameters can be changed after they have been checked.
  auto wrong_tree    = two_levels;
  wrong_tree.rtree_M = 3;
  check_throw(build_point_based_transfers(grid, wrong_tree));
  r3mglog.pop();

  r3mglog.push("admissibility");
  build_point_based_transfers(grid, two_levels);
  check_throw(build_point_based_transfers(line, two_levels));
  // Constant functions do not depend on the box, which can be flat.
  AgglomerationParameters constant_functions(3, 0, 2);
  constant_functions.skip_leaf_level = false;
  const auto constants = build_point_based_transfers(line, constant_functions);
  bool       all_flat = true, all_ones = true;
  for (const auto &boxes : constants.boxes)
    for (const auto &box : boxes)
      all_flat = all_flat && box.is_degenerate(1e-10);
  for (const auto &prolongation : constants.prolongations)
    for (types::global_dof_index i = 0; i < prolongation.m(); ++i)
      {
        const auto row = prolongation.get_sparsity_pattern().row(i);
        all_ones =
          all_ones && row.size() == 1 && prolongation.el(i, row[0]) == 1.;
      }
  r3mglog << "constants on flat boxes: " << all_flat << ' ' << all_ones
          << std::endl;
  check_throw(
    build_point_based_transfers(grid, AgglomerationParameters(2, 4, 2)));

  const std::vector<Point<2>> corners = {Point<2>(0., 0.),
                                         Point<2>(1., 0.),
                                         Point<2>(0., 1.),
                                         Point<2>(1., 1.)};
  prolongate(corners, {0, 1, 2, 3}, 4);

  // The function xy is zero on the two axes.
  check_throw(prolongate({Point<2>(0., 0.),
                          Point<2>(1., 0.),
                          Point<2>(0., 1.),
                          Point<2>(0.5, 0.),
                          Point<2>(0., 0.5)},
                         {0, 1, 2, 3, 4},
                         5));
  // The function (x-1/2)(y-1/2) is zero at the midpoints of the edges.
  check_throw(prolongate({Point<2>(0.5, 0.),
                          Point<2>(0., 0.5),
                          Point<2>(1., 0.5),
                          Point<2>(0.5, 1.)},
                         {0, 1, 2, 3},
                         4));
  // A degree of freedom without an agglomerate.
  check_throw(prolongate(corners, {0, 1, 2, 3}, 5));
  r3mglog.pop();
}
