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

// Check build_cell_based_transfers() on curved cells: a ring with a biquadratic
// continuous space, whose support points are on the arcs. The box of a cell has
// to contain the arcs, which go beyond the vertices. Print the boxes of the
// agglomerates, and check that they contain all the support points: if this is
// true, the bilinear coarse functions have values between 0 and 1.
//
// The expected boxes were compared with the ones of polyDEAL, branch
// continuous_agglo_implementation (commit b780c6d7b5), on the same mesh with
// MappingQ(2): ContinuousAggloUtils::CellsAgglo::
// agglomerate_and_compute_injection_matrices().

#include <r3mgc/agglomeration/cell_based.h>

#include <algorithm>
#include <cmath>
#include <vector>

#include "../tests.h"

using namespace r3mgc;



// The point number i along the circles and j along the radius, of a grid with
// two intervals per cell. The first angle is such that no vertex is at the
// leftmost, rightmost, lowest or highest point of a circle.
Point<2>
ring_point(const unsigned int i,
           const unsigned int j,
           const unsigned int n_angles,
           const unsigned int n_radii)
{
  const double angle  = 0.4 + std::acos(-1.) * i / n_angles;
  const double radius = 0.5 + 0.25 * j / n_radii;
  return Point<2>(radius * std::cos(angle), radius * std::sin(angle));
}



int
main()
{
  initlog();
  r3mglog.precision(10);

  const unsigned int n_angles = 24, n_radii = 4;

  FineMesh<2>                          mesh;
  std::vector<types::global_dof_index> vertices, support_points;
  for (unsigned int j = 0; j <= n_radii; ++j)
    for (unsigned int i = 0; i < n_angles; ++i)
      mesh.vertices.push_back(ring_point(2 * i, 2 * j, n_angles, n_radii));
  for (unsigned int j = 0; j <= 2 * n_radii; ++j)
    for (unsigned int i = 0; i < 2 * n_angles; ++i)
      mesh.support_points.push_back(ring_point(i, j, n_angles, n_radii));

  for (unsigned int j = 0; j < n_radii; ++j)
    for (unsigned int i = 0; i < n_angles; ++i)
      {
        for (unsigned int b = 0; b < 2; ++b)
          for (unsigned int a = 0; a < 2; ++a)
            vertices.push_back((j + b) * n_angles + (i + a) % n_angles);
        for (unsigned int b = 0; b < 3; ++b)
          for (unsigned int a = 0; a < 3; ++a)
            support_points.push_back((2 * j + b) * 2 * n_angles +
                                     (2 * i + a) % (2 * n_angles));
      }
  mesh.cell_vertices       = Connectivity(vertices, 4);
  mesh.cell_support_points = Connectivity(support_points, 9);

  const auto transfers =
    build_cell_based_transfers<2>(mesh,
                                  FineSpaceType::continuous,
                                  AgglomerationParameters(2, 1));

  for (const BoundingBox<2> &box : transfers.boxes[0])
    r3mglog << "box: " << box.get_boundary_points().first << ", "
            << box.get_boundary_points().second << std::endl;

  const SparseMatrix &P       = transfers.prolongations[0];
  const auto          entries = P.get_values();
  r3mglog << "prolongation: " << P.m() << " x " << P.n() << std::endl;
  r3mglog << "entries between 0 and 1: "
          << (*std::min_element(entries.begin(), entries.end()) > -1e-12 &&
              *std::max_element(entries.begin(), entries.end()) < 1. + 1e-12)
          << std::endl;
}
