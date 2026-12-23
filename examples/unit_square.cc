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

// Build the prolongation matrices for bilinear elements on a grid of squares,
// with both agglomeration strategies, and write them to files.

#include <r3mgc/agglomeration/cell_based.h>
#include <r3mgc/agglomeration/point_based.h>

#include <r3mgc/lac/coo_matrix.h>

#include <fstream>
#include <iostream>
#include <string>
#include <vector>

using namespace r3mgc;



void
print(const std::string &name, const MultilevelTransfers<2> &transfers)
{
  std::cout << name << '\n';
  for (std::size_t l = 0; l < transfers.prolongations.size(); ++l)
    std::cout << "  P_" << l << ": " << transfers.prolongations[l].m() << " x "
              << transfers.prolongations[l].n() << '\n';
}



int
main()
{
  // A grid of n x n squares on the unit square. The vertices are numbered row
  // by row, from the bottom left corner.
  const unsigned int n = 32;
  FineMesh<2>        mesh;

  for (unsigned int j = 0; j <= n; ++j)
    for (unsigned int i = 0; i <= n; ++i)
      mesh.vertices.emplace_back(double(i) / n, double(j) / n);

  std::vector<types::global_dof_index> indices;
  for (unsigned int j = 0; j < n; ++j)
    for (unsigned int i = 0; i < n; ++i)
      {
        const unsigned int corner = j * (n + 1) + i; // bottom left
        indices.push_back(corner);
        indices.push_back(corner + 1);
        indices.push_back(corner + n + 2);
        indices.push_back(corner + n + 1);
      }
  mesh.cell_vertices = Connectivity(indices, 4);

  // Bilinear elements: DoF i is at vertex i.
  mesh.support_points      = mesh.vertices;
  mesh.cell_support_points = mesh.cell_vertices;

  // Three levels, including yours, and coarse functions of degree 1. The nodes
  // of the tree have at least m = 2 children, and at most M = 2m.
  const AgglomerationParameters parameters(3, 1, 2);

  // Group the cells.
  const auto transfers =
    build_cell_based_transfers(mesh, FineSpaceType::continuous, parameters);
  print("cell-based", transfers);

  // Group the points: the cells are not needed.
  const auto point_based =
    build_point_based_transfers(mesh.support_points, parameters);
  print("point-based", point_based);

  // Two DoFs per point, e.g., the components of a displacement. DoF 2*i is the
  // first component at point i, and 2*i+1 is the second one.
  const unsigned int                   n_components = 2;
  std::vector<types::global_dof_index> dof_indices;
  for (std::size_t i = 0; i < mesh.support_points.size(); ++i)
    for (unsigned int c = 0; c < n_components; ++c)
      dof_indices.push_back(n_components * i + c);

  const auto vector_valued = build_cell_based_transfers(
    mesh, FineSpaceType::continuous, parameters, n_components, dof_indices);
  print("two components", vector_valued);

  // Write every matrix to a file, in the Matrix Market format.
  for (std::size_t l = 0; l < transfers.prolongations.size(); ++l)
    {
      const COOMatrix P = make_coo_matrix(transfers.prolongations[l]);
      std::ofstream   file("P_" + std::to_string(l) + ".mtx");
      write_matrix_market(P, file);
    }
}
