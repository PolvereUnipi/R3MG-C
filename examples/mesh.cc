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

// Describe a mesh and the degrees of freedom (DoFs) on it.
//
// The mesh is made of a square and two triangles:
//
//   3-------4-------5
//   |       | \     |
//   |       |   \   |
//   |       |     \ |
//   0-------1-------2
//
// It is too small to be agglomerated, but it is enough to show the content of
// FineMesh for continuous and discontinuous elements, for several DoFs per
// point, and for Dirichlet conditions.

#include <r3mgc/agglomeration/cell_based.h>

#include <iostream>
#include <string>
#include <vector>

using namespace r3mgc;



// Check the mesh, and print the support points of every cell.
void
print(const std::string  &name,
      const FineMesh<2>  &mesh,
      const FineSpaceType type)
{
  // Throws an exception if something is not consistent.
  check_fine_mesh(mesh, type);

  std::cout << name << ": " << mesh.support_points.size()
            << " support points\n";
  for (std::size_t k = 0; k < mesh.cell_support_points.n_cells(); ++k)
    {
      std::cout << "  cell " << k << ':';
      for (const auto i : mesh.cell_support_points.cell(k))
        std::cout << ' ' << i;
      std::cout << '\n';
    }
}



int
main()
{
  FineMesh<2> mesh;

  // Where every vertex is.
  mesh.vertices = {{0., 0.}, {1., 0.}, {2., 0.}, {0., 1.}, {1., 1.}, {2., 1.}};

  // The tables are easier to read without automatic formatting.
  // clang-format off

  // The vertices of every cell, one cell after the other.
  const std::vector<types::global_dof_index> indices = {0, 1, 4, 3,  // cell 0
                                                        1, 2, 4,     // cell 1
                                                        2, 5, 4};    // cell 2

  // Where every cell starts in indices, and the end.
  const std::vector<std::size_t> offsets = {0, 4, 7, 10};

  mesh.cell_vertices = Connectivity(offsets, indices);

  // Linear elements: DoF i is at vertex i.
  mesh.support_points      = mesh.vertices;
  mesh.cell_support_points = mesh.cell_vertices;
  print("linear", mesh, FineSpaceType::continuous);

  // If all the cells have the same number of vertices, that number replaces
  // the offsets. These are the two triangles alone.
  const Connectivity triangles({1, 2, 4, 2, 5, 4}, 3);
  std::cout << "only triangles: " << triangles.n_cells() << " cells\n";

  // Quadratic elements: the geometry is the same, but there are also DoFs at
  // the center of the edges and of the square.
  FineMesh<2> quadratic    = mesh;
  quadratic.support_points = {
    {0., 0.},  {1., 0.},  {2., 0.},  {0., 1.},  {1., 1.},  {2., 1.}, // vertices
    {0.5, 0.}, {1.5, 0.}, {0., 0.5}, {1., 0.5}, {2., 0.5},           // edges
    {0.5, 1.}, {1.5, 1.}, {1.5, 0.5},                                // edges
    {0.5, 0.5}};                                                     // center
  quadratic.cell_support_points =
    Connectivity({0, 9, 15, 21},
                 {0, 1, 4, 3, 6, 9, 11, 8, 14,   // cell 0
                  1, 2, 4, 7, 13, 9,             // cell 1
                  2, 5, 4, 10, 12, 13});         // cell 2
  print("quadratic", quadratic, FineSpaceType::continuous);

  // Discontinuous linear elements: every cell has its own DoFs, so a vertex is
  // repeated once for every cell that contains it.
  FineMesh<2> discontinuous    = mesh;
  discontinuous.support_points = {
    {0., 0.}, {1., 0.}, {1., 1.}, {0., 1.},   // cell 0
    {1., 0.}, {2., 0.}, {1., 1.},             // cell 1
    {2., 0.}, {2., 1.}, {1., 1.}};            // cell 2
  discontinuous.cell_support_points =
    Connectivity({0, 4, 7, 10}, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9});
  print("discontinuous", discontinuous, FineSpaceType::discontinuous);

  // Dirichlet conditions on the left side, whose DoFs (0 and 3) are not in the
  // matrix anymore. The other ones are numbered again: 1, 2, 4, 5 become
  // 0, 1, 2, 3. The geometry does not change.
  FineMesh<2> reduced         = mesh;
  reduced.support_points      = {{1., 0.}, {2., 0.}, {1., 1.}, {2., 1.}};
  reduced.cell_support_points = Connectivity({0, 2, 5, 8},
                                             {0, 2,        // cell 0
                                              0, 1, 2,     // cell 1
                                              1, 3, 2});   // cell 2
  print("without the DoFs on the left", reduced, FineSpaceType::continuous);

  // clang-format on
}
