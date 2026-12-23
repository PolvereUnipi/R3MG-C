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

// Read a mesh with Gmsh, and build the prolongation matrices for linear
// elements. Any file that Gmsh can open is accepted.
//
// Two details of the format need attention:
// - the vertices are identified by tags, that do not start from zero and can
//   have gaps, while the library needs positions in an array;
// - the file can contain vertices that no cell uses. Here, the center of the
//   hole. They have no DoF, and have to be ignored.

#include <r3mgc/agglomeration/cell_based.h>

#include <gmsh.h>

#include <iostream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using namespace r3mgc;



template <int dim>
FineMesh<dim>
read_gmsh(const std::string &filename)
{
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);
  gmsh::open(filename);

  // The cells, grouped by type (e.g., triangles, then quadrilaterals). The last
  // argument excludes the edges and faces of the boundary, which are also in
  // the file.
  std::vector<int>                      types;
  std::vector<std::vector<std::size_t>> cell_tags, vertex_tags;
  gmsh::model::mesh::getElements(types, cell_tags, vertex_tags, dim);

  std::unordered_set<std::size_t> used_tags;
  for (const auto &tags : vertex_tags)
    used_tags.insert(tags.begin(), tags.end());

  // The vertices, three coordinates each, in the order of the file.
  std::vector<std::size_t> tags;
  std::vector<double>      coordinates, parametric_coordinates;
  gmsh::model::mesh::getNodes(tags, coordinates, parametric_coordinates);

  FineMesh<dim>                                            mesh;
  std::unordered_map<std::size_t, types::global_dof_index> tag_to_index;
  for (std::size_t i = 0; i < tags.size(); ++i)
    if (used_tags.count(tags[i]) > 0)
      {
        Point<dim> p;
        for (unsigned int d = 0; d < dim; ++d)
          p[d] = coordinates[3 * i + d];
        tag_to_index[tags[i]] = mesh.vertices.size();
        mesh.vertices.push_back(p);
      }

  std::vector<std::size_t>             offsets = {0};
  std::vector<types::global_dof_index> indices;
  for (std::size_t t = 0; t < types.size(); ++t)
    {
      const std::size_t n_vertices =
        vertex_tags[t].size() / cell_tags[t].size();
      for (std::size_t k = 0; k < cell_tags[t].size(); ++k)
        {
          for (std::size_t v = 0; v < n_vertices; ++v)
            indices.push_back(
              tag_to_index.at(vertex_tags[t][k * n_vertices + v]));
          offsets.push_back(indices.size());
        }
    }
  mesh.cell_vertices = Connectivity(offsets, indices);

  gmsh::finalize();
  return mesh;
}



int
main(int argc, char **argv)
{
  FineMesh<2> mesh =
    read_gmsh<2>(argc > 1 ? argv[1] : "meshes/square_with_hole.msh");

  // Linear elements: DoF i is at vertex i. The system matrix must use the same
  // numbering.
  mesh.support_points      = mesh.vertices;
  mesh.cell_support_points = mesh.cell_vertices;

  const auto transfers =
    build_cell_based_transfers<4>(mesh,
                                  FineSpaceType::continuous,
                                  AgglomerationParameters(3, 1));

  std::cout << mesh.vertices.size() << " vertices, "
            << mesh.cell_vertices.n_cells() << " cells\n";
  for (const auto &P : transfers.prolongations)
    std::cout << P.m() << " x " << P.n() << '\n';
}
