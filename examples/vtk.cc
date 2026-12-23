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

// Read a mesh with VTK, and build the prolongation matrices for linear
// elements. The file is a legacy .vtk file. For .vtu files, replace the reader
// with vtkXMLUnstructuredGridReader.
//
// The file can also contain the edges and the faces of the boundary, and points
// that no cell uses: here, the center of the hole. Both have to be ignored.

#include <r3mgc/agglomeration/cell_based.h>

#include <vtkCell.h>
#include <vtkNew.h>
#include <vtkUnstructuredGrid.h>
#include <vtkUnstructuredGridReader.h>

#include <iostream>
#include <string>
#include <vector>

using namespace r3mgc;



template <int dim>
FineMesh<dim>
read_vtk(const std::string &filename)
{
  vtkNew<vtkUnstructuredGridReader> reader;
  reader->SetFileName(filename.c_str());
  reader->Update();
  vtkUnstructuredGrid *grid = reader->GetOutput();

  // The cells, with the numbering of the points of the file.
  std::vector<std::size_t>             offsets = {0};
  std::vector<types::global_dof_index> indices;
  for (vtkIdType k = 0; k < grid->GetNumberOfCells(); ++k)
    {
      vtkCell *cell = grid->GetCell(k);
      if (cell->GetCellDimension() == dim)
        {
          for (vtkIdType v = 0; v < cell->GetNumberOfPoints(); ++v)
            indices.push_back(cell->GetPointId(v));
          offsets.push_back(indices.size());
        }
    }

  // Only keep the points of these cells, in the order of the file.
  std::vector<bool> is_used(grid->GetNumberOfPoints(), false);
  for (const auto i : indices)
    is_used[i] = true;

  FineMesh<dim>                        mesh;
  std::vector<types::global_dof_index> new_index(is_used.size());
  for (std::size_t i = 0; i < is_used.size(); ++i)
    if (is_used[i])
      {
        Point<dim> p;
        for (unsigned int d = 0; d < dim; ++d)
          p[d] = grid->GetPoint(i)[d];
        new_index[i] = mesh.vertices.size();
        mesh.vertices.push_back(p);
      }
  for (auto &i : indices)
    i = new_index[i];

  mesh.cell_vertices = Connectivity(offsets, indices);
  return mesh;
}



int
main(int argc, char **argv)
{
  FineMesh<2> mesh =
    read_vtk<2>(argc > 1 ? argv[1] : "meshes/square_with_hole.vtk");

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
