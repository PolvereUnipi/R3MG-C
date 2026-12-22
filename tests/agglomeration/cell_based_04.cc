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

// Check that input that is not consistent throws in every build type with
// cell-based agglomeration. In particular, a support point that appears in two
// cells is accepted only if the space is declared as continuous, while
// different support points at the same position are always accepted.

#include <r3mgc/agglomeration/cell_based.h>

#include <limits>
#include <vector>

#include "../tests.h"

using namespace r3mgc;

using Indices = std::vector<types::global_dof_index>;



// Bilinear elements on n x n squares. In the discontinuous space, every cell
// has its own copy of its vertices.
FineMesh<2>
make_mesh(const unsigned int n, const FineSpaceType type)
{
  FineMesh<2> mesh;
  for (unsigned int j = 0; j <= n; ++j)
    for (unsigned int i = 0; i <= n; ++i)
      mesh.vertices.emplace_back(i, j);
  Indices cells;
  for (unsigned int j = 0; j < n; ++j)
    for (unsigned int i = 0; i < n; ++i)
      for (const unsigned int v : {0u, 1u, n + 1, n + 2})
        cells.push_back(j * (n + 1) + i + v);
  mesh.cell_vertices = Connectivity(cells, 4);

  if (type == FineSpaceType::continuous)
    {
      mesh.support_points      = mesh.vertices;
      mesh.cell_support_points = mesh.cell_vertices;
    }
  else
    {
      Indices own_points;
      for (const auto v : cells)
        {
          own_points.push_back(mesh.support_points.size());
          mesh.support_points.push_back(mesh.vertices[v]);
        }
      mesh.cell_support_points = Connectivity(own_points, 4);
    }
  return mesh;
}



int
main()
{
  initlog();

  r3mglog.push("connectivity");
  check_throw(Connectivity(Indices{0, 1, 2}, 0));
  check_throw(Connectivity(Indices{0, 1, 2}, 2));
  check_throw(Connectivity(std::vector<std::size_t>(), Indices()));
  check_throw(Connectivity(std::vector<std::size_t>{1, 3}, Indices{0, 1, 2}));
  check_throw(Connectivity(std::vector<std::size_t>{0, 2}, Indices{0, 1, 2}));
  check_throw(
    Connectivity(std::vector<std::size_t>{0, 2, 1, 3}, Indices{0, 1, 2}));
  const Connectivity mixed(std::vector<std::size_t>{0, 2, 2, 3},
                           Indices{5, 6, 7});
  r3mglog << Connectivity().n_cells() << ' ' << mixed.n_cells() << ", sizes "
          << mixed.cell(0).size() << ' ' << mixed.cell(1).size() << ' '
          << mixed.cell(2).size() << ", last " << mixed.cell(2)[0] << std::endl;
  r3mglog.pop();

  const unsigned int n             = 8;
  const FineMesh<2>  continuous    = make_mesh(n, FineSpaceType::continuous);
  const FineMesh<2>  discontinuous = make_mesh(n, FineSpaceType::discontinuous);

  const AgglomerationParameters two_levels(2, 1);
  const auto                    build = [&](const FineMesh<2>  &mesh,
                         const FineSpaceType type,
                         const unsigned int  n_components = 1,
                         const Indices      &dof_indices = {}) {
    return build_cell_based_transfers<2>(
      mesh, type, two_levels, n_components, dof_indices);
  };

  r3mglog.push("type");
  r3mglog
    << build(continuous, FineSpaceType::continuous).prolongations[0].m() << ' '
    << build(discontinuous, FineSpaceType::discontinuous).prolongations[0].m()
    << std::endl;
  check_throw(build(continuous, FineSpaceType::discontinuous));
  // Without shared points there is nothing to check in the continuous case.
  r3mglog
    << build(discontinuous, FineSpaceType::continuous).prolongations[0].m()
    << std::endl;
  r3mglog.pop();

  r3mglog.push("input");
  const auto type = FineSpaceType::continuous;
  check_throw(build(FineMesh<2>(), type));

  FineMesh<2> mesh         = continuous;
  mesh.cell_support_points = Connectivity(Indices(4, 0), 4);
  check_throw(build(mesh, type));

  mesh = continuous;
  mesh.vertices.pop_back();
  check_throw(build(mesh, type));

  mesh = continuous;
  mesh.support_points.pop_back();
  check_throw(build(mesh, type));

  mesh                = continuous;
  mesh.vertices[3][1] = std::numeric_limits<double>::quiet_NaN();
  check_throw(build(mesh, type));

  mesh                      = continuous;
  mesh.support_points[3][0] = std::numeric_limits<double>::infinity();
  check_throw(build(mesh, type));

  // The last cell has no vertices.
  std::vector<std::size_t> offsets;
  Indices                  cells;
  for (unsigned int k = 0; k + 1 < n * n; ++k)
    for (const auto v : continuous.cell_vertices.cell(k))
      cells.push_back(v);
  for (unsigned int k = 0; k < n * n; ++k)
    offsets.push_back(4 * k);
  offsets.push_back(offsets.back());
  mesh               = continuous;
  mesh.cell_vertices = Connectivity(offsets, cells);
  check_throw(build(mesh, type));

  // A support point that does not belong to any cell.
  mesh = continuous;
  mesh.support_points.emplace_back(0., 0.);
  check_throw(build(mesh, type));

  check_throw(build(continuous, type, 0));
  check_throw(build(continuous, type, 2));
  check_throw(build(continuous, type, 2, Indices(81)));
  check_throw(build(continuous, type, 1, Indices(81, 7)));
  check_throw(build(continuous, type, 1, Indices(81, 81)));
  r3mglog.pop();

  // Shared points belong to the first agglomerate, so the last ones can be left
  // without the points that are needed. Without shared points this cannot
  // happen: the same agglomerates are admissible.
  r3mglog.push("admissibility");
  check_throw(build(make_mesh(10, type), type));
  r3mglog << build(make_mesh(10, FineSpaceType::discontinuous),
                   FineSpaceType::discontinuous)
               .prolongations[0]
               .n()
          << std::endl;
  r3mglog.pop();
}
