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

// Cell-based agglomeration of three-dimensional meshes whose cells are not only
// hexahedra, for continuous and discontinuous fine spaces:
// - tetrahedra, with P^1 and P^2 spaces;
// - hexahedra, prisms and pyramids in the same mesh, with one degree of freedom
//   per vertex.
// The coarse functions are always the ones of Q^p on the boxes. For every case,
// log the sizes of the matrices, and check that
// - a polynomial of the coarse degree is transferred exactly through all the
//   levels to the fine support points;
// - every fine support point is interpolated by exactly one agglomerate, whose
//   box contains it. In discontinuous spaces, this agglomerate is the same for
//   all the support points of a cell.
//
// In a mesh of tetrahedra there are many more cells than vertices, so that with
// a continuous P^1 space the agglomerates own few points: m has to be larger
// than for the other spaces, otherwise an exception is thrown.
//
// All the boxes and the matrices on the tetrahedra were compared with the ones
// of polyDEAL, branch continuous_agglo_implementation (commit b780c6d7b5):
// ContinuousAggloUtils::CellsAgglo::
// agglomerate_and_compute_injection_matrices(), with FE_SimplexP and
// FE_SimplexDGP as fine spaces.

#include <r3mgc/agglomeration/cell_based.h>

#include <r3mgc/lac/coo_matrix.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "../tests.h"

using namespace r3mgc;

using Indices = std::vector<types::global_dof_index>;



// The vertices of a grid of n^3 cubes on the unit cube, in the lexicographic
// order. The interior ones are displaced by up to 15% of the mesh size.
std::vector<Point<3>>
make_vertices(const unsigned int n)
{
  std::vector<Point<3>> vertices;
  std::mt19937_64       generator(1);
  for (unsigned int k = 0; k <= n; ++k)
    for (unsigned int j = 0; j <= n; ++j)
      for (unsigned int i = 0; i <= n; ++i)
        {
          Point<3> p(i, j, k);
          for (unsigned int d = 0; d < 3; ++d)
            {
              if (p[d] > 0. && p[d] < n)
                p[d] += 0.3 * ((generator() >> 11) * 0x1.0p-53 - 0.5);
              p[d] /= n;
            }
          vertices.push_back(p);
        }
  return vertices;
}



// The indices of the eight vertices of a cube, in the lexicographic order.
std::array<types::global_dof_index, 8>
cube(const unsigned int n,
     const unsigned int i,
     const unsigned int j,
     const unsigned int k)
{
  std::array<types::global_dof_index, 8> v;
  for (unsigned int q = 0; q < 8; ++q)
    v[q] = (i + q % 2) + (n + 1) * ((j + (q / 2) % 2) + (n + 1) * (k + q / 4));
  return v;
}



// Six tetrahedra per cube, all of them with the same diagonal of the cube as an
// edge. The space is P^degree, with degree 1 or 2: the support points are the
// vertices and, for degree 2, the midpoints of the edges.
FineMesh<3>
make_tetrahedra(const unsigned int  n,
                const unsigned int  degree,
                const FineSpaceType type)
{
  FineMesh<3> mesh;
  mesh.vertices = make_vertices(n);

  // A support point is identified by the two vertices of its edge, or by twice
  // the same vertex.
  std::map<std::pair<types::global_dof_index, types::global_dof_index>,
           types::global_dof_index>
          point_indices;
  Indices cell_vertices, cell_points;

  const std::array<std::array<unsigned int, 4>, 6> tetrahedra = {
    {{{0, 1, 3, 7}},
     {{0, 3, 2, 7}},
     {{0, 2, 6, 7}},
     {{0, 6, 4, 7}},
     {{0, 4, 5, 7}},
     {{0, 5, 1, 7}}}};

  for (unsigned int k = 0; k < n; ++k)
    for (unsigned int j = 0; j < n; ++j)
      for (unsigned int i = 0; i < n; ++i)
        for (const auto &tetrahedron : tetrahedra)
          {
            const auto v = cube(n, i, j, k);
            if (type == FineSpaceType::discontinuous)
              point_indices.clear();

            for (unsigned int a = 0; a < 4; ++a)
              {
                cell_vertices.push_back(v[tetrahedron[a]]);
                for (unsigned int b = a; b < (degree == 1 ? a + 1 : 4); ++b)
                  {
                    const auto edge =
                      std::minmax(v[tetrahedron[a]], v[tetrahedron[b]]);
                    const auto [it, is_new] =
                      point_indices.emplace(edge, mesh.support_points.size());
                    if (is_new)
                      {
                        const Point<3> &p = mesh.vertices[edge.first];
                        const Point<3> &q = mesh.vertices[edge.second];
                        mesh.support_points.emplace_back((p[0] + q[0]) / 2,
                                                         (p[1] + q[1]) / 2,
                                                         (p[2] + q[2]) / 2);
                      }
                    cell_points.push_back(it->second);
                  }
              }
          }

  mesh.cell_vertices       = Connectivity(cell_vertices, 4);
  mesh.cell_support_points = Connectivity(cell_points, degree == 1 ? 4 : 10);
  return mesh;
}



// The columns of cubes along the last direction are made, in turn, of
// hexahedra, of two prisms per cube, and of six pyramids per cube, whose common
// apex is an additional vertex at the center of the cube.
FineMesh<3>
make_mixed_mesh(const unsigned int n, const FineSpaceType type)
{
  FineMesh<3> mesh;
  mesh.vertices = make_vertices(n);

  std::vector<std::size_t> offsets(1, 0);
  Indices                  indices;
  const auto               add_cell = [&](const Indices &cell) {
    indices.insert(indices.end(), cell.begin(), cell.end());
    offsets.push_back(indices.size());
  };

  for (unsigned int k = 0; k < n; ++k)
    for (unsigned int j = 0; j < n; ++j)
      for (unsigned int i = 0; i < n; ++i)
        {
          const auto v = cube(n, i, j, k);
          if ((i + j) % 3 == 0)
            add_cell(Indices(v.begin(), v.end()));
          else if ((i + j) % 3 == 1)
            {
              add_cell({v[0], v[1], v[2], v[4], v[5], v[6]});
              add_cell({v[1], v[3], v[2], v[5], v[7], v[6]});
            }
          else
            {
              const types::global_dof_index apex = mesh.vertices.size();
              Point<3>                      center(0., 0., 0.);
              for (const auto q : v)
                for (unsigned int d = 0; d < 3; ++d)
                  center[d] += mesh.vertices[q][d] / 8;
              mesh.vertices.push_back(center);

              add_cell({v[0], v[1], v[2], v[3], apex});
              add_cell({v[4], v[5], v[6], v[7], apex});
              add_cell({v[0], v[1], v[4], v[5], apex});
              add_cell({v[2], v[3], v[6], v[7], apex});
              add_cell({v[0], v[2], v[4], v[6], apex});
              add_cell({v[1], v[3], v[5], v[7], apex});
            }
        }
  mesh.cell_vertices = Connectivity(offsets, indices);

  if (type == FineSpaceType::continuous)
    {
      mesh.support_points      = mesh.vertices;
      mesh.cell_support_points = mesh.cell_vertices;
    }
  else
    {
      // Every cell has its own copy of its vertices.
      for (auto &index : indices)
        {
          mesh.support_points.push_back(mesh.vertices[index]);
          index = mesh.support_points.size() - 1;
        }
      mesh.cell_support_points = Connectivity(offsets, indices);
    }
  return mesh;
}



// A polynomial of degree p in every variable.
double
polynomial(const Point<3> &x, const unsigned int p)
{
  double product = 1.;
  for (unsigned int d = 0; d < 3; ++d)
    {
      double factor = 0.;
      for (unsigned int k = 0; k <= p; ++k)
        factor = factor * x[d] + (k + d + 1.);
      product *= factor;
    }
  return product;
}



bool
is_exact(const FineMesh<3> &mesh, const MultilevelTransfers<3> &transfers)
{
  const unsigned int     p = transfers.degrees[0];
  const LagrangeBasis<3> basis(p);
  std::vector<double>    values;
  for (const auto &box : transfers.boxes[0])
    for (const auto &node : basis.get_unit_support_points())
      values.push_back(polynomial(box.unit_to_real(node), p));

  for (const auto &prolongation : transfers.prolongations)
    {
      const COOMatrix     P = make_coo_matrix(prolongation);
      std::vector<double> finer_values(P.n_rows, 0.);
      for (std::size_t k = 0; k < P.values.size(); ++k)
        finer_values[P.row_indices[k]] +=
          P.values[k] * values[P.col_indices[k]];
      values = finer_values;
    }

  double error = 0.;
  for (std::size_t i = 0; i < values.size(); ++i)
    {
      const double exact = polynomial(mesh.support_points[i], p);
      error = std::max(error, std::abs(values[i] - exact) / std::abs(exact));
    }
  return values.size() == mesh.support_points.size() && error < 1e-12;
}



// Check the agglomerates that own the fine support points.
bool
are_owners_correct(const FineMesh<3>            &mesh,
                   const FineSpaceType           type,
                   const MultilevelTransfers<3> &transfers)
{
  const unsigned int n_dofs_per_cell =
    LagrangeBasis<3>(transfers.degrees.back()).n_dofs_per_cell();
  const SparsityPattern &sparsity =
    transfers.prolongations.back().get_sparsity_pattern();

  std::vector<types::global_cell_index> owners;
  for (types::global_dof_index i = 0; i < mesh.support_points.size(); ++i)
    {
      const auto row = sparsity.row(i);
      if (row.size() != n_dofs_per_cell)
        return false;
      owners.push_back(row[0] / n_dofs_per_cell);
      for (const auto j : row)
        if (j / n_dofs_per_cell != owners[i])
          return false;

      const auto &corners =
        transfers.boxes.back()[owners[i]].get_boundary_points();
      for (unsigned int d = 0; d < 3; ++d)
        if (mesh.support_points[i][d] < corners.first[d] ||
            mesh.support_points[i][d] > corners.second[d])
          return false;
    }

  if (type == FineSpaceType::discontinuous)
    for (types::global_cell_index k = 0; k < mesh.cell_support_points.n_cells();
         ++k)
      for (const auto i : mesh.cell_support_points.cell(k))
        if (owners[i] != owners[mesh.cell_support_points.cell(k)[0]])
          return false;

  return true;
}



// Three levels, with the same degree on the two coarse ones.
template <unsigned int rtree_m>
void
test(const std::string  &name,
     const FineMesh<3>  &mesh,
     const FineSpaceType type,
     const unsigned int  coarse_degree)
{
  const auto transfers = build_cell_based_transfers<rtree_m>(
    mesh, type, AgglomerationParameters(3, coarse_degree));

  r3mglog << name
          << (type == FineSpaceType::continuous ? ", continuous" :
                                                  ", discontinuous")
          << ", m = " << rtree_m << ", coarse degree " << coarse_degree << ": "
          << mesh.cell_vertices.n_cells() << " cells, sizes "
          << transfers.prolongations[0].n() << ' '
          << transfers.prolongations[1].n() << ' '
          << transfers.prolongations[1].m() << ", exact "
          << is_exact(mesh, transfers) << ", owners "
          << are_owners_correct(mesh, type, transfers) << std::endl;
}



int
main()
{
  initlog();

  const auto continuous    = FineSpaceType::continuous;
  const auto discontinuous = FineSpaceType::discontinuous;

  {
    const auto mesh = make_tetrahedra(12, 1, continuous);
    test<4>("tetrahedra P^1", mesh, continuous, 0);
    test<10>("tetrahedra P^1", mesh, continuous, 1);
    check_throw(test<4>("tetrahedra P^1", mesh, continuous, 1));
  }
  {
    const auto mesh = make_tetrahedra(8, 2, continuous);
    test<4>("tetrahedra P^2", mesh, continuous, 1);
    test<6>("tetrahedra P^2", mesh, continuous, 2);
  }
  test<4>("tetrahedra P^1",
          make_tetrahedra(8, 1, discontinuous),
          discontinuous,
          1);
  test<4>("tetrahedra P^2",
          make_tetrahedra(8, 2, discontinuous),
          discontinuous,
          2);

  for (const auto type : {continuous, discontinuous})
    test<4>("mixed cells", make_mixed_mesh(9, type), type, 1);
}
