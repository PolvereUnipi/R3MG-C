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

// Test the parts of the description of the fine space that do not appear in
// the other tests of cell-based agglomeration:
// - with several components and an arbitrary numbering of the fine degrees of
//   freedom, the entries are the ones of the scalar matrix;
// - the number of indices can change from cell to cell;
// - the additional points of curved cells enlarge the boxes.

#include <r3mgc/agglomeration/cell_based.h>

#include <r3mgc/lac/coo_matrix.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <vector>

#include "../tests.h"

using namespace r3mgc;

using Degrees = std::vector<unsigned int>;
using Indices = std::vector<types::global_dof_index>;



// A structured mesh of n^dim cells on the unit box, with the vertices in the
// lexicographic order, and the equidistant nodes of degree p on every cell.
template <int dim>
FineMesh<dim>
make_mesh(const unsigned int n, const unsigned int p, const FineSpaceType type)
{
  const auto power = [](const unsigned int base) {
    unsigned int result = 1;
    for (unsigned int d = 0; d < dim; ++d)
      result *= base;
    return result;
  };
  // The points of a grid with n_cells cells per direction.
  const auto grid_points = [&](const unsigned int n_cells) {
    std::vector<Point<dim>> points(power(n_cells + 1));
    for (unsigned int i = 0; i < points.size(); ++i)
      for (unsigned int d = 0, r = i; d < dim; ++d, r /= n_cells + 1)
        points[i][d] = double(r % (n_cells + 1)) / n_cells;
    return points;
  };
  // The indices of the points of the cells, if each cell has degree q.
  const auto cell_points = [&](const unsigned int q) {
    Indices indices;
    for (unsigned int cell = 0; cell < power(n); ++cell)
      for (unsigned int i = 0; i < power(q + 1); ++i)
        {
          unsigned int index = 0, stride = 1;
          for (unsigned int d = 0, r = cell, s = i; d < dim;
               ++d, r /= n, s /= q + 1, stride *= n * q + 1)
            index += (r % n * q + s % (q + 1)) * stride;
          indices.push_back(index);
        }
    return indices;
  };

  FineMesh<dim> mesh;
  mesh.vertices      = grid_points(n);
  mesh.cell_vertices = Connectivity(cell_points(1), power(2));

  const auto nodes      = grid_points(n * p);
  const auto cell_nodes = cell_points(p);
  if (type == FineSpaceType::continuous)
    {
      mesh.support_points      = nodes;
      mesh.cell_support_points = Connectivity(cell_nodes, power(p + 1));
    }
  else
    {
      for (const auto i : cell_nodes)
        mesh.support_points.push_back(nodes[i]);
      Indices indices(cell_nodes.size());
      std::iota(indices.begin(), indices.end(), 0);
      mesh.cell_support_points = Connectivity(indices, power(p + 1));
    }
  return mesh;
}



// A polynomial of degree p in every variable.
template <int dim>
double
polynomial(const Point<dim> &x, const unsigned int p)
{
  double product = 1.;
  for (unsigned int d = 0; d < dim; ++d)
    {
      double factor = 0.;
      for (unsigned int k = 0; k <= p; ++k)
        factor = factor * x[d] + (k + d + 1.);
      product *= factor;
    }
  return product;
}



std::vector<double>
vmult(const SparseMatrix &matrix, const std::vector<double> &x)
{
  std::vector<double> y(matrix.m(), 0.);
  const COOMatrix     coo = make_coo_matrix(matrix);
  for (std::size_t k = 0; k < coo.values.size(); ++k)
    y[coo.row_indices[k]] += coo.values[k] * x[coo.col_indices[k]];
  return y;
}



// Check that polynomials are transferred exactly.
template <int dim>
bool
is_exact(const FineMesh<dim> &mesh, const MultilevelTransfers<dim> &transfers)
{
  const unsigned int       p = transfers.degrees[0];
  const LagrangeBasis<dim> basis(p);
  std::vector<double>      values;
  for (const auto &box : transfers.boxes[0])
    for (const auto &node : basis.get_unit_support_points())
      values.push_back(polynomial(box.unit_to_real(node), p));
  for (const auto &prolongation : transfers.prolongations)
    values = vmult(prolongation, values);

  double error = 0.;
  for (std::size_t i = 0; i < values.size(); ++i)
    {
      const double exact = polynomial(mesh.support_points[i], p);
      error = std::max(error, std::abs(values[i] - exact) / std::abs(exact));
    }
  return values.size() == mesh.support_points.size() && error < 1e-12;
}



void
test_components()
{
  const unsigned int            n_components = 3;
  const AgglomerationParameters parameters(3, Degrees{1, 2});

  for (const auto type :
       {FineSpaceType::continuous, FineSpaceType::discontinuous})
    {
      const FineMesh<2> mesh = make_mesh<2>(12, 2, type);

      // A random numbering of the fine degrees of freedom.
      Indices dof_indices(mesh.support_points.size() * n_components);
      std::iota(dof_indices.begin(), dof_indices.end(), 0);
      std::mt19937_64 generator(11);
      for (std::size_t i = dof_indices.size() - 1; i > 0; --i)
        std::swap(dof_indices[i], dof_indices[generator() % (i + 1)]);

      const auto scalar = build_cell_based_transfers<2>(mesh, type, parameters);
      const auto vector = build_cell_based_transfers<2>(
        mesh, type, parameters, n_components, dof_indices);

      for (unsigned int l = 0; l < scalar.prolongations.size(); ++l)
        {
          const SparseMatrix &P = scalar.prolongations[l];
          const SparseMatrix &Q = vector.prolongations[l];

          bool equal =
            Q.m() == P.m() * n_components && Q.n() == P.n() * n_components &&
            Q.n_nonzero_elements() == P.n_nonzero_elements() * n_components;
          for (types::global_dof_index i = 0; i < P.m(); ++i)
            for (const auto j : P.get_sparsity_pattern().row(i))
              for (unsigned int c = 0; c < n_components; ++c)
                {
                  const auto row = (l + 1 == scalar.prolongations.size()) ?
                                     dof_indices[i * n_components + c] :
                                     i * n_components + c;
                  equal =
                    equal && Q.el(row, j * n_components + c) == P.el(i, j);
                }
          r3mglog << "components, transfer " << l << ": " << Q.m() << 'x'
                  << Q.n() << ", as the scalar one " << equal << std::endl;
        }
    }
}



// Split one quadrilateral out of two into two triangles, and add the center of
// the others to their list of vertices, which does not change their boxes.
void
test_mixed_cells()
{
  const FineMesh<2> quads = make_mesh<2>(12, 1, FineSpaceType::continuous);

  FineMesh<2>              mesh = quads;
  std::vector<std::size_t> offsets(1, 0), vertex_offsets(1, 0);
  Indices                  indices, vertex_indices;
  const auto add_cell = [&](const Indices &cell, const bool add_center) {
    indices.insert(indices.end(), cell.begin(), cell.end());
    offsets.push_back(indices.size());
    vertex_indices.insert(vertex_indices.end(), cell.begin(), cell.end());
    if (add_center)
      {
        const Point<2> &a = quads.vertices[cell[0]];
        const Point<2> &b = quads.vertices[cell[3]];
        vertex_indices.push_back(mesh.vertices.size());
        mesh.vertices.emplace_back((a[0] + b[0]) / 2, (a[1] + b[1]) / 2);
      }
    vertex_offsets.push_back(vertex_indices.size());
  };
  for (types::global_cell_index k = 0; k < quads.cell_vertices.n_cells(); ++k)
    {
      const auto v = quads.cell_vertices.cell(k);
      if (k % 2 == 0)
        add_cell({v[0], v[1], v[2], v[3]}, true);
      else
        {
          add_cell({v[0], v[1], v[2]}, false);
          add_cell({v[1], v[3], v[2]}, false);
        }
    }
  mesh.cell_vertices       = Connectivity(vertex_offsets, vertex_indices);
  mesh.cell_support_points = Connectivity(offsets, indices);

  const auto transfers =
    build_cell_based_transfers<2>(mesh,
                                  FineSpaceType::continuous,
                                  AgglomerationParameters(3, 1));
  r3mglog << "mixed cells, " << mesh.cell_vertices.n_cells() << " cells: exact "
          << is_exact(mesh, transfers) << std::endl;
}



// The last cell is curved, and reaches the ordinate 1.5.
void
test_curved_cell()
{
  FineMesh<2> mesh = make_mesh<2>(8, 1, FineSpaceType::continuous);

  std::vector<std::size_t> offsets(1, 0);
  Indices                  indices;
  for (types::global_cell_index k = 0; k < mesh.cell_vertices.n_cells(); ++k)
    {
      for (const auto v : mesh.cell_vertices.cell(k))
        indices.push_back(v);
      if (k + 1 == mesh.cell_vertices.n_cells())
        indices.push_back(mesh.vertices.size());
      offsets.push_back(indices.size());
    }
  mesh.vertices.emplace_back(0.95, 1.5);
  mesh.cell_vertices = Connectivity(offsets, indices);

  const auto transfers =
    build_cell_based_transfers<2>(mesh,
                                  FineSpaceType::continuous,
                                  AgglomerationParameters(2, 1));
  double top = 0.;
  for (const auto &box : transfers.boxes[0])
    top = std::max(top, box.get_boundary_points().second[1]);
  r3mglog << "curved cell: the boxes reach " << top << ", exact "
          << is_exact(mesh, transfers) << std::endl;
}



int
main()
{
  initlog();

  test_components();
  test_mixed_cells();
  test_curved_cell();
}
