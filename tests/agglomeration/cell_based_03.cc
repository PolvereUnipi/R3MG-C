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

// Test the properties of the transfers with cell-based agglomeration that do
// not need a reference implementation, for continuous and discontinuous fine
// spaces:
// - a polynomial of degree p in every variable, where p is the degree of the
//   coarsest space, is transferred exactly through all the levels to the fine
//   support points, also with different degrees on different levels;
// - in discontinuous spaces, all the support points of a cell belong to the
//   same agglomerate. In continuous ones this is not possible.

#include <r3mgc/agglomeration/cell_based.h>

#include <r3mgc/lac/coo_matrix.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <set>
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



// The agglomerate of the finest coarse space that owns each support point.
template <int dim>
Indices
owners(const MultilevelTransfers<dim> &transfers)
{
  const auto        &pattern = transfers.prolongations.back();
  const unsigned int n =
    LagrangeBasis<dim>(transfers.degrees.back()).n_dofs_per_cell();
  Indices result;
  for (types::global_dof_index i = 0; i < pattern.m(); ++i)
    result.push_back(pattern.get_sparsity_pattern().row(i)[0] / n);
  return result;
}



template <unsigned int rtree_m, int dim>
void
test_mesh(const unsigned int             n,
          const unsigned int             p,
          const AgglomerationParameters &parameters)
{
  for (const auto type :
       {FineSpaceType::continuous, FineSpaceType::discontinuous})
    {
      const FineMesh<dim> mesh = make_mesh<dim>(n, p, type);
      const auto          transfers =
        build_cell_based_transfers<rtree_m>(mesh, type, parameters);

      r3mglog << dim << "d, fine degree " << p << ", "
              << (type == FineSpaceType::continuous ? "continuous" :
                                                      "discontinuous")
              << ", degrees";
      for (const unsigned int degree : transfers.degrees)
        r3mglog << ' ' << degree;
      r3mglog << ", sizes";
      for (const auto &prolongation : transfers.prolongations)
        r3mglog << ' ' << prolongation.m() << 'x' << prolongation.n();
      r3mglog << ": exact " << is_exact(mesh, transfers);

      // The points of a cell that belong to more than one agglomerate are only
      // allowed in the continuous case.
      const Indices owner         = owners(transfers);
      unsigned int  n_cells_split = 0;
      for (types::global_cell_index cell = 0;
           cell < mesh.cell_support_points.n_cells();
           ++cell)
        {
          std::set<types::global_cell_index> agglomerates;
          for (const auto i : mesh.cell_support_points.cell(cell))
            agglomerates.insert(owner[i]);
          n_cells_split += (agglomerates.size() > 1);
        }
      r3mglog << ", cells split " << (n_cells_split > 0) << std::endl;
    }
}



int
main()
{
  initlog();

  test_mesh<2, 1>(300, 2, AgglomerationParameters(4, 1));
  test_mesh<2, 1>(100, 3, AgglomerationParameters(3, Degrees{1, 2}));
  test_mesh<2, 2>(12, 1, AgglomerationParameters(3, 0));
  test_mesh<2, 2>(12, 1, AgglomerationParameters(3, 1));
  test_mesh<2, 2>(12, 2, AgglomerationParameters(3, Degrees{1, 2}));
  test_mesh<4, 2>(24, 3, AgglomerationParameters(3, Degrees{2, 3}));
  test_mesh<4, 3>(9, 1, AgglomerationParameters(3, 1));
  test_mesh<4, 3>(9, 2, AgglomerationParameters(3, Degrees{1, 2}));
}
