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

// Test build_composite_prolongations() without a reference implementation. The
// coarse spaces are nested, so the entries of the composite matrices must be
// the values of the coarse functions at the fine support points, up to
// round-off. This is checked with cell-based and point-based agglomeration,
// continuous and discontinuous fine spaces, one or more components, and degrees
// that depend on the level.

#include <r3mgc/agglomeration/cell_based.h>
#include <r3mgc/agglomeration/point_based.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <string>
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



// The fine degree of freedom of component c at the support point i is
// c*n_points+i: first all the ones of the first component, then the others.
template <int dim>
void
test(const std::string              &name,
     const std::vector<Point<dim>>  &points,
     const MultilevelTransfers<dim> &transfers)
{
  const auto         composite    = build_composite_prolongations(transfers);
  const unsigned int n_components = transfers.n_components;
  const unsigned int n_levels     = transfers.prolongations.size();

  r3mglog << name << ", " << dim << "d, components " << n_components
          << ", degrees";
  for (const unsigned int degree : transfers.degrees)
    r3mglog << ' ' << degree;
  r3mglog << ", sizes";

  double max_error  = 0.;
  bool   pattern_ok = composite.size() == n_levels;
  for (unsigned int l = 0; l < n_levels; ++l)
    {
      const SparseMatrix      &P = composite[l];
      const LagrangeBasis<dim> basis(transfers.degrees[l]);
      const unsigned int       n = basis.n_dofs_per_cell();
      r3mglog << ' ' << P.m() << 'x' << P.n();
      pattern_ok = pattern_ok && P.m() == points.size() * n_components &&
                   P.n() == transfers.prolongations[l].n();

      for (unsigned int c = 0; c < n_components; ++c)
        for (std::size_t i = 0; i < points.size(); ++i)
          {
            // The row contains all the functions of component c of a single
            // agglomerate, and nothing else.
            const auto row =
              P.get_sparsity_pattern().row(c * points.size() + i);
            pattern_ok = pattern_ok && row.size() == n;
            if (!pattern_ok)
              break;
            const auto k    = row[0] / (n * n_components);
            const auto unit = transfers.boxes[l][k].real_to_unit(points[i]);
            for (unsigned int j = 0; j < n; ++j)
              {
                const auto column = (k * n + j) * n_components + c;
                pattern_ok        = pattern_ok && row[j] == column;
                max_error =
                  std::max(max_error,
                           std::abs(P.el(c * points.size() + i, column) -
                                    basis.shape_value(j, unit)));
              }
          }
    }

  // The finest composite matrix is the consecutive one.
  const SparseMatrix &last      = transfers.prolongations.back();
  bool                same_last = true;
  for (std::size_t i = 0; i < last.get_values().size(); ++i)
    same_last =
      same_last && last.get_values()[i] == composite.back().get_values()[i];

  r3mglog << ": pattern " << pattern_ok << ", values " << (max_error < 1e-13)
          << ", last " << same_last << std::endl;
}



Indices
by_component(const std::size_t n_points, const unsigned int n_components)
{
  Indices dof_indices;
  for (std::size_t i = 0; i < n_points; ++i)
    for (unsigned int c = 0; c < n_components; ++c)
      dof_indices.push_back(c * n_points + i);
  return dof_indices;
}



template <unsigned int rtree_m, int dim>
void
test_cells(const unsigned int             n,
           const unsigned int             p,
           const unsigned int             n_components,
           const AgglomerationParameters &parameters)
{
  for (const auto type :
       {FineSpaceType::continuous, FineSpaceType::discontinuous})
    {
      const FineMesh<dim> mesh = make_mesh<dim>(n, p, type);
      test<dim>(type == FineSpaceType::continuous ? "continuous" :
                                                    "discontinuous",
                mesh.support_points,
                build_cell_based_transfers<rtree_m>(
                  mesh,
                  type,
                  parameters,
                  n_components,
                  by_component(mesh.support_points.size(), n_components)));
    }
}



int
main()
{
  initlog();

  test_cells<4, 2>(24, 3, 1, AgglomerationParameters(3, Degrees{2, 3}));
  test_cells<4, 2>(24, 2, 2, AgglomerationParameters(3, Degrees{0, 2}));
  test_cells<4, 3>(9, 1, 3, AgglomerationParameters(3, 1));

  const auto points =
    make_mesh<2>(64, 1, FineSpaceType::continuous).support_points;
  test<2>(
    "points",
    points,
    build_point_based_transfers<4>(points,
                                   AgglomerationParameters(4, Degrees{1, 1, 2}),
                                   3,
                                   by_component(points.size(), 3)));

  // With two levels there is only one matrix.
  test<2>("points",
          points,
          build_point_based_transfers<4>(points,
                                         AgglomerationParameters(2, 2)));
}
