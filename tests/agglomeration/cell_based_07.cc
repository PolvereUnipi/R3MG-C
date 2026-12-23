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

// Check internal::set_allow_too_few_points() on a mesh of
// quadrilaterals with displaced vertices, where some agglomerates own fewer
// vertices than the nine coarse functions of degree two. The solver test,
// multigrid_01, checks that multigrid converges on such a problem.
// - Without the option, an exception is thrown.
// - With it, the transfers are built. Linear functions are still transferred
//   exactly to the fine points, and on the agglomerates with too few points the
//   coarse functions can still represent any value: the rank of their matrix
//   is the number of points.
// - The coarsest level must have enough points on its own, both if it is next
//   to the fine one and if it is not, and no coarse function can be zero at all
//   the points of its agglomerate.

#include <r3mgc/agglomeration/cell_based.h>
#include <r3mgc/agglomeration/developer_options.h>

#include <r3mgc/lac/full_matrix.h>

#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

#include "../tests.h"

using namespace r3mgc;

using Indices = std::vector<types::global_dof_index>;



// Bilinear elements on n x n quadrilaterals on the unit square, whose interior
// vertices are displaced by up to 20% of the mesh size.
FineMesh<2>
make_mesh(const unsigned int n)
{
  FineMesh<2>     mesh;
  std::mt19937_64 generator(1);
  for (unsigned int v = 0; v < (n + 1) * (n + 1); ++v)
    {
      Point<2> p(v % (n + 1), v / (n + 1));
      for (unsigned int d = 0; d < 2; ++d)
        {
          if (p[d] > 0. && p[d] < n)
            p[d] += 0.4 * ((generator() >> 11) * 0x1.0p-53 - 0.5);
          p[d] /= n;
        }
      mesh.vertices.push_back(p);
    }
  mesh.support_points = mesh.vertices;

  Indices indices;
  for (unsigned int j = 0; j < n; ++j)
    for (unsigned int i = 0; i < n; ++i)
      for (const unsigned int v : {0u, 1u, n + 1, n + 2})
        indices.push_back(j * (n + 1) + i + v);
  mesh.cell_vertices       = Connectivity(indices, 4);
  mesh.cell_support_points = mesh.cell_vertices;
  return mesh;
}



MultilevelTransfers<2>
build(const FineMesh<2> &mesh,
      const unsigned int n_levels,
      const bool         allow_too_few_points,
      const bool         skip_leaf_level = true)
{
  AgglomerationParameters parameters(n_levels, 2);
  internal::set_allow_too_few_points(parameters, allow_too_few_points);
  parameters.skip_leaf_level = skip_leaf_level;
  return build_cell_based_transfers<2>(mesh,
                                       FineSpaceType::continuous,
                                       parameters);
}



double
linear_function(const Point<2> &p)
{
  return 1. + p[0] - 2. * p[1];
}



int
main()
{
  initlog();

  const FineMesh<2> mesh = make_mesh(18);

  r3mglog.push("default");
  check_throw(build(mesh, 3, false));
  r3mglog.pop();

  r3mglog.push("option");
  const auto transfers = build(mesh, 3, true);
  for (const SparseMatrix &P : transfers.prolongations)
    r3mglog << P.m() << " x " << P.n() << std::endl;

  // The rows of the finest prolongation, for each agglomerate.
  const SparseMatrix  &P = transfers.prolongations.back();
  std::vector<Indices> rows(P.n() / 9);
  for (types::global_dof_index i = 0; i < P.m(); ++i)
    rows[P.get_sparsity_pattern().row(i)[0] / 9].push_back(i);
  unsigned int n_few = 0, n_any_value = 0;
  for (types::global_cell_index k = 0; k < rows.size(); ++k)
    if (rows[k].size() < 9)
      {
        FullMatrix local(rows[k].size(), 9);
        for (unsigned int i = 0; i < rows[k].size(); ++i)
          for (unsigned int j = 0; j < 9; ++j)
            local(i, j) = P.el(rows[k][i], 9 * k + j);
        ++n_few;
        n_any_value += (local.rank(1e-10) == rows[k].size());
      }
  r3mglog << n_few << " of " << rows.size()
          << " agglomerates with too few points, " << n_any_value
          << " represent any value" << std::endl;

  // The nodes of the coarse functions are at 0, 1/2 and 1 in each direction.
  const auto  composite = build_composite_prolongations(transfers);
  const auto &boxes     = transfers.boxes[0];
  double      error     = 0.;
  for (types::global_dof_index i = 0; i < P.m(); ++i)
    {
      double value = -linear_function(mesh.support_points[i]);
      for (const auto j : composite[0].get_sparsity_pattern().row(i))
        value +=
          composite[0].el(i, j) * linear_function(boxes[j / 9].unit_to_real(
                                    Point<2>(j % 9 % 3 / 2., j % 9 / 3 / 2.)));
      error = std::max(error, std::abs(value));
    }
  r3mglog << "linear functions are exact: " << (error < 1e-12) << std::endl;
  r3mglog.pop();

  r3mglog.push("coarsest");
  check_throw(build(mesh, 2, true));
  check_throw(build(make_mesh(6), 3, true, false));
  r3mglog.pop();

  r3mglog.push("zero");
  check_throw(build(make_mesh(26), 3, true));
  r3mglog.pop();
}
