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

// Check build_cell_based_transfers() for a continuous fine space: seven cases
// (uniform and displaced grids of quadrilaterals with Q^1, Q^2 and Q^3 spaces,
// a grid of triangles with a P^1 space, and hexahedra; coarse degrees 0..2,
// one or two coarse levels, with and without the leaf level). Print the boxes
// of all the coarse levels and all the prolongation matrices, with all the
// entries of their sparsity patterns (zeros included). The same degree is used
// on all the coarse levels.
//
// The expected output was generated with polyDEAL, branch
// continuous_agglo_implementation (commit b780c6d7b5), with
// ContinuousAggloUtils::CellsAgglo::
// agglomerate_and_compute_injection_matrices() on deal.II 9.9.0-pre (revision
// 20f665c7ab) and Boost 1.79, by a program which shares the generation of the
// meshes and the logging with this test. The rows of the finest prolongation
// are written in the DoF numbering of this test, matched with the one of
// deal.II through the support points. The boxes are the cells of the
// triangulations returned by that function.

#include <r3mgc/agglomeration/cell_based.h>

#include <r3mgc/base/bounding_box.h>
#include <r3mgc/base/point.h>
#include <r3mgc/base/types.h>

#include <r3mgc/lac/sparse_matrix.h>

#include <r3mgc/mesh/fine_mesh.h>

#include <array>
#include <cmath>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "../tests.h"

using namespace r3mgc;



// A mesh of the unit square or cube, together with the support points of a
// fine Lagrange space on it. It is generated without deal.II, by code shared
// with the program that produced the expected output.
template <int dim>
struct GridMesh
{
  std::vector<Point<dim>>              vertices;
  std::vector<types::global_dof_index> cell_vertices;
  std::vector<Point<dim>>              support_points;
  std::vector<types::global_dof_index> cell_support_points;
  unsigned int                         n_vertices_per_cell = 0;
  unsigned int                         n_dofs_per_cell     = 0;
  unsigned int                         fine_degree         = 0;
  bool                                 continuous          = true;
  bool                                 triangles           = false;
};



// A transfer matrix, reduced to what is written to the log: its size and, for
// every row, the columns of the sparsity pattern (in increasing order) with
// their values.
struct LoggedMatrix
{
  unsigned long long                                              m = 0;
  unsigned long long                                              n = 0;
  std::vector<std::vector<std::pair<unsigned long long, double>>> rows;
};



// Return a uniformly distributed number in [0,1), using only the raw output of
// std::mt19937_64, which is the same for all the standard libraries.
double
random_value(std::mt19937_64 &generator)
{
  return (generator() >> 11) * 0x1.0p-53;
}



// Return a grid of n[0] x n[1] (x n[2]) quadrilaterals or hexahedra on the
// unit box, cells and vertices numbered with x running fastest. If
// displacement is positive, every coordinate of every interior vertex is moved
// by up to that fraction of the mesh size.
template <int dim>
GridMesh<dim>
make_grid(const std::array<unsigned int, dim> &n,
          const double                         displacement,
          const unsigned int                   seed)
{
  GridMesh<dim> mesh;
  mesh.n_vertices_per_cell = 1u << dim;

  unsigned int n_vertices = 1;
  unsigned int n_cells    = 1;
  for (unsigned int d = 0; d < dim; ++d)
    {
      n_vertices *= n[d] + 1;
      n_cells *= n[d];
    }

  std::mt19937_64 generator(seed);
  for (unsigned int v = 0; v < n_vertices; ++v)
    {
      Point<dim>   p;
      unsigned int index    = v;
      bool         interior = true;
      for (unsigned int d = 0; d < dim; ++d)
        {
          const unsigned int i = index % (n[d] + 1);
          index /= n[d] + 1;
          p[d]     = static_cast<double>(i) / n[d];
          interior = interior && i > 0 && i < n[d];
        }
      if (interior && displacement > 0.)
        for (unsigned int d = 0; d < dim; ++d)
          p[d] +=
            (2. * random_value(generator) - 1.) * displacement * (1. / n[d]);
      mesh.vertices.push_back(p);
    }

  for (unsigned int c = 0; c < n_cells; ++c)
    for (unsigned int v = 0; v < (1u << dim); ++v)
      {
        unsigned int index = c, vertex = 0, stride = 1;
        for (unsigned int d = 0; d < dim; ++d)
          {
            vertex += (index % n[d] + ((v >> d) & 1)) * stride;
            index /= n[d];
            stride *= n[d] + 1;
          }
        mesh.cell_vertices.push_back(vertex);
      }
  return mesh;
}



// Add to a grid the support points of a continuous or discontinuous Q^p space,
// p = 1, 2, 3. The support points are the images of the Gauss-Lobatto nodes
// under the multilinear map of each cell. In the continuous case the DoFs are
// the nodes of the global grid, numbered with x running fastest; in the
// discontinuous one they are numbered cell by cell, and lexicographically
// inside each cell.
template <int dim>
void
add_fine_space(GridMesh<dim>                       &mesh,
               const std::array<unsigned int, dim> &n,
               const unsigned int                   p,
               const bool                           continuous)
{
  std::vector<double> nodes;
  if (p == 1)
    nodes = {0., 1.};
  else if (p == 2)
    nodes = {0., 0.5, 1.};
  else
    nodes = {0., 0.5 - std::sqrt(5.) / 10., 0.5 + std::sqrt(5.) / 10., 1.};

  unsigned int n_local = 1, n_cells = 1, n_global = 1;
  for (unsigned int d = 0; d < dim; ++d)
    {
      n_local *= p + 1;
      n_cells *= n[d];
      n_global *= p * n[d] + 1;
    }
  mesh.n_dofs_per_cell = n_local;
  mesh.fine_degree     = p;
  mesh.continuous      = continuous;
  mesh.support_points.resize(continuous ? n_global : n_cells * n_local);
  std::vector<bool> is_set(mesh.support_points.size(), false);

  for (unsigned int c = 0; c < n_cells; ++c)
    for (unsigned int i = 0; i < n_local; ++i)
      {
        unsigned int            cell = c, local = i, global = 0, stride = 1;
        std::array<double, dim> reference;
        for (unsigned int d = 0; d < dim; ++d)
          {
            const unsigned int a = local % (p + 1);
            local /= p + 1;
            reference[d] = nodes[a];
            global += (p * (cell % n[d]) + a) * stride;
            cell /= n[d];
            stride *= p * n[d] + 1;
          }
        const unsigned int dof = continuous ? global : c * n_local + i;
        mesh.cell_support_points.push_back(dof);
        if (is_set[dof])
          continue;
        is_set[dof] = true;

        Point<dim> point;
        for (unsigned int v = 0; v < (1u << dim); ++v)
          {
            double weight = 1.;
            for (unsigned int d = 0; d < dim; ++d)
              weight *= ((v >> d) & 1) ? reference[d] : 1. - reference[d];
            const auto &vertex =
              mesh.vertices[mesh.cell_vertices[c * (1u << dim) + v]];
            for (unsigned int d = 0; d < dim; ++d)
              point[d] += weight * vertex[d];
          }
        mesh.support_points[dof] = point;
      }
}



// Return a grid with the support points of a fine Q^p space.
template <int dim>
GridMesh<dim>
quad_mesh(const std::array<unsigned int, dim> &n,
          const unsigned int                   p,
          const bool                           continuous,
          const double                         displacement = 0.,
          const unsigned int                   seed         = 0)
{
  GridMesh<dim> mesh = make_grid<dim>(n, displacement, seed);
  add_fine_space<dim>(mesh, n, p, continuous);
  return mesh;
}



// Log the boxes of all the coarse levels (coarsest first), and then all the
// prolongation matrices.
template <int dim>
void
log_transfers(const std::vector<std::vector<BoundingBox<dim>>> &boxes,
              const std::vector<LoggedMatrix>                  &prolongations)
{
  for (unsigned int level = 0; level < boxes.size(); ++level)
    {
      r3mglog << "coarse level " << level << ": " << boxes[level].size()
              << " boxes" << std::endl;
      for (unsigned int k = 0; k < boxes[level].size(); ++k)
        r3mglog << "  box " << k << ": " << boxes[level][k] << std::endl;
    }

  for (unsigned int l = 0; l < prolongations.size(); ++l)
    {
      const LoggedMatrix &matrix    = prolongations[l];
      std::size_t         n_entries = 0;
      for (const auto &row : matrix.rows)
        n_entries += row.size();

      r3mglog << "prolongation " << l << ": " << matrix.m << " x " << matrix.n
              << ", " << n_entries << " entries" << std::endl;
      for (std::size_t i = 0; i < matrix.rows.size(); ++i)
        {
          r3mglog << "  row " << i << ":";
          for (const auto &[column, value] : matrix.rows[i])
            r3mglog << ' ' << column << ':' << value;
          r3mglog << std::endl;
        }
    }
}



// Build the transfers of the given mesh with R*-tree parameters m and 2m, the
// same degree on all the coarse levels, and log them.
template <unsigned int rtree_m, int dim>
void
run_case(const std::string   &name,
         const GridMesh<dim> &mesh,
         const unsigned int   n_levels,
         const unsigned int   degree,
         const bool           skip_leaf_level);



// Return the grid of nx x ny quadrilaterals with every one split into two
// triangles, with a continuous P^1 space: DoF i is vertex i.
GridMesh<2>
triangle_mesh(const unsigned int nx,
              const unsigned int ny,
              const double       displacement,
              const unsigned int seed)
{
  const GridMesh<2> quads = make_grid<2>({{nx, ny}}, displacement, seed);

  GridMesh<2> mesh;
  mesh.vertices            = quads.vertices;
  mesh.support_points      = quads.vertices;
  mesh.n_vertices_per_cell = 3;
  mesh.n_dofs_per_cell     = 3;
  mesh.fine_degree         = 1;
  mesh.triangles           = true;
  for (unsigned int c = 0; c < nx * ny; ++c)
    for (const unsigned int v : {0, 1, 2, 1, 3, 2})
      mesh.cell_vertices.push_back(quads.cell_vertices[4 * c + v]);
  mesh.cell_support_points = mesh.cell_vertices;
  return mesh;
}



void
run_all_cases()
{
  run_case<2>("case 1", quad_mesh<2>({{9, 9}}, 1, true), 3, 1, true);
  run_case<2>("case 2", quad_mesh<2>({{10, 9}}, 1, true, 0.2, 2), 3, 1, true);
  run_case<2>("case 3", quad_mesh<2>({{10, 9}}, 1, true, 0.2, 3), 3, 0, true);
  run_case<2>("case 4", quad_mesh<2>({{9, 9}}, 3, true, 0.2, 4), 3, 2, true);
  run_case<2>("case 5", quad_mesh<2>({{6, 6}}, 2, true, 0.2, 5), 3, 1, false);
  run_case<2>("case 6", triangle_mesh(8, 8, 0.2, 6), 3, 1, true);
  run_case<2>("case 7", quad_mesh<3>({{5, 5, 5}}, 1, true, 0.2, 7), 2, 1, true);
}



template <unsigned int rtree_m, int dim>
void
run_case(const std::string   &name,
         const GridMesh<dim> &grid,
         const unsigned int   n_levels,
         const unsigned int   degree,
         const bool           skip_leaf_level)
{
  FineMesh<dim> mesh;
  mesh.vertices = grid.vertices;
  mesh.cell_vertices =
    Connectivity(grid.cell_vertices, grid.n_vertices_per_cell);
  mesh.support_points = grid.support_points;
  mesh.cell_support_points =
    Connectivity(grid.cell_support_points, grid.n_dofs_per_cell);

  AgglomerationParameters parameters(n_levels, degree);
  parameters.skip_leaf_level = skip_leaf_level;

  const MultilevelTransfers<dim> transfers =
    build_cell_based_transfers<rtree_m>(mesh,
                                        grid.continuous ?
                                          FineSpaceType::continuous :
                                          FineSpaceType::discontinuous,
                                        parameters);

  std::vector<LoggedMatrix> prolongations;
  for (const SparseMatrix &matrix : transfers.prolongations)
    {
      LoggedMatrix logged;
      logged.m = matrix.m();
      logged.n = matrix.n();
      logged.rows.resize(matrix.m());
      for (types::global_dof_index i = 0; i < matrix.m(); ++i)
        for (const auto j : matrix.get_sparsity_pattern().row(i))
          logged.rows[i].emplace_back(j, matrix.el(i, j));
      prolongations.push_back(std::move(logged));
    }

  r3mglog.push(name);
  log_transfers<dim>(transfers.boxes, prolongations);
  r3mglog.pop();
}



int
main()
{
  initlog();
  r3mglog.precision(10);

  run_all_cases();
}
