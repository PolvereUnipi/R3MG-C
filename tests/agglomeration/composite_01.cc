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

// Check build_composite_prolongations(), and the transfers of a vector-valued
// space, against a reference:
// - "scalar": the composite matrices of a scalar space with three coarse levels
//   of degree one;
// - "vector": the consecutive and the composite matrices of a space with two
//   components, with coarse degrees 1 and 2.
//
// In the expected output, the agglomerates, the owners of the fine support
// points, and the consecutive matrices of the scalar space come from polyDEAL,
// branch continuous_agglo_implementation (commit b780c6d7b5). The matrices of
// the vector-valued space, which polyDEAL does not support, are the values of
// the shape functions of deal.II's FESystem(FE_DGQ), and the composite matrices
// are computed with deal.II's SparseMatrix::mmult() (deal.II 9.9.0-pre,
// revision 20f665c7ab). The program shares the generation of the meshes and the
// logging with this test. The rows and the columns are written in the numbering
// of R3MG-C: deal.II numbers the coarse degrees of freedom of a cell one
// component after the other, and here they are interleaved.

#include <r3mgc/agglomeration/cell_based.h>

#include <r3mgc/lac/sparse_matrix.h>

#include <algorithm>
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



template <unsigned int rtree_m, int dim>
void
run_scalar(const std::string   &name,
           const GridMesh<dim> &grid,
           const unsigned int   n_levels,
           const unsigned int   degree);



template <unsigned int rtree_m, int dim>
void
run_vector(const std::string               &name,
           const GridMesh<dim>             &grid,
           const unsigned int               n_components,
           const std::vector<unsigned int> &degrees);



// The degree of freedom of component c at the support point i is c*n_points+i,
// i.e., the components of the fine space are numbered one after the other.
void
run_all_cases()
{
  run_scalar<2>("scalar", quad_mesh<2>({{10, 9}}, 2, true, 0.2, 5), 4, 1);
  run_vector<2>("vector", quad_mesh<2>({{9, 9}}, 2, true, 0.2, 4), 2, {1, 2});
}



template <int dim>
FineMesh<dim>
to_fine_mesh(const GridMesh<dim> &grid)
{
  FineMesh<dim> mesh;
  mesh.vertices = grid.vertices;
  mesh.cell_vertices =
    Connectivity(grid.cell_vertices, grid.n_vertices_per_cell);
  mesh.support_points = grid.support_points;
  mesh.cell_support_points =
    Connectivity(grid.cell_support_points, grid.n_dofs_per_cell);
  return mesh;
}



std::vector<LoggedMatrix>
to_logged(const std::vector<SparseMatrix> &matrices)
{
  std::vector<LoggedMatrix> result;
  for (const SparseMatrix &matrix : matrices)
    {
      LoggedMatrix logged;
      logged.m = matrix.m();
      logged.n = matrix.n();
      logged.rows.resize(matrix.m());
      for (types::global_dof_index i = 0; i < matrix.m(); ++i)
        for (const auto j : matrix.get_sparsity_pattern().row(i))
          logged.rows[i].emplace_back(j, matrix.el(i, j));
      result.push_back(logged);
    }
  return result;
}



template <unsigned int rtree_m, int dim>
void
run_scalar(const std::string   &name,
           const GridMesh<dim> &grid,
           const unsigned int   n_levels,
           const unsigned int   degree)
{
  AgglomerationParameters parameters(n_levels, degree, rtree_m);
  parameters.skip_leaf_level = false;
  const auto transfers       = build_cell_based_transfers(to_fine_mesh(grid),
                                                    FineSpaceType::continuous,
                                                    parameters);

  r3mglog.push(name);
  r3mglog.push("composite");
  log_transfers<dim>(transfers.boxes,
                     to_logged(build_composite_prolongations(transfers)));
  r3mglog.pop();
  r3mglog.pop();
}



template <unsigned int rtree_m, int dim>
void
run_vector(const std::string               &name,
           const GridMesh<dim>             &grid,
           const unsigned int               n_components,
           const std::vector<unsigned int> &degrees)
{
  const std::size_t                    n_points = grid.support_points.size();
  std::vector<types::global_dof_index> dof_indices;
  for (std::size_t i = 0; i < n_points; ++i)
    for (unsigned int c = 0; c < n_components; ++c)
      dof_indices.push_back(c * n_points + i);

  const auto transfers = build_cell_based_transfers(
    to_fine_mesh(grid),
    FineSpaceType::continuous,
    AgglomerationParameters(degrees.size() + 1, degrees, rtree_m),
    n_components,
    dof_indices);

  r3mglog.push(name);
  r3mglog.push("consecutive");
  log_transfers<dim>(transfers.boxes, to_logged(transfers.prolongations));
  r3mglog.pop();

  // The last composite matrix is the last consecutive one.
  std::vector<SparseMatrix> composite =
    build_composite_prolongations(transfers);
  composite.pop_back();
  r3mglog.push("composite");
  log_transfers<dim>({}, to_logged(composite));
  r3mglog.pop();
  r3mglog.pop();
}



int
main()
{
  initlog();
  r3mglog.precision(10);
  run_all_cases();
}
