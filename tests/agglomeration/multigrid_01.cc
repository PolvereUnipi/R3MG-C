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

// Use the transfers for their purpose: solve linear systems with the conjugate
// gradient method, preconditioned by one V-cycle of the multigrid method whose
// level matrices are P^T A P.
//
// The matrices are discretizations of the Poisson problem with Q^1 elements on
// meshes with displaced vertices, in two and three dimensions. The degrees of
// freedom on the boundary have a diagonal row. The smoother is Gauss-Seidel,
// which has no parameters: forward before the coarse correction and backward
// after it, so that the preconditioner is symmetric. The coarsest matrix is
// factorized with the Cholesky method, which only works if the matrix is
// positive definite, and in particular not singular.
//
// The right hand side is computed from a known solution. For every problem, log
// the number of iterations without preconditioner and with multigrid, and
// whether the solution is correct. The residuals are not close to the tolerance
// when the iterations stop, so round-off does not change their number.

#include <r3mgc/agglomeration/cell_based.h>
#include <r3mgc/agglomeration/developer_options.h>
#include <r3mgc/agglomeration/point_based.h>

#include <r3mgc/lac/full_matrix.h>
#include <r3mgc/lac/sparse_matrix.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "../tests.h"

using namespace r3mgc;

using Vector  = std::vector<double>;
using Indices = std::vector<types::global_dof_index>;



/* ----------------------------- Linear algebra ---------------------------- */

double
dot(const Vector &x, const Vector &y)
{
  double sum = 0.;
  for (std::size_t i = 0; i < x.size(); ++i)
    sum += x[i] * y[i];
  return sum;
}



// Call f(j, a_ij) for all the entries of row i.
template <typename Function>
void
for_each_entry(const SparseMatrix           &A,
               const types::global_dof_index i,
               const Function               &f)
{
  const auto        columns = A.get_sparsity_pattern().row(i);
  const std::size_t start   = A.get_sparsity_pattern().row_start(i);
  for (std::size_t k = 0; k < columns.size(); ++k)
    f(columns[k], A.get_values()[start + k]);
}



Vector
vmult(const SparseMatrix &A, const Vector &x)
{
  Vector y(A.m(), 0.);
  for (types::global_dof_index i = 0; i < A.m(); ++i)
    for_each_entry(A, i, [&](const auto j, const double a) {
      y[i] += a * x[j];
    });
  return y;
}



SparseMatrix
transpose(const SparseMatrix &A)
{
  DynamicSparsityPattern pattern(A.n(), A.m());
  for (types::global_dof_index i = 0; i < A.m(); ++i)
    for_each_entry(A, i, [&](const auto j, const double) {
      pattern.add(j, i);
    });
  SparseMatrix B{SparsityPattern(pattern)};
  for (types::global_dof_index i = 0; i < A.m(); ++i)
    for_each_entry(A, i, [&](const auto j, const double a) { B.add(j, i, a); });
  return B;
}



// The Cholesky factorization of a small matrix.
class Cholesky
{
public:
  Cholesky(const SparseMatrix &A)
    : n(A.m())
    , L(n * n, 0.)
  {
    for (std::size_t i = 0; i < n; ++i)
      for_each_entry(A, i, [&](const auto j, const double a) {
        L[i * n + j] = a;
      });
    for (std::size_t j = 0; j < n; ++j)
      {
        const double diagonal = L[j * n + j];
        for (std::size_t k = 0; k < j; ++k)
          L[j * n + j] -= L[j * n + k] * L[j * n + k];
        check_pivot(L[j * n + j], diagonal);
        L[j * n + j] = std::sqrt(L[j * n + j]);
        for (std::size_t i = j + 1; i < n; ++i)
          {
            for (std::size_t k = 0; k < j; ++k)
              L[i * n + j] -= L[i * n + k] * L[j * n + k];
            L[i * n + j] /= L[j * n + j];
          }
      }
  }

  Vector
  solve(Vector x) const
  {
    for (std::size_t i = 0; i < n; ++i)
      {
        for (std::size_t k = 0; k < i; ++k)
          x[i] -= L[i * n + k] * x[k];
        x[i] /= L[i * n + i];
      }
    for (std::size_t i = n; i-- > 0;)
      {
        for (std::size_t k = i + 1; k < n; ++k)
          x[i] -= L[k * n + i] * x[k];
        x[i] /= L[i * n + i];
      }
    return x;
  }

private:
  static void
  check_pivot(const double pivot, const double diagonal)
  {
    R3MGC_AssertThrow(pivot > 1e-10 * diagonal,
                      ExcMessage("The coarsest matrix is singular."));
  }

  std::size_t n;
  Vector      L;
};



// One V-cycle, used as preconditioner.
class VCycle
{
public:
  VCycle(const SparseMatrix &A, const std::vector<SparseMatrix> &prolongations)
    : P(prolongations)
    , matrices(P.size() + 1)
  {
    matrices.back() = A;
    for (std::size_t l = P.size(); l-- > 0;)
      {
        R.insert(R.begin(), transpose(P[l]));
        SparseMatrix AP;
        matrices[l + 1].mmult(AP, P[l]);
        R.front().mmult(matrices[l], AP);
      }
    coarse_solver = std::make_unique<Cholesky>(matrices[0]);
  }

  Vector
  operator()(const Vector &b) const
  {
    return cycle(P.size(), b);
  }

private:
  Vector
  cycle(const std::size_t level, const Vector &b) const
  {
    if (level == 0)
      return coarse_solver->solve(b);

    const SparseMatrix &A = matrices[level];
    Vector              x(b.size(), 0.);
    for (std::size_t i = 0; i < x.size(); ++i)
      relax(A, b, x, i);

    Vector residual = vmult(A, x);
    for (std::size_t i = 0; i < x.size(); ++i)
      residual[i] = b[i] - residual[i];
    const Vector correction =
      vmult(P[level - 1], cycle(level - 1, vmult(R[level - 1], residual)));
    for (std::size_t i = 0; i < x.size(); ++i)
      x[i] += correction[i];

    for (std::size_t i = x.size(); i-- > 0;)
      relax(A, b, x, i);
    return x;
  }

  static void
  relax(const SparseMatrix &A, const Vector &b, Vector &x, const std::size_t i)
  {
    double sum = b[i], diagonal = 0.;
    for_each_entry(A, i, [&](const auto j, const double a) {
      if (j == i)
        diagonal = a;
      else
        sum -= a * x[j];
    });
    x[i] = sum / diagonal;
  }

  const std::vector<SparseMatrix> &P;
  std::vector<SparseMatrix>        R;
  std::vector<SparseMatrix>        matrices;
  std::unique_ptr<Cholesky>        coarse_solver;
};



// Solve Ax = b with the preconditioned conjugate gradient method, starting from
// zero. Return the number of iterations needed to reduce the residual by 1e-8.
template <typename Preconditioner>
unsigned int
solve_cg(const SparseMatrix   &A,
         const Vector         &b,
         const Preconditioner &preconditioner,
         Vector               &x)
{
  x.assign(b.size(), 0.);
  Vector       r         = b;
  Vector       z         = preconditioner(r);
  Vector       p         = z;
  double       rz        = dot(r, z);
  const double tolerance = 1e-8 * std::sqrt(dot(b, b));
  for (unsigned int iteration = 1; iteration <= 1000; ++iteration)
    {
      const Vector Ap    = vmult(A, p);
      const double alpha = rz / dot(p, Ap);
      for (std::size_t i = 0; i < x.size(); ++i)
        {
          x[i] += alpha * p[i];
          r[i] -= alpha * Ap[i];
        }
      const double norm = std::sqrt(dot(r, r));
      R3MGC_AssertThrow(std::abs(norm / tolerance - 1.) > 1e-3,
                        ExcMessage("The number of iterations depends on "
                                   "round-off: change the problem."));
      if (norm < tolerance)
        return iteration;
      z                   = preconditioner(r);
      const double rz_new = dot(r, z);
      for (std::size_t i = 0; i < x.size(); ++i)
        p[i] = z[i] + rz_new / rz * p[i];
      rz = rz_new;
    }
  return 1000;
}



/* ------------------------------ Discretization ---------------------------- */

// A mesh of n^dim cells on the unit box, whose interior vertices are displaced
// by up to 20% of the mesh size, with the support points of Q^1 elements. In
// the discontinuous case, every cell has its own copy of its vertices.
template <int dim>
FineMesh<dim>
make_mesh(const unsigned int n, const FineSpaceType type)
{
  unsigned int n_vertices = 1, n_cells = 1;
  for (unsigned int d = 0; d < dim; ++d)
    {
      n_vertices *= n + 1;
      n_cells *= n;
    }

  FineMesh<dim>   mesh;
  std::mt19937_64 generator(1);
  for (unsigned int v = 0; v < n_vertices; ++v)
    {
      Point<dim> p;
      for (unsigned int d = 0, r = v; d < dim; ++d, r /= n + 1)
        {
          p[d] = r % (n + 1);
          if (p[d] > 0. && p[d] < n)
            p[d] += 0.4 * ((generator() >> 11) * 0x1.0p-53 - 0.5);
          p[d] /= n;
        }
      mesh.vertices.push_back(p);
    }

  Indices indices;
  for (unsigned int cell = 0; cell < n_cells; ++cell)
    for (unsigned int v = 0; v < (1u << dim); ++v)
      {
        unsigned int index = 0, stride = 1;
        for (unsigned int d = 0, r = cell; d < dim;
             ++d, r /= n, stride *= n + 1)
          index += (r % n + ((v >> d) & 1)) * stride;
        indices.push_back(index);
      }
  mesh.cell_vertices = Connectivity(indices, 1u << dim);

  if (type == FineSpaceType::continuous)
    {
      mesh.support_points      = mesh.vertices;
      mesh.cell_support_points = mesh.cell_vertices;
    }
  else
    {
      for (auto &index : indices)
        {
          mesh.support_points.push_back(mesh.vertices[index]);
          index = mesh.support_points.size() - 1;
        }
      mesh.cell_support_points = Connectivity(indices, 1u << dim);
    }
  return mesh;
}



// The stiffness matrix of the Q^1 element on a cell, integrated with the Gauss
// formula with two points per direction.
template <int dim>
FullMatrix
cell_matrix(const std::vector<Point<dim>> &vertices)
{
  constexpr unsigned int n = 1u << dim;
  FullMatrix             matrix(n, n);
  for (unsigned int q = 0; q < n; ++q)
    {
      // The gradients of the shape functions on the unit cell, and the Jacobian
      // of the map, next to the identity matrix.
      std::array<std::array<double, dim>, n>       gradients;
      std::array<std::array<double, 2 * dim>, dim> J{};
      for (unsigned int i = 0; i < n; ++i)
        for (unsigned int d = 0; d < dim; ++d)
          {
            gradients[i][d] = ((i >> d) & 1) ? 1. : -1.;
            for (unsigned int e = 0; e < dim; ++e)
              if (e != d)
                gradients[i][d] *=
                  0.5 * (1. + (((i >> e) & 1) == ((q >> e) & 1) ? 1. : -1.) /
                                std::sqrt(3.));
            for (unsigned int e = 0; e < dim; ++e)
              J[e][d] += vertices[i][e] * gradients[i][d];
          }
      // Compute the inverse and the determinant by elimination. The diagonal
      // dominates, since the cells are almost squares.
      double determinant = 1.;
      for (unsigned int d = 0; d < dim; ++d)
        J[d][dim + d] = 1.;
      for (unsigned int d = 0; d < dim; ++d)
        {
          const double pivot = J[d][d];
          determinant *= pivot;
          for (double &entry : J[d])
            entry /= pivot;
          for (unsigned int e = 0; e < dim; ++e)
            if (e != d)
              {
                const double factor = J[e][d];
                for (unsigned int k = 0; k < 2 * dim; ++k)
                  J[e][k] -= factor * J[d][k];
              }
        }
      std::array<std::array<double, dim>, n> real_gradients{};
      for (unsigned int i = 0; i < n; ++i)
        for (unsigned int d = 0; d < dim; ++d)
          for (unsigned int e = 0; e < dim; ++e)
            real_gradients[i][d] += J[e][dim + d] * gradients[i][e];
      for (unsigned int i = 0; i < n; ++i)
        for (unsigned int j = 0; j < n; ++j)
          for (unsigned int d = 0; d < dim; ++d)
            matrix(i, j) +=
              real_gradients[i][d] * real_gradients[j][d] * determinant / n;
    }
  return matrix;
}



// Assemble the matrix of the Poisson problem. With several components, they are
// coupled by a matrix with 2 on the diagonal and 1 elsewhere, and the degree of
// freedom of component c at the point i is i*n_components+c.
//
// In the discontinuous case, the jumps between the values of different cells at
// the same vertex are penalized. This is not a method that one would use to
// solve the Poisson problem, but it is the simplest one that couples the cells
// and gives a positive definite matrix.
template <int dim>
SparseMatrix
assemble(const FineMesh<dim> &mesh, const unsigned int n_components)
{
  const std::size_t       n_points = mesh.support_points.size();
  std::vector<Indices>    blocks;
  std::vector<FullMatrix> matrices;

  std::vector<Indices> points_at_vertex(mesh.vertices.size());
  for (types::global_cell_index k = 0; k < mesh.cell_vertices.n_cells(); ++k)
    {
      const auto              cell_vertices = mesh.cell_vertices.cell(k);
      const auto              cell_points   = mesh.cell_support_points.cell(k);
      std::vector<Point<dim>> vertices;
      for (std::size_t i = 0; i < cell_vertices.size(); ++i)
        {
          vertices.push_back(mesh.vertices[cell_vertices[i]]);
          Indices &points = points_at_vertex[cell_vertices[i]];
          if (std::find(points.begin(), points.end(), cell_points[i]) ==
              points.end())
            points.push_back(cell_points[i]);
        }
      blocks.emplace_back(cell_points.begin(), cell_points.end());
      matrices.push_back(cell_matrix(vertices));
    }

  // The entries scale as h^(dim-2), like the ones of the stiffness matrix.
  const double penalty = matrices[0](0, 0);
  for (const Indices &points : points_at_vertex)
    if (points.size() > 1)
      {
        FullMatrix jumps(points.size(), points.size());
        for (unsigned int i = 0; i < points.size(); ++i)
          for (unsigned int j = 0; j < points.size(); ++j)
            jumps(i, j) = penalty * (i == j ? points.size() - 1. : -1.);
        blocks.push_back(points);
        matrices.push_back(jumps);
      }

  const auto on_boundary = [&](const types::global_dof_index i) {
    for (unsigned int d = 0; d < dim; ++d)
      if (mesh.support_points[i][d] == 0. || mesh.support_points[i][d] == 1.)
        return true;
    return false;
  };

  DynamicSparsityPattern pattern(n_points * n_components,
                                 n_points * n_components);
  // Call f(row, column, value) for all the contributions.
  const auto loop = [&](const auto &f) {
    for (std::size_t b = 0; b < blocks.size(); ++b)
      for (unsigned int i = 0; i < blocks[b].size(); ++i)
        for (unsigned int j = 0; j < blocks[b].size(); ++j)
          if (i == j ||
              (!on_boundary(blocks[b][i]) && !on_boundary(blocks[b][j])))
            for (unsigned int c = 0; c < n_components; ++c)
              for (unsigned int e = 0; e < n_components; ++e)
                if (n_components == 1 || c == e || !on_boundary(blocks[b][i]))
                  f(blocks[b][i] * n_components + c,
                    blocks[b][j] * n_components + e,
                    matrices[b](i, j) *
                      (n_components == 1 ? 1. : (c == e ? 2. : 1.)));
  };
  loop([&](const auto row, const auto column, const double) {
    pattern.add(row, column);
  });
  SparseMatrix A{SparsityPattern(pattern)};
  loop([&](const auto row, const auto column, const double value) {
    A.add(row, column, value);
  });
  return A;
}



/* ---------------------------------- Test --------------------------------- */

template <int dim>
void
test(const std::string              &name,
     const FineMesh<dim>            &mesh,
     const MultilevelTransfers<dim> &transfers)
{
  const SparseMatrix A = assemble(mesh, transfers.n_components);

  Vector exact(A.m());
  for (std::size_t i = 0; i < exact.size(); ++i)
    exact[i] =
      std::cos(0.7 * i) +
      mesh.support_points[i / transfers.n_components][0] * (1. + i % 2);
  const Vector b = vmult(A, exact);

  Vector             x;
  const unsigned int n_plain = solve_cg(
    A, b, [](const Vector &r) { return r; }, x);
  const unsigned int n_multigrid =
    solve_cg(A, b, VCycle(A, transfers.prolongations), x);

  double error = 0.;
  for (std::size_t i = 0; i < x.size(); ++i)
    error = std::max(error, std::abs(x[i] - exact[i]));

  r3mglog << name << ", " << dim << "d, components " << transfers.n_components
          << ", degrees";
  for (const unsigned int degree : transfers.degrees)
    r3mglog << ' ' << degree;
  r3mglog << ", unknowns " << A.m() << ": iterations " << n_plain << " -> "
          << n_multigrid << ", solution correct " << (error < 1e-5)
          << std::endl;
}



template <unsigned int rtree_m, int dim>
void
test_all(const unsigned int             n,
         const AgglomerationParameters &parameters,
         const unsigned int             n_components = 1)
{
  const auto continuous    = make_mesh<dim>(n, FineSpaceType::continuous);
  const auto discontinuous = make_mesh<dim>(n, FineSpaceType::discontinuous);

  const auto dof_indices = [&](const FineMesh<dim> &mesh) {
    Indices indices(mesh.support_points.size() * n_components);
    for (std::size_t i = 0; i < indices.size(); ++i)
      indices[i] = i;
    return indices;
  };

  test("points",
       continuous,
       build_point_based_transfers<rtree_m>(continuous.support_points,
                                            parameters,
                                            n_components,
                                            dof_indices(continuous)));
  test("cells",
       continuous,
       build_cell_based_transfers<rtree_m>(continuous,
                                           FineSpaceType::continuous,
                                           parameters,
                                           n_components,
                                           dof_indices(continuous)));
  test("discontinuous",
       discontinuous,
       build_cell_based_transfers<rtree_m>(discontinuous,
                                           FineSpaceType::discontinuous,
                                           parameters,
                                           n_components,
                                           dof_indices(discontinuous)));
}



int
main()
{
  initlog();

  // The ratio between the sizes of the agglomerates and of the cells is the
  // same for the two meshes: the iterations should not depend on their size.
  test_all<2, 2>(32, AgglomerationParameters(2, 0));
  test_all<2, 2>(16, AgglomerationParameters(2, 1));
  test_all<2, 2>(32, AgglomerationParameters(2, 1));

  test_all<2, 2>(32, AgglomerationParameters(3, 1));
  test_all<2, 2>(20, AgglomerationParameters(3, 1), 2);
  test_all<4, 3>(9, AgglomerationParameters(2, 1));

  // Some agglomerates of the intermediate level own fewer points than coarse
  // functions, so its matrix is singular. The coarsest one is not.
  AgglomerationParameters few_points(3, 2);
  internal::set_allow_too_few_points(few_points, true);
  const auto mesh = make_mesh<2>(34, FineSpaceType::continuous);
  test("cells, too few points",
       mesh,
       build_cell_based_transfers<2>(mesh,
                                     FineSpaceType::continuous,
                                     few_points));
}
