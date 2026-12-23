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

// Solve a Poisson problem with PETSc: conjugate gradient, preconditioned by a
// multigrid V-cycle (PCMG) that uses the prolongation matrices of the library.
//
// The problem is discretized with linear elements on the unit square, divided
// into n x n squares of two triangles each. The solution is zero on the
// boundary, whose DoFs are still in the matrix, with only a diagonal entry.
// The program runs on one process.

#include <r3mgc/agglomeration/cell_based.h>

#include <r3mgc/lac/coo_matrix.h>

#include <petscksp.h>

#include <iostream>
#include <vector>

using namespace r3mgc;



// Convert a prolongation matrix. The indices of the library have 64 bits, while
// the ones of PETSc can have 32.
Mat
make_petsc_matrix(const SparseMatrix &matrix)
{
  const COOMatrix       P = make_coo_matrix(matrix);
  std::vector<PetscInt> rows(P.row_indices.begin(), P.row_indices.end());
  std::vector<PetscInt> cols(P.col_indices.begin(), P.col_indices.end());
  const std::vector<PetscScalar> values(P.values.begin(), P.values.end());

  Mat result;
  MatCreate(PETSC_COMM_SELF, &result);
  MatSetSizes(result, P.n_rows, P.n_cols, P.n_rows, P.n_cols);
  MatSetType(result, MATSEQAIJ);
  MatSetPreallocationCOO(result, rows.size(), rows.data(), cols.data());
  MatSetValuesCOO(result, values.data(), INSERT_VALUES);
  return result;
}



// The levels of PETSc are numbered as the ones of the library: 0 is the
// coarsest. PETSc computes the coarse matrices P^T A P.
void
set_up_multigrid(PC pc, const MultilevelTransfers<2> &transfers)
{
  const PetscInt n_coarse_levels = transfers.prolongations.size();
  PCSetType(pc, PCMG);
  PCMGSetLevels(pc, n_coarse_levels + 1, nullptr);
  PCMGSetGalerkin(pc, PC_MG_GALERKIN_BOTH);
  for (PetscInt l = 0; l < n_coarse_levels; ++l)
    {
      Mat P = make_petsc_matrix(transfers.prolongations[l]);
      PCMGSetInterpolation(pc, l + 1, P);
      MatDestroy(&P);
    }
}



FineMesh<2>
make_mesh(const unsigned int n)
{
  FineMesh<2> mesh;
  for (unsigned int j = 0; j <= n; ++j)
    for (unsigned int i = 0; i <= n; ++i)
      mesh.vertices.emplace_back(double(i) / n, double(j) / n);

  std::vector<types::global_dof_index> indices;
  for (unsigned int j = 0; j < n; ++j)
    for (unsigned int i = 0; i < n; ++i)
      {
        const unsigned int corner = j * (n + 1) + i;
        for (const unsigned int v : {0u, 1u, n + 1, 1u, n + 2, n + 1})
          indices.push_back(corner + v);
      }
  mesh.cell_vertices       = Connectivity(indices, 3);
  mesh.support_points      = mesh.vertices;
  mesh.cell_support_points = mesh.cell_vertices;
  return mesh;
}



// The matrix of the Laplace operator, without boundary conditions.
Mat
assemble_matrix(const FineMesh<2> &mesh)
{
  const PetscInt n_dofs = mesh.support_points.size();
  Mat            A;
  MatCreateSeqAIJ(PETSC_COMM_SELF, n_dofs, n_dofs, 9, nullptr, &A);
  for (std::size_t k = 0; k < mesh.cell_vertices.n_cells(); ++k)
    {
      const auto  cell = mesh.cell_vertices.cell(k);
      const auto &a = mesh.vertices[cell[0]], &b = mesh.vertices[cell[1]],
                 &c = mesh.vertices[cell[2]];
      const double twice_area =
        (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);

      // The gradients of the three functions, multiplied by twice the area.
      const double gradients[3][2] = {{b[1] - c[1], c[0] - b[0]},
                                      {c[1] - a[1], a[0] - c[0]},
                                      {a[1] - b[1], b[0] - a[0]}};
      for (unsigned int i = 0; i < 3; ++i)
        for (unsigned int j = 0; j < 3; ++j)
          MatSetValue(A,
                      cell[i],
                      cell[j],
                      (gradients[i][0] * gradients[j][0] +
                       gradients[i][1] * gradients[j][1]) /
                        (2. * twice_area),
                      ADD_VALUES);
    }
  MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY);
  return A;
}



int
main(int argc, char **argv)
{
  // Stop the program at the first error, as if every call was checked.
  PetscInitialize(&argc, &argv, nullptr, nullptr);
  PetscPushErrorHandler(PetscAbortErrorHandler, nullptr);

  for (const unsigned int n : {32, 64, 128})
    {
      const FineMesh<2> mesh = make_mesh(n);
      Mat               A    = assemble_matrix(mesh);
      Vec               x, b;
      MatCreateVecs(A, &x, &b);
      VecSet(b, 1. / (n * n));

      // Zero on the boundary: clear the rows and the columns of these DoFs, and
      // put 1 on the diagonal. The matrix is still symmetric.
      std::vector<PetscInt> boundary_dofs;
      for (std::size_t i = 0; i < mesh.support_points.size(); ++i)
        {
          const auto &p = mesh.support_points[i];
          if (p[0] == 0. || p[0] == 1. || p[1] == 0. || p[1] == 1.)
            boundary_dofs.push_back(i);
        }
      VecSet(x, 0.);
      MatZeroRowsColumns(
        A, boundary_dofs.size(), boundary_dofs.data(), 1., x, b);

      // The boundary DoFs are in the matrix, so they are also in the mesh.
      const auto transfers =
        build_cell_based_transfers<4>(mesh,
                                      FineSpaceType::continuous,
                                      AgglomerationParameters(3, 1));

      KSP ksp;
      PC  pc;
      KSPCreate(PETSC_COMM_SELF, &ksp);
      KSPSetOperators(ksp, A, A);
      KSPSetType(ksp, KSPCG);
      KSPSetTolerances(ksp, 1e-8, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);
      KSPGetPC(ksp, &pc);
      set_up_multigrid(pc, transfers);
      KSPSetFromOptions(ksp);
      KSPSolve(ksp, b, x);

      KSPConvergedReason reason;
      PetscInt           n_iterations;
      PetscReal          maximum;
      KSPGetConvergedReason(ksp, &reason);
      KSPGetIterationNumber(ksp, &n_iterations);
      VecMax(x, nullptr, &maximum);

      // The number of iterations depends on the version of PETSc: only write it
      // on the error stream. The maximum of the exact solution is 0.0737.
      std::cerr << n_iterations << " iterations\n";
      std::cout << mesh.support_points.size()
                << " DoFs: " << (reason > 0 ? "converged" : "not converged")
                << ", " << (n_iterations <= 20 ? "at most" : "more than")
                << " 20 iterations, maximum " << int(1e4 * maximum + 0.5)
                << "e-4\n";

      KSPDestroy(&ksp);
      VecDestroy(&x);
      VecDestroy(&b);
      MatDestroy(&A);
    }
  PetscFinalize();
}
