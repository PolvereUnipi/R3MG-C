# R3MG-C

Development repository for the code assembling the transfer matrices needed to
implement R3MG-C in any algebraic multigrid context.

The library agglomerates a fine discretization (a cloud of support points, or a
mesh of cells together with its DoF numbering) through an R*-tree, and returns
the prolongation operators between the levels of the resulting hierarchy in
COO format, ready to be assembled by any AMG framework (PETSc, Trilinos,
MATLAB, Python, ...).

**Boost is the only dependency** (header-only components only).

## Status

| Step | Content                                                  | Status |
|------|----------------------------------------------------------|--------|
| 1    | Project skeleton, `Point`, `BoundingBox`, R-tree wrapper | done   |
| 2    | R-tree hierarchy (agglomerates + parent/children)        | done   |
| 3    | Lagrange `Q^p` basis on boxes                            | done   |
| 4    | Sparse matrices, COO / Matrix Market output              | done   |
| 5    | Point-based transfers                                    | done   |
| 6    | Cell-based transfers (continuous and discontinuous)      | done   |
| 7    | Composite transfers, multi-component tests               | done   |
| 8    | Continuous integration                                   | written, not yet run on GitHub |

## Usage

You give the library the positions of your degrees of freedom (DoFs), and it
gives you back the prolongation matrices `P`. You keep your own matrix `A` and
your own solver: the library never sees them. With these prolongations, the AMG
framework computes the coarse matrices as `P^T A P`.

### 1. Add it to your project

The library is header-only. With CMake, copy it (or add it as a submodule) into
your project, and

```cmake
set(R3MGC_BUILD_TESTS OFF)
add_subdirectory(R3MG-C)
target_link_libraries(my_program PRIVATE R3MGC::r3mgc)
```

Without CMake, compile with `-std=c++17 -I/path/to/R3MG-C/include` and the
include directory of Boost. There is no `make install` yet.

For real problems, compile with optimization: `-DCMAKE_BUILD_TYPE=Release`, or
`-O2 -DNDEBUG`. If your CMake project does not choose a build type,
`add_subdirectory(R3MG-C)` sets it to `Debug`, which is slow.

### 2. Choose how to agglomerate

| Your fine space | What you have | Function |
|---|---|---|
| continuous | only the support points of the DoFs | `build_point_based_transfers` |
| continuous | also the mesh | `build_cell_based_transfers`, `FineSpaceType::continuous` |
| discontinuous (DG) | the mesh (needed) | `build_cell_based_transfers`, `FineSpaceType::discontinuous` |

#### Only the points

This is a complete program. The points are the ones of a 100 x 100 grid:

```cpp
#include <r3mgc/agglomeration/point_based.h>
#include <r3mgc/lac/coo_matrix.h>

#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int
main()
{
  // Point i is the position of the DoF i, i.e., of row i of your matrix.
  std::vector<r3mgc::Point<2>> points;
  for (unsigned int j = 0; j < 100; ++j)
    for (unsigned int i = 0; i < 100; ++i)
      points.emplace_back(i / 99., j / 99.);

  // Three levels, counting the fine one, and coarse functions of degree 1.
  const r3mgc::AgglomerationParameters parameters(3, 1);

  // The nodes of the R*-tree have between 2 and 4 children.
  const auto transfers =
    r3mgc::build_point_based_transfers<2>(points, parameters);

  // Two matrices, starting from the coarsest level.
  for (std::size_t l = 0; l < transfers.prolongations.size(); ++l)
    {
      const r3mgc::COOMatrix P =
        r3mgc::make_coo_matrix(transfers.prolongations[l]);
      std::cout << "P_" << l << ": " << P.n_rows << " x " << P.n_cols << '\n';

      std::ofstream file("P_" + std::to_string(l) + ".mtx");
      r3mgc::write_matrix_market(P, file);
    }
}
```

#### Points and mesh

The mesh is described by two lists of points, and by the indices of the points
of every cell, one cell after the other:

```cpp
#include <r3mgc/agglomeration/cell_based.h>

r3mgc::FineMesh<2> mesh;
mesh.vertices            = vertices;                          // points
mesh.cell_vertices       = r3mgc::Connectivity(cells, 4);     // 4 per cell
mesh.support_points      = support_points;                    // points
mesh.cell_support_points = r3mgc::Connectivity(cell_dofs, 9); // 9 for Q^2

const auto transfers = r3mgc::build_cell_based_transfers<2>(
  mesh, r3mgc::FineSpaceType::continuous, parameters);
```

- The order of the indices inside a cell does not matter.
- If cells are curved, add to `cell_vertices` other points of the cell, so that
  its bounding box contains all of it.
- If the cells do not have the same number of points, use
  `Connectivity(offsets, indices)`.
- In a DG space every cell has its own DoFs. Points of different cells at the
  same position must be repeated, with different indices.

#### Several DoFs per point

For problems such as elasticity, list every point once, and pass the number of
components and the DoF indices: entry `i * n_components + c` is the DoF of
component `c` at point `i`. Both functions take these two last arguments.

```cpp
const auto transfers = r3mgc::build_point_based_transfers<2>(
  points, parameters, n_components, dof_indices);
```

#### Dirichlet boundary conditions

The points must be the ones of the rows of your matrix, no more and no less. If
the DoFs on the boundary are still in the matrix (with a diagonal row), pass
their points like all the others. If they were removed from it, leave them out.

### 3. Choose the parameters

- **Coarse degree**: 1 is a good start. You do not have to tell the library the
  degree of your discretization, but the coarse degree should not be larger.
  `AgglomerationParameters(3, {1, 2})` uses degree 1 on the coarsest level, and
  2 on the next one.
- **Minimum number of children `m`** (the template argument): larger values give
  larger agglomerates, and a faster coarsening. Start with 2. If an exception
  says that the hierarchy is not admissible, increase it: high coarse degrees and
  3d problems need more points per agglomerate, e.g., `m = 4`.
- **Number of levels**: it includes the fine one. If the problem is too small for
  it, the exception says how many levels are available.

If something is wrong, the library throws an exception derived from
`std::exception`, in release mode too, and never returns matrices that would make
`P^T A P` singular because of the agglomerates.

### 4. Use the matrices

`transfers.prolongations[l]` goes from the coarse level `l` to the next finer
one. Level 0 is the coarsest, and the rows of the last matrix are your DoFs. The
restrictions are the transposes. If you need the matrices that go from each
level directly to the fine one, call `build_composite_prolongations(transfers)`.

`COOMatrix` has the arrays `row_indices`, `col_indices` (64 bit, from zero), and
`values`.

**PETSc** (one process). The levels of `PCMG` are numbered in the same way:

```cpp
#include <petscksp.h>

Mat
to_petsc(const r3mgc::COOMatrix &P)
{
  std::vector<PetscInt> rows(P.row_indices.begin(), P.row_indices.end());
  std::vector<PetscInt> cols(P.col_indices.begin(), P.col_indices.end());

  Mat matrix;
  MatCreate(PETSC_COMM_SELF, &matrix);
  MatSetSizes(matrix, P.n_rows, P.n_cols, P.n_rows, P.n_cols);
  MatSetType(matrix, MATSEQAIJ);
  MatSetPreallocationCOO(matrix, rows.size(), rows.data(), cols.data());
  MatSetValuesCOO(matrix, P.values.data(), INSERT_VALUES);
  return matrix;
}

void
set_up_multigrid(PC pc, const r3mgc::MultilevelTransfers<2> &transfers)
{
  const PetscInt n_coarse_levels = transfers.prolongations.size();
  PCSetType(pc, PCMG);
  PCMGSetLevels(pc, n_coarse_levels + 1, nullptr);
  PCMGSetGalerkin(pc, PC_MG_GALERKIN_BOTH); // PETSc computes P^T A P
  for (PetscInt l = 0; l < n_coarse_levels; ++l)
    {
      Mat P = to_petsc(r3mgc::make_coo_matrix(transfers.prolongations[l]));
      PCMGSetInterpolation(pc, l + 1, P);
      MatDestroy(&P);
    }
}
```

**Python**: `P = scipy.io.mmread("P_1.mtx").tocsr()`.

## Layout

```
include/r3mgc/agglomeration/   Transfer matrices of the multilevel hierarchy
include/r3mgc/base/            Point, BoundingBox, ArrayView, exceptions, index types
include/r3mgc/boost_adaptors/  Boost.Geometry traits for Point and BoundingBox
include/r3mgc/fe/              Gauss-Lobatto points, Lagrange basis of the coarse spaces
include/r3mgc/lac/             Dense and sparse matrices, COO and Matrix Market output
include/r3mgc/mesh/            Description of the fine mesh for cell-based agglomeration
include/r3mgc/rtree/           R-tree construction, traversal, agglomeration hierarchy
tests/<module>/                deal.II-style tests: <name>.cc + <name>.output
cmake/                         test pickup macro and test driver
```

## Building and testing

Requirements: a C++17 compiler, CMake >= 3.16, Boost >= 1.70.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug -DBoost_ROOT=/path/to/boost
cmake --build build -j
ctest --test-dir build --output-on-failure
```

The default build type is `Debug`, in which the internal consistency checks
(`R3MGC_Assert`) are active. Use `-DCMAKE_BUILD_TYPE=Release` to disable them.

### Tests

Tests work like the ones of deal.II. Every file `tests/<module>/<name>.cc` is a
program that writes its results to `r3mglog` (see `tests/tests.h`). The output
is compared with the expected output `<name>.output`, or with
`<name>.debug.output` / `<name>.release.output` if the output depends on the
build type. To add a test, write the `.cc` file, run it once, check its output
*by hand*, and save it as the expected output. Modules are registered in
`tests/CMakeLists.txt`. `ctest -R rtree/` runs the tests of a single module.

### Code style

The code follows the deal.II style, enforced by the `.clang-format` file (the
one of deal.II, with the include categories adapted to R3MG-C):

```sh
clang-format -i $(find include tests -name "*.h" -o -name "*.cc")
```
