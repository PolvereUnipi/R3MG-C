# R3MG-C

R3MG-C is a header-only C++17 library that constructs the prolongation matrices of
a multilevel preconditioner for finite element discretizations. It only uses
geometric information, and its output can be used in any algebraic multigrid
(AMG) framework.

The cells of the mesh, or the support points of the degrees of freedom (DoFs), are
recursively grouped into agglomerates by an R\*-tree [3]. A space of discontinuous
polynomials of degree p' is defined on the bounding boxes of the agglomerates of
every level, and its interpolation on the next finer level gives the
prolongation matrix P. The AMG framework then computes the coarse matrices
P<sup>T</sup>AP. The system matrix A is not needed by the library.

The method is described in [1] for continuous finite elements and in [2] for
discontinuous Galerkin methods. The library supports:

- continuous and discontinuous Lagrangian elements of any degree;
- triangles, quadrilaterals, tetrahedra, hexahedra, prisms and pyramids, also in
  the same mesh;
- scalar and vector-valued problems.

## Requirements

- A C++17 compiler. GCC and Clang are tested.
- [Boost](https://www.boost.org) 1.70 or later (header-only components).
- CMake 3.16 or later, for CMake projects and for the examples.

## Installation

The library does not have to be compiled. Download it with

```sh
git clone https://github.com/PolvereUnipi/R3MG-C.git
```

**With CMake**, place it inside your project, e.g., as a Git submodule, and add to
your `CMakeLists.txt`

```cmake
set(R3MGC_BUILD_TESTS OFF)
add_subdirectory(R3MG-C)
target_link_libraries(my_program PRIVATE R3MGC::r3mgc)
```

**Without CMake**, compile with `-std=c++17`, and add `R3MG-C/include` and the
include directory of Boost to the include path.

In production, compile with optimization and with `NDEBUG` defined, as
`-DCMAKE_BUILD_TYPE=Release` does.

## Usage

Describe the mesh (section 1) and the degrees of freedom (section 2), taking the
boundary conditions into account (section 3). The library returns the prolongation
matrices (section 4), which depend on a few parameters (section 5).

The code of this section comes from the examples [mesh.cc](examples/mesh.cc) and
[unit_square.cc](examples/unit_square.cc), and uses `using namespace r3mgc;`.

### 1. The mesh

A mesh consists of points, the **vertices**, and of **cells**, such as triangles
or hexahedra, whose corners are vertices. The library needs two pieces of
information:

- **where every vertex is**: a list of points, with their coordinates. The
  position of a vertex in the list, starting from 0, is its *index*;
- **which vertices form every cell**: for every cell, the indices of its
  vertices. This is called the *connectivity* of the mesh.

For example, this mesh has 6 vertices and 3 cells, a square and two triangles:

![A mesh and the arrays that describe it](doc/images/mesh.svg)

Cell 1 is the triangle with vertices 1, 2 and 4, so the connectivity contains
1, 2, 4. The lists of all the cells are written one after the other in a single
array, `indices`. Since the cells can have a different number of vertices, a second
array, `offsets`, contains the position in `indices` where every cell starts. Its
last entry is the length of `indices`. For example, cell 1 starts at position 4, and
ends before position 7, where cell 2 starts.

The same mesh in C++ is

```cpp
FineMesh<2> mesh;

// Where every vertex is.
mesh.vertices = {{0., 0.}, {1., 0.}, {2., 0.}, {0., 1.}, {1., 1.}, {2., 1.}};

// The vertices of every cell, one cell after the other.
const std::vector<types::global_dof_index> indices = {0, 1, 4, 3,  // cell 0
                                                      1, 2, 4,     // cell 1
                                                      2, 5, 4};    // cell 2

// Where every cell starts in indices, and the end.
const std::vector<std::size_t> offsets = {0, 4, 7, 10};

mesh.cell_vertices = Connectivity(offsets, indices);
```

In `FineMesh<2>`, 2 is the dimension of the space. In three dimensions, use
`FineMesh<3>` and points with three coordinates.

- The order of the vertices inside a cell does not matter.
- If all the cells have the same number of vertices, that number replaces the
  offsets, e.g., `Connectivity(indices, 3)` for a mesh of triangles.
- Only the cells have to be listed, not the edges and the faces of the boundary,
  which mesh files often contain.

The example [unit_square.cc](examples/unit_square.cc) fills these arrays with a loop,
for a grid of squares. To read a mesh from a file, start from the
examples for [Gmsh](examples/gmsh.cc) and [VTK](examples/vtk.cc).

### 2. The degrees of freedom

The mesh describes the geometry. The library also has to know where the unknowns of
your linear system are. In Lagrangian finite elements, every unknown, or DoF, is the
value of the solution at one point, the **support point** of the DoF. The
support points depend on the elements that you use:

![The support points of three finite element spaces on the same mesh](doc/images/dofs.svg)

They are described in the same way as the vertices: a list of points,
`support_points`, and for every cell the indices of its points,
`cell_support_points`.

**The index of a support point is the index of its row in the matrix A**: the point
number 7 in the list is the one of the unknown number 7 of the linear system. The
library cannot check it, and a different order gives a wrong preconditioner.

With linear (or bilinear) continuous elements, the support points are the
vertices. If the unknowns are numbered as the vertices, there is nothing to add:

```cpp
mesh.support_points      = mesh.vertices;
mesh.cell_support_points = mesh.cell_vertices;
```

With all the other elements, these two members come from your finite element code,
which knows the position of the DoFs and the DoFs of every cell. In the figure, with
quadratic elements, the DoFs of cell 1 are 1, 2, 4 (vertices), 7, 13, 9 (edges).
With discontinuous elements, every cell has its own DoFs: vertex 4 belongs to
three cells, and it is the support point of three different DoFs, 2, 6 and 9.

The page [Mesh and degrees of freedom](doc/mesh_and_dofs.md) contains the code for
the three cases, and explains how to pass **several DoFs per point**, e.g., the
components of a displacement.

### 3. Boundary conditions

The support points must be the ones of the rows of A, no more and no less. With
Dirichlet conditions:

- if the constrained DoFs **are still in the matrix**, with only a diagonal entry in
  their row, pass their support points like all the others;
- if they **were removed from the matrix**, also remove their support points, and
  number the remaining ones as the rows of the smaller matrix.

If a condition constrains only some of the components of a point, e.g., the
normal displacement, the constrained DoFs must stay in the matrix. Neumann and Robin
conditions do not require anything. See
[Boundary conditions](doc/boundary_conditions.md) for the details.

### 4. The prolongation matrices

There are two ways to group a mesh into agglomerates:

![Cell-based and point-based agglomeration](doc/images/agglomeration.svg)

- **Cell-based** agglomeration groups the cells. It is the only choice for
  discontinuous elements.
- **Point-based** agglomeration groups the support points, and does not need the
  mesh. It is only for continuous elements.

```cpp
// Three levels, including yours, and coarse functions of degree 1. The nodes
// of the tree have at least m = 2 children, and at most M = 2m.
const AgglomerationParameters parameters(3, 1, 2);

// Group the cells.
const auto transfers =
  build_cell_based_transfers(mesh, FineSpaceType::continuous, parameters);

// Group the points: the cells are not needed.
const auto point_based =
  build_point_based_transfers(mesh.support_points, parameters);
```

For discontinuous elements, use `FineSpaceType::discontinuous`. The functions are in
the headers `r3mgc/agglomeration/cell_based.h` and
`r3mgc/agglomeration/point_based.h`.

The result contains one matrix between every level and the next finer one:

![The levels of the hierarchy and the prolongation matrices](doc/images/prolongations.svg)

On the coarse levels there are no cells, but only the boxes of the agglomerates. On
every box there is a small set of DoFs: its corners, if the coarse degree is 1. A
prolongation matrix takes the values at the DoFs of a level, and returns the
values at the DoFs of the next one. The restriction is its transpose.

`transfers.prolongations[0]` is the coarsest matrix, and the rows of the last one are
the rows of A. Every matrix can be converted to the coordinate (COO) format, i.e.,
three arrays with the row, the column and the value of every entry, which all the
frameworks accept. It can also be written to a file:

```cpp
// Write every matrix to a file, in the Matrix Market format.
for (std::size_t l = 0; l < transfers.prolongations.size(); ++l)
  {
    const COOMatrix P = make_coo_matrix(transfers.prolongations[l]);
    std::ofstream   file("P_" + std::to_string(l) + ".mtx");
    write_matrix_market(P, file);
  }
```

The example [petsc.cc](examples/petsc.cc) solves a problem with PETSc. See
[Prolongation matrices](doc/matrices.md) for the numbering of the coarse DoFs, and
for the matrices that go directly from each level to the finest one.

### 5. Choosing the parameters

The parameters are the number of levels, the degree p' of the coarse functions, and
`m` and `M`, the minimum and the maximum number of children of the nodes of the
R\*-tree. `M` cannot be smaller than `2m`, and it is `2m` if you do not give it.

`M` determines the number of agglomerates and the size of most of them: the finest
ones contain M<sup>2</sup> cells (or points), and every coarser level has `M` times fewer
agglomerates. `m` guarantees that no agglomerate is too small: the finest ones contain at
least `m * M` cells.

- Do not use a coarse degree larger than the degree of your elements.
- Do not increase the degree towards coarser levels.
- Do not use small `m` and `M` with a high coarse degree or in three dimensions, since every
  agglomerate needs enough support points. Start with `m = 2` and `M = 4` in two
  dimensions, and with `m = 4` and `M = 8` in three.

If the parameters are not suitable, the library throws an exception that explains
the problem, and does not return any matrix. In most cases, the solution is to
increase `m` and `M`. See [Parameters and exceptions](doc/parameters.md).

## Examples and documentation

- The [example gallery](doc/examples.md) contains complete programs, which are
  compiled and run by the tests.
- The documentation consists of the pages linked above and of the description of
  all the classes and functions. To generate it with
  [Doxygen](https://www.doxygen.nl), run `doxygen doc/Doxyfile` in this
  directory, and open `build/doc/html/index.html`.
- To contribute, see [Development](doc/development.md).

## License

R3MG-C is licensed under the Apache License 2.0 with LLVM Exception or, at your
choice, the GNU Lesser General Public License v2.1 or later. See
[LICENSE.md](LICENSE.md).

## References

[1] D. Polverino, M. Feder, L. Heltai. *R3MG-C: a high-order algebraic-geometric
multilevel preconditioner for continuous finite element discretizations*. 2026.
[arXiv:2607.28235](https://arxiv.org/abs/2607.28235).

[2] M. Feder, A. Cangiani, L. Heltai. *R3MG: R-tree based agglomeration of
polytopal grids with applications to multilevel methods*. Journal of
Computational Physics 526, 113773, 2025.
[doi:10.1016/j.jcp.2025.113773](https://doi.org/10.1016/j.jcp.2025.113773).

[3] N. Beckmann, H.-P. Kriegel, R. Schneider, B. Seeger. *The R\*-tree: an
efficient and robust access method for points and rectangles*. SIGMOD Record 19(2),
322-331, 1990. [doi:10.1145/93605.98741](https://doi.org/10.1145/93605.98741).
