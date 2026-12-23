# Example gallery

Every example is a complete program, and one of the tests of the library.

| Example | Content | Needs |
|---|---|---|
| [mesh.cc](../examples/mesh.cc) | describe a small mesh and its DoFs: linear, quadratic and discontinuous elements, Dirichlet conditions | |
| [unit_square.cc](../examples/unit_square.cc) | build the prolongation matrices with both strategies, also with two components, and write them to files | |
| [gmsh.cc](../examples/gmsh.cc) | read a mesh with Gmsh | Gmsh |
| [vtk.cc](../examples/vtk.cc) | read a mesh with VTK | VTK |
| [petsc.cc](../examples/petsc.cc) | solve a Poisson problem with the multigrid preconditioner of PETSc | PETSc, MPI |

To build and run them, from the main directory:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBoost_ROOT=/path/to/boost
cmake --build build -j
ctest --test-dir build -L examples
```

The examples whose libraries are not found are skipped. If Gmsh is not found, set
`-DGMSH_INCLUDE_DIR` and `-DGMSH_LIBRARY`. If PETSc is not found, add the directory of
its file `PETSc.pc` to the environment variable `PKG_CONFIG_PATH`.
