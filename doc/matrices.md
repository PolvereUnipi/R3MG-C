# Prolongation matrices

![The levels of the hierarchy and the prolongation matrices](images/prolongations.svg)

The functions of the library return a `MultilevelTransfers` object. Its member
`prolongations` contains the matrices from every coarse level to the next finer one,
starting from the coarsest level. The entry (i, j) of a matrix is the value of the
coarse function j at the support point of the DoF i of the finer level.

## Numbering of the coarse DoFs

The boxes of level `l` are in `transfers.boxes[l]`. The DoFs are numbered box by box.
On the box `k`, the function `i` has the index `k * n + i`, where `n` is the number of
functions per box. With `c` components, the index of the component `j` is
`(k * n + i) * c + j`: the components of the same function are consecutive.

The functions are the Lagrange polynomials on the Gauss-Lobatto points of the box, in
lexicographic order. See r3mgc::LagrangeBasis.

## From each level to the finest one

`build_composite_prolongations(transfers)` returns the matrices that go directly from
each coarse level to your discretization. They are the products of the previous ones,
and are only needed by the solvers that do not go through the levels one by one.

## Output

`make_coo_matrix()` converts a matrix to a `COOMatrix`, with the arrays `row_indices`,
`col_indices` and `values`. The indices start from zero and have 64 bits: some
frameworks need a conversion to their own integer type.

- **PETSc**: the levels of `PCMG` have the same numbering, and the matrices can be
  assembled by `MatSetValuesCOO()`. See the example [petsc.cc](../examples/petsc.cc).
- **Files**: `write_matrix_market()` writes the Matrix Market format, which many
  programs can read, e.g., Python with `scipy.io.mmread()`.
