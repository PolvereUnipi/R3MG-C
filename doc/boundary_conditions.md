# Boundary conditions

The rows of the last prolongation matrix are the rows of the system matrix A. Hence,
`support_points` must contain the points of the DoFs of A, no more and no less.

## Dirichlet conditions, DoFs still in the matrix

In many codes the constrained DoFs are not removed: their row only has a diagonal
entry. Their support points must be passed like all the others.

If the solver needs a symmetric matrix, as the conjugate gradient method does, the
columns of these DoFs must also be zero, except for the diagonal. The library does
not see the matrix, and cannot check it. The example
[petsc.cc](../examples/petsc.cc) shows this case.

## Dirichlet conditions, DoFs removed from the matrix

The support points of the removed DoFs must be removed from `support_points` and
from `cell_support_points`, and the other ones must be numbered as the rows of the
smaller matrix. The members `vertices` and `cell_vertices` do not change.

For example, take linear elements on the mesh of the README, with a condition on
the left side, where the vertices 0 and 3 are. The DoFs 1, 2, 4 and 5 are left,
and become 0, 1, 2 and 3:

```cpp
FineMesh<2> reduced         = mesh;
reduced.support_points      = {{1., 0.}, {2., 0.}, {1., 1.}, {2., 1.}};
reduced.cell_support_points = Connectivity({0, 2, 5, 8},
                                           {0, 2,        // cell 0
                                            0, 1, 2,     // cell 1
                                            1, 3, 2});   // cell 2
```

Cell 0 only has two support points left. This is allowed, and a cell can also have
none.

## Conditions on some of the components

In vector-valued problems a condition can constrain only some of the components at a
point, e.g., the normal displacement on a symmetry plane.

The library requires all the components at every support point. Hence, **the
constrained DoFs must stay in the matrix**, with only a diagonal entry in their row.
Removing them is only possible if all the components of the point are constrained: in
that case, remove the point.

## Other conditions

Neumann and Robin conditions only change the entries of A, and nothing has to be done.

In a problem with only Neumann conditions A is singular, since the constant functions
are in its kernel. They are also in all the coarse spaces, so the matrix of the
coarsest level is singular too, and the solver of that level has to support it.
