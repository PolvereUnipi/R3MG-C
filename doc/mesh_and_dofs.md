# Mesh and degrees of freedom

The description of the mesh in the README is enough for linear elements. This page
completes it for the other ones. All the code is part of the examples
[mesh.cc](../examples/mesh.cc) and [unit_square.cc](../examples/unit_square.cc).

## The content of FineMesh

| Member | Content | Where it comes from |
|---|---|---|
| `vertices` | the coordinates of the vertices | the mesh |
| `cell_vertices` | for every cell, the indices of its vertices in `vertices` | the mesh |
| `support_points` | the coordinates of the support points of the DoFs | the finite element code |
| `cell_support_points` | for every cell, the indices of its points in `support_points` | the finite element code |

The cells must be in the same order in `cell_vertices` and in
`cell_support_points`. Inside a cell, the order of the indices does not matter.

`check_fine_mesh(mesh, type)` throws an exception if the arrays are not consistent.
It is called by the library, but it is also useful to find the errors early.

Point-based agglomeration only needs `support_points`.

![The support points of three finite element spaces on the same mesh](images/dofs.svg)

## Higher-order continuous elements

There are support points also on the edges, on the faces, and inside the cells. A
point shared by several cells is listed once, and its index appears in all of them.
These are the quadratic elements of the figure:

```cpp
quadratic.support_points = {
  {0., 0.},  {1., 0.},  {2., 0.},  {0., 1.},  {1., 1.},  {2., 1.}, // vertices
  {0.5, 0.}, {1.5, 0.}, {0., 0.5}, {1., 0.5}, {2., 0.5},           // edges
  {0.5, 1.}, {1.5, 1.}, {1.5, 0.5},                                // edges
  {0.5, 0.5}};                                                     // center
quadratic.cell_support_points =
  Connectivity({0, 9, 15, 21},
               {0, 1, 4, 3, 6, 9, 11, 8, 14,   // cell 0
                1, 2, 4, 7, 13, 9,             // cell 1
                2, 5, 4, 10, 12, 13});         // cell 2
```

The degree of the elements is not needed. If the cells are curved, nothing special
has to be done: the box of a cell contains both its vertices and its support points.

## Discontinuous elements

Every DoF belongs to exactly one cell. If a vertex belongs to three cells, it is the
support point of three DoFs, and it must be listed three times:

```cpp
discontinuous.support_points = {
  {0., 0.}, {1., 0.}, {1., 1.}, {0., 1.},   // cell 0
  {1., 0.}, {2., 0.}, {1., 1.},             // cell 1
  {2., 0.}, {2., 1.}, {1., 1.}};            // cell 2
discontinuous.cell_support_points =
  Connectivity({0, 4, 7, 10}, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9});
```

The type of the space has to be declared with `FineSpaceType::discontinuous`. If the
same index appears in two cells, an exception is thrown.

## Several DoFs per support point

In vector-valued problems, such as elasticity, there are several DoFs at every
support point, one per component. Every point must still be listed only once.
Two more arguments say how many components there are, and which DoFs are at every
point: the entry `i * n_components + c` of `dof_indices` is the DoF of the component
`c` at the point `i`.

If the DoFs of the same point are consecutive, i.e., the unknowns are
x0, y0, x1, y1, ..., this is

```cpp
const unsigned int                   n_components = 2;
std::vector<types::global_dof_index> dof_indices;
for (std::size_t i = 0; i < mesh.support_points.size(); ++i)
  for (unsigned int c = 0; c < n_components; ++c)
    dof_indices.push_back(n_components * i + c);

const auto vector_valued =
  build_cell_based_transfers<2>(mesh,
                                FineSpaceType::continuous,
                                parameters,
                                n_components,
                                dof_indices);
```

If instead the unknowns are x0, x1, ..., y0, y1, ..., the DoF of the component `c` at
the point `i` is `c * n_points + i`. Any other numbering is accepted.

- The DoFs must be numbered from zero without gaps, and every point must have all
  the components. See [Boundary conditions](boundary_conditions.md) if only some of
  them are constrained.
- Fields with different support points, such as velocity and pressure with
  Taylor-Hood elements, need separate calls.
