# Parameters and exceptions

## Parameters

**Number of levels.** The first argument of `AgglomerationParameters` is the number of
levels, including the one of your discretization. With `n` levels there are `n-1`
prolongation matrices.

**Coarse degree.** The second argument is the degree p' of the coarse functions. On
every box there are (p'+1)<sup>d</sup> of them in dimension d. To use a different degree
on every level, pass a list that starts from the coarsest one, e.g.,
`AgglomerationParameters(3, {1, 2}, 4)`. The degrees must not decrease along the list.

The degree should not be larger than the one of your elements. The library does not
know it, and cannot check it.

**The parameters m and M of the R\*-tree.** Every node of the tree has between `m` and
`M` children (only the root can have fewer). They are the third and the fourth
argument, and `M = 2m` if it is not given: `AgglomerationParameters(3, 1, 4)` uses
`m = 4` and `M = 8`. An exception is thrown if `m` is zero, or if `M` is smaller than
`2m`.

- **`M` determines the number of agglomerates, and the size of most of them.** The nodes
  are filled completely, when possible: on the last level of the tree a full node
  contains `M` cells (or points, if the agglomeration is point-based), on the level above
  M<sup>2</sup>, then M<sup>3</sup>, and so on. With `n` cells, these levels have n/M,
  n/M<sup>2</sup>, n/M<sup>3</sup>, ... nodes, rounded up. Since the last level is not used
  by default, the finest agglomerates contain M<sup>2</sup> cells, and every coarser level
  has `M` times fewer agglomerates.
- **`m` guarantees the size of the smallest agglomerates.** If `n` is not a multiple of
  these sizes, some cells are left, and at most two nodes on every level are not full.
  They still have at least `m` children, so that on the finest level that is used by
  default every agglomerate contains at least `m * M` cells. This is important: a single
  agglomerate with too few support points is enough for the hierarchy to be rejected.

The best guarantee for a given `M` is `m = M/2`, i.e., the default `M = 2m`: even the
smallest agglomerates are at least half full. For larger agglomerates, increase both.

| Case | First choice, with `M = 2m` |
|---|---|
| two dimensions, coarse degree 0 or 1 | `m = 2` |
| two dimensions, coarse degree 2 or more | `m = 4` |
| three dimensions | `m = 4` |
| tetrahedra, linear continuous elements, cell-based | `m = 6`, or more: some meshes need `m = 10` |

The last case is special because a mesh of tetrahedra has many more cells than
vertices, so that a group of cells owns few support points. Point-based agglomeration is
not affected.

**Leaf level.** The groups on the last level of the tree are very small, and by default
they are not used. Set `parameters.skip_leaf_level = false` to use them.

**Tolerances.** `box_tolerance` and `rank_tolerance` decide when a box is flat, and
when the coarse functions are linearly dependent. There is usually no reason to
change them.

## Exceptions

If something is wrong, the library throws an exception derived from `std::exception`,
also in release mode. No matrix is returned. The message says which agglomerate, on
which level, has the problem.

| Exception | Meaning | What to do |
|---|---|---|
| `ExcTooFewPoints` | an agglomerate has fewer support points than coarse functions | increase `m` and `M`, or reduce the coarse degree |
| `ExcRankDeficient`, `ExcZeroBasisFunction` | the support points of an agglomerate are in positions that do not determine the coarse functions, e.g., all on a diagonal of the box | increase `m` and `M`, or reduce the coarse degree |
| `ExcDegenerateBox` | a box is flat, since its points are aligned | increase `m` and `M`, or use the coarse degree 0 |
| `ExcMessage`, `ExcDimensionMismatch`, `ExcIndexRange` | the input is not consistent, or the problem is too small for the number of levels | read the message |

Without the checks of the first two rows of the table, the coarse matrix
P<sup>T</sup>AP would be singular.
