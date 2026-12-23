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

// Check that the R*-trees whose numbers of children m and M are given at
// runtime, i.e., bgi::dynamic_rstar(M, m), are the same as the ones where they
// are template arguments, i.e., bgi::rstar<M, m>: same levels, agglomerates,
// children and boxes, for random points and random boxes in one, two and three
// dimensions.
//
// Also check that every node, except for the root, has between m and M
// children, and that the packing fills the nodes: k levels above the entities
// there are n/M^k nodes, rounded up, and at most two of them do not contain M^k
// entities. These ones contain at least m*M^(k-1) entities.

#include <r3mgc/base/bounding_box.h>
#include <r3mgc/base/point.h>
#include <r3mgc/base/types.h>

#include <r3mgc/rtree/rtree.h>
#include <r3mgc/rtree/rtree_hierarchy.h>

#include <algorithm>
#include <random>
#include <vector>

#include "../tests.h"

using namespace r3mgc;
namespace bgi = boost::geometry::index;



// Return a uniformly distributed number in [0,1), using only the raw output of
// std::mt19937_64, which is the same for all the standard libraries.
double
random_value(std::mt19937_64 &generator)
{
  return (generator() >> 11) * 0x1.0p-53;
}



template <typename HierarchyType1, typename HierarchyType2>
bool
are_equal(const HierarchyType1 &a, const HierarchyType2 &b)
{
  if (a.n_levels() != b.n_levels())
    return false;

  for (unsigned int level = 0; level < a.n_levels(); ++level)
    {
      if (a.n_nodes(level) != b.n_nodes(level))
        return false;
      for (types::global_cell_index k = 0; k < a.n_nodes(level); ++k)
        {
          const auto x = a.agglomerate(level, k);
          const auto y = b.agglomerate(level, k);
          if (!std::equal(x.begin(), x.end(), y.begin(), y.end()))
            return false;
          if (level + 1 < a.n_levels() &&
              a.children(level, k) != b.children(level, k))
            return false;
          if (a.bounding_box(level, k).get_boundary_points() !=
              b.bounding_box(level, k).get_boundary_points())
            return false;
        }
    }
  return true;
}



template <typename HierarchyType>
bool
is_within_bounds(const HierarchyType &hierarchy,
                 const unsigned int   m,
                 const unsigned int   M)
{
  for (unsigned int level = 1; level < hierarchy.n_levels(); ++level)
    for (types::global_cell_index k = 0; k < hierarchy.n_nodes(level); ++k)
      {
        // The nodes of the last level only have entities.
        const auto n_children = (level + 1 == hierarchy.n_levels()) ?
                                  hierarchy.agglomerate(level, k).size() :
                                  hierarchy.n_children(level, k);
        if (n_children < m || n_children > M)
          return false;
      }
  return true;
}



template <typename HierarchyType>
bool
is_full(const HierarchyType &hierarchy,
        const unsigned int   m,
        const unsigned int   M)
{
  const types::global_cell_index n    = hierarchy.n_leaves();
  types::global_cell_index       size = M;
  for (unsigned int level = hierarchy.n_levels() - 1; level > 0; --level)
    {
      if (hierarchy.n_nodes(level) != (n + size - 1) / size)
        return false;

      unsigned int n_not_full = 0;
      for (types::global_cell_index k = 0; k < hierarchy.n_nodes(level); ++k)
        {
          const auto n_entities = hierarchy.agglomerate(level, k).size();
          n_not_full += (n_entities != size);
          if (n_entities < m * (size / M))
            return false;
        }
      if (n_not_full > 2)
        return false;
      size *= M;
    }
  return true;
}



template <unsigned int m, unsigned int M, int dim>
void
test(const unsigned int n)
{
  std::mt19937_64               generator(n);
  std::vector<Point<dim>>       points(n);
  std::vector<BoxAndIndex<dim>> boxes;
  for (unsigned int i = 0; i < n; ++i)
    {
      Point<dim> opposite;
      for (unsigned int d = 0; d < dim; ++d)
        {
          points[i][d] = random_value(generator);
          opposite[d]  = points[i][d] + 0.1 * random_value(generator);
        }
      boxes.emplace_back(BoundingBox<dim>({points[i], opposite}), i);
    }

  const bgi::dynamic_rstar index(M, m);

  const auto static_points  = pack_rtree_of_indices<bgi::rstar<M, m>>(points);
  const auto dynamic_points = pack_rtree_of_indices(points, index);
  const auto static_boxes   = pack_rtree<bgi::rstar<M, m>>(boxes);
  const auto dynamic_boxes  = pack_rtree(boxes, index);

  const RTreeHierarchy a(static_points);
  const RTreeHierarchy b(dynamic_points);
  const RTreeHierarchy c(static_boxes);
  const RTreeHierarchy d(dynamic_boxes);

  r3mglog << dim << "d, n = " << n << ", m = " << m << ", M = " << M << ": "
          << b.n_nodes(b.n_levels() - 1) << " leaf nodes, equal "
          << are_equal(a, b) << ' ' << are_equal(c, d) << ", within bounds "
          << is_within_bounds(b, m, M) << ' ' << is_within_bounds(d, m, M)
          << ", full nodes " << is_full(b, m, M) << ' ' << is_full(d, m, M)
          << std::endl;
}



int
main()
{
  initlog();

  test<2, 4, 1>(300);
  test<2, 4, 2>(1000);
  test<2, 8, 2>(1000);
  test<3, 8, 2>(1000);
  test<4, 8, 2>(1000);
  test<4, 9, 2>(1000);
  test<4, 16, 2>(1000);
  test<4, 8, 3>(3000);
  test<6, 12, 3>(3000);
  test<10, 20, 3>(3000);
}
