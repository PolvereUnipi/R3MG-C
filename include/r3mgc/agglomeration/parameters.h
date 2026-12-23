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

#ifndef r3mgc_agglomeration_parameters_h
#define r3mgc_agglomeration_parameters_h

#include <r3mgc/base/config.h>

#include <r3mgc/base/exceptions.h>
#include <r3mgc/base/types.h>

#include <string>
#include <vector>

R3MGC_NAMESPACE_OPEN

// Forward declaration
struct AgglomerationParameters;



namespace internal
{
  /**
   * Return the value set by set_allow_too_few_points(), false by default.
   */
  inline bool
  get_allow_too_few_points(const AgglomerationParameters &parameters);

  /**
   * An option for the development of the library. It is only defined in
   * r3mgc/agglomeration/developer_options.h, which is not included by the other
   * headers, so that it cannot be used by accident.
   */
  inline void
  set_allow_too_few_points(AgglomerationParameters &parameters,
                           const bool               allow);

  /**
   * Throw an exception, also in release mode, if there is no R-tree whose nodes
   * have between @p rtree_m and @p rtree_M children.
   */
  inline void
  check_rtree_parameters(const unsigned int rtree_m,
                         const unsigned int rtree_M);
} // namespace internal



/**
 * The parameters that define the multilevel hierarchy to be extracted from an
 * R-tree, and the tolerances of the checks on it.
 *
 * For example, three levels, bilinear coarse functions, and between 4 and 8
 * children for every node of the tree:
 * @code
 * const AgglomerationParameters parameters(3, 1, 4, 8);
 * @endcode
 */
struct AgglomerationParameters
{
  /**
   * Use the same polynomial degree, @p coarse_degree, on all the coarse levels.
   * See the other constructor for the meaning of the other arguments.
   */
  AgglomerationParameters(
    const unsigned int n_levels,
    const unsigned int coarse_degree,
    const unsigned int rtree_m,
    const unsigned int rtree_M = numbers::invalid_unsigned_int);

  /**
   * Build a hierarchy of @p n_levels levels, where the finest one, i.e., the
   * space provided by the user, is included in the count. The coarse spaces
   * are therefore n_levels-1, and as many are the transfer matrices.
   *
   * @p coarse_degrees contains the polynomial degree of each coarse space,
   * starting from the coarsest one. Degrees must not increase towards coarser
   * levels, otherwise the coarser space is not contained in the finer one.
   *
   * Every node of the R*-tree has between @p rtree_m and @p rtree_M children,
   * with 1 <= rtree_m <= rtree_M/2. Only the root can have fewer. If
   * @p rtree_M is omitted, it is 2*rtree_m.
   *
   * An exception is thrown, also in release mode, if the arguments do not
   * satisfy these requirements. The library does not know the degree p of the
   * fine space, so it cannot check that the degrees are not larger than p.
   */
  AgglomerationParameters(
    const unsigned int               n_levels,
    const std::vector<unsigned int> &coarse_degrees,
    const unsigned int               rtree_m,
    const unsigned int               rtree_M = numbers::invalid_unsigned_int);

  /**
   * The number of levels, including the finest one.
   */
  unsigned int n_levels;

  /**
   * The degree of each coarse space, starting from the coarsest one.
   */
  std::vector<unsigned int> coarse_degrees;

  /**
   * The minimum number of children of the nodes of the R*-tree, except for the
   * root. It guarantees the size of the smallest agglomerates. When the number
   * of entities is not a multiple of the sizes of the full nodes, see #rtree_M,
   * at most two nodes on every level are not full. If the full ones have
   * rtree_M^k entities, these have at least rtree_m*rtree_M^(k-1). One
   * agglomerate with too few support points is enough for the hierarchy to be
   * rejected, so the largest value, rtree_M/2, is the safest one.
   */
  unsigned int rtree_m;

  /**
   * The maximum number of children of the nodes of the R*-tree. It determines
   * the number of agglomerates and the size of most of them, since the tree is
   * built by packing, which fills the nodes. With n entities (cells or points),
   * the last level of the tree has n/rtree_M nodes, the one above n/rtree_M^2,
   * and so on, rounded up, and all of them are full, except for at most two on
   * every level.
   */
  unsigned int rtree_M;

  /**
   * Whether to ignore the leaf nodes of the tree, and start agglomerating from
   * their parents. The leaf nodes contain few entities, often not enough to
   * define the coarse functions.
   */
  bool skip_leaf_level = true;

  /**
   * An agglomerate box is degenerate if its shortest side is not longer than
   * this number times its longest side. Degenerate boxes are not admissible,
   * unless the coarse degree is zero.
   */
  double box_tolerance = 1e-10;

  /**
   * The relative tolerance used to compute the rank of the local interpolation
   * matrices, see FullMatrix::rank().
   */
  double rank_tolerance = 1e-10;

private:
  /**
   * Whether to accept agglomerates with too few points. This is not an option
   * for users: see internal::set_allow_too_few_points().
   */
  bool allow_too_few_points = false;

  friend bool
  internal::get_allow_too_few_points(const AgglomerationParameters &parameters);

  friend void
  internal::set_allow_too_few_points(AgglomerationParameters &parameters,
                                     const bool               allow);
};



/* ------------------------- Inline functions ------------------------------ */

inline AgglomerationParameters::AgglomerationParameters(
  const unsigned int n_levels,
  const unsigned int coarse_degree,
  const unsigned int rtree_m,
  const unsigned int rtree_M)
  : AgglomerationParameters(
      n_levels,
      std::vector<unsigned int>(n_levels > 0 ? n_levels - 1 : 0, coarse_degree),
      rtree_m,
      rtree_M)
{}



inline AgglomerationParameters::AgglomerationParameters(
  const unsigned int               n_levels,
  const std::vector<unsigned int> &coarse_degrees,
  const unsigned int               rtree_m,
  const unsigned int               rtree_M)
  : n_levels(n_levels)
  , coarse_degrees(coarse_degrees)
  , rtree_m(rtree_m)
  , rtree_M(rtree_M == numbers::invalid_unsigned_int ? 2 * rtree_m : rtree_M)
{
  R3MGC_AssertThrow(n_levels >= 2,
                    ExcMessage("At least two levels are needed: the fine space "
                               "and a coarse one."));
  R3MGC_AssertThrow(coarse_degrees.size() == n_levels - 1,
                    ExcDimensionMismatch(coarse_degrees.size(), n_levels - 1));
  for (unsigned int l = 1; l < coarse_degrees.size(); ++l)
    R3MGC_AssertThrow(coarse_degrees[l - 1] <= coarse_degrees[l],
                      ExcMessage("The polynomial degrees must not increase "
                                 "towards coarser levels. Note that the first "
                                 "degree is the one of the coarsest level."));
  internal::check_rtree_parameters(this->rtree_m, this->rtree_M);
}



inline void
internal::check_rtree_parameters(const unsigned int rtree_m,
                                 const unsigned int rtree_M)
{
  // Written in this way, there is no overflow.
  R3MGC_AssertThrow(rtree_m >= 1 && rtree_m <= rtree_M / 2,
                    ExcMessage(
                      "The numbers of children of the nodes of the R-tree must "
                      "satisfy 1 <= m <= M/2, but m = " +
                      std::to_string(rtree_m) +
                      " and M = " + std::to_string(rtree_M) + "."));
}



inline bool
internal::get_allow_too_few_points(const AgglomerationParameters &parameters)
{
  return parameters.allow_too_few_points;
}

R3MGC_NAMESPACE_CLOSE

#endif
