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

#include <vector>

R3MGC_NAMESPACE_OPEN

/**
 * The parameters that define the multilevel hierarchy to be extracted from an
 * R-tree, and the tolerances of the checks on it.
 *
 * The minimum and maximum number of children of the nodes of the tree are not
 * here: in Boost they are part of the type of the tree, so they are template
 * arguments of the functions that build the transfers.
 */
struct AgglomerationParameters
{
  /**
   * Use the same polynomial degree, @p coarse_degree, on all the coarse levels.
   * See the other constructor for the meaning of @p n_levels.
   */
  AgglomerationParameters(const unsigned int n_levels,
                          const unsigned int coarse_degree);

  /**
   * Build a hierarchy of @p n_levels levels, where the finest one, i.e., the
   * space provided by the user, is included in the count. The coarse spaces
   * are therefore n_levels-1, and as many are the transfer matrices.
   *
   * @p coarse_degrees contains the polynomial degree of each coarse space,
   * starting from the coarsest one. Degrees must not increase towards coarser
   * levels, otherwise the coarser space is not contained in the finer one.
   *
   * An exception is thrown, also in release mode, if the arguments do not
   * satisfy these requirements. The library does not know the degree p of the
   * fine space, so it cannot check that the degrees are not larger than p.
   */
  AgglomerationParameters(const unsigned int               n_levels,
                          const std::vector<unsigned int> &coarse_degrees);

  /**
   * The number of levels, including the finest one.
   */
  unsigned int n_levels;

  /**
   * The degree of each coarse space, starting from the coarsest one.
   */
  std::vector<unsigned int> coarse_degrees;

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

  /**
   * Whether to accept agglomerates that own fewer fine support points than
   * their coarse functions, on all the coarse levels but the coarsest one.
   *
   * On these agglomerates the coarse functions are linearly dependent. The
   * coarse space does not lose anything, but some of its functions are
   * redundant, and the matrix P^T A P of that level is singular. Multigrid
   * methods still converge if they only use that matrix in a smoother that
   * accepts it, e.g., Chebyshev-Jacobi or pointwise Gauss-Seidel. Other
   * smoothers fail, in particular the ones that invert diagonal blocks, such
   * as the default one of PETSc, if it is not used with -mat_no_inode.
   *
   * The matrix of the coarsest level is usually factorized, so it must not be
   * singular: this is checked on the fine support points. A coarse function
   * that is zero at all the points of its agglomerate is never accepted, since
   * its diagonal entry of P^T A P would be zero.
   */
  bool allow_too_few_points = false;
};



/* ------------------------- Inline functions ------------------------------ */

inline AgglomerationParameters::AgglomerationParameters(
  const unsigned int n_levels,
  const unsigned int coarse_degree)
  : AgglomerationParameters(
      n_levels,
      std::vector<unsigned int>(n_levels > 0 ? n_levels - 1 : 0, coarse_degree))
{}



inline AgglomerationParameters::AgglomerationParameters(
  const unsigned int               n_levels,
  const std::vector<unsigned int> &coarse_degrees)
  : n_levels(n_levels)
  , coarse_degrees(coarse_degrees)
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
}

R3MGC_NAMESPACE_CLOSE

#endif
