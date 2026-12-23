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

#ifndef r3mgc_agglomeration_developer_options_h
#define r3mgc_agglomeration_developer_options_h

#include <r3mgc/base/config.h>

#include <r3mgc/agglomeration/parameters.h>

/**
 * @file
 *
 * Options for the development of the library and for numerical experiments.
 * They disable checks that protect the users, and must not be used in
 * applications. No other header of the library includes this file.
 */

R3MGC_NAMESPACE_OPEN

namespace internal
{
  /**
   * Set whether to accept agglomerates that own fewer fine support points than
   * their coarse functions, on all the coarse levels but the coarsest one. By
   * default an exception is thrown.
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
  inline void
  set_allow_too_few_points(AgglomerationParameters &parameters,
                           const bool               allow)
  {
    parameters.allow_too_few_points = allow;
  }
} // namespace internal

R3MGC_NAMESPACE_CLOSE

#endif
