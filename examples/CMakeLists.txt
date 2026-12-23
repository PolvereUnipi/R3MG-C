# -----------------------------------------------------------------------------
#
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
# Copyright (C) 2026 by the R3MG-C authors
#
# This file is part of the R3MG-C library.
#
# -----------------------------------------------------------------------------

#
# The example gallery. Every example is also a test: its standard output is
# compared with <name>.output. The examples that need other libraries are
# skipped if these are not found, unless R3MGC_REQUIRE_ALL_EXAMPLES is set, as in
# continuous integration. The library itself does not need any of them.
#
option(R3MGC_REQUIRE_ALL_EXAMPLES
  "Stop if a library needed by one of the examples is missing." OFF)

#
# r3mgc_add_example(<name> <library>...)
#
function(r3mgc_add_example name)
  set(target "examples.${name}")
  set(directory "${CMAKE_CURRENT_BINARY_DIR}/${name}")

  add_executable(${target} "${name}.cc")
  target_link_libraries(${target} PRIVATE R3MGC::r3mgc ${ARGN})
  target_compile_options(${target} PRIVATE
    $<$<OR:$<CXX_COMPILER_ID:GNU>,$<CXX_COMPILER_ID:Clang>,$<CXX_COMPILER_ID:AppleClang>>:
      -Wall -Wextra -Wpedantic>)
  set_target_properties(${target} PROPERTIES
    OUTPUT_NAME "${name}"
    RUNTIME_OUTPUT_DIRECTORY "${directory}")

  # The examples look for the meshes in the current directory.
  file(COPY meshes DESTINATION "${directory}")

  add_test(NAME "examples/${name}"
    COMMAND ${CMAKE_COMMAND}
      -DTEST_EXECUTABLE=$<TARGET_FILE:${target}>
      -DTEST_DIRECTORY=${directory}
      -DEXPECTED_OUTPUT=${CMAKE_CURRENT_SOURCE_DIR}/${name}.output
      -DUSE_STDOUT=ON
      -P "${PROJECT_SOURCE_DIR}/cmake/run_test.cmake")
  set_tests_properties("examples/${name}" PROPERTIES LABELS "examples")
endfunction()

function(r3mgc_skip_example name library)
  if(R3MGC_REQUIRE_ALL_EXAMPLES)
    message(FATAL_ERROR "The example ${name} needs ${library}.")
  endif()
  message(STATUS "${library} not found: the example ${name} is skipped.")
endfunction()

r3mgc_add_example(mesh)
r3mgc_add_example(unit_square)

#
# Gmsh. If it is not found, set GMSH_INCLUDE_DIR and GMSH_LIBRARY.
#
find_path(GMSH_INCLUDE_DIR gmsh.h)
find_library(GMSH_LIBRARY gmsh)
if(GMSH_INCLUDE_DIR AND GMSH_LIBRARY)
  add_library(r3mgc_gmsh INTERFACE)
  target_include_directories(r3mgc_gmsh SYSTEM INTERFACE "${GMSH_INCLUDE_DIR}")
  target_link_libraries(r3mgc_gmsh INTERFACE "${GMSH_LIBRARY}")
  r3mgc_add_example(gmsh r3mgc_gmsh)
else()
  r3mgc_skip_example(gmsh Gmsh)
endif()

#
# VTK.
#
find_package(VTK QUIET COMPONENTS CommonCore CommonDataModel IOLegacy)
if(VTK_FOUND)
  r3mgc_add_example(vtk ${VTK_LIBRARIES})
else()
  r3mgc_skip_example(vtk VTK)
endif()

#
# PETSc, which needs MPI. If it is not found, add the directory of PETSc.pc to
# the environment variable PKG_CONFIG_PATH.
#
find_package(PkgConfig QUIET)
find_package(MPI QUIET COMPONENTS CXX)
if(PKG_CONFIG_FOUND)
  pkg_check_modules(PETSC QUIET IMPORTED_TARGET PETSc)
endif()
if(PETSC_FOUND AND MPI_CXX_FOUND)
  r3mgc_add_example(petsc PkgConfig::PETSC MPI::MPI_CXX)
else()
  r3mgc_skip_example(petsc PETSc)
endif()

#
# Every C++ snippet of the README and of the documentation must be the copy of a
# part of an example, so that it is certainly correct.
#
add_test(NAME "examples/snippets"
  COMMAND ${CMAKE_COMMAND}
    -DSOURCE_DIRECTORY=${PROJECT_SOURCE_DIR}
    -P "${PROJECT_SOURCE_DIR}/cmake/check_snippets.cmake")
set_tests_properties("examples/snippets" PROPERTIES LABELS "examples")
