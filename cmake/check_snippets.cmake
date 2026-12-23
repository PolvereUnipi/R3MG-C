# -----------------------------------------------------------------------------
#
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
# Copyright (C) 2026 by the R3MG-C authors
#
# This file is part of the R3MG-C library.
#
# -----------------------------------------------------------------------------

#
# Check the C++ snippets of the README and of the pages of the documentation,
# invoked by ctest in script mode as
#
#   cmake -DSOURCE_DIRECTORY=<dir> -P check_snippets.cmake
#
# Every block of code that starts with ```cpp is divided into paragraphs, at the
# empty lines. All of them must appear in the same example, i.e., in the same
# file examples/*.cc, ignoring spaces and line breaks. Since the examples are
# compiled and run, the snippets cannot show functions that do not exist.
#

cmake_minimum_required(VERSION 3.16)

file(GLOB pages
  "${SOURCE_DIRECTORY}/README.md"
  "${SOURCE_DIRECTORY}/doc/*.md")
file(GLOB examples "${SOURCE_DIRECTORY}/examples/*.cc")

set(n_snippets 0)
set(n_errors 0)
foreach(page ${pages})
  file(READ "${page}" text)
  while(TRUE)
    string(FIND "${text}" "```cpp\n" start)
    if(start EQUAL -1)
      break()
    endif()
    math(EXPR start "${start} + 7")
    string(SUBSTRING "${text}" ${start} -1 text)
    string(FIND "${text}" "```" end)
    string(SUBSTRING "${text}" 0 ${end} snippet)
    math(EXPR end "${end} + 3")
    string(SUBSTRING "${text}" ${end} -1 text)
    math(EXPR n_snippets "${n_snippets} + 1")

    set(is_found FALSE)
    foreach(example ${examples})
      file(READ "${example}" code)
      string(REGEX REPLACE "[ \t\r\n]+" "" code "${code}")

      set(contains_all TRUE)
      set(rest "${snippet}\n\n")
      while(TRUE)
        string(FIND "${rest}" "\n\n" end)
        if(end EQUAL -1)
          break()
        endif()
        string(SUBSTRING "${rest}" 0 ${end} paragraph)
        math(EXPR end "${end} + 2")
        string(SUBSTRING "${rest}" ${end} -1 rest)

        string(REGEX REPLACE "[ \t\r\n]+" "" paragraph "${paragraph}")
        string(FIND "${code}" "${paragraph}" position)
        if(position EQUAL -1)
          set(contains_all FALSE)
          break()
        endif()
      endwhile()

      if(contains_all)
        set(is_found TRUE)
        break()
      endif()
    endforeach()

    if(NOT is_found)
      math(EXPR n_errors "${n_errors} + 1")
      message("This snippet of ${page} is not in any example:\n${snippet}")
    endif()
  endwhile()
endforeach()

if(n_snippets EQUAL 0)
  message(FATAL_ERROR "No snippets found: this script does not work.")
endif()
if(n_errors GREATER 0)
  message(FATAL_ERROR "${n_errors} of ${n_snippets} snippets are wrong.")
endif()
message("${n_snippets} snippets checked.")
