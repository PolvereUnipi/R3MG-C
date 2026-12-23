# Development

## Layout

| Directory | Content |
|---|---|
| `include/r3mgc/agglomeration` | prolongation matrices of the multilevel hierarchy |
| `include/r3mgc/base` | points, bounding boxes, exceptions, index types |
| `include/r3mgc/boost_adaptors` | use of points and boxes in Boost.Geometry |
| `include/r3mgc/fe` | Gauss-Lobatto points, Lagrange basis of the coarse spaces |
| `include/r3mgc/lac` | dense and sparse matrices, output formats |
| `include/r3mgc/mesh` | description of the fine mesh |
| `include/r3mgc/rtree` | R\*-tree and hierarchy of agglomerates |
| `tests` | tests, one directory per module |
| `examples` | example gallery |
| `doc` | pages and figures of the documentation |

## Building and testing

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug -DBoost_ROOT=/path/to/boost
cmake --build build -j
ctest --test-dir build --output-on-failure
```

The default build type is `Debug`, in which the internal consistency checks
(`R3MGC_Assert`) are active. Always run the tests in `Release` too.
`ctest -R rtree/` runs the tests of one module, and `ctest -L examples` the examples.

## Tests

Every file `tests/<module>/<name>.cc` is a program that writes to `r3mglog`. Its output
is compared with `<name>.output`, or with `<name>.debug.output` and
`<name>.release.output` if it depends on the build type. To add a test, write the
program and an empty `.output` file, run it, check the output by hand, and save it as the
expected one. New modules are added to `tests/CMakeLists.txt`.

## Examples and snippets

An example is a program in `examples`, whose standard output is compared with
`<name>.output`. It is added in `examples/CMakeLists.txt`, and described in
`doc/examples.md`. The ones that need other libraries are skipped if these are not
found.

The C++ code in the README and in these pages must be copied from an example. The test
`examples/snippets` checks it, so that the documentation cannot show code that does not
work. When an example changes, the test says which snippets have to be updated.

## Documentation

Run `doxygen doc/Doxyfile` in the main directory. The result is in
`build/doc/html/index.html`. The figures are drawn by `doc/images/make_images.cc`, which
explains how to update them.

## Style

The code follows the deal.II style, and is formatted by `clang-format` 17:

```sh
clang-format -i $(find include tests examples doc -name "*.h" -o -name "*.cc")
```
