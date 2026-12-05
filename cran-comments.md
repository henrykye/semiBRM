## Test environments

* local Ubuntu 24.04.5 LTS, R 4.6.2 (2026-10-29)

## R CMD check results

There were no ERRORs or WARNINGs.

`R CMD check --as-cran` reported 2 NOTEs:

* checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Hyungil Kye <henrykye301@gmail.com>'

  New submission

* checking compilation flags used ... NOTE
  Compilation used the following non-portable flag(s):
    '-mno-omit-leaf-frame-pointer'

  That flag is in this machine's R Makeconf `CXXFLAGS` (the Ubuntu CRAN
  build of R 4.6.2). `src/Makevars` only sets `PKG_CXXFLAGS` and
  `PKG_LIBS` to `$(SHLIB_OPENMP_CXXFLAGS)`.

The PDF and HTML manuals were checked. There was no future-timestamp NOTE.

## Test suite

`testthat` edition 3: 19 tests, 129 expectations, 0 failures, 0 warnings,
0 skips.
