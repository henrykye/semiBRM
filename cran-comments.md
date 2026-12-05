## Test environments

* local Ubuntu 24.04, R 4.3.3 (2024-02-29)

## R CMD check results

There were no ERRORs or WARNINGs.

There were 3 NOTEs:

* checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Hyungil Kye <henrykye301@gmail.com>'

  New submission

* checking for future file timestamps ... NOTE
  unable to verify current time

  The check host could not confirm the clock. Source files are not
  timestamped in the future.

* checking compilation flags used ... NOTE
  Compilation used the following non-portable flag(s):
    '-mno-omit-leaf-frame-pointer'

  That flag is in this machine's R Makeconf `CXXFLAGS`. `src/Makevars`
  only sets `PKG_CXXFLAGS` and `PKG_LIBS` to `$(SHLIB_OPENMP_CXXFLAGS)`.

## Test suite

`testthat` edition 3: 18 tests, 123 expectations, 0 failures, 0 warnings,
0 skips.
