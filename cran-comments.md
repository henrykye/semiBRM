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

## Other pre-submission checks

* `spelling::spell_check_package()`: no misspellings.
* `urlchecker::url_check()` (urlchecker 2.0.0): all URLs correct.
* Source tarball `semiBRM_0.1.0.tar.gz` does not include `cran-comments.md`,
  `.github/`, `LICENSE.md`, `README.Rmd`, `Example.R`, `MonteCarlo.R`, or
  compiled objects. `R CMD build` still adds `build/vignette.rds`,
  `build/partial.rdb`, and the rendered `inst/doc/` vignette.
* AddressSanitizer and UndefinedBehaviorSanitizer
  (`-fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize=vptr
  -fno-lto -g -O1`), with the sanitized library loaded: 19 tests, 0
  failures, and the Rd examples. No AddressSanitizer or
  UndefinedBehaviorSanitizer diagnostics. LeakSanitizer was left off
  because it false-positives inside uninstrumented R.
* Valgrind 3.22.0 (`R -d valgrind`, `OMP_NUM_THREADS=1`,
  `options(semiBRM.threads = 1)`): the same 19 tests and Rd examples.
  0 invalid reads or writes, 0 bytes definitely lost. One 352-byte
  "possibly lost" block is glibc thread-local storage allocated by
  `pthread_create` inside `libgomp`'s `GOMP_parallel`, reached from
  `GaussianUnivarLeaveOneOutOMP`. The package does not allocate that
  block. This system has no `R.supp`.
