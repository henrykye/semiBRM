# Set the number of threads

Sets how many OpenMP threads the kernel routines may use. The count is
always at least 1. Under `_R_CHECK_LIMIT_CORES_` it is capped at 2, and
it never exceeds `OMP_THREAD_LIMIT`.

## Usage

``` r
set_num_threads(x)
```

## Arguments

- x:

  a positive integer.

## Value

The thread count that was stored, invisibly.

## Examples

``` r
set_num_threads(1L)
get_num_threads()
#> [1] 1
```
