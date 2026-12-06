# Plot the estimated link against probit and logit

Draws the Gaussian Nadaraya-Watson estimate of \\P(Y = 1 \mid v)\\ and
overlays probit and logit curves fitted to the same index.

## Usage

``` r
# S3 method for class 'semiBRM'
plot(
  x,
  main = "Estimated link",
  xlab = "Index",
  ylab = "P(Y = 1 | index)",
  ...
)
```

## Arguments

- x:

  a fitted `semiBRM` object.

- main, xlab, ylab:

  title and axis labels.

- ...:

  further arguments passed to
  [`plot`](https://rdrr.io/r/graphics/plot.default.html).

## Value

`NULL`, invisibly.

## Examples

``` r
set.seed(1)
n <- 80
x1 <- rnorm(n)
y <- as.integer(x1 + rnorm(n) > 0)
fit <- semiBRM(y ~ x1, control = list(iterlim = 5))
plot(fit)
```
