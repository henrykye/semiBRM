# Formula, terms, model frame, and model matrix

Formula, terms, model frame, and model matrix

## Usage

``` r
# S3 method for class 'semiBRM'
formula(x, ...)

# S3 method for class 'semiBRM'
terms(x, ...)

# S3 method for class 'semiBRM'
model.frame(formula, ...)

# S3 method for class 'semiBRM'
model.matrix(object, ...)

# S3 method for class 'semiBRM'
na.action(object, ...)

# S3 method for class 'semiBRM'
update(object, formula., ..., evaluate = TRUE)
```

## Arguments

- x, formula, object:

  a fitted `semiBRM` object.

- ...:

  further updates.

- formula.:

  an updated formula, passed to
  [`update.formula`](https://rdrr.io/r/stats/update.formula.html).

- evaluate:

  if `TRUE`, refit the updated call.

## Value

The requested model component.
