# Unique and Duplicated implementations for MLG objects

internal use

## Usage

``` r
# S4 method for class 'MLG'
unique(x, incomparables = FALSE, ...)

# S4 method for class 'MLG'
duplicated(x, incomparables = FALSE, ...)
```

## Arguments

- incomparables:

  vector of values that cannot be compared

- ...:

  options passed on to the base function
  [unique](https://rdrr.io/r/base/unique.html) or
  [duplicated](https://rdrr.io/r/base/duplicated.html).

## See also

[`visible`](MLG-accessors.md) [`MLG`](MLG-class.md)
[`genclone`](genclone-class.md) [`snpclone`](genclone-class.md)
[`initialize,MLG-method`](MLG-method.md)
[`levels,MLG-method`](levels-methods.md)
