# Unique and Duplicated implementations for MLG objects

internal use

## Usage

``` r
# S4 method for class 'MLG'
levels(x)

# S4 method for class 'MLG'
levels(x) <- value
```

## Arguments

- x:

  an MLG object

## Value

a character vector showing the levels of custom MLGs or NULL if the
visible slot is not set to "custom"

## See also

[`visible`](MLG-accessors.md) [`MLG`](MLG-class.md)
[`genclone`](genclone-class.md) [`snpclone`](genclone-class.md)
