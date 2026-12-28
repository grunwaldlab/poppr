# Methods used for the bruvomat object.

This is not designed for user interaction.

## Usage

``` r
# S4 method for class 'bruvomat'
initialize(.Object, gen, replen)

# S4 method for class 'bruvomat'
dim(x)

# S4 method for class 'bruvomat,ANY,ANY,ANY'
x[i, j, ..., drop = FALSE]
```

## Arguments

- .Object:

  a character, "bruvomat"

- gen:

  `"`[`genind`](https://rdrr.io/pkg/adegenet/man/genind.html)`"` object

- replen:

  a vector of numbers indicating the repeat length for each
  microsatellite locus.

- x:

  a `"`[`bruvomat`](bruvomat-class.md)`"` object

- i:

  vector of numerics indicating number of individuals desired

- j:

  a vector of numerics corresponding to the loci desired.

- ...:

  unused.

- drop:

  set to `FALSE`

## Author

Zhian N. Kamvar
