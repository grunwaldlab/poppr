# Tabulate alleles the occur in only one population.

Tabulate alleles the occur in only one population.

## Usage

``` r
private_alleles(
  gid,
  form = alleles ~ .,
  report = "table",
  level = "population",
  count.alleles = TRUE,
  drop = FALSE
)
```

## Arguments

- gid:

  a [adegenet::genind](https://rdrr.io/pkg/adegenet/man/new.genind.html)
  or [genclone](genclone-class.md) object.

- form:

  a [`formula()`](https://rdrr.io/r/stats/formula.html) giving the
  levels of markers and hierarchy to analyze. See Details.

- report:

  one of `"table", "vector",` or `"data.frame"`. Tables (Default) and
  data frame will report counts along with populations or individuals.
  Vectors will simply report which populations or individuals contain
  private alleles. Tables are matrices with populations or individuals
  in rows and alleles in columns. Data frames are long form.

- level:

  one of `"population"` (Default) or `"individual"`.

- count.alleles:

  `logical`. If `TRUE` (Default), The report will return the observed
  number of alleles private to each population. If `FALSE`, each private
  allele will be counted once, regardless of dosage.

- drop:

  `logical`. if `TRUE`, populations/individuals without private alleles
  will be dropped from the result. Defaults to `FALSE`.

## Value

a matrix, data.frame, or vector defining the populations or individuals
containing private alleles. If vector is chosen, alleles are not
defined.

## Details

the argument `form` allows for control over the strata at which private
alleles should be computed. It takes a form where the left hand side of
the formula can be either "allele", "locus", or "loci". The right hand
of the equation, by default is ".". If you change it, it must correspond
to strata located in the
[`adegenet::strata()`](https://rdrr.io/pkg/adegenet/man/strata-methods.html)
slot. Note, that the right hand side is disabled for genpop objects.

## Author

Zhian N. Kamvar

## Examples

``` r

data(Pinf) # Load P. infestans data.
private_alleles(Pinf)
#>               Pi02.150 Pi02.152 Pi02.154 Pi02.156 Pi02.166 Pi02.170 D13.104
#> South America        0        0        1        0        0        0       0
#> North America        3        2        0        2        2        1       2
#>               D13.108 D13.110 D13.132 D13.148 D13.150 D13.152 D13.154 D13.158
#> South America       3       0       2       0       0       1       6       0
#> North America       0       5       0       3       1       0       0       1
#>               D13.164 D13.172 D13.174 D13.176 D13.184 D13.188 D13.190 Pi33.209
#> South America       0       0       0       0       0       0       0        0
#> North America       6       1       2       2       1       4       2        1
#>               Pi4B.205 Pi4B.215 Pi16.168 Pi16.172 Pi16.182 G11.140 G11.148
#> South America       16        2        0        0        0       5       5
#> North America        0        0        2       11        1       0       0
#>               G11.150 G11.152 G11.158 G11.170 G11.198 G11.206 G11.208 G11.210
#> South America       1      11       0       1       1       0       0       0
#> North America       0       0       3       0       0      19       2       5
#>               G11.212 G11.246 G11.266 Pi56.154 Pi70.195 Pi89.191 Pi89.197
#> South America       0       0       0        0        4        0        0
#> North America       1       2       1        2        0        1       22
#>               Pi89.199 Pi89.201 Pi89.203 Pi89.205 Pi89.207 Pi89.209 Pi89.213
#> South America        0        0        0        0        0        0        0
#> North America        7        2        1        2        1        3        1

if (FALSE) { # \dontrun{
# Analyze private alleles based on the country of interest:
private_alleles(Pinf, alleles ~ Country)

# Number of observed alleles per locus
private_alleles(Pinf, locus ~ Country, count.alleles = TRUE)

# Get raw number of private alleles per locus.
(pal <- private_alleles(Pinf, locus ~ Country, count.alleles = FALSE))

# Get percentages.
sweep(pal, 2, nAll(Pinf)[colnames(pal)], FUN = "/")

# An example of how these data can be displayed.
library("ggplot2")
Pinfpriv <- private_alleles(Pinf, report = "data.frame")
ggplot(Pinfpriv) + geom_tile(aes(x = population, y = allele, fill = count))
} # }
```
