# Perform bootstrap statistics, calculate, and plot confidence intervals.

This function is for calculating bootstrap statistics and their
confidence intervals. It is important to note that the calculation of
confidence intervals is not perfect (See Details). Please be cautious
when interpreting the results.

## Usage

``` r
diversity_ci(
  tab,
  n = 1000,
  n.boot = 1L,
  ci = 95,
  total = TRUE,
  rarefy = FALSE,
  n.rare = 10,
  plot = TRUE,
  raw = TRUE,
  center = TRUE,
  ...
)
```

## Arguments

- tab:

  a
  [`adegenet::genind()`](https://rdrr.io/pkg/adegenet/man/new.genind.html),
  [`genclone()`](genclone-class.md), [`snpclone()`](genclone-class.md),
  OR a matrix produced from [`mlg.table()`](mlg.md).

- n:

  an integer defining the number of bootstrap replicates (defaults to
  1000).

- n.boot:

  an integer specifying the number of samples to be drawn in each
  bootstrap replicate. If `n.boot` \< 2 (default), the number of samples
  drawn for each bootstrap replicate will be equal to the number of
  samples in the data set. See Details.

- ci:

  the percent for confidence interval.

- total:

  argument to be passed on to [`mlg.table()`](mlg.md) if `tab` is a
  genind object.

- rarefy:

  if `TRUE`, bootstrapping will be performed on the smallest population
  size or the value of `n.rare`, whichever is larger. Defaults to
  `FALSE`, indicating that bootstrapping will be performed respective to
  each population size.

- n.rare:

  an integer specifying the smallest size at which to resample data.
  This is only used if `rarefy = TRUE`.

- plot:

  If `TRUE` (default), boxplots will be produced for each population,
  grouped by statistic. Colored dots will indicate the observed
  value.This plot can be retrieved by using `p <- last_plot()` from the
  ggplot2 package.

- raw:

  if `TRUE` (default) a list containing three elements will be returned

- center:

  if `TRUE` (default), the confidence interval will be centered around
  the observed statistic. Otherwise, if `FALSE`, the confidence interval
  will be bias-corrected normal CI as reported from
  [`boot::boot.ci()`](https://rdrr.io/pkg/boot/man/boot.ci.html)

- ...:

  parameters to be passed on to
  [`boot::boot()`](https://rdrr.io/pkg/boot/man/boot.html) and
  [`diversity_stats()`](diversity_stats.md)

## Value

### raw = TRUE

- **obs** a matrix with observed statistics in columns, populations in
  rows

- **est** a matrix with estimated statistics in columns, populations in
  rows

- **CI** an array of 3 dimensions giving the lower and upper bound, the
  index measured, and the population.

- **boot** a list containing the output of
  [`boot::boot()`](https://rdrr.io/pkg/boot/man/boot.html) for each
  population.

### raw = FALSE

a data frame with the statistic observations, estimates, and confidence
intervals in columns, and populations in rows. Note that the confidence
intervals are converted to characters and rounded to three decimal
places.

## Details

### Bootstrapping

For details on the bootstrapping procedures, see
[`diversity_boot()`](diversity_boot.md). Default bootstrapping is
performed by sampling **N** samples from a multinomial distribution
weighted by the relative multilocus genotype abundance per population
where **N** is equal to the number of samples in the data set. If
**n.boot** \> 2, then **n.boot** samples are taken at each bootstrap
replicate. When `rarefy = TRUE`, then samples are taken at the smallest
population size without replacement. This will provide confidence
intervals for all but the smallest population.

### Confidence intervals

Confidence intervals are derived from the function
[`boot::norm.ci()`](https://rdrr.io/pkg/boot/man/norm.ci.html). This
function will attempt to correct for bias between the observed value and
the bootstrapped estimate. When `center = TRUE` (default), the
confidence interval is calculated from the bootstrapped distribution and
centered around the bias-corrected estimate as prescribed in Marcon
(2012). This method can lead to undesirable properties, such as the
confidence interval lying outside of the maximum possible value. For
rarefaction, the confidence interval is simply determined by calculating
the percentiles from the bootstrapped distribution. If you want to
calculate your own confidence intervals, you can use the results of the
permutations stored in the `$boot` element of the output.

### Rarefaction

Rarefaction in the sense of this function is simply sampling a subset of
the data at size **n.rare**. The estimates derived from this method have
straightforward interpretations and allow you to compare diversity
across populations since you are controlling for sample size.

### Plotting

Results are plotted as boxplots with point estimates. If there is no
rarefaction applied, confidence intervals are displayed around the point
estimates. The boxplots represent the actual values from the
bootstrapping and will often appear below the estimates and confidence
intervals.

## Note

### Confidence interval calculation

Almost all of the statistics supplied here have a maximum when all
genotypes are equally represented. This means that bootstrapping the
samples will always be downwardly biased. In many cases, the confidence
intervals from the bootstrapped distribution will fall outside of the
observed statistic. The reported confidence intervals here are reported
by assuming the variance of the bootstrapped distribution is the same as
the variance around the observed statistic. As different statistics have
different properties, there will not always be one clear method for
calculating confidence intervals. A suggestion for correction in
Shannon's index is to center the CI around the observed statistic
(Marcon, 2012), but there are theoretical limitations to this. For
details, see <https://stats.stackexchange.com/q/156235/49413>.

### User-defined functions

While it is possible to use custom functions with this, there are three
important things to remember when using these functions:

    1. The function must return a single value.
    2. The function must allow for both matrix and vector inputs
    3. The function name cannot match or partially match any arguments
    from [boot::boot()]

Anonymous functions are okay  
(e.g. `function(x) vegan::rarefy(t(as.matrix(x)), 10)`).

## References

Marcon, E., Herault, B., Baraloto, C. and Lang, G. (2012). The
Decomposition of Shannon’s Entropy and a Confidence Interval for Beta
Diversity. *Oikos* 121(4): 516-522.

## See also

[`diversity_boot()`](diversity_boot.md)
[`diversity_stats()`](diversity_stats.md) [`poppr()`](poppr.md)
[`boot::boot()`](https://rdrr.io/pkg/boot/man/boot.html)
[`boot::norm.ci()`](https://rdrr.io/pkg/boot/man/norm.ci.html)
[`boot::boot.ci()`](https://rdrr.io/pkg/boot/man/boot.ci.html)

## Author

Zhian N. Kamvar

## Examples

``` r
library(poppr)
data(Pinf)
diversity_ci(Pinf, n = 100L)
#> 
#> Confidence Intervals have been centered around observed statistic.
#> Please see ?diversity_ci for details.
#> Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
#> ℹ Please use tidy evaluation idioms with `aes()`.
#> ℹ See also `vignette("ggplot2-in-packages")` for more information.
#> ℹ The deprecated feature was likely used in the poppr package.
#>   Please report the issue at <https://github.com/grunwaldlab/poppr/issues/>.

#> $obs
#>                Index
#> Pop                    H        G    lambda       E.5
#>   South America 3.267944 23.29032 0.9570637 0.8825297
#>   North America 3.687013 34.90909 0.9713542 0.8711297
#>   Total         4.188215 57.78125 0.9826933 0.8748360
#> 
#> $est
#>                Index
#> Pop                    H        G    lambda       E.5
#>   South America 2.851370 15.11105 0.9326454 0.8577247
#>   North America 3.168414 20.54172 0.9505122 0.8517970
#>   Total         3.722651 35.67644 0.9717117 0.8554276
#> 
#> $CI
#> , , Pop = South America
#> 
#>         Index
#> CI              H        G    lambda       E.5
#>   2.5 %  3.048272 19.38546 0.9391246 0.8050557
#>   97.5 % 3.487617 27.19519 0.9750028 0.9600038
#> 
#> , , Pop = North America
#> 
#>         Index
#> CI              H        G    lambda       E.5
#>   2.5 %  3.490920 29.77672 0.9586742 0.7877403
#>   97.5 % 3.883106 40.04146 0.9840342 0.9545192
#> 
#> , , Pop = Total
#> 
#>         Index
#> CI              H        G    lambda       E.5
#>   2.5 %  4.048701 51.19215 0.9772231 0.8123699
#>   97.5 % 4.327728 64.37035 0.9881635 0.9373021
#> 
#> 
#> $boot
#> $boot$`South America`
#> 
#> PARAMETRIC BOOTSTRAP
#> 
#> 
#> Call:
#> boot::boot(data = xi, statistic = boot_stats, R = n, sim = "parametric", 
#>     ran.gen = rg, mle = mle, H = H, G = G, lambda = lambda, E5 = E5)
#> 
#> 
#> Bootstrap Statistics :
#>       original      bias    std. error
#> t1*  3.2679442 -0.41657385 0.112079945
#> t2* 23.2903226 -8.17926912 1.992315500
#> t3*  0.9570637 -0.02441828 0.009152788
#> t4*  0.8825297 -0.02480504 0.039528292
#> 
#> $boot$`North America`
#> 
#> PARAMETRIC BOOTSTRAP
#> 
#> 
#> Call:
#> boot::boot(data = xi, statistic = boot_stats, R = n, sim = "parametric", 
#>     ran.gen = rg, mle = mle, H = H, G = G, lambda = lambda, E5 = E5)
#> 
#> 
#> Bootstrap Statistics :
#>       original       bias    std. error
#> t1*  3.6870132  -0.51859951  0.10004935
#> t2* 34.9090909 -14.36736961  2.61860310
#> t3*  0.9713542  -0.02084201  0.00646951
#> t4*  0.8711297  -0.01933272  0.04254644
#> 
#> $boot$Total
#> 
#> PARAMETRIC BOOTSTRAP
#> 
#> 
#> Call:
#> boot::boot(data = xi, statistic = boot_stats, R = n, sim = "parametric", 
#>     ran.gen = rg, mle = mle, H = H, G = G, lambda = lambda, E5 = E5)
#> 
#> 
#> Bootstrap Statistics :
#>       original       bias    std. error
#> t1*  4.1882146  -0.46556382 0.071181590
#> t2* 57.7812500 -22.10480783 3.361846273
#> t3*  0.9826933  -0.01098161 0.002790969
#> t4*  0.8748360  -0.01940844 0.031871045
#> 
#> 
if (FALSE) { # \dontrun{
# With pretty results
diversity_ci(Pinf, n = 100L, raw = FALSE)

# This can be done in a parallel fasion (OSX uses "multicore", Windows uses "snow")
system.time(diversity_ci(Pinf, 10000L, parallel = "multicore", ncpus = 4L))
system.time(diversity_ci(Pinf, 10000L))

# We often get many requests for a clonal fraction statistic. As this is
# simply the number of observed MLGs over the number of samples, we
# recommended that people calculate it themselves. With this function, you
# can add it in:

CF <- function(x){
 x <- drop(as.matrix(x))
 if (length(dim(x)) > 1){
   res <- rowSums(x > 0)/rowSums(x)
 } else {
   res <- sum(x > 0)/sum(x)
 }
 return(res)
}
# Show pretty results

diversity_ci(Pinf, 1000L, CF = CF, center = TRUE, raw = FALSE)
diversity_ci(Pinf, 1000L, CF = CF, rarefy = TRUE, raw = FALSE)
} # }
```
