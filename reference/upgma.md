# UPGMA

UPGMA clustering. Just a wrapper function around
[`hclust`](https://rdrr.io/r/stats/hclust.html).

## Usage

``` r
upgma(d)
```

## Arguments

- d:

  A distance matrix.

## Value

A phylogenetic tree of class `phylo`.

## See also

[`hclust`](https://rdrr.io/r/stats/hclust.html),
[`as.phylo`](https://rdrr.io/pkg/ape/man/as.phylo.html)

## Author

Klaus Schliep <klaus.schliep@gmail.com>

## Examples

``` r

library(ape)
#> 
#> Attaching package: ‘ape’
#> The following objects are masked from ‘package:igraph’:
#> 
#>     degree, edges, mst, ring
data(woodmouse)
dm <- dist.dna(woodmouse)
tree <- upgma(dm)
plot(tree)

```
