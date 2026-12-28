# Index of Association

Calculate the Index of Association and Standardized Index of
Association.

## Usage

``` r
ia(
  gid,
  sample = 0,
  method = 1,
  quiet = FALSE,
  missing = "ignore",
  plot = TRUE,
  hist = TRUE,
  index = "rbarD",
  valuereturn = FALSE
)

pair.ia(
  gid,
  sample = 0L,
  quiet = FALSE,
  plot = TRUE,
  low = "blue",
  high = "red",
  limits = NULL,
  index = "rbarD",
  method = 1L
)

resample.ia(gid, n = NULL, reps = 999, quiet = FALSE, use_psex = FALSE, ...)

jack.ia(gid, n = NULL, reps = 999, quiet = FALSE)
```

## Arguments

- gid:

  a
  [`adegenet::genind()`](https://rdrr.io/pkg/adegenet/man/new.genind.html)
  or [`genclone()`](genclone-class.md) object.

- sample:

  an integer indicating the number of permutations desired (eg 999).

- method:

  an integer from 1 to 4 indicating the sampling method desired. see
  [`shufflepop()`](shufflepop.md) for details.

- quiet:

  Should the function print anything to the screen while it is
  performing calculations? `TRUE` prints nothing. `FALSE` (default) will
  print the population name and progress bar.

- missing:

  a character string. see [`missingno()`](missingno.md) for details.

- plot:

  When `TRUE` (default), a heatmap of the values per locus pair will be
  plotted (for `pair.ia()`). When `sampling > 0`, different things
  happen with `ia()` and `pair.ia()`. For `ia()`, a histogram for the
  data set is plotted. For `pair.ia()`, p-values are added as text on
  the heatmap.

- hist:

  `logical` Deprecated. Use plot.

- index:

  `character` either "Ia" or "rbarD". If `hist = TRUE`, this indicates
  which index you want represented in the plot (default: "rbarD").

- valuereturn:

  `logical` if `TRUE`, the index values from the reshuffled data is
  returned. If `FALSE` (default), the index is returned with associated
  p-values in a 4 element numeric vector.

- low:

  (for pair.ia) a color to use for low values when \`plot = TRUE\`

- high:

  (for pair.ia) a color to use for low values when \`plot = TRUE\`

- limits:

  (for pair.ia) the limits to be used for the color scale. Defaults to
  \`NULL\`. If you want to use a custom range, supply two numbers
  between -1 and 1, (e.g. \`limits = c(-0.15, 1)\`)

- n:

  an integer specifying the number of samples to be drawn. Defaults to
  `NULL`, which then uses the number of multilocus genotypes.

- reps:

  an integer specifying the number of replicates to perform. Defaults to
  999.

- use_psex:

  a logical. If `TRUE`, the samples will be weighted by the value of
  psex. Defaults to `FALSE`.

- ...:

  arguments passed on to [`psex`](psex.md)

## Value

### for `pair.ia()`

A matrix with two columns and choose(nLoc(gid), 2) rows representing the
values for Ia and rbarD per locus pair.

### If no sampling has occurred:

A named number vector of length 2 giving the Index of Association, "Ia";
and the Standardized Index of Association, "rbarD"

### If there is sampling:

A a named numeric vector of length 4 with the following values:

- Ia - numeric. The index of association.

- p.Ia - A number indicating the p-value resulting from a one-sided
  permutation test based on the number of samples indicated in the
  original call.

- rbarD - numeric. The standardized index of association.

- p.rD - A factor indicating the p-value resulting from a one-sided
  permutation test based on the number of samples indicated in the
  original call.

### If there is sampling and `valureturn = TRUE`

A list with the following elements:

- index The above vector

- samples A data frame with s by 2 column data frame where s is the
  number of samples defined. The columns are for the values of Ia and
  rbarD, respectively.

### resample.ia()

a data frame with the index of association and standardized index of
association in columns. Number of rows represents the number of reps.

## Details

- `ia()` calculates the index of association over all loci in the data
  set.

- `pair.ia()` calculates the index of association in a pairwise manner
  among all loci.

- `resample.ia()` calculates the index of association on a reduced data
  set multiple times to create a distribution, showing the variation of
  values observed at a given sample size (previously `jack.ia()`).

The index of association was originally developed by A.H.D. Brown
analyzing population structure of wild barley (Brown, 1980). It has been
widely used as a tool to detect clonal reproduction within populations .
Populations whose members are undergoing sexual reproduction, whether it
be selfing or out-crossing, will produce gametes via meiosis, and thus
have a chance to shuffle alleles in the next generation. Populations
whose members are undergoing clonal reproduction, however, generally do
so via mitosis. This means that the most likely mechanism for a change
in genotype is via mutation. The rate of mutation varies from species to
species, but it is rarely sufficiently high to approximate a random
shuffling of alleles. The index of association is a calculation based on
the ratio of the variance of the raw number of differences between
individuals and the sum of those variances over each locus . You can
also think of it as the observed variance over the expected variance. If
they are the same, then the index is zero after subtracting one (from
Maynard-Smith, 1993): \$\$I_A = \frac{V_O}{V_E}-1\$\$

Since the distance is more or less a binary distance, any sort of marker
can be used for this analysis. In the calculation, phase is not
considered, and any difference increases the distance between two
individuals. Remember that each column represents a different allele and
that each entry in the table represents the fraction of the genotype
made up by that allele at that locus. Notice also that the sum of the
rows all equal one. Poppr uses this to calculate distances by simply
taking the sum of the absolute values of the differences between rows.

The calculation for the distance between two individuals at a single
locus with *a* allelic states and a ploidy of *k* is as follows (except
for Presence/Absence data):

\$\$ d = \displaystyle \frac{k}{2}\sum\_{i=1}^{a} \mid A\_{i} -
B\_{i}\mid\$\$

To find the total number of differences between two individuals over all
loci, you just take *d* over *m* loci, a value we'll call *D*:

\$\$D = \displaystyle \sum\_{i=1}^{m} d_i \$\$

These values are calculated over all possible combinations of
individuals in the data set, \\{n \choose 2}\\ after which you end up
with \\{n \choose 2}\cdot{}m\\ values of *d* and \\{n \choose 2}\\
values of *D*. Calculating the observed variances is fairly
straightforward (modified from Agapow and Burt, 2001):

\$\$ V_O = \frac{\displaystyle \sum\_{i=1}^{n \choose 2} D\_{i}^2 -
\frac{(\displaystyle\sum\_{i=1}^{n \choose 2} D\_{i})^2}{{n \choose
2}}}{{n \choose 2}}\$\$

Calculating the expected variance is the sum of each of the variances of
the individual loci. The calculation at a single locus, *j* is the same
as the previous equation, substituting values of *D* for *d*:

\$\$ var_j = \frac{\displaystyle \sum\_{i=1}^{n \choose 2} d\_{i}^2 -
\frac{(\displaystyle\sum\_{i=1}^{n \choose 2} d_i)^2}{{n \choose 2}}}{{n
\choose 2}} \$\$

The expected variance is then the sum of all the variances over all *m*
loci:

\$\$ V_E = \displaystyle \sum\_{j=1}^{m} var_j \$\$

Agapow and Burt showed that \\I_A\\ increases steadily with the number
of loci, so they came up with an approximation that is widely used,
\\\bar r_d\\. For the derivation, see the manual for *multilocus*.

\$\$ \bar r_d = \frac{V_O - V_E} {2\displaystyle
\sum\_{j=1}^{m}\displaystyle \sum\_{k \neq
j}^{m}\sqrt{var_j\cdot{}var_k}} \$\$

## Note

`jack.ia()` is deprecated as the name was misleading. Please use
`resample.ia()`

## References

Paul-Michael Agapow and Austin Burt. Indices of multilocus linkage
disequilibrium. *Molecular Ecology Notes*, 1(1-2):101-102, 2001

A.H.D. Brown, M.W. Feldman, and E. Nevo. Multilocus structure of natural
populations of *Hordeum spontaneum*. *Genetics*, 96(2):523-536, 1980.

J M Smith, N H Smith, M O'Rourke, and B G Spratt. How clonal are
bacteria? Proceedings of the National Academy of Sciences,
90(10):4384-4388, 1993.

## See also

[`poppr()`](poppr.md), [`missingno()`](missingno.md),
[`adegenet::import2genind()`](https://rdrr.io/pkg/adegenet/man/import2genind.html),
[`read.genalex()`](read.genalex.md),
[`clonecorrect()`](clonecorrect.md), [`win.ia()`](win.ia.md),
[`samp.ia()`](samp.ia.md)

## Author

Zhian N. Kamvar

## Examples

``` r
data(nancycats)
ia(nancycats)
#>         Ia      rbarD 
#> 0.17207262 0.02178965 

# Pairwise over all loci:
data(partial_clone)
res <- pair.ia(partial_clone)

plot(res, low = "black", high = "green", index = "Ia")


# Resampling
data(Pinf)
resample.ia(Pinf, reps = 99)
#>           Ia      rbarD
#> 1  0.6219091 0.06818525
#> 2  0.6159506 0.06751610
#> 3  0.6765042 0.07412505
#> 4  0.6501530 0.07129541
#> 5  0.7222774 0.08245087
#> 6  0.6300040 0.06881345
#> 7  0.8268980 0.09101943
#> 8  0.6028000 0.06908922
#> 9  0.6503509 0.07165556
#> 10 0.6903909 0.07536046
#> 11 0.6034168 0.06601336
#> 12 0.6014697 0.06567982
#> 13 0.7664038 0.08760574
#> 14 0.6067145 0.06632250
#> 15 0.5709692 0.06223764
#> 16 0.8277999 0.09050976
#> 17 0.6946858 0.07624953
#> 18 0.6317884 0.07214740
#> 19 0.6992484 0.07647052
#> 20 0.5806174 0.06669342
#> 21 0.6845793 0.07532279
#> 22 0.5837276 0.06414892
#> 23 0.7286204 0.07984494
#> 24 0.5817118 0.06349748
#> 25 0.6171022 0.06746714
#> 26 0.6521928 0.07165086
#> 27 0.7242346 0.07935317
#> 28 0.8322954 0.09608854
#> 29 0.6750539 0.07394553
#> 30 0.6802308 0.07507986
#> 31 0.5149566 0.05617062
#> 32 0.6660362 0.07286511
#> 33 0.6805595 0.07460961
#> 34 0.8041098 0.09211913
#> 35 0.6872993 0.07515041
#> 36 0.5477988 0.05977198
#> 37 0.7204369 0.07881676
#> 38 0.7857356 0.09067390
#> 39 0.5413270 0.05918899
#> 40 0.5853921 0.06397210
#> 41 0.8274237 0.09510906
#> 42 0.6350988 0.06940898
#> 43 0.7235288 0.07908580
#> 44 0.8515369 0.09336886
#> 45 0.6826312 0.07512297
#> 46 0.7202520 0.07910932
#> 47 0.7824862 0.08598349
#> 48 0.5852223 0.06450052
#> 49 0.7446582 0.08171797
#> 50 0.5844979 0.06396034
#> 51 0.7337855 0.08391773
#> 52 0.8488224 0.09315318
#> 53 0.7037535 0.07695476
#> 54 0.5502992 0.06011421
#> 55 0.6453288 0.07053350
#> 56 0.6543719 0.07140983
#> 57 0.6989404 0.08019646
#> 58 0.6645329 0.07288091
#> 59 0.6872322 0.07530424
#> 60 0.5877308 0.06441684
#> 61 0.7215015 0.07912714
#> 62 0.7047719 0.08089192
#> 63 0.4820252 0.05251697
#> 64 0.6217558 0.06791137
#> 65 0.7174643 0.07875762
#> 66 0.8055066 0.08859553
#> 67 0.6668155 0.07302426
#> 68 0.6509034 0.07119260
#> 69 0.6165691 0.06722342
#> 70 0.5350827 0.05843211
#> 71 0.6266642 0.06848722
#> 72 0.7172085 0.08204352
#> 73 0.5984471 0.06571857
#> 74 0.7519670 0.08617009
#> 75 0.7231544 0.07940441
#> 76 0.7057696 0.07748648
#> 77 0.5845637 0.06395685
#> 78 0.6513775 0.07121698
#> 79 0.7879939 0.08682508
#> 80 0.6101092 0.06670986
#> 81 0.7095420 0.07736404
#> 82 0.7153403 0.07841350
#> 83 0.5579795 0.06117513
#> 84 0.6827568 0.07465568
#> 85 0.6080930 0.06660974
#> 86 0.6571070 0.07164607
#> 87 0.7287269 0.08325413
#> 88 0.7746536 0.08890222
#> 89 0.5802654 0.06329961
#> 90 0.5773191 0.06313924
#> 91 0.5420956 0.05930157
#> 92 0.6609634 0.07293851
#> 93 0.5171797 0.05648366
#> 94 0.6124844 0.06695921
#> 95 0.5248791 0.05729169
#> 96 0.7773103 0.08511878
#> 97 0.5690345 0.06205786
#> 98 0.7471741 0.08251583
#> 99 0.6077947 0.06645292

if (FALSE) { # \dontrun{

# Pairwise IA with p-values (this will take about a minute)
res <- pair.ia(partial_clone, sample = 999)
head(res)

# Plot the results of resampling rbarD.
library("ggplot2")
Pinf.resamp <- resample.ia(Pinf, reps = 999)
ggplot(Pinf.resamp[2], aes(x = rbarD)) +
  geom_histogram() +
  geom_vline(xintercept = ia(Pinf)[2]) +
  geom_vline(xintercept = ia(clonecorrect(Pinf))[2], linetype = 2) +
  xlab(expression(bar(r)[d]))

# Get the indices back and plot the distributions.
nansamp <- ia(nancycats, sample = 999, valuereturn = TRUE)

plot(nansamp, index = "Ia")
plot(nansamp, index = "rbarD")

# You can also adjust the parameters for how large to display the text
# so that it's easier to export it for publication/presentations.
library("ggplot2")
plot(nansamp, labsize = 5, linesize = 2) +
  theme_bw() +                                      # adding a theme
  theme(text = element_text(size = rel(5))) +       # changing text size
  theme(plot.title = element_text(size = rel(4))) + # changing title size
  ggtitle("Index of Association of nancycats")      # adding a new title

# Get the index for each population.
lapply(seppop(nancycats), ia)
# With sampling
lapply(seppop(nancycats), ia, sample = 999)

# Plot pairwise ia for all populations in a grid with cowplot
# Set up the library and data
library("cowplot")
data(monpop)
splitStrata(monpop) <- ~Tree/Year/Symptom
setPop(monpop)      <- ~Tree

# Need to set up a list in which to store the plots.
plotlist        <- vector(mode = "list", length = nPop(monpop))
names(plotlist) <- popNames(monpop)

# Loop throgh the populations, calculate pairwise ia, plot, and then
# capture the plot in the list
for (i in popNames(monpop)){
  x <- pair.ia(monpop[pop = i], limits = c(-0.15, 1)) # subset, calculate, and plot
  plotlist[[i]] <- ggplot2::last_plot() # save the last plot
}

# Use the plot_grid function to plot.
plot_grid(plotlist = plotlist, labels = paste("Tree", popNames(monpop)))

} # }
```
