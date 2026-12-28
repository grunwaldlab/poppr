# Bootgen object

An internal object used for bootstrapping. Not intended for user
interaction.

## Slots

- `type`:

  a character denoting Codominant ("codom") or Dominant data ("P/A")

- `ploidy`:

  an integer denoting the ploidy of the data set. (\>=1)

- `alllist`:

  a list with numeric vectors, each representing a different locus where
  each element in the vector represents the index for a specific allele.

- `names`:

  a vector containing names of the observed samples.

## Extends

Virtual Class
`"`[`gen`](https://rdrr.io/pkg/adegenet/man/virClasses.html)`"`.

## Author

Zhian N. Kamvar
