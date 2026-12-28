# Process a list of files with poppr

poppr.all is a wrapper function that will loop through a list of files
from the working directory, execute \[poppr()\], and concatenate the
output into one data frame.

## Usage

``` r
poppr.all(filelist, ...)
```

## Arguments

- filelist:

  a list of files in the current working directory

- ...:

  arguments passed on to poppr

## Value

see \[poppr()\]

## See also

\[poppr()\], \[getfile()\]

## Author

Zhian N. Kamvar

## Examples

``` r
if (FALSE) { # \dontrun{
# Obtain a list of fstat files from a directory.
x <- getfile(multi=TRUE, pattern="^.+?dat$")

# run the analysis on each file.
poppr.all(file.path(x$path, x$files))
} # }
```
