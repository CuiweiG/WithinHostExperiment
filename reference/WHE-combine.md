# Combine WithinHostExperiment objects by rows or columns

Methods for the
[`combineRows`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
and
[`combineCols`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
generics. `combineRows` combines objects vertically (adding variant
sites); all objects must have the same samples (columns). Samples are
matched by their column names: an object that holds them in another
order is put in the first object's order, and one that holds other
samples is an error naming them. The `colData` and the `metadata` are
the first object's. `combineCols` combines objects horizontally (adding
samples); all objects must have the same variant sites (rows). Sites are
matched by sequence name, position, `ref` and `alt`: an object that
holds them in another order is put in the first object's order, and one
that holds other sites is an error counting them. Objects read from
separate files usually hold different sites; read the files together
with [`readWithinHost`](readWithinHost.md) instead, which takes the
union. QC logs and filters from all objects are merged. The assays are
those of the first object, together with `callerPass` and the strand
counts when any object has them, which are `NA` in the cells of an
object without them. When some objects have the `variantType` column and
others lack it, the rows of the others are given their type from `ref`
and `alt`, as an import does, and `NA` without those columns. Any other
assay that only a later object has is left out, and one that the first
object has and another lacks is an error naming the assay and the
object.

## Usage

``` r
# S4 method for class 'WithinHostExperiment'
combineRows(x, ...)

# S4 method for class 'WithinHostExperiment'
combineCols(x, ..., use.names = TRUE)

# S4 method for class 'WithinHostExperiment'
rbind(..., deparse.level = 1)

# S4 method for class 'WithinHostExperiment'
cbind(..., deparse.level = 1)
```

## Arguments

- x:

  A [`WithinHostExperiment`](WithinHostExperiment.md).

- ...:

  Further [`WithinHostExperiment`](WithinHostExperiment.md) objects to
  combine; for `rbind` and `cbind`, all the objects.

- use.names:

  Accepted for compatibility with the generic. Sites are matched by
  sequence name, position and alleles, not by row name.

- deparse.level:

  Accepted for compatibility with the generic and not used.

## Value

A [`WithinHostExperiment`](WithinHostExperiment.md).

## Details

`rbind` and `cbind` are the methods of `SummarizedExperiment`, which
need the same assays in every object, with one step before them: each
object is given the `callerPass` and strand count assays that any of
them has, as `NA`, and, when another object has the `variantType`
column, its own from `ref` and `alt`. Unlike `combineRows` and
`combineCols`, the two reorder nothing and merge no QC history: samples
or sites held in another order are an error, and the QC log and filters
are the first object's alone. Both are methods of the generics of
BiocGenerics, which the package exports with them: once it is attached,
[`rbind()`](https://rdrr.io/r/base/cbind.html) and
[`cbind()`](https://rdrr.io/r/base/cbind.html) are those generics, which
pass an object without a method of its own to the functions of base R.

## Examples

``` r
data(example_whe)
whe1 <- example_whe[1:10, ]
whe2 <- example_whe[11:nrow(example_whe), ]
merged <- combineRows(whe1, whe2)
nrow(merged) == nrow(example_whe)
#> [1] TRUE

whe_d <- example_whe[, 1]
whe_r <- example_whe[, 2]
merged <- combineCols(whe_d, whe_r)
ncol(merged)
#> [1] 2

## rbind() and cbind() keep the QC log and filters of the first
## object only
nrow(rbind(whe1, whe2))
#> [1] 28
ncol(cbind(whe_d, whe_r))
#> [1] 2
```
