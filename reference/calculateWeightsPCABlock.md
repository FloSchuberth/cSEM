# Internal: PCA weights

Weights of the first principal component of a block

## Usage

``` r
calculateWeightsPCABlock(
   .S = args_default()$.S 
   )
```

## Arguments

- .S:

  The (K x K) empirical indicator correlation matrix.

## Value

A numeric vector of weights for the indicators of the block, scaled such
that the composite has unit variance.
