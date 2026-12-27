# Confidence limits for variance, pooled variance, or residual variance

Computes two-sided or one-sided confidence limit(s) for a one-group
variance, a pooled variance from two or more independent groups, or a
residual variance from a linear model. The function requires an estimate
of the variance and the degrees of freedom (df) for the variance. For a
one-group variance df = n - 1, for a pooled variance df = n - k where k
is the number of groups, and for a residual variance df = n - s - 1
where s is the number of predictor variables and n is the sample size.
This function should be used only if the data appear to come from an
approximate normal or mildly platykurtic distribution.

## Usage

``` r
ci.var(alpha, var, df, type)
```

## Arguments

- alpha:

  alpha value for upper 1-alpha confidence

- var:

  estimated variance

- df:

  degrees of freedom

- type:

  - set to 1 for two-sided confidence interval

  - set to 2 for one-sided upper confidence limit

  - set to 3 for one-sided lower confidence limit

## Value

Returns two-sided or one-sided confidence limit(s) of a population
variance

## References

Bonett DG (2021). *Statistical Methods for Psychologists
https://dgbonett.sites.ucsc.edu/*.

## Examples

``` r
ci.var(.05, 15.2, 98, 2)
#>        UL
#>  19.55785

# Should return:
#       UL
# 19.55785

ci.var(.05, 15, 98, 1)
#>        LL      UL
#>  11.54915 20.2756

# Should return:
#        LL      UL
#  11.70314 20.54594
 
```
