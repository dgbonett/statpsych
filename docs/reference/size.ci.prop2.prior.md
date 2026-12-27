# Sample size for a 2-group proportion difference confidence interval using estimated proportions from a prior study

Computes the sample size required to estimate a difference in population
proportions in a 2-group design with desired confidence interval
precision in applications where an estimated proportion from a prior
study is available. The actual confidence interval width in the planned
study will depend on the value of the estimated proportion in the
planned study. Estimated proportions from a prior study are used to
predict the value of the estimated proportions in the planned study, and
the predicted proportion estimates are then used as planning values in
the sample size computation. The probability that the 1-alpha1
confidence interval for the proportion difference in the planned study
will have a width that is less than the desired width is approximately
1-alpha2 where alpha1 and alpha2 are specified values. Set R = 1 for
equal sample sizes in the planned study. This sample size approach
assumes that the population proportions in the prior study are very
similar to the population proportions in the planned study.

The similar
[size.ci.prop2](https://dgbonett.github.io/statpsych/reference/size.ci.prop2.md)
function uses proportion planning values that are subjective estimates
of the proportion estimates that will be observed in the planned study.

For more details, see Section 1.16 of Bonett (2021, Volume 3)

## Usage

``` r
size.ci.prop2.prior(alpha1, alpha2, p01, p02, n01, n02, w, R)
```

## Arguments

- alpha1:

  alpha level for 1-alpha1 confidence in the planned study

- alpha2:

  alpha level for the 1-alpha2 prediction interval

- p01:

  estimated group 1 proportion in prior study

- p02:

  estimated group 2 proportion in prior study

- n01:

  group 1 sample size in prior study

- n02:

  group 2 sample size in prior study

- w:

  desired confidence interval width

- R:

  n2/n1 ratio in planned study

## Value

Returns the required sample size per group

## References

Bonett DG (2021). *Statistical Methods for Psychologists
https://dgbonett.sites.ucsc.edu/*.

## Examples

``` r
size.ci.prop2.prior(.05, .10, .342, .157, 50, 75, .2, 1)
#>   n1  n2
#>  160 160

# Should return:
#  n1  n2
# 160 160

```
