# Sample size for a mean difference confidence interval using an estimated pooled variance from a prior study

Computes the sample size required to estimate a population mean
difference in a 2-group design with desired confidence interval
precision in applications where an estimated pooled variance from a
prior study is available. The actual confidence interval width in the
planned study will depend on the value of the estimated variance in the
planned study. An estimated pooled variance from a prior study can be
used to compute an upper 1-alpha2 prediction limit for the estimated
pooled variance in the planned study. The upper prediction limit is then
used as the variance planning value. The probability that the 1-alpha1
confidence interval for the population mean difference in the planned
study will have a width that is less than the desired width is
approximately 1-alpha2 where alpha1 and alpha2 are specified values. Set
R = 1 for equal sample sizes in the planned study. For unequal sample
sizes in the planned study, this function assumes equal population
variances. This sample size approach assumes that the population pooled
variance in the prior study is very similar to the population pooled
variance in the planned study.

The similar
[size.ci.mean2](https://dgbonett.github.io/statpsych/reference/size.ci.mean2.md)
function uses an average variance planning value that is a subjective
estimate of the estimated average variance that will be observed in the
planned study.

For more details, see Section 1.31 of Bonett (2021, Volume 1)

## Usage

``` r
size.ci.mean2.prior(alpha1, alpha2, var01, var02, n01, n02, w, R)
```

## Arguments

- alpha1:

  alpha level for 1-alpha1 confidence in the planned study

- alpha2:

  alpha level for the 1-alpha2 prediction interval

- var01:

  estimated group 1 variance in prior study

- var02:

  estimated group 2 variance in prior study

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
size.ci.mean2.prior(.05, .10, 18.35, 24.21, 30, 30, 5, 1)
#>  n1 n2
#>  38 38

# Should return:
# n1  n2
# 38  38

size.ci.mean2.prior(.05, .20, 18.35, 24.21, 30, 30, 5, 1)
#>  n1 n2
#>  34 34

# Should return:
# n1  n2
# 34  34

```
