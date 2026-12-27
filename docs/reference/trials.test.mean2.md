# Sample size for a test of a 2-group mean difference with a given number of measurement trials

Computes the sample size required to test a difference in population
means with desired power in a 2-group design where the response variable
is an average from t2 measurement trials. Multiple measurement trials
are often used in studies that measure reaction time, brain activity, or
physical performance. The measurement trials could also be different
raters or alternate forms of a test or questionnaire.

The planning variance is assumed to have been estimated in a pilot study
that used t1 measurement trials. Using a smaller number of trials in the
planned study will require a larger sample size but less time per
participant. This function requires a planning value of the reliability
of a response variable based on t1 measurement trials. If this
reliability is not known, it could be estimated in a pilot study using
Cronbach's alpha. Set R = 1 for equal sample sizes.

## Usage

``` r
trials.test.mean2(alpha, pow, var, es, rel, t1, t2, R)
```

## Arguments

- alpha:

  alpha level for hypothesis test

- pow:

  desired power

- var:

  planning value of within-group variance for an average score of t1
  trials

- es:

  planning value of mean difference

- rel:

  reliability of an average score of t1 trials

- t1:

  number of measurement trials in the prior study

- t2:

  number of measurement trials in the planned study

- R:

  n2/n1 ratio

## Value

Returns the required sample size per group

## References

Bonett DG (2026). “Sample size planning for studies with multiple
measurement trials.” *Psychological Methods*, **31**.
[doi:10.1037/met0000856](https://doi.org/10.1037/met0000856) .

## Examples

``` r
trials.test.mean2(.05, .95, 100, 10, .824, 40, 30, 1)
#>  n1 n2
#>  29 29

# Should return:
# n1 n2
# 29 29

trials.test.mean2(.05, .95, 100, 10, .824, 40, 60, 1)
#>  n1 n2
#>  26 26

# Should return:
# n1 n2
# 26 26

```
