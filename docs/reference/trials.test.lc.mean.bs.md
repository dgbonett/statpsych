# Sample size for a test of a linear contrast of means in a between-subjects design with a given number of measurement trials

Computes the sample size required to test a linear contrast of
population means with desired power in a between-subjects design where
the response variable is an average from t2 measurement trials. Multiple
measurement trials are often used in studies that measure reaction time,
brain activity, or physical performance. The measurement trials could
also be different raters or alternate forms of a test or questionnaire.

The planning variance is assumed to have been estimated in a pilot study
that used t1 measurement trials. Using a smaller number of trials in the
planned study will require a larger sample size but less time per
participant. This function requires a planning value of the reliability
of a response variable based on t1 measurement trials. If this
reliability is not known, it could be estimated in a pilot study using
Cronbach's alpha.

## Usage

``` r
trials.test.lc.mean.bs(alpha, pow, var, es, rel, t1, t2, v)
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

  number of measurement trials in the pilot study

- t2:

  number of measurement trials in the planned study

- v:

  vector of contrast coefficients

## Value

Returns the required sample size per group

## References

Bonett DG (2026). “Sample size planning for studies with multiple
measurement trials.” *Psychological Methods*, **31**.
[doi:10.1037/met0000856](https://doi.org/10.1037/met0000856) .

## Examples

``` r
v <- c(.5, .5, -.5, -.5)
trials.test.lc.mean.bs(.05, .90, 225, 8.5, .615, 10, 40, v)
#>  Sample size per group
#>                     24

# Should return:
# Sample size per group
#                    24

v <- c(.5, .5, -.5, -.5)
trials.test.lc.mean.bs(.05, .90, 225, 8.5, .615, 10, 20, v)
#>  Sample size per group
#>                     27

# Should return:
# Sample size per group
#                    27

```
