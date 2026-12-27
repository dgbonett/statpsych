# Sample size for a test of a within-subjects mean linear contrast for a given number of measurement trials

Computes the sample size required to test a linear contrast of
population means with desired power in a within-subjects design where
the response variable is an average from t2 trials. Multiple measurement
trials are often used in studies that measure reaction time, brain
activity, or physical performance. The measurement trials could also be
different raters or alternate forms of a test or questionnaire.

The planning variance is assumed to have been estimated in a pilot study
that used t1 measurement trials. Using a smaller number of trials in the
planned study will require a larger sample size but less time per
participant. This function requires a planning value of the reliability
of a response variable based on t1 measurement trials. If this
reliability is not known, it could be estimated in a pilot study using
Cronbach's alpha.

## Usage

``` r
trials.test.lc.mean.ws(alpha, pow, var, es, cor, rel, t1, t2, q)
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

  planning value of linear contrast of means

- cor:

  planning value of average correlation among average scores of t1
  trials

- rel:

  reliability of an average score of t1 trials

- t1:

  number of measurement trials in the pilot study

- t2:

  number of measurement trials in the planned study

- q:

  vector of contrast coefficients

## Value

Returns the required sample size

## References

Bonett DG (2026). “Sample size planning for studies with multiple
measurement trials.” *Psychological Methods*, **31**.
[doi:10.1037/met0000856](https://doi.org/10.1037/met0000856) .

## Examples

``` r
q <- c(.5, .5, -.5, -.5)
trials.test.lc.mean.ws(.05, .90, 50.7, 2, .85, .95, 80, 40, q)
#>  Sample size
#>           29

# Should return:
# Sample size
#          29

q <- c(.5, .5, -.5, -.5)
trials.test.lc.mean.ws(.05, .90, 50.7, 2, .85, .95, 80, 120, q)
#>  Sample size
#>           20

# Should return:
# Sample size
#          20

```
