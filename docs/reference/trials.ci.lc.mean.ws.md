# Sample size for a within-subjects linear contrast confidence interval for a given number of measurement trials

Computes the sample size required to test a linear contrast of
population means with desired confidence interval precision in a
within-subjects design where the response variable is an average from t2
measurement trials. Multiple measurement trials are often used in
studies that measure reaction time, brain activity, or physical
performance. The measurement trials could also be different raters or
alternate forms of a test or questionnaire.

The planning variance is assumed to have been estimated in a pilot study
that used t1 measurement trials. Using a smaller number of trials in the
planned study will require a larger sample size but less time per
participant. This function requires a planning value of the reliability
of a response variable based on t1 measurement trials. If this
reliability is not known, it could be estimated in a pilot study using
Cronbach's alpha.

## Usage

``` r
trials.ci.lc.mean.ws(alpha, var, cor, w, rel, t1, t2, q)
```

## Arguments

- alpha:

  alpha level for 1-alpha confidence

- var:

  planning value of within-group variance for an average score of t1
  trials

- cor:

  planning value of average correlation among average scores of t1
  trials

- w:

  desired confidence interval width

- rel:

  reliability of an average score of t1 trials

- t1:

  number of measurement trials in the pilot study

- t2:

  number of measurement trials in the planned study

- q:

  vector of within-subjects contrast coefficients

## Value

Returns the required sample size

## References

Bonett DG (2026). “Sample size planning for studies with multiple
measurement trials.” *Psychological Methods*, **31**.
[doi:10.1037/met0000856](https://doi.org/10.1037/met0000856) .

## Examples

``` r
q <- c(1, -1, -1, 1)
trials.ci.lc.mean.ws(.05, 265, .8, 10, .87, 30, 40, q)
#>  Sample size
#>           30

# Should return:
# Sample size
#          30

q <- c(1, -1, -1, 1)
trials.ci.lc.mean.ws(.05, 265, .8, 10, .87, 30, 20, q)
#>  Sample size
#>           46

# Should return:
# Sample size
#          46

```
