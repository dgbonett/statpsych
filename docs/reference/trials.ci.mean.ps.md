# Sample size for a paired-samples mean difference confidence interval with a given number of measurement trials

Computes the sample size required to estimate a difference in population
means with desired confidence interval precision in a paired-samples
design where the response variable is an average from t2 measurement
trials. Multiple measurement trials are often used in studies that
measure reaction time, brain activity, or physical performance. The
measurement trials could also be different raters or alternate forms of
a test or questionnaire.

The planning variance is assumed to have been estimated in a pilot study
that used t1 measurement trials. Using a smaller number of trials in the
planned study will require a larger sample size but less time per
participant. This function requires a planning value of the reliability
of a response variable based on t1 measurement trials. If this
reliability is not known, it could be estimated in a pilot study using
Cronbach's alpha.

## Usage

``` r
trials.ci.mean.ps(alpha, var, cor, w, rel, t1, t2)
```

## Arguments

- alpha:

  alpha level for 1-alpha confidence

- var:

  planning value of variance for an average score of t1 trials

- cor:

  planning value of correlation for paired average scores of t1 trials

- w:

  desired confidence interval width

- rel:

  reliability of an average score of t1 trials

- t1:

  number of measurement trials in the pilot study

- t2:

  number of measurement trials in the planned study

## Value

Returns the required sample size

## References

Bonett DG (2026). “Sample size planning for studies with multiple
measurement trials.” *Psychological Methods*, **31**.
[doi:10.1037/met0000856](https://doi.org/10.1037/met0000856) .

## Examples

``` r
trials.ci.mean.ps(.05, 23550, .427, 100, .402, 20, 30)
#>  Sample size
#>           29

# Should return:
# Sample size
#          29

trials.ci.mean.ps(.05, 23550, .427, 100, .402, 20, 50)
#>  Sample size
#>           18

# Should return:
# Sample size
#          18

```
