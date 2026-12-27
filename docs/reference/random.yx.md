# Generates random bivariate normal scores

Generates a random sample of y scores and x scores from a bivariate
normal distributions with specified population means, standard
deviations, and correlation. This function is useful for generating
hypothetical data for classroom demonstrations.

## Usage

``` r
random.yx(n, my, mx, sdy, sdx, cor, dec)
```

## Arguments

- n:

  sample size

- my:

  population mean of y scores

- mx:

  population mean of x scores

- sdy:

  population standard deviation of y scores

- sdx:

  population standard deviation of x scores

- cor:

  population correlation between x and y

- dec:

  number of decimal points

## Value

Returns n pairs of y and x scores

## Examples

``` r
random.yx(10, 50, 20, 4, 2, .5, 1)
#>       y    x
#> 1  47.2 17.6
#> 2  49.4 18.1
#> 3  42.3 18.8
#> 4  46.5 20.4
#> 5  43.0 18.2
#> 6  44.5 18.0
#> 7  53.4 19.7
#> 8  41.6 15.7
#> 9  43.3 16.2
#> 10 49.9 20.9

# Should return: 
#        y    x
#  1  50.3 21.6
#  2  52.0 21.6
#  3  53.0 22.7
#  4  46.9 21.3
#  5  56.3 23.8
#  6  50.4 20.3
#  7  44.6 19.9
#  8  49.9 18.3
#  9  49.4 18.5
# 10  42.3 20.2
 
```
