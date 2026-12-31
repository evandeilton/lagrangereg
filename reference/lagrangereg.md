# Fit a Lagrangian or Quasi-Probability Regression Model

Calls
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
for the families of bounded counts (`"QBD2"`, `"QPD2"`,
`"BetaBinomial"`, `"Binomial"`) and
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
for the families of unbounded counts (`"LKD"`, `"GPD"`, `"NB1"`,
`"Poisson"`).

## Usage

``` r
lagrangereg(
  formula,
  data,
  family = c("QBD2", "QPD2", "BetaBinomial", "Binomial", "LKD", "GPD", "NB1", "Poisson"),
  ...
)
```

## Arguments

- formula:

  Model formula of the mean submodel, with a
  `cbind(successes, failures)` response for bounded counts.

- data:

  Optional data frame, list or environment with the variables, as in
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
  and
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md).

- family:

  Family name (default `"QBD2"`, for bounded counts).

- ...:

  Further arguments of
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
  or
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md).

## Value

The value of
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
(class `c("qpdreg", "lagrangereg")`) or of
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
(class `c("lkdreg", "lagrangereg")`).

## Details

The models, links and estimation are described in
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
and
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md).
The arguments are passed on as written and evaluated in the environment
of the caller, so that `subset`, `na.action` and `offset` work as in
these functions. The component `call` of the result is the call of
`lagrangereg()`, and
[`stats::update()`](https://rdrr.io/r/stats/update.html) applies to it.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhauser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Paul, S. R. (1982). Analysis of proportions of affected foetuses in
teratological experiments. *Biometrics*, 38(2), 361-370.
[doi:10.2307/2530450](https://doi.org/10.2307/2530450)

## Examples

``` r
set.seed(1)
y <- rnbinom(100, mu = 3, size = 2)
fit <- lagrangereg(y ~ 1, data = data.frame(y = y), family = "GPD")
class(fit)
#> [1] "lkdreg"      "lagrangereg"
c(code = fit$convergence, logLik = fit$logLik)
#>      code    logLik 
#>    0.0000 -191.5683 
update(fit, family = "NB1")$logLik
#> [1] -191.8526

# Rabbit fetus data (Paul, 1982)
if (requireNamespace("aod", quietly = TRUE)) {
  data("rabbits", package = "aod")
  qbd <- lagrangereg(cbind(y, n - y) ~ group, data = rabbits)
  print(qbd)
  print(qbd$convergence)
}
#> Lagrangian / Quasi-Probability Regression Model
#> Family: QBD2   
#> Call:
#> lagrangereg(formula = cbind(y, n - y) ~ group, data = rabbits)
#> 
#> Mean coefficients:
#> (Intercept)       groupH       groupL       groupM  
#>    -1.81794      0.58576     -0.06434      1.18999  
#> 
#> Dispersion coefficients:
#> (Intercept)  
#>       1.503  
#> 
#> Log-likelihood: -129.6644 on 5 df | AIC: 269.33 | BIC: 281.48
#> [1] 0
```
