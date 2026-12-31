# Worm Plot of Randomized Quantile Residuals

Detrended normal Q-Q plot (van Buuren and Fredriks, 2001) of the
randomized quantile residuals of a fitted model.

## Usage

``` r
wormplot(object, seed = 123L, plot = TRUE, ...)

# S3 method for class 'lagrangereg'
wormplot(object, seed = 123L, plot = TRUE, ...)
```

## Arguments

- object:

  Fitted model of class `"lagrangereg"`.

- seed:

  Seed of the randomization (default 123), passed to
  [`set.seed()`](https://rdrr.io/r/base/Random.html); the state of the
  generator is restored at the end, with the exception given in
  [residuals()](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md).
  `NULL` continues the random number stream of the session.

- plot:

  Logical; if `TRUE` (default), draws the plot.

- ...:

  Graphical parameters passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html);
  `xlab`, `ylab` and `main` are set by the function and cannot be given.

## Value

Invisibly, a data frame with columns `theoretical` (\\z_i\\) and
`deviation` (\\r\_{(i)} - z_i\\).

## Details

With the ordered residuals \\r\_{(i)}\\ of
`residuals(object, type = "quantile", seed = seed)` and \\z_i =
\Phi^{-1}\\p_i\\\\, where \\p_i\\ are the points of
[`stats::ppoints()`](https://rdrr.io/r/stats/ppoints.html), the plot
shows \\r\_{(i)} - z_i\\ against \\z_i\\, with a dashed line at zero. A
model that describes the data gives points scattered around that line.
No pointwise bands are drawn. See
[lagrangereg-methods](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
for the residuals.

## References

van Buuren, S. and Fredriks, M. (2001). Worm plot: a simple diagnostic
device for modelling growth reference curves. *Statistics in Medicine*,
20(8), 1259-1277. [doi:10.1002/sim.746](https://doi.org/10.1002/sim.746)

Gange, S. J., Munoz, A., Saez, M. and Alonso, J. (1996). Use of the
beta-binomial distribution to model the effect of policy changes on
appropriateness of hospital stays. *Applied Statistics*, 45(3), 371-382.
[doi:10.2307/2986094](https://doi.org/10.2307/2986094)

## Examples

``` r
set.seed(1)
y <- rnbinom(100, mu = 3, size = 2)
fit <- lkdreg(y ~ 1, family = "GPD")
fit$convergence
#> [1] 0
w <- wormplot(fit)

head(w)
#>   theoretical   deviation
#> 1   -2.575829 -1.10772983
#> 2   -2.170090  0.16426782
#> 3   -1.959964 -0.01640110
#> 4   -1.811911  0.03771683
#> 5   -1.695398 -0.00166686
#> 6   -1.598193  0.08215039

# Inappropriate hospital days (Gange et al., 1996)
if (requireNamespace("gamlss.data", quietly = TRUE)) {
  data("aep", package = "gamlss.data")
  f <- cbind(noinap, los - noinap) ~ ward + year + loglos
  bin <- qpdreg(f, data = aep, family = "Binomial")
  qbd <- qpdreg(f, data = aep)
  print(c(bin$convergence, qbd$convergence))
  op <- par(mfrow = c(1, 2))
  wormplot(bin)
  wormplot(qbd)
  par(op)
}
#> [1] 0 0

```
