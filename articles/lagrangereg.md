# Regression for counts with lagrangereg

This vignette fits regression models to unbounded and to bounded counts,
compares nested models and shows how to read the convergence code of a
fit.
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
covers counts 0, 1, 2, … with the Poisson, generalized Poisson, negative
binomial type 1 and Lagrangian Katz families.
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
covers a number of successes out of a known number of trials with the
binomial, beta-binomial, quasi-binomial type II and quasi-Polya type II
families. The distributions are described by Consul and Famoye (2006).

``` r

library(lagrangereg)
```

## Unbounded counts

This section models the mean and the dispersion of a count. The data are
simulated from a generalized Poisson distribution whose variance is 2.2
times the mean, with a covariate `age` and two groups.

``` r

set.seed(2027)
n <- 300
d <- data.frame(age = round(runif(n, 20, 70)), group = gl(2, n / 2, labels = c("a", "b")))
mu <- exp(0.4 + 0.02 * (d$age - 45) + 0.3 * (d$group == "b"))
d$visits <- lagrangedist::rlkd(n, mu, phi = 2.2, beta = 0)
```

The mean has a log link in every family. The families differ in the
dispersion and in the shape of the distribution, and the generalized
Poisson and the negative binomial have one parameter more than the
Poisson.

``` r

f <- visits ~ age + group
families <- c(Poisson = "Poisson", GPD = "GPD", NB1 = "NB1", LKD = "LKD")
fits <- lapply(families, function(k) lkdreg(f, data = d, family = k))
sapply(fits, function(m) c(logLik = m$logLik, df = m$df, AIC = AIC(m), code = m$convergence))
#>          Poisson       GPD       NB1       LKD
#> logLik -547.5657 -513.6768 -514.0106 -513.6768
#> df        3.0000    4.0000    4.0000    5.0000
#> AIC    1101.1314 1035.3536 1036.0211 1037.3536
#> code      0.0000    0.0000    0.0000    7.0000
```

The coefficients of the mean are on the log scale, and `phi:(Intercept)`
is the logarithm of the dispersion.

``` r

summary(fits$GPD)
#> Call:
#> lkdreg(formula = f, data = d, family = k)
#> 
#> Family: GPD  
#> 
#> Coefficients:
#>                  Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)     -0.674643   0.232153  -2.906  0.00366 ** 
#> age              0.023166   0.004241   5.462 4.71e-08 ***
#> groupb           0.193038   0.116341   1.659  0.09707 .  
#> phi:(Intercept)  0.648343   0.104245   6.219 4.99e-10 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Log-likelihood: -513.6768 on 4 df (N = 300) | AIC: 1035.35 | BIC: 1050.17
#> Convergence: 0 (0 iterations) | Hessian cond: 4.41e+04
#> Message: interior maximum: positive definite information and negligible predicted gain
```

The argument `formula.phi` gives the dispersion its own covariates, and
`formula.zi` adds a zero-inflation part in the same way.
[`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md)
compares nested models. Here it tests whether the dispersion differs
between the groups.

``` r

by_group <- lkdreg(f, ~ group, data = d, family = "GPD")
lrtest(fits$GPD, by_group)
#> Likelihood Ratio Test (GPD vs. GPD)
#>   LRT = 1.9953, df = 1, p-value = 0.1578
#>   Null distribution: chi-square with 1 df
```

Some comparisons have no chi-square reference. The generalized Poisson
is the Lagrangian Katz at `beta = 0`, where the score of `beta` is zero,
so
[`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md)
returns `NA` with the reason. A parametric bootstrap is available for
such pairs with `reference = "bootstrap"`; its conditions are in
[`?lrtest`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md).

``` r

lrtest(fits$GPD, fits$LKD)
#> Likelihood Ratio Test (GPD vs. LKD)
#>   LRT = 0.0000, df = 1, p-value = NA
#>   Null distribution: not available 
#>   Note: beta = 0 is a fold of the LKD, where the score of beta is zero
```

## Underdispersed counts

This section shows what the parameters mean when the variance is below
the mean. Below a bound of the dispersion the distribution is truncated
to a finite support and renormalized. The parameter `mu` is then not the
mean, nor `phi * mu` the variance, and
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) returns the
mean of the fitted distribution. The difference is often small. It is
visible in these data, where the truncation removes more probability.

``` r

set.seed(11)
y <- lagrangedist::rlkd(200, 1.5, 0.3, 0, truncate = TRUE)
under <- lkdreg(y ~ 1, family = "GPD")
c(mean = mean(y), variance = var(y), fitted = fitted(under)[[1]],
  mu = predict(under, type = "mu")[[1]], phi = under$phi[[1]])
#>      mean  variance    fitted        mu       phi 
#> 1.5350000 0.4007789 1.5350000 1.5496705 0.2844836
under$truncated[[1]]
#> [1] TRUE
```

Counts enter the support as the parameters change, and the
log-likelihood can have a kink there: at the count 2 for the generalized
Poisson, and at every count from 2 on for the Lagrangian Katz with
`beta > 0`. A maximum at a kink has code 5 and no standard errors. At a
maximum between kinks the standard errors use the curvature of the
smooth piece that holds it.

## Bounded counts

This section models a proportion of successes with extra-binomial
variation. The data are the numbers of affected fetuses in litters of
rabbits under four treatment groups (Paul, 1982), from the package
‘aod’.

``` r

data("rabbits", package = "aod")
g <- cbind(y, n - y) ~ group
families <- c(Binomial = "Binomial", BetaBinomial = "BetaBinomial", QBD2 = "QBD2", QPD2 = "QPD2")
litters <- lapply(families, function(k) qpdreg(g, data = rabbits, family = k))
sapply(litters, function(m) c(logLik = m$logLik, df = m$df, AIC = AIC(m), code = m$convergence))
#>         Binomial BetaBinomial      QBD2     QPD2
#> logLik -148.4873    -130.9857 -129.6644 -129.653
#> df        4.0000       5.0000    5.0000    6.000
#> AIC     304.9746     271.9715  269.3288  271.306
#> code      0.0000       0.0000    0.0000    0.000
```

The mean of every family is the number of trials times a probability,
which has a logit link by default. The quasi-binomial type II adds the
dispersion `s`, which is zero in the binomial and can have covariates in
`formula.s`.

``` r

lrtest(litters$Binomial, litters$QBD2)
#> Likelihood Ratio Test (Binomial vs. QBD2)
#>   LRT = 37.6458, df = 1, p-value = 8.483e-10
#>   Null distribution: chi-square with 1 df
new <- data.frame(group = factor(levels(rabbits$group), levels(rabbits$group)))
setNames(predict(litters$QBD2, newdata = new, type = "prob"), levels(rabbits$group))
#>         C         H         L         M 
#> 0.1396809 0.2258001 0.1321271 0.3479748
```

The quasi-Polya type II adds one more parameter, `r`. With the default
link of `s` the information of `s` and `r` can be nearly singular where
the second one is zero, and the note of the test says that its p-value
is approximate.

``` r

lrtest(litters$QBD2, litters$QPD2)
#> Likelihood Ratio Test (QBD2 vs. QPD2)
#>   LRT = 0.0229, df = 1, p-value = 0.8798
#>   Null distribution: chi-square with 1 df 
#>   Note: the information of (s, r) can be nearly singular at r = 0 with this link of s, so the p-value is approximate
```

## Reading and checking a fit

This section describes the information that goes with the estimates. The
component `convergence` is a code. Code 0 is an interior maximum, and
the standard errors of all parameters are available. Codes 4 to 7 are
solutions on a wall of the parameter space, at a support change, along a
flat direction and at a limit, and some or all of their standard errors
are `NA`. Codes 1 and 3 come with a warning and are not verified maxima.
The full list is in
[`?lagrangereg.control`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md).

``` r

fits$GPD$message
#> [1] "interior maximum: positive definite information and negligible predicted gain"
fits$LKD$message
#> [1] "supremum approached as a parameter runs to the edge of the parameter space"
```

The Lagrangian Katz fit above has code 7 because its shape goes to the
limit `beta = 0`, where it is the generalized Poisson fit. A code
describes the solution locally. The search uses several starting values,
but the log-likelihood can have more than one local maximum, mostly in
small samples, and the global one is not guaranteed.

Randomized quantile residuals are approximately standard normal when the
model is correct. The worm plot shows their deviation from the normal
quantiles, and proper scoring rules compare models by their predictive
distributions, with lower values for better ones.

``` r

wormplot(fits$GPD)
```

![Worm plot of the generalized Poisson
fit](lagrangereg_files/figure-html/unnamed-chunk-12-1.png)

``` r

sapply(fits, function(m) scoring.rules(m)$mean.log.score)
#>  Poisson      GPD      NB1      LKD 
#> 1.825219 1.712256 1.713369 1.712256
```

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhauser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Paul, S. R. (1982). Analysis of proportions of affected foetuses in
teratological experiments. *Biometrics*, 38(2), 361-370.
[doi:10.2307/2530450](https://doi.org/10.2307/2530450)
