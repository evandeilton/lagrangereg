# Dispersion and excess zeros in count regression

A count can vary more than a Poisson variable for two reasons that call
for different models. All counts may be more spread out than the Poisson
allows, or some units may have a zero for a reason of their own. This
vignette analyzes one data set from the question to the conclusion and
shows how to tell the two apart with
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md).
It assumes familiarity with generalized linear models. The basic use of
the package is in
[`vignette("lagrangereg")`](https://evandeilton.github.io/lagrangereg/articles/lagrangereg.md),
and counts out of a known number of trials are in
[`vignette("proportions")`](https://evandeilton.github.io/lagrangereg/articles/proportions.md).

## The data

This section presents the data and the question. `CreditCard`, in the
package ‘AER’ (Kleiber and Zeileis, 2008), is Table F21.4 of Greene
(2003). Each row is one of 1,319 applicants for a type of credit card,
observed once. The response `active` is the number of active credit
accounts of the applicant. We ask how this number depends on income, on
home ownership and on the time at the current address, and who has no
active account at all.

``` r

library(lagrangereg)
data("CreditCard", package = "AER")
cards <- CreditCard
# One unit is a doubling: of the income around USD 30,000, and of 1 + years at the address
cards$income2 <- log2(cards$income / 3)
cards$years2 <- log2(1 + cards$months / 12)
with(cards, c(n = length(active), mean = mean(active), variance = var(active),
              zeros = mean(active == 0), max = max(active)))
#>            n         mean     variance        zeros          max 
#> 1319.0000000    6.9969674   39.7632685    0.1660349   46.0000000
```

The variance is several times the mean, and 17% of the applicants have
no active account. The variable `income` is in units of USD 10,000 a
year, so `income2` is 0 at USD 30,000, and `years2` is 0 for somebody
who has just moved, 1 after one year, 2 after three and 3 after seven.
The age is not used, because some of its values are below one year. The
first figure looks at the zeros and at the positive counts separately.

``` r

cards$stay <- cut(cards$months, c(-1, 6, 12, 24, 48, 96, Inf))
by_stay <- aggregate(cbind(years = months / 12, zero = active == 0) ~ stay, cards, mean)
positive <- aggregate(active ~ stay, cards, mean, subset = active > 0)
op <- par(mfrow = c(1, 2), mar = c(4, 4, 1, 1))
plot(zero ~ years, by_stay, log = "x", type = "b", pch = 19, ylim = c(0, 0.45),
     xlab = "Years at the address (log scale)", ylab = "Share with no active account")
plot(by_stay$years, positive$active, log = "x", type = "b", pch = 19, ylim = c(0, 12),
     xlab = "Years at the address (log scale)", ylab = "Mean of the positive counts")
par(op)
```

![Two panels against years at the current address. Left: the share of
applicants with no active account falls from about one third to less
than one tenth. Right: the mean of the positive counts changes
little.](counts_files/figure-html/explore-1.png)

The applicants are in six groups by time at the address, placed at the
mean time of each group. The share of zeros falls steeply over the first
years, and the mean of the positive counts changes little. This suggests
that time at the address matters for having any account rather than for
how many, which the models below put to the test.

## Four distributions with the same mean

This section compares the families without covariates, to show what
their parameters do. Let \mu be the mean of the count and \phi the
dispersion, the ratio of the variance to the mean. The Poisson has \phi
= 1. The generalized Poisson (GPD) and the negative binomial of type 1
(NB1) have a free \phi, which for the NB1 is above 1. The Lagrangian
Katz (LKD) adds a shape \beta, with 0 \le \beta \< 1, which changes the
distribution when the mean and the variance are held fixed. The GPD is
the case \beta = 0, and the NB1 the case \beta = 1 - 1/\phi (Consul and
Famoye, 2006).

``` r

families <- c(Poisson = "Poisson", GPD = "GPD", NB1 = "NB1", LKD = "LKD")
one <- lapply(families, function(k) lkdreg(active ~ 1, data = cards, family = k))
# Probability of no account under a fit without covariates
p0 <- function(m) lagrangedist::dlkd(0, m$mu[1], m$phi[1], m$beta[1], truncate = m$truncated[1])
round(sapply(one, function(m) c(logLik = m$logLik, phi = m$phi[1], beta = m$beta[1],
  fitted.mean = fitted(m)[[1]], P.zero = p0(m), code = m$convergence)), 3)
#>               Poisson       GPD       NB1       LKD
#> logLik      -5940.709 -4024.906 -3973.827 -3947.889
#> phi             1.000     8.398     7.462     6.524
#> beta            0.000     0.000     0.866     0.934
#> fitted.mean     6.997     6.997     6.997     6.997
#> P.zero          0.001     0.089     0.113     0.129
#> code            0.000     0.000     0.000     0.000
```

All four reproduce the sample mean. The Poisson leaves almost no
probability at zero, and its log-likelihood is thousands of units lower.
The GPD and the NB1 have one dispersion parameter each and differ all
the same: the GPD gives less probability to zero. The LKD comes nearest
to the observed share of 0.166, with a shape close to 1, but still falls
short of it. The fitted LKD is truncated to a finite support, where
these meanings of \mu and \phi are approximate; see
[`vignette("lagrangereg")`](https://evandeilton.github.io/lagrangereg/articles/lagrangereg.md).

[`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md)
compares nested models, and the reference distribution depends on the
pair. The Poisson is a limit of the NB1, at the edge \phi = 1 of its
parameter space. The likelihood ratio statistic is then zero in about
half of the samples drawn under the Poisson, and the p-value comes from
an equal mixture of a point mass at zero and a chi-square with one
degree of freedom (Self and Liang, 1987). For the GPD against the LKD
there is no such reference: the derivative of the log-likelihood in
\beta, the score, is zero at \beta = 0 whatever the data, and the
p-value is `NA`.

``` r

lrtest(one$Poisson, one$NB1)
#> Likelihood Ratio Test (Poisson vs. NB1)
#>   LRT = 3933.7647, df = 1, p-value = 0
#>   Null distribution: Self-Liang boundary mixture: 0.5*chi2(0) + 0.5*chi2(1) 
#>   Note: phi = 1 is on the boundary of the parameter space
lrtest(one$GPD, one$LKD)
#> Likelihood Ratio Test (GPD vs. LKD)
#>   LRT = 154.0327, df = 1, p-value = NA
#>   Null distribution: not available 
#>   Note: beta = 0 is a fold of the LKD, where the score of beta is zero
```

The `NA` is not a failure of the fits. A parametric bootstrap,
`reference = "bootstrap"`, can give a p-value for such pairs, under the
conditions in
[`?lrtest`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md).
The NB1 is inside the parameter space of the LKD, and that test is an
ordinary one, used below.

Does the LKD fit better because the counts have its shape, or because
only the shape can still raise the probability of zero? In a
zero-inflated model a count is zero with probability \pi, an excess
zero, and otherwise comes from the count distribution, which can also
give a zero (Lambert, 1992). The parameters \mu and \phi then describe
the counts that are not excess zeros, and the ratio of the variance to
the mean of the response is \phi + \pi\mu. The argument
`formula.zi = ~ 1` adds a constant \pi.

``` r

one_zi <- lapply(families[c("NB1", "LKD")], function(k)
  lkdreg(active ~ 1, formula.zi = ~ 1, data = cards, family = k))
sapply(one_zi, function(m) c(logLik = m$logLik, beta = m$beta[1], pi = m$pi[1],
                             code = m$convergence))
#>                  NB1           LKD
#> logLik -3912.6672941 -3910.9069491
#> beta       0.7912283     0.8682647
#> pi         0.1355766     0.1281595
#> code       0.0000000     0.0000000
lrtest(one_zi$NB1, one_zi$LKD)
#> Likelihood Ratio Test (NB1 vs. LKD)
#>   LRT = 3.5207, df = 1, p-value = 0.06061
#>   Null distribution: chi-square with 1 df
```

The statistic of the NB1 against the LKD drops from 51.9 to 3.5 once the
zeros have their own parameter. Most of what the shape contributed was a
way to describe the zeros. The regression models below therefore use the
NB1.

## Dispersion or zeros

This section adds the covariates and asks where the time at the address
belongs. All models have the same mean submodel, \log \mu_i linear in
the three covariates. The argument `formula.phi` gives \log(\phi_i - 1)
of the NB1 its own covariates, and `formula.zi` does the same for the
logit of \pi_i. The scale of the dispersion coefficients depends on the
family: for the GPD and the LKD they refer to \log \phi_i.

``` r

f <- active ~ income2 + owner + years2
nb <- lkdreg(f, data = cards, family = "NB1")
nb_phi <- update(nb, formula.phi = ~ years2)
nb_zi1 <- update(nb, formula.zi = ~ 1)
nb_zi <- update(nb, formula.zi = ~ income2 + owner + years2)
nb_both <- update(nb_zi, formula.phi = ~ years2)
models <- list("constant phi" = nb, "phi ~ years2" = nb_phi, "zi ~ 1" = nb_zi1,
               "zi ~ all" = nb_zi, "zi ~ all, phi ~ years2" = nb_both)
t(sapply(models, function(m) c(logLik = m$logLik, df = m$df, AIC = AIC(m),
  code = m$convergence, mean.slope = coef(m)[["years2"]])))
#>                           logLik df      AIC code   mean.slope
#> constant phi           -3895.258  5 7800.516    0  0.120196051
#> phi ~ years2           -3875.242  6 7762.485    0  0.037111675
#> zi ~ 1                 -3839.195  6 7690.391    0  0.004328382
#> zi ~ all               -3786.466  9 7590.932    0 -0.042258685
#> zi ~ all, phi ~ years2 -3786.466 10 7592.932    0 -0.042256180
```

The last column is the coefficient of `years2` in the mean. The AIC, the
log-likelihood penalized by the number of parameters, is lowest for
`zi ~ all`. It is a rough guide here, because the absence of zero
inflation is at the edge of the parameter space. Suppose that the
analysis stopped at the first two rows. The test of a dispersion that
depends on the time at the address is regular, and its p-value is tiny.

``` r

lrtest(nb, nb_phi)
#> Likelihood Ratio Test (NB1 vs. NB1)
#>   LRT = 40.0310, df = 1, p-value = 2.5e-10
#>   Null distribution: chi-square with 1 df
coef(nb_phi, what = "dispersion")
#> (Intercept)      years2 
#>   2.4057512  -0.3435092
```

The dispersion falls with the time at the address, and it would be easy
to conclude that newer residents are simply more variable. But a group
with many excess zeros also has a large ratio of variance to mean,
\phi + \pi\mu. Without a zero-inflation part only the mean and the
dispersion can follow the zeros, and here both do: the coefficient of
`years2` in the mean is positive in the first two models and slightly
negative in `zi ~ all`. The way to tell the explanations apart is to let
them compete in one model.

``` r

lrtest(nb_zi, nb_both)
#> Likelihood Ratio Test (NB1 vs. NB1)
#>   LRT = 0.0000, df = 1, p-value = 0.9995
#>   Null distribution: chi-square with 1 df
coef(nb_both, what = "dispersion")
#>  (Intercept)       years2 
#> 1.188781e+00 3.951864e-05
```

With covariates in the zero-inflation part, the dispersion submodel adds
nothing: its coefficient is close to zero, with a standard error of
0.06. The converse does not hold. The fits with `phi ~ years2` and with
both submodels differ by 89 units of log-likelihood, for 4 parameters.

That last comparison has no p-value from
[`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md),
nor has `nb` against `nb_zi`: without inflation the coefficients of \pi
have no meaning, and the reference distribution is not known. Two steps
avoid the problem: a test of a constant \pi, with the mixture as the
reference, and a regular test of the covariates added to it.

``` r

lrtest(nb, nb_zi1)
#> Likelihood Ratio Test (NB1 vs. NB1)
#>   LRT = 112.1248, df = 1, p-value = 1.678e-26
#>   Null distribution: Self-Liang boundary mixture: 0.5*chi2(0) + 0.5*chi2(1) 
#>   Note: pi = 0 is on the boundary of the parameter space
lrtest(nb_zi1, nb_zi)
#> Likelihood Ratio Test (NB1 vs. NB1)
#>   LRT = 105.4584, df = 3, p-value = 1.041e-22
#>   Null distribution: chi-square with 3 df
```

The zeros are not the whole of the extra variation: with the
zero-inflation submodel the estimate of \phi is 4.3, still far from the
value 1 of the Poisson.

## Checking the models

This section asks whether the chosen model describes the counts, and not
only whether it is better than the others. Randomized quantile residuals
are approximately standard normal under a correct model (Dunn and Smyth,
1996). The worm plot shows their deviations from the normal quantiles,
so that a good model gives a flat band around zero (van Buuren and
Fredriks, 2001).
[`wormplot()`](https://evandeilton.github.io/lagrangereg/reference/wormplot.md)
draws it, and also returns the points, used here to put three models on
the same scale.

``` r

op <- par(mfrow = c(3, 1), mar = c(4, 4, 2, 1), cex = 1)
for (k in c("constant phi", "phi ~ years2", "zi ~ all")) {
  w <- wormplot(models[[k]], seed = 1, plot = FALSE)
  plot(w, pch = 20, col = "#0072B280", ylim = c(-0.5, 0.5), main = k,
       xlab = "Normal quantile", ylab = "Deviation")
  abline(h = 0, lty = 2)
}
par(op)
```

![Worm plots of three NB1 models, one above the other. Without zero
inflation, with or without a dispersion submodel, the points form an
arch; with the zero-inflation submodel they stay near the zero line
except at the ends.](counts_files/figure-html/worms-1.png)

Without zero inflation the points form an arch, and the dispersion
submodel leaves it almost as it was. With the zero-inflation submodel
the band is flat between about -2 and 2, and the few points above the
line at the upper end are applicants with more accounts than the model
expects.

Scoring rules compare predictive distributions, with lower values for
better ones. On the data of the fit the mean logarithmic score is the
log-likelihood divided by -n, which favors larger models. In a five-fold
cross-validation each applicant is scored by a model fitted without the
fifth of the data that contains the applicant.

``` r

set.seed(1)
fold <- sample(rep(1:5, length.out = nrow(cards)))
score <- sapply(models[c("constant phi", "phi ~ years2", "zi ~ all")], function(m) {
  out <- numeric(nrow(cards))
  for (k in 1:5)
    out[fold == k] <- scoring.rules(update(m, data = cards[fold != k, ]),
                                    newdata = cards[fold == k, ])$log.score
  out
})
colMeans(score)
#> constant phi phi ~ years2     zi ~ all 
#>     2.956981     2.942816     2.877033
# Gain of each model over the one before it, with the standard error of the mean
gain <- cbind("phi ~ years2" = score[, 1] - score[, 2], "zi ~ all" = score[, 2] - score[, 3])
rbind(gain = colMeans(gain), se = apply(gain, 2, sd) / sqrt(nrow(gain)))
#>      phi ~ years2    zi ~ all
#> gain  0.014165156 0.065782613
#> se    0.005205727 0.009722532
```

The dispersion submodel predicts better than a constant dispersion, as
its p-value says, but most of the gain comes only with the model for the
zeros.

## What the model says

This section reads the estimates in the units of the problem. The Wald
intervals come from [`confint()`](https://rdrr.io/r/stats/confint.html).

``` r

ci <- cbind(estimate = coef(nb_zi), confint(nb_zi))
round(ci, 3)
#>                 estimate  2.5 % 97.5 %
#> (Intercept)        1.968  1.868  2.068
#> income2            0.225  0.157  0.293
#> owneryes           0.367  0.275  0.459
#> years2            -0.042 -0.081 -0.003
#> phi:(Intercept)    1.189  1.055  1.322
#> zi:(Intercept)     0.000 -0.428  0.427
#> zi:income2         0.551  0.191  0.911
#> zi:owneryes       -0.455 -0.894 -0.016
#> zi:years2         -1.151 -1.499 -0.803
```

The exponentiated coefficients of the mean submodel are ratios of \mu,
the mean number of accounts of applicants who are not excess zeros. With
the other covariates fixed, homeowners have 1.44 times the mean of the
others (95% interval 1.32 to 1.58), and a doubling of the income goes
with a factor of 1.25 (1.17 to 1.34). The factor for a doubling of one
plus the years at the address is 0.96 (0.92 to 1.00), at most a small
decrease.

In the zero-inflation part the same exponentials are odds ratios of
being an excess zero. Each doubling of one plus the years multiplies
these odds by 0.32 (0.22 to 0.45), and a doubling of the income by 1.73
(1.21 to 2.49). Income thus works in two directions: applicants with
higher incomes have higher odds of being an excess zero, and more
accounts when they are not.

The probability of having no account does not follow these odds alone.
It is \pi + (1 - \pi) P(0), where P(0), the probability of zero of the
count distribution, falls as \mu grows. The function `p_zero()` computes
it for applicants without a home of their own, and
[`predict()`](https://rdrr.io/r/stats/predict.html) gives \pi and the
mean of the response, zeros included.

``` r

# One value per applicant, or per column of coefficients
p_zero <- function(par, years, income2 = 0) {
  x <- log2(1 + years)
  phi <- 1 + exp(par["phi:(Intercept)", ])
  mu <- exp(par["(Intercept)", ] + par["income2", ] * income2 + par["years2", ] * x)
  excess <- plogis(par["zi:(Intercept)", ] + par["zi:income2", ] * income2 +
                     par["zi:years2", ] * x)
  excess + (1 - excess) * dnbinom(0, size = mu / (phi - 1), prob = 1 / phi)
}
best <- cbind(coef(nb_zi))
new <- expand.grid(years = c(0, 1, 7), income = c(3, 6))
new <- transform(new, years2 = log2(1 + years), income2 = log2(income / 3), owner = "no")
round(cbind(new[c("income", "years")], excess.zero = predict(nb_zi, new, type = "zero"),
            no.account = p_zero(best, new$years, new$income2),
            mean.accounts = predict(nb_zi, new, type = "response")), 2)
#>   income years excess.zero no.account mean.accounts
#> 1      3     0        0.50       0.52          3.58
#> 2      3     1        0.24       0.28          5.21
#> 3      3     7        0.03       0.09          6.11
#> 4      6     0        0.63       0.64          3.28
#> 5      6     1        0.35       0.37          5.55
#> 6      6     7        0.05       0.08          7.49
```

At both incomes fewer applicants are excess zeros after some years, so
that the mean of all applicants rises although \mu does not.
[`predict()`](https://rdrr.io/r/stats/predict.html) has no standard
errors. Approximate intervals for a change of the probability come from
coefficients drawn from the normal distribution with the estimated
covariance matrix.

``` r

set.seed(2)
draws <- coef(nb_zi) + t(chol(vcov(nb_zi))) %*% matrix(rnorm(9 * 2000), 9)
change <- function(par) cbind(
  "0 to 7 years, USD 30,000" = p_zero(par, 7) - p_zero(par, 0),
  "USD 30,000 to 60,000, 0 years" = p_zero(par, 0, 1) - p_zero(par, 0),
  "USD 30,000 to 60,000, 7 years" = p_zero(par, 7, 1) - p_zero(par, 7))
round(cbind(change = change(best)[1, ],
            t(apply(change(draws), 2, quantile, c(0.025, 0.975)))), 2)
#>                               change  2.5% 97.5%
#> 0 to 7 years, USD 30,000       -0.43 -0.54 -0.31
#> USD 30,000 to 60,000, 0 years   0.12  0.03  0.19
#> USD 30,000 to 60,000, 7 years  -0.01 -0.03  0.02
```

Seven years at the address go with a clear decrease of the probability
at USD 30,000. A doubling of the income raises it just after a move and
shows no clear change after seven years. The next figure has the whole
curve and compares two models with the data.

``` r

grid <- seq(0, 20, 0.25)
band <- sapply(grid, function(s) quantile(p_zero(draws, s), c(0.025, 0.975)))
# Mean fitted probability of no account in each group of applicants
group_zero <- function(m) tapply(
  lagrangedist::dzilkd(0, m$mu, m$phi, m$beta, if (m$zero.inflated) m$pi else 0),
  cards$stay, mean)
op <- par(mar = c(4, 4, 1, 1))
plot(grid, sapply(grid, function(s) p_zero(best, s)), type = "l", col = "#0072B2", lwd = 2,
     ylim = c(0, 0.65), xlab = "Years at the current address",
     ylab = "Probability of no active account")
polygon(c(grid, rev(grid)), c(band[1, ], rev(band[2, ])), col = "#0072B233", border = NA)
points(by_stay$years, by_stay$zero, pch = 19)
points(by_stay$years, group_zero(nb_zi), pch = 2, col = "#0072B2", lwd = 2)
points(by_stay$years, group_zero(nb_phi), pch = 4, col = "#D55E00", lwd = 2)
legend("topright", bty = "n", pch = c(NA, 19, 2, 4), lwd = c(2, NA, NA, NA),
       pt.lwd = 2, col = c("#0072B2", "black", "#0072B2", "#D55E00"),
       legend = c("zi ~ all, renter with USD 30,000 (95% band)", "observed share, all applicants",
                  "zi ~ all, mean of the group", "phi ~ years2, mean of the group"))
par(op)
```

![Probability of no active account against years at the current address.
The zero-inflated model falls from about one half to below one tenth,
and its average over the applicants follows the observed shares; the
average of the dispersion model is too low for recent
movers.](counts_files/figure-html/curve-1.png)

The symbols are averages over all the applicants of the six groups of
the first figure: those of the model `zi ~ all` follow the observed
shares, and those of `phi ~ years2` are too low for recent movers.

## A small group

This section repeats the analysis where the data are few, to show what a
convergence code asks of the analyst. The 91 self-employed applicants
have only 8 zeros among them.

``` r

self <- subset(cards, selfemp == "yes")
s_nb <- lkdreg(f, data = self, family = "NB1")
s_zi1 <- update(s_nb, formula.zi = ~ 1)
s_zi <- update(s_nb, formula.zi = ~ years2)
sapply(list("no zi" = s_nb, "zi ~ 1" = s_zi1, "zi ~ years2" = s_zi),
       function(m) c(logLik = m$logLik, code = m$convergence))
#>            no zi    zi ~ 1 zi ~ years2
#> logLik -276.2644 -275.3953   -271.3849
#> code      0.0000    0.0000      7.0000
lrtest(s_nb, s_zi1)
#> Likelihood Ratio Test (NB1 vs. NB1)
#>   LRT = 1.7383, df = 1, p-value = 0.09368
#>   Null distribution: Self-Liang boundary mixture: 0.5*chi2(0) + 0.5*chi2(1) 
#>   Note: pi = 0 is on the boundary of the parameter space
lrtest(s_zi1, s_zi)
#> Likelihood Ratio Test (NB1 vs. NB1)
#>   LRT = 8.0207, df = 1, p-value = 0.004625
#>   Null distribution: chi-square with 1 df
```

The first test finds little evidence of excess zeros in this group. The
second seems to say that they depend on the time at the address, but the
larger model has code 7: the log-likelihood keeps rising as some
coefficients diverge, and their estimates are only where the search
stopped. A code like this is a reason to look at the data before the
p-value.

``` r

coef(s_zi, what = "zero")
#> (Intercept)      years2 
#>  -410.39161    83.41217
self[s_zi$pi > 0.5, c("active", "months", "income", "owner", "age")]
#>      active months income owner age
#> 1240      0    429     11   yes  53
sort(self$months, decreasing = TRUE)[1:4]
#> [1] 429 288 264 204
```

The submodel gives probability one of being an excess zero to a single
applicant, who has the longest stay of the group and no account, and
practically zero to all the others. The test result is the effect of one
row, in a direction opposite to that in the full data. Without that row
the maximum is an interior one.

``` r

s_less <- update(s_zi, data = self[self$months < max(self$months), ])
s_less$convergence
#> [1] 0
cbind(estimate = coef(s_less)["zi:years2"], confint(s_less, "zi:years2"))
#>            estimate     2.5 %     97.5 %
#> zi:years2 -1.842481 -3.557175 -0.1277874
confint(s_less, "zi:years2", type = "profile")
#>           2.5 % 97.5 %
#> zi:years2  -Inf    Inf
# Deviance between this fit and the same model without inflation
2 * (s_less$logLik - update(s_less, formula.zi = NULL)$logLik)
#> [1] 3.730485
```

The slope now has the sign found in the full data, and its Wald
interval, the estimate plus and minus 1.96 standard errors, excludes
zero. The profile interval, which holds the values that a likelihood
ratio test does not reject, is the whole line. The reason is that, for
any slope, an intercept far below zero removes the inflation, so no
value of the slope can have a deviance above the last number of the
output, which is less than 3.84, the 95% quantile of the chi-square with
one degree of freedom. These applicants alone do not support a
conclusion about the slope.
[`vignette("proportions")`](https://evandeilton.github.io/lagrangereg/articles/proportions.md)
compares the two types of interval further. Code 0 does not certify the
highest maximum either: a code describes the solution found. The
argument `nstart` of
[`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md)
adds starting values and gives a partial check.

## Conclusion

This section returns to the question. On average, homeowners have more
active accounts than other applicants with the same income and time at
the address. A higher income goes with more accounts among applicants
who are not excess zeros, but also with more excess zeros, so that no
gain shows for those who have just moved. Applicants who moved recently
are more often without any account, and time at the address has little
to do with the number of accounts of those who are not excess zeros. A
model without a zero-inflation part attributes part of this pattern to
the dispersion, with a very small p-value and a worse description of the
data.

The analysis has limits. The associations are not effects of moving or
of buying a home, since a short stay may stand for a short credit
history, which the data do not record. The data are applications for one
type of card, and nothing here says how the applicants compare with the
population. The model does not identify which applicants without an
account are excess zeros, and the split between them and the zeros of
the count distribution depends on the family. The models were chosen
with the data that gave the p-values, which are therefore descriptive.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhauser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
*Journal of Computational and Graphical Statistics*, 5(3), 236-244.
[doi:10.1080/10618600.1996.10474708](https://doi.org/10.1080/10618600.1996.10474708)

Greene, W. H. (2003). *Econometric Analysis*, 5th edition. Prentice
Hall, Upper Saddle River, NJ. Data: Table F21.4 of the [online
complements](https://pages.stern.nyu.edu/~wgreene/Text/tables/tablelist5.htm).

Kleiber, C. and Zeileis, A. (2008). *Applied Econometrics with R*.
Springer, New York.
[doi:10.1007/978-0-387-77318-6](https://doi.org/10.1007/978-0-387-77318-6)

Lambert, D. (1992). Zero-inflated Poisson regression, with an
application to defects in manufacturing. *Technometrics*, 34(1), 1-14.
[doi:10.2307/1269547](https://doi.org/10.2307/1269547)

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*, 82(398),
605-610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)

van Buuren, S. and Fredriks, M. (2001). Worm plot: a simple diagnostic
device for modelling growth reference curves. *Statistics in Medicine*,
20(8), 1259-1277. [doi:10.1002/sim.746](https://doi.org/10.1002/sim.746)
