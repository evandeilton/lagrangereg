# Proportions with extra-binomial variation

When trials come in clusters, such as the animals of a herd or the seeds
of a plate, the number of successes usually varies more between clusters
than a binomial distribution allows. This vignette analyzes one such
data set from the question to the conclusion with
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md):
is the mortality of lambs lower where the ewes were treated against
intestinal worms? The basic use of the package is in
[`vignette("lagrangereg")`](https://evandeilton.github.io/lagrangereg/articles/lagrangereg.md),
and counts without a number of trials are the subject of
[`vignette("counts")`](https://evandeilton.github.io/lagrangereg/articles/counts.md).

``` r

library(lagrangereg)
```

## Lamb deaths in 75 herds

This section describes the data and settles which variables can enter
the model. The data frame `dja` of the package ‘aod’ comes from a field
trial in Kolda, Senegal, part of a survey of small ruminants whose
database is described by Lancelot et al. (1998). A row is a herd. The
column `n` is the number of animals exposed to mortality before one year
of age, `y` the number that died, `group` says whether the ewes were
dewormed (`TREAT`) or not (`CTRL`), and `trisk` is the total time at
risk of the animals of the herd, in years.

``` r

data("dja", package = "aod")
head(dja, 4)
#>   group village herd  n  trisk y
#> 1  CTRL     BAK ABBA 12 11.534 0
#> 2 TREAT     SAG ADAM 30 25.422 5
#> 3 TREAT     BYD ADIA  9  8.515 1
#> 4 TREAT     SAM ALBA  8  7.036 2
totals <- aggregate(cbind(y, n) ~ group, data = dja, FUN = sum)
cbind(totals, herds = as.vector(table(dja$group)), dead = totals$y / totals$n)
#>   group  y   n herds     dead
#> 1  CTRL 73 196    28 0.372449
#> 2 TREAT 64 337    47 0.189911
```

Overall, 37% of the animals died in the control herds and 19% in the
treated ones. The herds have from 1 to 30 animals, so they carry very
different amounts of information. The time at risk looks like a natural
covariate, but it is partly a result of the outcome: an animal that dies
stops adding to it. A model with this time would explain the deaths by
one of their consequences, so it is left out.

## What the binomial model misses

This section fits the binomial model and compares its variance with that
of the data. Let Y_i be the number of deaths among the n_i animals of
herd i and p_i the probability of death. The binomial model takes the
animals as independent, which gives the proportion Y_i/n_i the variance
p_i (1 - p_i)/n_i. Animals of one herd share pasture, care and
infections. If \rho_i is the correlation between the outcomes of two
animals of herd i, the variance is

\mathrm{Var}(Y_i/n_i) = \frac{p_i (1 - p_i)}{n_i}\\\\1 + (n_i -
1)\rho_i\\.

The factor in braces is the variance inflation. A small correlation is
enough to matter in a large herd: with \rho_i = 0.05 the inflation is
1.05 for two animals and 2.45 for thirty.

``` r

f <- cbind(y, n - y) ~ group
bin <- qpdreg(f, data = dja, family = "Binomial")
summary(bin)$coefficients
#>               Estimate Std. Error   z value     Pr(>|z|)
#> (Intercept) -0.5217249  0.1477454 -3.531242 4.136126e-04
#> groupTREAT  -0.9288638  0.2027726 -4.580816 4.631656e-06
# Pearson statistic over its degrees of freedom, by group: near 1 for a binomial
pearson <- tapply(residuals(bin, type = "pearson")^2, dja$group, sum) /
  (table(dja$group) - 1)
pearson
#>      CTRL     TREAT 
#> 2.0606464 0.8444756
```

The estimates are those of [`glm()`](https://rdrr.io/r/stats/glm.html)
with `family = binomial`. The Pearson ratio says that the variance is
about 2.1 times the binomial one in the control herds, and close to it
in the treated herds. The figure has the herds, the fitted probability,
and lines that enclose the central 95% of the fitted distribution for
each herd size.

``` r

# Herds and the central 95% of the fitted distribution, for each herd size
plot_herds <- function(model) {
  op <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
  on.exit(par(op))
  size <- 1:30
  for (g in levels(dja$group)) {
    new <- data.frame(group = rep(g, length(size)))
    p <- predict(model, newdata = new, type = "prob")
    # The binomial is the QBD-II with s = 0
    s <- if (model$family == "Binomial") 0 else
      predict(model, newdata = new, type = "dispersion", size = size)
    herds <- dja[dja$group == g, ]
    plot(herds$n, herds$y / herds$n, xlim = c(0, 30), ylim = c(0, 1), pch = 19,
         col = adjustcolor("#0072B2", 0.5), xlab = "Animals in the herd",
         ylab = "Proportion dead", main = c(CTRL = "Control", TREAT = "Treated")[[g]])
    lines(size, p, col = "#D55E00", lwd = 2)
    for (prob in c(0.025, 0.975))
      lines(size, lagrangedist::qqbd2(prob, size, p, s) / size, col = "#D55E00", lty = 2)
  }
}
plot_herds(bin)
```

![Proportion of dead animals against herd size in control and treated
herds, with the binomial probability and 95 percent limits. Three
control herds with more than ten animals are outside the
limits.](proportions_files/figure-html/fig-binomial-1.png)

The limits are jagged because the counts are whole numbers. Three
control herds with more than ten animals are outside them, two with few
deaths, both from the village `BAK`, and one with many. The binomial
standard errors count every animal as an independent observation, and
with clusters like these they are too small.

## Two parameters for the extra variation

This section introduces the distributions that
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
offers for this situation. The quasi-binomial distribution of type II,
QBD-II (`family = "QBD2"`), has mean np and one dispersion parameter s.
With q = 1 - p its probabilities are

P(Y = y) = \binom{n}{y}\\ \frac{p\\(p + y s)^{y - 1}\\ q\\\\q + (n - y)
s\\^{n - y - 1}}{(1 + n s)^{n - 1}}, \qquad y = 0, \ldots, n.

It is the binomial at s = 0. A positive s makes the outcomes of a
cluster more alike and increases the variance, and a negative s reduces
it. The quasi-Polya distribution of type II, QPD-II (`family = "QPD2"`),
has a second parameter r. With r = 0 it is the QBD-II, and with s = 0
and r \> 0 it is the beta-binomial (`family = "BetaBinomial"`), in which
every herd has its own probability of death, drawn from a beta
distribution with shapes p/r and q/r.

In the beta-binomial the correlation of two animals is \rho = r/(1 + r)
in herds of any size. In the QBD-II it depends on n as well as on s. The
help page
[`` ?`lagrangereg-methods` ``](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
gives it as the last term of a recursion, which for r = 0 is the
following.

``` r

# Variance of a QBD-II count over the binomial variance n p q; it does not depend on p
inflation <- function(n, s) {
  rho <- 0
  if (n > 1) for (j in (n - 2):0)
    rho <- ((j + 2) * s + (n - 2 - j) * s * rho) / (1 + n * s)
  1 + (n - 1) * rho
}
```

## A model for the dispersion

This section chooses how s depends on the herd. Two questions matter:
how the variation changes with the size of a cluster, and whether s can
be negative. The argument `link.s` settles both by relating s_i to a
linear predictor \zeta_i with the covariates of `formula.s`. The default
link, `"softmin"`, sets s_i = (m_i/n_i)(e^{\zeta_i} - 1), where m_i is a
smooth version of \min(p_i, 1 - p_i). Every value of \zeta_i then gives
a valid distribution, zero is the binomial, and negative values are less
variable than it. The link `"poly"` is similar, with p_i(1 - p_i) in
place of m_i. The link `"identity"` has s_i = \zeta_i, which must stay
above -\min(p_i, 1 - p_i)/n_i in every herd, and `"log"` has s_i =
e^{\zeta_i}, which only allows extra variation.

With a constant predictor, the first two links make s_i proportional to
1/n_i for a given probability, and the other two keep s_i the same in
every herd. The control herds, taken alone, show what follows for the
variance inflation of herds of 2, 8, 15 and 26 animals.

``` r

control <- subset(dja, group == "CTRL")
f0 <- cbind(y, n - y) ~ 1
softmin <- qpdreg(f0, data = control)
log_s <- qpdreg(f0, data = control, link.s = "log")
betabin <- qpdreg(f0, data = control, family = "BetaBinomial")
size <- c(2, 8, 15, 26)
one <- data.frame(row.names = 1:4)
s_soft <- predict(softmin, one, type = "dispersion", size = size)
infl <- rbind(softmin = mapply(inflation, size, s_soft),
              log = sapply(size, inflation, s = log_s$s[1]),
              BetaBinomial = 1 + (size - 1) * betabin$r[1] / (1 + betabin$r[1]))
colnames(infl) <- paste("n =", size)
round(cbind(infl, logLik = c(softmin$logLik, log_s$logLik, betabin$logLik)), 2)
#>              n = 2 n = 8 n = 15 n = 26 logLik
#> softmin       1.44  2.34   2.65   2.84 -48.86
#> log           1.13  2.03   3.33   5.81 -47.75
#> BetaBinomial  1.16  2.14   3.27   5.06 -47.84
```

With `"softmin"` the inflation levels off as the herd grows, and in the
other two models it keeps growing. The choice can follow from what is
known. In the beta-binomial the correlation of two animals is the same
in herds of any size. With a constant positive s it increases with the
size of the herd, and with `"softmin"` or `"poly"` it decreases, as when
a contagion is diluted in large clusters. Here the log-likelihoods
differ by about one unit, too little to decide.

The Pearson ratios suggested that the groups differ in dispersion, so
`group` also enters `formula.s`. Each fit has a convergence code that
tells what kind of solution it is.

``` r

links <- c(softmin = "softmin", identity = "identity", log = "log")
by_link <- lapply(links, function(k) qpdreg(f, ~ group, data = dja, link.s = k))
round(t(sapply(by_link, function(m) c(coef(m), AIC = AIC(m), code = m$convergence))), 3)
#>          (Intercept) groupTREAT s:(Intercept) s:groupTREAT     AIC code
#> softmin       -0.588     -0.860         1.164       -1.731 215.366    0
#> identity      -0.609     -0.831         0.074       -0.080 212.853    4
#> log           -0.609     -0.841        -2.604      -24.516 213.597    7
summary(by_link$identity)$coefficients
#>                  Estimate Std. Error z value Pr(>|z|)
#> (Intercept)   -0.60932525         NA      NA       NA
#> groupTREAT    -0.83060164         NA      NA       NA
#> s:(Intercept)  0.07394161         NA      NA       NA
#> s:groupTREAT  -0.08032683         NA      NA       NA
summary(by_link$log)$coefficients
#>                  Estimate Std. Error   z value     Pr(>|z|)
#> (Intercept)    -0.6093253  0.2218481 -2.746588 6.021871e-03
#> groupTREAT     -0.8412635  0.2617338 -3.214195 1.308107e-03
#> s:(Intercept)  -2.6044796  0.4816257 -5.407683 6.384517e-08
#> s:groupTREAT  -24.5158609         NA        NA           NA
```

The treated herds vary slightly less than a binomial, so the best value
of their s is negative. The softmin link can represent it and has code
0, an interior maximum with standard errors for all coefficients;
`"poly"` has the same maximum, because m_i and p_i (1 - p_i) are
constant within a group. The identity link stops at the lowest s that is
valid for the largest treated herd, with 30 animals. This is code 4, a
maximum on a wall of the parameter space, where no coefficient has a
standard error. The log link cannot go below zero, and its coefficient
for the treated herds runs toward minus infinity. This is code 7, a
limit at which these herds are binomial. The value printed for that
coefficient is only where the search stopped.

An `NA` does not mean that the fit failed. Codes 1 and 3 come with a
warning and are not verified maxima; the full list is in
[`?lagrangereg.control`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md).
No code guarantees that the maximum is the global one, and the control
argument `nstart` adds starting values for a deeper search.

The AIC is lower for `"identity"` and `"log"`, by 2.5 and 1.8, a mild
preference for a constant s, and only a rough guide, because the usual
argument for the AIC assumes an interior maximum. The analysis goes on
with `"softmin"`, for which all coefficients have a standard error, and
compares the effect of the treatment under the other choices below.

## Comparing and checking the models

This section tests the parts of the model and checks its fit.
[`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md)
chooses the reference distribution of the likelihood ratio from the two
models, and says which one it used.

``` r

betabin <- qpdreg(f, data = dja, family = "BetaBinomial")
qbd <- qpdreg(f, data = dja)
qbd_group <- qpdreg(f, ~ group, data = dja)
lrtest(bin, betabin)
#> Likelihood Ratio Test (Binomial vs. BetaBinomial)
#>   LRT = 7.1781, df = 1, p-value = 0.00369
#>   Null distribution: Self-Liang boundary mixture: 0.5*chi2(0) + 0.5*chi2(1) 
#>   Note: r = 0 is on the boundary of the parameter space
lrtest(qbd, qbd_group)
#> Likelihood Ratio Test (QBD2 vs. QBD2)
#>   LRT = 5.5784, df = 1, p-value = 0.01818
#>   Null distribution: chi-square with 1 df
```

In the first test the null value r = 0 is the end of the parameter space
of the beta-binomial, and the reference is an equal mixture of a point
mass at zero and a chi-square with one degree of freedom (Self and
Liang, 1987). The binomial is clearly rejected. The second test adds a
covariate to s, a regular case, and gives moderate evidence that the
dispersion differs between the groups.

The QPD-II asks whether r adds something to s. The beta-binomial and the
QBD-II are not nested in each other, and the AIC compares them, as does
the mean logarithmic score of
[`scoring.rules()`](https://evandeilton.github.io/lagrangereg/reference/scoring.rules.md),
which is lower for a better predictive distribution.

``` r

qpd_group <- qpdreg(f, ~ group, data = dja, family = "QPD2")
models <- list(Binomial = bin, BetaBinomial = betabin, QBD2 = qbd,
               "QBD2, s by group" = qbd_group, "QPD2, s by group" = qpd_group)
round(t(sapply(models, function(m)
  c(logLik = m$logLik, df = m$df, AIC = AIC(m),
    log.score = scoring.rules(m)$mean.log.score, code = m$convergence))), 3)
#>                    logLik df     AIC log.score code
#> Binomial         -110.692  2 225.384     1.476    0
#> BetaBinomial     -107.103  3 220.206     1.428    0
#> QBD2             -106.472  3 218.944     1.420    0
#> QBD2, s by group -103.683  4 215.366     1.382    0
#> QPD2, s by group -103.606  5 217.212     1.381    7
```

The parameter r adds almost nothing: `lrtest(qbd_group, qpd_group)` has
p-value 0.7. This p-value is approximate, as a note of the test says,
because the information of s and r can be nearly singular there. With an
identity link and a constant s it is exactly singular, because the
scores of s and r are proportional at r = 0, and
[`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md)
gives `NA` in place of a p-value. The QBD-II with a dispersion for each
group has the lowest AIC. The scores use the herds of the fit, which
favors larger models.

The worm plot shows how the randomized quantile residuals depart from
the normal distribution that they follow, approximately, under a correct
model. An upward slope means that the data vary more than the model
says.

``` r

op <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
wormplot(bin, ylim = c(-1.3, 1.3), col = "#0072B2")
wormplot(qbd_group, ylim = c(-1.3, 1.3), col = "#0072B2")
par(op)
```

![Worm plots of the binomial and of the QBD-II with dispersion by group.
The binomial points rise from lower left to upper right, and most QBD-II
points are near the zero
line.](proportions_files/figure-html/fig-worm-1.png)

The binomial points rise from left to right, and those of the QBD-II
stay near zero except for a few of the lowest residuals. The residuals
have a random part, which is largest in small herds: the lowest one of
the second plot belongs to a herd of size 1, which says almost nothing
about the model.

## The effect of the treatment

This section turns the coefficients into statements about mortality.

``` r

wald <- confint(qbd_group)
profile <- confint(qbd_group, type = "profile")
cbind(estimate = coef(qbd_group), wald, profile)
#>                 estimate     2.5 %     97.5 %      2.5 %     97.5 %
#> (Intercept)   -0.5884669 -1.030151 -0.1467823 -1.0530600 -0.1497947
#> groupTREAT    -0.8597183 -1.368469 -0.3509675 -1.3685147 -0.3355706
#> s:(Intercept)  1.1639187  0.542532  1.7853054  0.5553211  1.8152863
#> s:groupTREAT  -1.7314064 -3.870028  0.4072154       -Inf -0.2371560
```

After the estimate come the Wald limits, the estimate plus and minus
1.96 standard errors, and the profile likelihood limits, which hold the
values that a likelihood ratio test does not reject. For the mean they
nearly agree. The odds of death in a treated herd are 0.42 times those
in a control herd, with a 95% profile interval from 0.25 to 0.71. This
interval takes the herds as independent, an assumption that the next
section examines. The standard error of the coefficient is 0.26, against
0.20 in the binomial model.

For `s:groupTREAT` the two intervals disagree. The Wald interval
contains zero, and the profile interval does not, in agreement with the
test of the previous section. As this coefficient decreases, the s of
the treated herds approaches its lower limit and the log-likelihood
levels off before the values are rejected, so the lower profile limit is
`-Inf`. A Wald interval, symmetric by construction, cannot show this,
and the profile interval is the one to report. A profile limit can also
be `NA`, with a warning, or too close to the estimate when the search
misses a better maximum; see
[`?confint.lagrangereg`](https://evandeilton.github.io/lagrangereg/reference/confint.lagrangereg.md).

The link of s was a matter of judgment, so the coefficient of the
treatment is compared under the other choices.

``` r

effect <- function(m) c(estimate = coef(m)[["groupTREAT"]],
                        confint(m, "groupTREAT", type = "profile")[1, ], code = m$convergence)
round(t(sapply(c(by_link, list(BetaBinomial = betabin)), effect)), 2)
#>              estimate 2.5 % 97.5 % code
#> softmin         -0.86 -1.37  -0.34    0
#> identity        -0.83 -1.33  -0.31    4
#> log             -0.84 -1.35  -0.31    7
#> BetaBinomial    -0.85 -1.35  -0.34    0
```

The four rows nearly agree. The identity fit has no standard errors but
has a profile interval, whose chi-square reference is not exact on a
wall. The mean has a logit link; the probit, cloglog and cauchit choices
of `link` give the same fit here, because each group has one
probability.

[`predict()`](https://rdrr.io/r/stats/predict.html) gives the
probabilities. It has no standard errors, but in a model without a
constant each coefficient of the mean is the logit of one probability,
and its interval can be transformed.

``` r

by_group <- update(qbd_group, . ~ 0 + group)
prob <- cbind(prob = predict(by_group, data.frame(group = levels(dja$group)), type = "prob"),
              plogis(confint(by_group, 1:2, type = "profile")))
round(prob, 2)
#>            prob 2.5 % 97.5 %
#> groupCTRL  0.36  0.26   0.46
#> groupTREAT 0.19  0.15   0.23
```

The estimated mortality is 36% in control herds and 19% in treated ones.
The last figure repeats the first one with the QBD-II.

``` r

plot_herds(qbd_group)
```

![Proportion of dead animals against herd size in control and treated
herds, with the QBD-II probability and 95 percent limits. The limits of
the control group are much wider than the binomial
ones.](proportions_files/figure-html/fig-qbd-1.png)

The limits for the control herds are wide even for large herds: the mean
mortality of the group says little about a particular untreated herd.
These limits treat the estimates as known, so they are somewhat too
narrow for a new herd.

## Influential herds and the role of villages

This section asks how much the results depend on single herds and on the
design.
[`local.influence()`](https://evandeilton.github.io/lagrangereg/reference/local.influence.md)
measures the effect on the estimates of small changes in the weight of
each herd (Cook, 1986). The values B_i add up to one over the herds. The
table has the five largest, with the coefficient of the treatment and
the p-value of a common dispersion in the model fitted without that
herd.

``` r

influence <- local.influence(qbd_group)
top <- order(influence$B.i, decreasing = TRUE)[1:5]
without <- t(sapply(top, function(i) {
  m <- qpdreg(f, ~ group, data = dja[-i, ])
  same <- qpdreg(f, data = dja[-i, ])
  c(effect = coef(m)[["groupTREAT"]], p.dispersion = lrtest(same, m)$p.value)
}))
cbind(dja[top, c("group", "village", "n", "y")],
      B = round(influence$B.i[top], 3), round(without, 3))
#>    group village  n  y     B effect p.dispersion
#> 39 TREAT     SAM 10  5 0.155 -0.921        0.004
#> 71  CTRL     BAN 26 18 0.147 -0.689        0.046
#> 1   CTRL     BAK 12  0 0.115 -0.976        0.050
#> 34  CTRL     BAK 23  3 0.059 -0.978        0.039
#> 62 TREAT     LAY 11  0 0.047 -0.817        0.008
```

These herds have many deaths, or few, for their size. Without any one of
them, the coefficient of the treatment stays between -0.98 and -0.69,
within one standard error of the estimate -0.86. The evidence for a
difference in dispersion is less stable. The record of such a herd
should be checked, and the results reported with and without it, but it
should not be deleted for being unusual: such herds are what the
dispersion describes.

The design matters more. In the data, no village has herds of both
groups. A difference between villages, in pasture or in disease, is
therefore mixed with the effect of the treatment. Herds of one village
may also be alike, as the two herds of `BAK` with few deaths suggest,
and the models above ignore it. One check takes the village as the
cluster, with its animals added up.

``` r

# One row per village, because each has one group
villages <- aggregate(cbind(y, n) ~ village + group, data = dja, FUN = sum)
c(rows = nrow(villages), villages = nlevels(dja$village))
#>     rows villages 
#>       19       19
by_village <- list(BetaBinomial = qpdreg(f, data = villages, family = "BetaBinomial"),
                   "QBD2, softmin" = qpdreg(f, data = villages),
                   "QBD2, log" = qpdreg(f, data = villages, link.s = "log"))
cbind(round(t(sapply(by_village, effect)), 2), AIC = round(sapply(by_village, AIC), 1))
#>               estimate 2.5 % 97.5 % code  AIC
#> BetaBinomial     -0.60 -1.34   0.20    0 94.5
#> QBD2, softmin    -0.93 -1.64  -0.21    0 95.0
#> QBD2, log        -0.53 -1.28   0.30    0 94.1
```

The estimates still favor the treatment, but the intervals are wide and
depend on the model. Only one of the three excludes zero, and the AIC
does not separate the models. The link of s matters now because the
villages differ much in size: `"softmin"` gives the large ones more
weight.

A second check does not rely on a model for the variation between
villages. If the treatment made no difference and the villages were
otherwise comparable, the labels of the groups could be exchanged among
the villages. The p-value is the share of random exchanges with a
coefficient at least as far from zero as the observed one.

``` r

set.seed(1)
position <- match(dja$village, villages$village)
exchanged <- replicate(199, {
  shuffled <- transform(dja, group = sample(villages$group)[position])
  coef(qpdreg(f, ~ group, data = shuffled))[["groupTREAT"]]
})
(1 + sum(abs(exchanged) >= abs(coef(qbd_group)[["groupTREAT"]]))) / 200
#> [1] 0.155
```

With 199 exchanges this p-value has a simulation error of about 0.03. A
coefficient like the observed one is not rare among random allocations,
so the evidence is much weaker with villages as the units than it seemed
with herds.

## Conclusion

This section states what the data support. The estimated mortality
before one year is 19% in treated herds and 36% in control herds, an
odds ratio of 0.42. The interval from 0.25 to 0.71 takes the herds as
independent, and is too narrow if herds of one village are alike. At
that level the estimate changes little with the link of s or without any
one of the five most influential herds. The control herds vary much more
than a binomial and the treated ones do not, but the evidence for this
difference is moderate and rests partly on a few herds.

No village has herds of both groups, so the effect of the treatment
cannot be separated from differences between villages. The data suggest
a lower mortality where the ewes were dewormed, and do not establish it.
A firmer conclusion needs more villages, or both groups within each
village.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhauser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Cook, R. D. (1986). Assessment of local influence. *Journal of the Royal
Statistical Society, Series B*, 48(2), 133-169.
[doi:10.1111/j.2517-6161.1986.tb01398.x](https://doi.org/10.1111/j.2517-6161.1986.tb01398.x)

Lancelot, R., Faye, B., Juanès, X., Ndiaye, M., Pérochon, L. and
Tillard, E. (1998). La base de données BAOBAB : un outil pour modéliser
la production et la santé des petits ruminants dans les systèmes
d’élevage traditionnels au Sénégal. *Revue d’élevage et de médecine
vétérinaire des pays tropicaux*, 51(2), 135-146.
[doi:10.19182/remvt.9640](https://doi.org/10.19182/remvt.9640)

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*, 82(398),
605-610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)
