# Proportions from litters and other clusters

A litter of rats, a pen of calves and a plate of seeds all give a number
of successes out of a known number of trials, and the trials of one
cluster are seldom independent. This vignette analyzes two experiments
with
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md).
The first asks whether a chemical in the diet of pregnant rats lowers
the survival of their pups, where litters differ more than a binomial
distribution allows. The second asks whether two species of snail die at
different rates, where the groups differ less. Each analysis starts from
the binomial model and ends with the sentences of a report. The basic
use of the package is in
[`vignette("lagrangereg")`](https://evandeilton.github.io/lagrangereg/articles/lagrangereg.md).

``` r

library(lagrangereg)
```

## Survival of rat pups under two diets

This section describes the experiment and its unit of analysis. The data
frame `rats` of the package ‘aod’ has an experiment of Weil (1970) that
Williams (1975) analyzed with a beta-binomial model. Sixteen pregnant
rats had a control diet during pregnancy and lactation, and sixteen had
a diet with a chemical. A row is a litter: `n` is the number of pups
alive at 4 days and `y` the number of these that survived the 21 days of
lactation.

``` r

data("rats", package = "aod")
totals <- aggregate(cbind(y, n) ~ group, data = rats, FUN = sum)
cbind(totals, litters = as.vector(table(rats$group)), survived = round(totals$y / totals$n, 3))
#>   group   y   n litters survived
#> 1  CTRL 142 158      16    0.899
#> 2 TREAT 112 145      16    0.772
with(rats, tapply(n - y, group, sort))
#> $CTRL
#>  [1] 0 0 0 0 0 0 1 1 1 1 1 1 2 2 3 3
#> 
#> $TREAT
#>  [1] 0 0 0 0 1 1 1 1 1 1 2 3 3 5 7 7
```

The second output has the pups lost in each litter. Survival was 90% in
the control group and 77% in the treated one. The treated losses are
concentrated: ten of the 16 litters lost one pup or none, and three lost
five or more. The diet was given to the mothers, so the experiment has
32 independent units, the litters, and not 303, the pups.

## Three familiar models

This section fits the models that most analysts would try first. The
binomial model takes the pups as independent. The quasi-binomial
multiplies its variance by one factor, estimated from the Pearson
residuals. In the beta-binomial model each litter has its own
probability of survival, drawn from a beta distribution, and the
parameter `phi` of
[`aod::betabin()`](https://rdrr.io/pkg/aod/man/betabin.html) is the
correlation between two pups of a litter.

``` r

f <- cbind(y, n - y) ~ group
bin <- glm(f, family = binomial, data = rats)
quasi <- glm(f, family = quasibinomial, data = rats)
bb <- aod::betabin(f, ~ 1, data = rats)
coefs <- list(binomial = summary(bin)$coefficients, quasibinomial = summary(quasi)$coefficients,
              "beta-binomial" = aod::summary(bb)@Coef)
effect <- t(sapply(coefs, function(m) unlist(m["groupTREAT", ])))
colnames(effect) <- c("estimate", "std.error", "statistic", "p.value")
round(effect, 3)
#>               estimate std.error statistic p.value
#> binomial        -0.961     0.330    -2.915   0.004
#> quasibinomial   -0.961     0.541    -1.778   0.086
#> beta-binomial   -0.664     0.460    -1.446   0.148
# Pearson statistic over its degrees of freedom in each group: near 1 for a binomial
pearson <- tapply(residuals(bin, type = "pearson")^2, rats$group, sum) / (table(rats$group) - 1)
round(pearson, 2)
#>  CTRL TREAT 
#>  1.27  4.11
```

The rows have the log odds ratio of survival, treated against control.
The binomial finds a clear effect, but its standard error ignores the
litters. The other two models take them into account, and have p-values
above 0.05. They share an assumption that the last line puts in doubt:
the control litters vary almost as a binomial, with a ratio of 1.3, and
the variance of the treated litters is about 4 times the binomial one.
When the correlation differs between groups and the model makes it
equal, the estimates of the beta-binomial mean are themselves biased
(Williams, 1988).

## How the dispersion may differ between the diets

This section fits a model in which the two groups can vary differently.
The quasi-binomial distribution of type II, QBD-II, is the default
family of
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md).
It has mean np, as the binomial, and a dispersion parameter s: zero
gives the binomial, a positive value makes the litters more different,
and a negative value makes them more alike. The formula is that of
[`glm()`](https://rdrr.io/r/stats/glm.html).

``` r

qbd <- qpdreg(f, data = rats)
qbd$convergence
#> [1] 0
round(summary(qbd)$coefficients, 3)
#>               Estimate Std. Error z value Pr(>|z|)
#> (Intercept)      2.208      0.361   6.114    0.000
#> groupTREAT      -1.124      0.496  -2.267    0.023
#> s:(Intercept)    1.749      0.318   5.500    0.000
```

The convergence code 0 means an interior maximum, where all standard
errors are available. The coefficient `s:(Intercept)` is on the scale of
a link, and the link says what one parameter assumes. With the default,
`"softmin"`, s is proportional to about \min(p, 1 - p)/n: it is smaller
where nearly all pups survive, and in larger litters. The treated
litters, with a lower survival, then have a larger s without a parameter
of their own. With `"identity"`, s is the same number in all litters. A
second formula, `~ group`, gives each diet its own dispersion, as
[`aod::betabin()`](https://rdrr.io/pkg/aod/man/betabin.html) can also
do. The table compares them.

``` r

same_s <- qpdreg(f, data = rats, link.s = "identity")
own_s <- qpdreg(f, ~ group, data = rats, link.s = "identity")
own <- qpdreg(f, ~ group, data = rats)
bb2 <- aod::betabin(f, ~ group, data = rats)
qrow <- function(m) c(summary(m)$coefficients["groupTREAT", 1:2], AIC = AIC(m))
arow <- function(m) c(unlist(aod::summary(m)@Coef["groupTREAT", 1:2]), 2 * (m@nbpar - m@logL))
fits <- rbind("QBD-II, same s" = qrow(same_s), "beta-binomial, same phi" = arow(bb),
  "QBD-II, default link" = qrow(qbd), "QBD-II, default link, by diet" = qrow(own),
  "QBD-II, s by diet" = qrow(own_s), "beta-binomial, phi by diet" = arow(bb2))
round(fits, 2)
#>                               Estimate Std. Error    AIC
#> QBD-II, same s                   -0.64       0.46 116.58
#> beta-binomial, same phi          -0.66       0.46 117.22
#> QBD-II, default link             -1.12       0.50 114.07
#> QBD-II, default link, by diet    -1.07       0.46 113.94
#> QBD-II, s by diet                -1.14       0.47 112.96
#> beta-binomial, phi by diet       -1.13       0.46 113.57
p_disp <- c(default = lrtest(qbd, own)$p.value, identity = lrtest(same_s, own_s)$p.value)
round(p_disp, 3)
#>  default identity 
#>    0.144    0.018
```

The effect is near -0.6 in the two models that force the same s or the
same correlation on both diets, and near -1.1 in the four that let the
dispersion differ, whether by a second parameter or by the default link.
The last line tests the second parameter. Its p-value is 0.14 with the
default link and 0.02 with a constant s, so whether the diets need
separate parameters depends on the link. We go on with the default link,
which has one parameter less and nearly the lowest AIC. The
beta-binomial with `phi` by diet serves as well.

## Does the model describe the litters?

This section compares the fitted distribution with the data, and asks
how much the result depends on one litter and on the model. The figure
has the number of litters by pups lost, and the numbers expected under
the binomial and the QBD-II, added over the litters with their own
sizes.

``` r

lost <- 0:8
expected <- function(size, p, s)
  sapply(lost, function(k) sum(lagrangedist::dqbd2(k, size, 1 - p, s)))
par(mfrow = c(1, 2), mar = c(4, 4, 2, 1), xpd = TRUE)
for (g in levels(rats$group)) {
  i <- rats$group == g
  observed <- table(factor(rats$n[i] - rats$y[i], levels = lost))
  x <- barplot(observed, ylim = c(0, 8), col = "grey85", border = NA, xlab = "Pups lost",
               ylab = "Litters", main = c(CTRL = "Control", TREAT = "Treated")[[g]])
  points(x, expected(rats$n[i], fitted(bin)[i], 0), pch = 4, lwd = 2, col = "#D55E00")
  points(x, expected(rats$n[i], qbd$fitted.prob[i], qbd$s[i]), pch = 19, col = "#0072B2")
}
legend("topright", c("Observed", "Binomial", "QBD-II"), pch = c(15, 4, 19), pt.lwd = 2,
       col = c("grey85", "#D55E00", "#0072B2"), bty = "n")
```

![Number of litters against pups lost, in two panels. In the control
group the binomial is close to the bars and the QBD-II expects too many
litters without a loss. In the treated group the binomial expects too
few litters without a loss and too few with five or more, and the QBD-II
is closer to the bars.](proportions_files/figure-html/fig-rats-1.png)

In the treated group the binomial expects most litters to lose one to
three pups, while the data have many litters with little or no loss and
a few with a heavy one, which the QBD-II follows better. In the control
group the binomial is closer: the QBD-II with one parameter expects too
many litters without a loss. A dispersion for each diet corrects this,
with nearly the same effect in the table above.

The function
[`local.influence()`](https://evandeilton.github.io/lagrangereg/reference/local.influence.md)
ranks the litters by their effect on the estimates. The model is
refitted without the first of them, and with the litter size in the
mean. The last lines need no model for the litters: they exchange the
diets at random and count how often the mean survivals differ as much as
in the data.

``` r

influence <- local.influence(qbd)$B.i
top <- which.max(influence)
without <- update(qbd, data = rats[-top, ])
ratio <- function(m) exp(c(odds.ratio = coef(m)[["groupTREAT"]],
                           confint(m, "groupTREAT", type = "profile")[1, ]))
odds <- rbind("all litters" = ratio(qbd), "without the top litter" = ratio(without),
              "with litter size" = ratio(update(qbd, . ~ . + n)))
round(odds, 2)
#>                        odds.ratio 2.5 % 97.5 %
#> all litters                  0.32  0.12   0.87
#> without the top litter       0.46  0.18   1.17
#> with litter size             0.45  0.16   1.22
set.seed(1)
gap <- function(group) diff(tapply(rats$y / rats$n, group, mean))
exchanged <- replicate(4999, gap(sample(rats$group)))
(p_exchange <- (1 + sum(abs(exchanged) >= abs(gap(rats$group)) - 1e-12)) / 5000)
#> [1] 0.0728
```

These are odds ratios of survival with 95% profile likelihood intervals,
the values that a likelihood ratio test does not reject. All point to
lower survival with the chemical, but the evidence is moderate. The top
litter lost all its 7 pups and has 40% of the total influence. The
interval includes 1 without it, and also with the litter size in the
model, although the number of pups alive at 4 days may itself depend on
a diet that started in pregnancy. The random exchange has a p-value of
0.07. The loss of a whole litter is the kind of harm that the study
looks for, so this litter stays, and the report says how much rests on
it.

## Survival, difference and risk of a heavy loss

This section turns the model into quantities for a report. Without a
constant in the mean, each coefficient is the logit of the survival of
one group. The function gives the survival of both groups in percent,
and their difference in points with an interval by the delta method.

``` r

loss <- function(m) {
  by_group <- update(m, . ~ 0 + group)
  p <- plogis(coef(by_group)[1:2])
  gradient <- p * (1 - p) * c(1, -1)
  se <- sqrt(drop(gradient %*% vcov(by_group)[1:2, 1:2] %*% gradient))
  d <- p[[1]] - p[[2]]
  100 * c(p, difference = d, lower = d - 1.96 * se, upper = d + 1.96 * se)
}
survival <- rbind("all litters" = loss(qbd), "without the top litter" = loss(without))
round(survival, 1)
#>                        groupCTRL groupTREAT difference lower upper
#> all litters                 90.1       74.7       15.4   1.3  29.5
#> without the top litter      90.0       80.5        9.5  -2.1  21.0
# Probability that a litter of ten loses half of its pups or more, by group
new <- data.frame(group = levels(rats$group))
s <- predict(qbd, new, type = "dispersion", size = 10)
heavy <- lagrangedist::pqbd2(4, 10, 1 - predict(qbd, new, type = "prob"), s, lower.tail = FALSE)
round(heavy, 2)
#> [1] 0.02 0.21
```

The survival of the treated group is lower here than the 77% of the
first table, because there each pup has the same weight, and here the
litters have more equal weights. A report could read: *survival from day
4 to day 21 was 90% in control litters and 75% in treated litters, a
difference of 15.4 percentage points (95% interval 1.3 to 29.5; odds
ratio 0.32, 0.12 to 0.87; QBD-II regression, 32 litters). The evidence
is moderate: without the one litter that had no survivors the difference
is 9.5 points (-2.1 to 21.0), and a permutation test has p = 0.07. Half
of the pups or more were lost in four of the 16 treated litters and in
no control litter; for a litter of ten the model puts this risk at about
21% in the treated group and 2% in the control group.*

## Snails that vary less than a binomial

This section has the opposite problem. The data frame `snails` of the
package ‘MASS’ (Venables and Ripley, 2002) comes from a completely
randomized experiment: groups of 20 snails of species A or B were held
for 1 to 4 weeks at one of three temperatures and four levels of
relative humidity, and the dead were then counted, one group for each
combination. The purpose, according to the help page, was to model
survival and in particular to test for differences between the species.

``` r

xtabs(Deaths ~ Species + Exposure, data = MASS::snails)
#>        Exposure
#> Species   1   2   3   4
#>       A   0   3  24  55
#>       B   0  11  69 113
snails <- transform(subset(MASS::snails, Exposure > 1), week = factor(Exposure),
                    humidity = (Rel.Hum - 70) / 10, warmth = (Temp - 15) / 5)
g <- cbind(Deaths, N - Deaths) ~ Species + week + humidity + warmth
sbin <- qpdreg(g, data = snails, family = "Binomial")
X2 <- sum(residuals(sbin, type = "pearson")^2)
c(Pearson = X2, df = nrow(snails) - length(coef(sbin)))
#>  Pearson       df 
#> 27.97609 66.00000
# The same statistic for data drawn from the fitted binomial
set.seed(1)
range(replicate(199, {
  new <- transform(snails, Deaths = rbinom(nrow(snails), N, sbin$fitted.prob))
  sum(residuals(update(sbin, data = new), type = "pearson")^2)
}))
#> [1]  42.8214 108.9834
```

No snail died in the first week. With a separate effect of each week,
those 24 groups have a fitted probability of zero and say nothing about
the other effects, so they are left out. The coefficients of the
covariates are for 10 points of humidity and for 5 °C. The Pearson
statistic is less than half of its degrees of freedom. Small expected
counts can also lower this statistic, but all 199 values from simulated
binomial data are above the observed 28.0. A model that misses an effect
on the mean tends to raise the statistic, not to lower it, so the groups
are more alike than independent snails would be. The data do not say
why. Each group may have had a similar mix of weak and strong animals,
or the counts may have been smoothed or adjusted, a question for those
who collected them.

A beta-binomial cannot describe this, because a correlation from random
probabilities is never negative. The quasi-binomial can, with a factor
below 1, and so can the QBD-II, with s \< 0. The lower limit of s
depends on the probability and size of each group, and the default link
follows it.

``` r

sbb <- qpdreg(g, data = snails, family = "BetaBinomial")
sqbd <- qpdreg(g, data = snails)
squasi <- glm(g, family = quasibinomial, data = snails)
est <- function(m) c(summary(m)$coefficients["SpeciesB", 1:2], AIC = AIC(m), code = m$convergence)
round(rbind(binomial = est(sbin), "beta-binomial" = est(sbb), "QBD-II" = est(sqbd),
            quasibinomial = c(summary(squasi)$coefficients["SpeciesB", 1:2], NA, NA)), 3)
#>               Estimate Std. Error     AIC code
#> binomial         1.287      0.162 203.014    0
#> beta-binomial    1.287      0.162 205.014    7
#> QBD-II           1.328      0.120 188.361    7
#> quasibinomial    1.287      0.105      NA   NA
```

Code 7 says that a parameter runs to its limit (see
[`?lagrangereg.control`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md)).
For the beta-binomial the limit is the binomial. For the QBD-II it is
the smallest variance that this link allows, and the AIC falls by 15;
the standard error takes the coefficient of s as fixed at the limit. The
estimates of the species effect are close, and the binomial has the
largest standard error: here the usual analysis is too cautious.

``` r

limits <- function(m, ...) {
  i <- order(m$fitted.prob)
  for (prob in c(0.025, 0.975))
    lines(m$fitted.prob[i], lagrangedist::qqbd2(prob, 20, m$fitted.prob[i], m$s[i]) / 20, ...)
}
par(mar = c(4, 4, 1, 1))
plot(sqbd$fitted.prob, snails$Deaths / snails$N, ylim = c(0, 1), pch = c(1, 19)[snails$Species],
     xlab = "Fitted probability of death (QBD-II)", ylab = "Proportion dead in the group")
abline(0, 1, col = "gray60")
limits(sbin, col = "#D55E00", lty = 2)
limits(sqbd, col = "#0072B2", lwd = 2)
legend("topleft", c("Species A", "Species B", "95% limits, binomial", "95% limits, QBD-II"),
       pch = c(1, 19, NA, NA), lty = c(NA, NA, 2, 1), lwd = c(NA, NA, 1, 2),
       col = c("black", "black", "#D55E00", "#0072B2"), bty = "n", cex = 0.9)
```

![Observed proportion of dead snails against the fitted probability for
72 groups. The points lie close to the diagonal and all are inside the
95 percent limits of the binomial. The limits of the QBD-II are narrower
for the larger
probabilities.](proportions_files/figure-html/fig-snails-1.png)

The limits are jagged because the counts are whole numbers. With 72
groups one or two would be expected outside, and none is, even for the
QBD-II. The next table has the odds ratios of death.

``` r

ratios <- exp(cbind(odds.ratio = coef(sbin), confint(sbin, type = "profile")))
ratios <- rbind(ratios[c("SpeciesB", "humidity", "warmth"), ], "SpeciesB, QBD-II" =
  exp(c(coef(sqbd)[["SpeciesB"]], confint(sqbd, "SpeciesB", type = "profile"))))
round(ratios, 2)
#>                  odds.ratio 2.5 % 97.5 %
#> SpeciesB               3.62  2.65   5.00
#> humidity               0.35  0.27   0.46
#> warmth                 1.59  1.32   1.92
#> SpeciesB, QBD-II       3.77  3.00   4.81
```

A report could read: *at the same exposure, humidity and temperature,
the odds of death of species B were 3.62 times those of species A (95%
profile interval 2.65 to 5.00; binomial regression, 72 groups of 20
snails). They were multiplied by 0.35 for each 10 points of humidity and
by 1.59 for each 5 °C. The counts varied less than a binomial (Pearson
statistic 28 on 66 degrees of freedom), so the intervals are probably
too wide; a QBD-II regression gives 3.00 to 4.81 for the species.* The
binomial interval comes first because the low variation has no known
cause and the QBD-II is at its limit.

## The same steps for other data

This section gathers what the two analyses have in common. The row of
the data is the unit that received the treatment. The Pearson statistic
of the binomial model, taken by group, says whether the rows vary more
or less than independent trials, and whether they do so equally. Where
groups vary differently, compare a model that forces the same dispersion
on them with one that does not, and look at the effect of interest in
both. Where the rows vary less than a binomial, its intervals are too
wide rather than too narrow. A mixed model is the better tool when
clusters are nested, such as litters of the same mother, because
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
takes its rows as independent. Counts without a number of trials are the
subject of
[`vignette("counts")`](https://evandeilton.github.io/lagrangereg/articles/counts.md).

## References

Lesnoff, M. and Lancelot, R. (2012). *aod: Analysis of Overdispersed
Data*. R package. <https://cran.r-project.org/package=aod>

Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
with S*, 4th edition. Springer, New York.
[doi:10.1007/978-0-387-21706-2](https://doi.org/10.1007/978-0-387-21706-2)

Weil, C. S. (1970). Selection of the valid number of sampling units and
a consideration of their combination in toxicological studies involving
reproduction, teratogenesis or carcinogenesis. *Food and Cosmetics
Toxicology*, 8, 177-182.
[doi:10.1016/s0015-6264(70)80337-6](https://doi.org/10.1016/s0015-6264%2870%2980337-6)

Williams, D. A. (1975). The analysis of binary responses from
toxicological experiments involving reproduction and teratogenicity.
*Biometrics*, 31(4), 949-952.
[doi:10.2307/2529820](https://doi.org/10.2307/2529820)

Williams, D. A. (1988). Estimation bias using the beta-binomial
distribution in teratology. *Biometrics*, 44(1), 305-309.
[doi:10.2307/2531921](https://doi.org/10.2307/2531921)
