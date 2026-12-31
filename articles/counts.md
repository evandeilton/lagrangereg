# Doctor visits and credit reports: two count regressions

This vignette analyzes two published data sets of counts, from the
question to a sentence for a report. The first asks how often elderly
people on Medicaid see a doctor, and whether those in a managed care
program go less often. The second asks which credit card applicants have
derogatory reports, where one group has only zeros. Both start from
[`glm()`](https://rdrr.io/r/stats/glm.html) and
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) and add
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md).
The basic use of the package is in
[`vignette("lagrangereg")`](https://evandeilton.github.io/lagrangereg/articles/lagrangereg.md),
and counts out of a known number of trials are in
[`vignette("proportions")`](https://evandeilton.github.io/lagrangereg/articles/proportions.md).

## Doctor visits of elderly Medicaid eligibles

This section presents the data and the question. `Medicaid1986`, in the
package ‘AER’ (Kleiber and Zeileis, 2008), comes from the 1986 Medicaid
Consumer Survey in two counties of California. Gurmu (1997) modeled the
number of doctor visits with Poisson, negative binomial and hurdle
regressions, separately for two programs: families with dependent
children, and people with Supplementary Security Income (SSI). We use
the SSI sample, in which everybody is 65 or older. The families are a
different population, mostly women around 30.

``` r

library(lagrangereg)
data("Medicaid1986", package = "AER")
ssi <- subset(Medicaid1986, program == "ssi")
ssi$age10 <- (ssi$age - 78) / 10  # decades from age 78, the mean
t(sapply(split(ssi, ssi$enroll), function(d) c(persons = nrow(d), visits = mean(d$visits),
  variance = var(d$visits), none = mean(d$visits == 0), max = max(d$visits),
  days = mean(d$exposure), health1 = mean(d$health1))))
#>     persons   visits  variance      none max     days     health1
#> no      264 2.272727 14.533702 0.3295455  50 103.6856 -0.02399242
#> yes     247 2.194332  7.539317 0.3319838  14 104.6316  0.02567206
```

The rows are the persons not enrolled and enrolled in the managed care
program. Both groups average a little over two visits in about 104 days,
with variances several times the means. The health index `health1` is
the first principal component of three variables: functional
limitations, acute conditions and chronic conditions. It has mean zero
and a standard deviation of 1.4. The help page does not say which end is
poor health. Larger values go with more visits, which suggests poor
health, but the visits themselves cannot confirm it.

Each person was observed for 71 to 120 days (`exposure`). Visits
accumulate with time, so the logarithm of the days enters as an offset,
a term with coefficient fixed at one, and the model describes visits per
100 days. The other covariates are those of Gurmu (1997), with age and
its square.

## The familiar models and the generalized Poisson

This section fits the usual models and one more. The Poisson has
variance equal to the mean \mu. The negative binomial of `glm.nb()` has
variance \mu + \mu^2/\theta, so that the ratio of variance to mean grows
with the mean. In the generalized Poisson (`family = "GPD"`; Consul and
Famoye, 2006) the variance is \phi\mu, with the same ratio \phi for
everybody, as in a quasi-Poisson model but with a full distribution.
`"NB1"` is a negative binomial with that same variance. All of them have
a log link for the mean.

``` r

f <- visits ~ health1 + health2 + access + age10 + I(age10^2) + gender + married + ethnicity +
  school + children + income + enroll + offset(log(exposure / 100))
pois <- glm(f, family = poisson, data = ssi)
nb2 <- MASS::glm.nb(f, data = ssi)
gpd <- lkdreg(f, data = ssi, family = "GPD")
nb1 <- lkdreg(f, data = ssi, family = "NB1")
c(Poisson = AIC(pois), glm.nb = AIC(nb2), NB1 = AIC(nb1), GPD = AIC(gpd))
#>  Poisson   glm.nb      NB1      GPD 
#> 2396.544 1982.356 1984.522 1979.709
main <- c("health1", "health2", "I(age10^2)", "enrollyes")
se <- function(m) sqrt(diag(vcov(m)))[main]
round(cbind(Poisson = coef(pois)[main], se = se(pois), glm.nb = coef(nb2)[main], se = se(nb2),
            GPD = coef(gpd)[main], se = se(gpd)), 3)
#>            Poisson    se glm.nb    se    GPD    se
#> health1      0.248 0.020  0.273 0.036  0.211 0.030
#> health2     -0.069 0.043 -0.145 0.077 -0.130 0.068
#> I(age10^2)  -0.471 0.060 -0.421 0.089 -0.455 0.092
#> enrollyes   -0.074 0.061 -0.087 0.107 -0.037 0.096
```

The Poisson is far behind, and its standard errors are too small,
between a half and two thirds of the others, because it ignores the
extra variation. Among the other three, the GPD has the lowest AIC, by
2.6 over `glm.nb()`. That is a slight preference, not a verdict, so the
main results below are given under both.

Before the distribution is refined, the mean should be right. The first
check estimates the coefficient of the logarithm of the days, which the
offset fixes at one, and the second compares observed and fitted visits
in five groups of equal size, from the lowest to the highest values of
the health index, with and without a quadratic term.

``` r

free <- update(gpd, . ~ . + log(exposure))  # its coefficient is added to the 1 of the offset
round(1 + c(exponent = coef(free)[["log(exposure)"]], confint(free, "log(exposure)")), 2)
#> exponent                   
#>     0.21    -0.98     1.39
fifth <- cut(ssi$health1, quantile(ssi$health1, 0:5 / 5), include.lowest = TRUE)
gpd2 <- update(gpd, . ~ . + I(health1^2))
by_fifth <- function(x) tapply(x, fifth, mean)
round(rbind(observed = by_fifth(ssi$visits), linear = by_fifth(fitted(gpd)),
            quadratic = by_fifth(fitted(gpd2))), 2)
#>           [-2.26,-1.37] (-1.37,-0.65] (-0.65,0.416] (0.416,1.32] (1.32,4.81]
#> observed           1.05          1.87          1.94         2.66        3.72
#> linear             1.43          1.78          2.01         2.51        3.47
#> quadratic          1.23          1.77          2.15         2.74        3.32
```

The days vary little, and the 95% interval of their coefficient contains
both one and zero: the data neither confirm nor reject the offset, which
we keep because visits accumulate with time. The model that is linear in
`health1` predicts too many visits for the lowest fifth. The quadratic
term corrects part of this (likelihood ratio test, p = 0.017), and we
keep it.

## Does the model need a dispersion submodel or a zero part?

This section asks whether the distribution describes the counts, or
needs one of two extensions. With `formula.phi` the ratio \phi depends
on covariates. With `formula.zi` some persons have a zero with
certainty, on top of the zeros of the count distribution (Lambert,
1992). The simplest versions let \phi change with the health index and
give everybody the same probability of a certain zero.

``` r

check <- function(d) {
  m <- update(gpd2, data = d)
  c(phi = m$phi[1], p.phi.health = lrtest(m, update(m, formula.phi = ~ health1))$p.value,
    p.zero = lrtest(m, update(m, formula.zi = ~ 1))$p.value, AIC.GPD = AIC(m),
    AIC.glm.nb = AIC(MASS::glm.nb(formula(m), data = d)), AIC.NB1 = AIC(update(m, family = "NB1")))
}
all_persons <- check(ssi)
round(all_persons, 3)
#>          phi p.phi.health       p.zero      AIC.GPD   AIC.glm.nb      AIC.NB1 
#>        3.184        0.025        1.000     1975.975     1977.856     1980.677
```

The same probability of a certain zero for all adds nothing. The
dispersion seems to increase with the health index, with a p-value of
0.025. Before believing it, we look for persons on whom the fit depends.
[`local.influence()`](https://evandeilton.github.io/lagrangereg/reference/local.influence.md)
gives each person’s share of the total influence on the estimates (Cook,
1986).

``` r

share <- drop(local.influence(gpd2)$B.i)
top <- order(share, decreasing = TRUE)[1:3]
cbind(ssi[top, c("visits", "exposure", "age", "health1", "gender", "enroll")],
      share = round(share[top], 3))
#>     visits exposure age health1 gender enroll share
#> 755     50      119  82   1.728   male     no 0.119
#> 720      8       99  98   1.577 female    yes 0.014
#> 942      0      118  82   0.486   male     no 0.012
others <- ssi[-top[1], ]
without_him <- check(others)
round(without_him, 3)
#>          phi p.phi.health       p.zero      AIC.GPD   AIC.glm.nb      AIC.NB1 
#>        2.780        0.352        0.390     1942.054     1949.216     1940.985
```

One man, not enrolled, had 50 visits in 119 days, and carries 12% of the
total influence. The last line repeats the checks without him, and the
evidence for the dispersion submodel is gone, with a p-value of 0.35. We
therefore keep a constant \phi and no zero part. The GPD stays ahead of
`glm.nb()`, and the NB1 becomes as good as the GPD. Fifty visits in 17
weeks are unusual but possible, and nothing in the data says that the
record is wrong, so he stays in the analysis and the report mentions
him.

The figure compares the number of persons with 0, 1, 2, … visits with
the number expected under each model, the sum over persons of the fitted
probabilities.

``` r

nb2 <- update(nb2, . ~ . + I(health1^2))
pois <- update(pois, . ~ . + I(health1^2))
expected <- function(prob) {
  e <- sapply(0:12, function(k) sum(prob(k)))
  c(e, nrow(ssi) - sum(e))
}
freq <- cbind(
  observed = tabulate(pmin(ssi$visits, 13) + 1, 14),
  Poisson = expected(function(k) dpois(k, fitted(pois))),
  glm.nb = expected(function(k) dnbinom(k, mu = fitted(nb2), size = nb2$theta)),
  GPD = expected(function(k) lagrangedist::dlkd(k, gpd2$mu, gpd2$phi, beta = 0)))
rownames(freq) <- c(0:12, "13+")
par(mar = c(4, 4, 1, 1))
x <- barplot(freq[, "observed"], col = "grey85", border = NA, ylim = c(0, 180), cex.names = 0.8,
             xlab = "Doctor visits in the observation period", ylab = "Persons")
points(x, freq[, "Poisson"], pch = 4, lwd = 2, col = "#D55E00")
points(x, freq[, "glm.nb"], pch = 2, lwd = 2, col = "#009E73")
points(x, freq[, "GPD"], pch = 19, col = "#0072B2")
legend("topright", bty = "n", pch = c(15, 4, 2, 19), pt.lwd = 2,
       col = c("grey85", "#D55E00", "#009E73", "#0072B2"),
       legend = c("Observed", "Poisson", "glm.nb", "GPD"))
```

![Bars of the observed number of persons with 0 to 12 and 13 or more
visits, with the numbers expected under three models. The Poisson
expects half of the observed zeros and too many counts of one to three;
the negative binomial and the generalized Poisson follow the bars
closely.](counts_files/figure-html/frequencies-1.png)

``` r

round(t(freq[1:6, ]), 1)
#>              0     1     2    3    4    5
#> observed 169.0 103.0  71.0 56.0 43.0 14.0
#> Poisson   89.8 123.2 108.0 78.0 50.3 29.9
#> glm.nb   166.6 112.1  73.1 48.2 32.4 22.2
#> GPD      169.6 106.3  71.3 48.8 33.8 23.6
```

The Poisson expects 90 persons without a visit, and there are 169. This
gap is often read as a need for a zero-inflated or hurdle model. Here
the GPD and the negative binomial close it with one dispersion
parameter.

## Visits by enrollment and by the health index

This section turns the coefficients into visits. The exponential of a
coefficient is a ratio of means: enrolled persons have 0.95 times the
visits of the others with the same covariates. A ratio is hard to judge
without its base, here about 2.1 visits in 100 days, and the
coefficients of a quadratic cannot be read one by one. We therefore
compute mean visits. The function gives all persons the same value of
one covariate, keeps their other covariates, and averages the fitted
means, or their differences if there is a second value. The interval
comes from the delta method, because
[`predict()`](https://rdrr.io/r/stats/predict.html) has no standard
errors. The function is for models with a log link, from
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
or `glm.nb()`, and leaves the offset out, which here means 100 days.

``` r

# Average fitted mean with covariate `name` set to `to`, or its change from `from` to `to`.
# Log link; the offset is taken as 0.
mean_count <- function(fit, data, name, to, from = NULL) {
  at <- function(value) {
    data[[name]][] <- value  # one value for everybody; [] keeps the levels of a factor
    X <- model.matrix(delete.response(terms(fit)), data)
    mu <- drop(exp(X %*% coef(fit)[colnames(X)]))
    list(mean = mean(mu), gradient = colMeans(mu * X))
  }
  a <- at(to)
  if (!is.null(from)) a <- Map(`-`, a, at(from))
  V <- vcov(fit)[names(a$gradient), names(a$gradient)]
  a$mean + c(estimate = 0, lower = -1.96, upper = 1.96) * sqrt(drop(a$gradient %*% V %*% a$gradient))
}
q <- quantile(ssi$health1, c(0.25, 0.75), names = FALSE)
fits <- list(GPD = gpd2, "GPD without him" = update(gpd2, data = others), glm.nb = nb2)
enrolled <- t(sapply(fits, mean_count, ssi, "enroll", to = "yes", from = "no"))
health <- t(sapply(fits, mean_count, ssi, "health1", to = q[2], from = q[1]))
round(enrolled, 2)  # enrolled minus not enrolled
#>                 estimate lower upper
#> GPD                -0.11 -0.51  0.29
#> GPD without him    -0.08 -0.46  0.30
#> glm.nb             -0.21 -0.66  0.23
round(health, 2)    # upper minus lower quartile of health1
#>                 estimate lower upper
#> GPD                 1.26  0.87  1.65
#> GPD without him     1.21  0.84  1.57
#> glm.nb              1.54  1.09  1.98
```

No model shows a clear difference between enrolled and other persons;
the intervals say how large a difference the data leave open. The visits
increase with the health index in all three. The next figure has the
whole curve, with the observed means of the five groups.

``` r

grid <- seq(-2.2, 3, 0.2)
curve_h <- sapply(grid, function(h) mean_count(gpd2, ssi, "health1", to = h))
par(mar = c(4, 4, 1, 1))
plot(grid, curve_h[1, ], type = "l", lwd = 2, col = "#0072B2", ylim = c(0, 5),
     xlab = "Health index (health1)", ylab = "Mean visits in 100 days")
polygon(c(grid, rev(grid)), c(curve_h[2, ], rev(curve_h[3, ])), col = "#0072B233", border = NA)
points(by_fifth(ssi$health1), by_fifth(100 * ssi$visits / ssi$exposure), pch = 19)
legend("topleft", bty = "n", pch = c(NA, 19), lwd = c(2, NA), col = c("#0072B2", "black"),
       legend = c("GPD, 95% band", "Observed mean, fifths of the sample"))
```

![Mean visits in 100 days against the health index. The fitted curve
rises from about one visit at the lowest values to more than three at
the highest, with a band that widens at the right end; the observed
means of five groups lie near the
curve.](counts_files/figure-html/health-curve-1.png)

The curve stops at 3, because only 2% of the persons are beyond. A
report could say the following. *Among 511 people aged 65 or more and
eligible for Medicaid, those enrolled in managed care had 0.11 fewer
doctor visits per 100 days than the others with the same recorded
characteristics (95% interval from 0.51 fewer to 0.29 more; generalized
Poisson regression). Without one person with 50 visits the difference
was 0.08 fewer (0.46 fewer to 0.30 more). Persons at the upper quartile
of an index of limitations and conditions had 1.26 more visits than
those at the lower quartile (0.87 to 1.65); the direction of the index
is not documented.* The quadratic form was chosen with the same data, so
the last interval may be somewhat too narrow. The data do not say how
people came to be enrolled: the comparison is an association and not the
effect of the program, and it does not exclude a difference of half a
visit.

## Derogatory credit reports: a group with only zeros

This section takes a case with many more zeros, and asks whether they
need separate treatment. `CreditCard`, also in ‘AER’, is Table F21.4 of
Greene (2003). The response `reports` is the number of major derogatory
reports of an applicant for a credit card. The help page
[`?AER::Greene2003`](https://rdrr.io/pkg/AER/man/Greene2003.html)
reproduces two of his models with age, income, home ownership and card
expenditure: a Poisson, and a “split population” model, which is a
zero-inflated Poisson. We leave the expenditure out. It is zero for
every applicant who was refused, and those refused have many more
reports, so it is partly a consequence of the response. Seven applicants
with a recorded age below one year are left out too.

``` r

data("CreditCard", package = "AER")
cards <- transform(subset(CreditCard, age >= 18), age10 = (age - 35) / 10,
                   income2 = log2(income / 3), none = active == 0)
g <- reports ~ age10 + income2 + owner
split_pois <- lkdreg(g, formula.zi = ~ 1, data = cards, family = "Poisson")
card_gpd <- lkdreg(g, data = cards, family = "GPD")
card_zi <- update(card_gpd, formula.zi = ~ 1)
c(Poisson = AIC(glm(g, poisson, cards)), "Poisson + zero part" = AIC(split_pois),
  glm.nb = AIC(MASS::glm.nb(g, cards)), GPD = AIC(card_gpd), "GPD + zero part" = AIC(card_zi))
#>             Poisson Poisson + zero part              glm.nb                 GPD 
#>            2957.361            2269.991            2102.259            2096.442 
#>     GPD + zero part 
#>            2097.905
```

80% of the applicants have no report. The zero part improves the Poisson
enormously and declares 77% of the applicants to be certain zeros, but
an overdispersed model without a zero part is better still, and adding
one to it gains nothing (likelihood ratio test, p = 0.23). As with the
visits, a large share of zeros is not evidence of a separate process.

The place to look for one is the subject matter. A derogatory report
usually concerns a credit account, and some applicants have no active
account.

``` r

with(cards, table("no account" = none, "any report" = reports > 0))
#>           any report
#> no account FALSE TRUE
#>      FALSE   835  258
#>      TRUE    219    0
nb_all <- MASS::glm.nb(update(g, . ~ . + log2(active + 1)), data = cards)
holders <- transform(subset(cards, !none), active2 = log2(active))
hold_nb <- MASS::glm.nb(update(g, . ~ active2 + .), data = holders)
hold_gpd <- lkdreg(formula(hold_nb), data = holders, family = "GPD")
c("glm.nb, everybody" = AIC(nb_all), "glm.nb, holders" = AIC(hold_nb), "GPD, holders" = AIC(hold_gpd))
#> glm.nb, everybody   glm.nb, holders      GPD, holders 
#>          1968.736          1943.527          1954.198
round(exp(cbind(ratio = coef(hold_nb), confint.default(hold_nb)))[-1, ], 2)
#>          ratio 2.5 % 97.5 %
#> active2   1.73  1.50   1.99
#> age10     1.16  0.99   1.37
#> income2   1.03  0.79   1.34
#> owneryes  0.43  0.31   0.60
```

None of the 219 applicants without an active account has a report. With
the share of applicants with reports seen among those with a single
account, about 15 of them would have one. The zeros of this group can be
stated as a fact, and the counts modeled for the holders of accounts.
Certain zeros add nothing to the log-likelihood, so the AIC of this
analysis can be compared with that of a `glm.nb()` for everybody with
the number of accounts in the mean: it is lower by 25.

Among the holders `glm.nb()` is the better model, and it expects 836
zeros where 835 were observed. What
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
contributes in this case is the test of a zero part, which `glm.nb()`
does not have; the final model is `glm.nb()`. A report could say: *no
applicant without an active account had a derogatory report. Among the
others, twice as many active accounts went with 1.73 times as many
reports (95% interval 1.50 to 1.99), and homeowners had 0.43 times the
reports of other applicants (0.31 to 0.60), at the same age and income.*
The data describe applicants for one card at one time, and do not show
whether the accounts or the reports came first.

## With other data

This section sums up the steps to repeat. Fit the Poisson and
`glm.nb()`, add the GPD and the NB1, and compare the AIC, which helps to
tell whether the variance grows in proportion to the mean or faster.
Check the mean before the distribution. Add a dispersion submodel or a
zero part only where an overdispersed model fails, and see whether the
evidence survives without the most influential rows. If a known group
has only zeros, separate it by name. Look at the component `convergence`
of each
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
fit: 0 is an interior maximum, and
[`?lagrangereg.control`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md)
explains the other codes. Then report a difference in the units of the
count, with its interval.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhauser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Cook, R. D. (1986). Assessment of local influence. *Journal of the Royal
Statistical Society, Series B*, 48(2), 133-169.
[doi:10.1111/j.2517-6161.1986.tb01398.x](https://doi.org/10.1111/j.2517-6161.1986.tb01398.x)

Greene, W. H. (2003). *Econometric Analysis*, 5th edition. Prentice
Hall, Upper Saddle River, NJ. Data: Table F21.4 of the [online
complements](https://pages.stern.nyu.edu/~wgreene/Text/tables/tablelist5.htm).

Gurmu, S. (1997). Semi-parametric estimation of hurdle regression models
with an application to Medicaid utilization. *Journal of Applied
Econometrics*, 12(3), 225-242. Data: [Journal of Applied Econometrics
Data Archive](http://qed.econ.queensu.ca/jae/1997-v12.3/gurmu/).

Kleiber, C. and Zeileis, A. (2008). *Applied Econometrics with R*.
Springer, New York.
[doi:10.1007/978-0-387-77318-6](https://doi.org/10.1007/978-0-387-77318-6)

Lambert, D. (1992). Zero-inflated Poisson regression, with an
application to defects in manufacturing. *Technometrics*, 34(1), 1-14.
[doi:10.2307/1269547](https://doi.org/10.2307/1269547)
