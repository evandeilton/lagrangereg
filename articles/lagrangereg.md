# Regression for counts: a travel cost study with lagrangereg

What is a boating trip to a public lake worth to those who make it?
There is no market price, but those who live farther away pay more for
each trip and make fewer. This vignette estimates that relation from
counts of trips and ends with a value in dollars per trip. Two short
examples then cover rates and proportions, and the last section says
which model suits which data.

## The data

This section looks at the data and chooses the sample.
`RecreationDemand`, in the package ‘AER’, has the number of boating
trips to Lake Somerville, Texas, in 1980, from a survey of registered
owners of leisure boats (Seller, Stoll and Chavas, 1985). Its help page
fits a Poisson and a negative binomial, as in Cameron and Trivedi
(1998). The cost of a visit in dollars is `costS` for this lake, and
`costC` and `costH` for the lakes Conroe and Houston. The other
variables are a rating of the quality of the lake, water-skiing, income
and the payment of an annual user fee.

``` r

library(lagrangereg)
```

``` r

data("RecreationDemand", package = "AER")
boats <- RecreationDemand
table(rating = boats$quality, "any trip" = boats$trips > 0)
#>       any trip
#> rating FALSE TRUE
#>      0   372    2
#>      1    10   22
#>      2     7   24
#>      3    17   84
#>      4     7   60
#>      5     4   50
# The two owners for whom this lake is cheapest relative to the others
relative <- boats$costS / ((boats$costC + boats$costH) / 2)
boats[order(relative)[1:2], c("trips", "quality", "costS", "costC", "costH")]
#>     trips quality costS costC costH
#> 554     3       5 8.057 71.41 66.74
#> 659    88       2 6.210 22.49 25.46
odd <- which.min(relative)
visitors <- subset(boats[-odd, ], quality > 0)
```

The first owner of the second table would pay eight to nine times less
for this lake than for the others. The next largest ratio is less than
half of that, so the cost is implausible, and this owner is left out. A
rating of 0 is not a low one: according to the help page, it stands for
owners who had not visited the lake. The analysis keeps the 284 owners
with a rating. This selection is related to the response: nearly all
owners with trips have a rating and few of the others do, and at the
same costs for the other lakes those with a higher cost for this one are
less often among them. The results are about the number of trips of
owners who had visited the lake, not about the demand of all boat
owners.

## A first fit

This section fits the Poisson and then the same formula with
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md).
Both have a log link for the mean.

``` r

f <- trips ~ quality + ski + income + userfee + costC + costS + costH
pois <- glm(f, family = poisson, data = visitors)
sum(residuals(pois, type = "pearson")^2) / df.residual(pois)
#> [1] 6.539537
fit <- lkdreg(f, data = visitors, family = "GPD")
summary(fit)
#> Call:
#> lkdreg(formula = f, data = visitors, family = "GPD")
#> 
#> Family: GPD  
#> 
#> Coefficients:
#>                  Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)      1.142308   0.231295   4.939 7.86e-07 ***
#> quality          0.166690   0.047239   3.529 0.000418 ***
#> skiyes           0.266799   0.115324   2.313 0.020697 *  
#> income          -0.043506   0.034673  -1.255 0.209561    
#> userfeeyes       0.629993   0.190003   3.316 0.000914 ***
#> costC            0.024890   0.008386   2.968 0.002997 ** 
#> costS           -0.047100   0.006015  -7.831 4.86e-15 ***
#> costH            0.018589   0.005918   3.141 0.001682 ** 
#> phi:(Intercept)  1.898636   0.140340  13.529  < 2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Log-likelihood: -705.0405 on 9 df (N = 284) | AIC: 1428.08 | BIC: 1460.92
#> Convergence: 0 (0 iterations) | Hessian cond: 2.92e+05
#> Message: interior maximum: positive definite information and negligible predicted gain
```

The first number would be near 1 if the variance were equal to the mean,
as the Poisson assumes. The family `"GPD"`, the generalized Poisson
(Consul and Famoye, 2006), has mean \mu and variance \phi\mu. The
coefficients of the mean are read as those of
[`glm()`](https://rdrr.io/r/stats/glm.html): one more point of the
rating goes with 18% more trips. The last one, `phi:(Intercept)`, is the
logarithm of the dispersion \phi, so the variance is estimated as 6.7
times the mean. The message is that of convergence code 0, an interior
maximum (see
[`?lagrangereg.control`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md)).

## Choosing a model

This section compares the GPD with the negative binomial of `glm.nb()`.
The variance of the latter is \mu + \mu^2/\theta, so that its ratio to
the mean grows with the mean instead of being the constant \phi. In
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
the argument `formula.phi` lets \phi depend on covariates, here on what
an owner saves by going to Lake Somerville instead of Lake Conroe. With
a log link, the consumer surplus per trip, what a visitor would have
paid beyond the actual cost, is -1/\gamma_S, where \gamma_S is the
coefficient of `costS` (Creel and Loomis, 1990).

``` r

nb <- MASS::glm.nb(f, data = visitors)
gpd <- lkdreg(f, formula.phi = ~ I(costC - costS), data = visitors, family = "GPD")
surplus <- function(m) -1 / coef(m)[["costS"]]
models <- list(Poisson = pois, GPD = fit, "GPD, phi by saving" = gpd, glm.nb = nb)
round(sapply(models, function(m) c(AIC = AIC(m), surplus = surplus(m))), 1)
#>         Poisson    GPD GPD, phi by saving glm.nb
#> AIC      2150.1 1428.1             1406.5 1408.6
#> surplus    14.0   21.2               14.7   14.2
round(cbind(glm.nb = coef(nb), nb.se = sqrt(diag(vcov(nb))),
            GPD = coef(gpd, "mean"), GPD.se = sqrt(diag(vcov(gpd)))[1:8]), 3)
#>             glm.nb nb.se    GPD GPD.se
#> (Intercept)  0.906 0.253  0.929  0.232
#> quality      0.216 0.053  0.181  0.047
#> skiyes       0.471 0.132  0.261  0.115
#> income      -0.058 0.040 -0.037  0.034
#> userfeeyes   0.527 0.277  0.630  0.203
#> costC        0.044 0.012  0.049  0.009
#> costS       -0.070 0.007 -0.068  0.007
#> costH        0.021 0.008  0.016  0.006
```

A lower AIC is better, and `glm.nb()` is well ahead of the GPD with a
constant \phi. The dispersion submodel closes the gap. The saving is
closely related to the fitted mean (rank correlation 0.90), so that it
makes the ratio of variance to mean grow with the mean, which `glm.nb()`
does by construction. The two then agree on the costs, although the
coefficient of water-skiing is smaller in the GPD. The submodel was
chosen among several with the same data, and any covariate of the model
alone gives a higher surplus. We therefore report `glm.nb()`, which
needed no such choice, and use the GPD as a second opinion.

## Checking the fit

This section compares the observed numbers of trips with the sums of the
fitted probabilities over the owners.

``` r

y <- 0:500
group <- cut(y, c(-1:5, 9, 19, 29, Inf), labels = c(0:5, "6-9", "10-19", "20-29", "30+"))
expected <- function(prob) tapply(rowSums(sapply(seq_len(nrow(visitors)), prob)), group, sum)
counts <- cbind(
  Observed = table(group[visitors$trips + 1]),
  Poisson = expected(function(i) dpois(y, fitted(pois)[i])),
  glm.nb = expected(function(i) dnbinom(y, mu = fitted(nb)[i], size = nb$theta)),
  GPD = expected(function(i) lagrangedist::dlkd(y, gpd$mu[i], gpd$phi[i], beta = 0)))
colors <- c("grey85", "#D55E00", "#009E73", "#0072B2")
par(mar = c(4, 4, 1, 1))
x <- barplot(counts[, 1], ylim = c(0, 75), col = colors[1], border = NA, cex.names = 0.9,
             xlab = "Trips in 1980", ylab = "Number of owners")
matpoints(x, counts[, -1], pch = c(4, 2, 19), col = colors[-1], lwd = 2)
legend("topright", colnames(counts), pch = c(15, 4, 2, 19), col = colors, pt.lwd = 2, bty = "n")
```

![Observed number of owners by number of trips, as bars, with the
expected numbers of three models as points. The Poisson expects too few
owners at zero, one and thirty or more trips. The two other models are
close to each other; they expect more owners than observed with no trip
and with six to nine, and fewer with
one.](lagrangereg_files/figure-html/fig-check-1.png)

The Poisson misses both ends. `glm.nb()` and the GPD, here with its
dispersion submodel, are close to each other and better, but 68 owners
made one trip and 45 made none, against 47 and 60 expected by
`glm.nb()`. The selection may explain part of this, since a rating
requires a visit.

## The value of a trip

This section answers the question, with profile likelihood intervals,
and repeats the estimates in other samples.

``` r

limits <- rbind(glm.nb = confint(nb, "costS"),
                GPD = confint(gpd, "costS", type = "profile")[1, ])
value <- cbind(surplus = c(surplus(nb), surplus(gpd)), -1 / limits)
round(value, 1)
#>        surplus 2.5 % 97.5 %
#> glm.nb    14.2  11.7   18.0
#> GPD       14.7  12.3   18.2
samples <- list("without 88 trips" = subset(visitors, trips < 88),
                "with the odd cost" = subset(boats, quality > 0),
                "with unrated owners" = boats[-odd, ])
other <- sapply(list(glm.nb = nb, GPD = gpd, Poisson = pois), function(m)
  sapply(samples, function(d) surplus(update(m, data = d))))
round(other, 1)
#>                     glm.nb  GPD Poisson
#> without 88 trips      15.8 15.4    15.7
#> with the odd cost     15.3 17.2    24.8
#> with unrated owners   10.4 12.7    12.9
```

The estimate does not rest on the owner with the most trips. The odd
cost matters little for `glm.nb()` and much for the Poisson. With the
unrated owners, coded 0 as in the published models, the values are
lower. The next table has the expected trips of an owner who would pay
USD 40 for either of the other lakes.

``` r

new <- data.frame(quality = 3, ski = "no", income = 3, userfee = "no", costC = 40, costH = 40,
                  costS = c(20, 30, 40))
round(cbind(costS = new$costS, glm.nb = predict(nb, new, type = "response"),
            GPD = predict(gpd, new)), 1)
#>   costS glm.nb  GPD
#> 1    20   13.1 13.6
#> 2    30    6.5  6.9
#> 3    40    3.2  3.5
```

A report could say: *among registered boat owners who had visited the
lake, a cost higher by one dollar went with 6.8% fewer trips in 1980, at
the same costs for the other lakes. The consumer surplus was about USD
14 per trip (95% interval 12 to 18; negative binomial regression, one
owner with an implausible cost left out). A generalized Poisson with a
dispersion submodel gave 15 (12 to 18). With the owners without a rating
the values were 10 and 13.* The comparison is between owners with
different costs, and the value reads as willingness to pay only if they
are otherwise alike.

## Rates and proportions

This section treats two other kinds of counts. When units differ in
exposure, the logarithm of the exposure enters as an offset.
`ShipAccidents`, in ‘AER’, has the damage incidents of ships by type and
period, with the months of service (McCullagh and Nelder, 1989). An
offset assumes that the count is proportional to the exposure, which can
be tested by adding the same variable with a free coefficient.

``` r

data("ShipAccidents", package = "AER")
ships <- subset(ShipAccidents, service > 0)
rate <- incidents ~ type + construction + operation + offset(log(service))
ship_gpd <- lkdreg(rate, data = ships, family = "GPD")
lrtest(ship_gpd, update(ship_gpd, . ~ . + log(service)))$p.value
#> [1] 0.4536151
ship_pois <- glm(rate, family = poisson, data = ships)
c(Poisson = AIC(ship_pois), GPD = AIC(ship_gpd))
#>  Poisson      GPD 
#> 154.8291 155.5422
sum(residuals(ship_pois, type = "pearson")^2) / df.residual(ship_pois)
#> [1] 1.697658
ratio <- exp(c(coef(ship_gpd)["operation1975-79"], confint(ship_gpd, "operation1975-79")))
round(unname(ratio), 2)
#> [1] 1.47 1.13 1.92
```

The data are compatible with the offset. The AIC hardly separates the
two models, but the Pearson statistic of the Poisson is 1.7 times its
degrees of freedom, so the interval is that of the GPD, which allows for
extra variation. Incidents per month of service in 1975-79 were 1.5
times those in 1960-74 (95% interval 1.1 to 1.9) for ships of the same
type and construction period.

When the count has a known maximum,
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
takes successes and failures, as
[`glm()`](https://rdrr.io/r/stats/glm.html) does. In `orob2`, from
‘aod’, a row is a plate with `n` seeds, of which `y` germinated, for two
types of seed and two root extracts (Crowder, 1978). The default family,
a quasi-binomial, lets plates vary more than a binomial does.

``` r

data("orob2", package = "aod")
seeds <- qpdreg(cbind(y, n - y) ~ seed * root, data = orob2)
round(summary(seeds)$coefficients, 3)
#>                      Estimate Std. Error z value Pr(>|z|)
#> (Intercept)            -0.418      0.230  -1.820    0.069
#> seedO75                -0.137      0.278  -0.493    0.622
#> rootCUCUMBER            0.545      0.319   1.708    0.088
#> seedO75:rootCUCUMBER    0.772      0.386   1.999    0.046
#> s:(Intercept)           0.520      0.325   1.600    0.110
lrtest(update(seeds, family = "Binomial"), seeds)$p.value
#> [1] 0.1278333
```

The mean has a logit link, and `s:(Intercept)` belongs to the
dispersion. The evidence for extra variation is weak in these data.
[`vignette("proportions")`](https://evandeilton.github.io/lagrangereg/articles/proportions.md)
has a full analysis where it is strong.

## Which model for which data

This section gives a rule of thumb. For counts without an upper limit,
fit `glm.nb()` and `lkdreg(family = "GPD")`, and compare the AIC and the
expected frequencies. If the two agree, report the one that your readers
know. The negative binomial is better when the variance grows with the
square of the mean.
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
is useful when the ratio of variance to mean is roughly constant, when
the variation itself is of interest and gets a `formula.phi`, or when
zeros need a `formula.zi`, as discussed in
[`vignette("counts")`](https://evandeilton.github.io/lagrangereg/articles/counts.md).

For successes out of known totals, start with the binomial. If the
clusters vary more, use a beta-binomial or the quasi-binomial of
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md);
if they vary less, only the latter applies. When the dispersion differs
between groups,
[`aod::betabin()`](https://rdrr.io/pkg/aod/man/betabin.html) and the
quasi-binomial take a formula for it, and the beta-binomial of
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
does not. When a person or a farm contributes several rows, use a mixed
model, for example from ‘lme4’.

## References

Cameron, A. C. and Trivedi, P. K. (1998). *Regression Analysis of Count
Data*. Cambridge University Press, Cambridge.
[doi:10.1017/CBO9780511814365](https://doi.org/10.1017/CBO9780511814365)

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhauser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Creel, M. D. and Loomis, J. B. (1990). Theoretical and empirical
advantages of truncated count data estimators for analysis of deer
hunting in California. *American Journal of Agricultural Economics*,
72(2), 434-441. [doi:10.2307/1242345](https://doi.org/10.2307/1242345)

Crowder, M. J. (1978). Beta-binomial Anova for proportions. *Applied
Statistics*, 27(1), 34-37.
[doi:10.2307/2346223](https://doi.org/10.2307/2346223)

McCullagh, P. and Nelder, J. A. (1989). *Generalized Linear Models*, 2nd
edition. Chapman and Hall, London.
[doi:10.1007/978-1-4899-3242-6](https://doi.org/10.1007/978-1-4899-3242-6)

Seller, C., Stoll, J. R. and Chavas, J.-P. (1985). Validation of
empirical measures of welfare change: a comparison of nonmarket
techniques. *Land Economics*, 61(2), 156-175.
[doi:10.2307/3145808](https://doi.org/10.2307/3145808)
