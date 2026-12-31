# Local Influence Diagnostics

Local influence of the observations under case-weight perturbation
(Cook, 1986).

## Usage

``` r
local.influence(object, type = c("case.weight"), ...)

# S3 method for class 'lagrangereg'
local.influence(object, type = c("case.weight"), ...)
```

## Arguments

- object:

  Fitted model of class `"lagrangereg"`.

- type:

  Perturbation scheme; only `"case.weight"`.

- ...:

  Not used. A name close to `type` is an error.

## Value

A list with the components below. Rows of a
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
fit without trials have influence 0.

- C.max:

  numeric, the maximum curvature.

- l.max:

  one-column matrix, the unit direction of maximum curvature (its sign
  is arbitrary).

- C.i:

  one-column matrix of total local influences.

- B.i:

  one-column matrix \\C_i / \sum_j C_j\\.

- threshold:

  numeric, \\2/n\\.

## Details

Let \\\ell\_\omega(\theta) = \sum_i \omega_i \ell_i(\theta)\\ be the
perturbed log-likelihood, \\\Delta\\ the matrix whose column \\i\\ is
the score \\\Delta_i\\ of observation \\i\\ at the estimate, and \\H\\
the observed Hessian. The normal curvature in the direction \\l\\,
\\\\l\\ = 1\\, is \$\$C_l = 2\\ l^\top \Delta^\top (-H)^{-1} \Delta\\
l.\$\$ The function returns the maximum curvature \\C\_{\max}\\, its
direction \\l\_{\max}\\, the total local influence \$\$C_i = 2\\
\Delta_i^\top (-H)^{-1} \Delta_i,\$\$ the normalized values \\B_i = C_i
/ \sum_j C_j\\ and the reference value \\2/n\\, twice the mean of the
\\B_i\\, where \\n\\ is the number of rows. Eigenvalues of \\-H\\ below
1e-12 are replaced by 1e-12.

The theory assumes an interior maximum; a warning is given when the
`convergence` code is not 0. Zero-inflated models are not supported and
give an error.

## References

Cook, R. D. (1986). Assessment of local influence. *Journal of the Royal
Statistical Society, Series B*, 48(2), 133-169.
[doi:10.1111/j.2517-6161.1986.tb01398.x](https://doi.org/10.1111/j.2517-6161.1986.tb01398.x)

Cameron, A. C. and Trivedi, P. K. (1986). Econometric models based on
count data: comparisons and applications of some estimators and tests.
*Journal of Applied Econometrics*, 1(1), 29-53.
[doi:10.1002/jae.3950010104](https://doi.org/10.1002/jae.3950010104)

## Examples

``` r
set.seed(1)
y <- c(rpois(50, 3), 20)
fit <- lkdreg(y ~ 1, family = "GPD")
fit$convergence
#> [1] 0
li <- local.influence(fit)
which(li$B.i > li$threshold)
#> [1] 51

# Doctor visits, Australian Health Survey (Cameron and Trivedi, 1986)
if (requireNamespace("AER", quietly = TRUE)) {
  data("DoctorVisits", package = "AER")
  gp <- lkdreg(visits ~ gender + age + illness + reduced,
               data = DoctorVisits, family = "GPD")
  print(gp$convergence)
  li <- local.influence(gp)
  print(li$C.max)
  top <- order(li$B.i, decreasing = TRUE)[1:5]
  print(DoctorVisits[top, c("visits", "illness", "reduced")])
  plot(li$B.i, type = "h", xlab = "observation", ylab = "B_i")
  abline(h = li$threshold, lty = 2)
}
#> [1] 0
#> [1] 3.514129
#>     visits illness reduced
#> 48       8       2       7
#> 599      8       1       9
#> 334      7       1       3
#> 711      7       2       0
#> 663      9       5      14

```
