# lagrangereg: Regression Models for Counts Based on Lagrangian and Quasi-Probability Distributions

Maximum likelihood regression for counts with the distributions
described by Consul and Famoye (2006), evaluated through the package
lagrangedist.

## Details

- Unbounded counts,
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md):

  Lagrangian Katz, generalized Poisson, negative binomial of type 1 and
  Poisson, with submodels for the mean and the dispersion, optional zero
  inflation and a truncated form for underdispersion.

- Bounded counts,
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md):

  quasi-Polya and quasi-binomial of type II, beta-binomial and binomial.

[`lagrangereg()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.md)
calls one of the two according to the family. Fitted models have the
methods of
[lagrangereg-methods](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
and the functions
[`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md),
[`local.influence()`](https://evandeilton.github.io/lagrangereg/reference/local.influence.md),
[`scoring.rules()`](https://evandeilton.github.io/lagrangereg/reference/scoring.rules.md)
and
[`wormplot()`](https://evandeilton.github.io/lagrangereg/reference/wormplot.md).
The optimizer settings and convergence codes are described in
[`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md).

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhauser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

## See also

Useful links:

- <https://github.com/evandeilton/lagrangereg>

- <https://evandeilton.github.io/lagrangereg/>

- Report bugs at <https://github.com/evandeilton/lagrangereg/issues>

## Author

**Maintainer**: José Evandeilton Lopes <evandeilton@gmail.com>
([ORCID](https://orcid.org/0009-0007-5887-4084))

Authors:

- José Evandeilton Lopes <evandeilton@gmail.com>
  ([ORCID](https://orcid.org/0009-0007-5887-4084))
