#ifndef LAGRANGEREG_LKD_LARGE_H
#define LAGRANGEREG_LKD_LARGE_H

#include <RcppArmadillo.h>
#include <lagrangedist.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <vector>

// LKD log-probabilities with their derivatives in (mu, phi, beta), 0 <= beta < 1.
// Probabilities, normalizers and supports come from lagrangedist::lkd::Law and Kernel. The score of
// the truncated law needs expectations of the score over the support: a sum over the counts, or, for
// large supports, Gaussian rules for equally spaced points, whose cost grows with the logarithm of
// the support size.
namespace lkdlarge {

using lagrangedist::lkd::Kernel;
using lagrangedist::lkd::Law;
using lagrangedist::lkd::ObsDerivs;
using lagrangedist::lkd::TruncEval;
using lagrangedist::detail::DD;
using lagrangedist::detail::LinearProdEval;

const double kInfinity = std::numeric_limits<double>::infinity();

const double kSwitch = 1000.0;  // support points above which the quadrature is used

// Sums over j = 1, ..., k - 1 of log(A + j h), j^s / (A + j h)^r, continued to real k > 2 (h >= 0)
inline LinearProdEval linear_prod(double A, double h, double k, int order) {
  LinearProdEval out{true, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  const double m = k - 1.0;
  if (!(A + h > 0.0)) { out.valid = false; return out; }
  if (h == 0.0) {
    out.s0 = m * std::log(A);
    if (order >= 1) { out.s10 = m / A; out.s11 = 0.5 * k * m / A; }
    if (order >= 2) {
      const double iA2 = 1.0 / (A * A);
      out.s20 = m * iA2;
      out.s21 = 0.5 * k * m * iA2;
      out.s22 = m * k * (2.0 * k - 1.0) / 6.0 * iA2;
    }
    return out;
  }
  const double z = A / h;
  if (z < 2.0 * k) {
    using lagrangedist::detail::digamma_cpp;
    using lagrangedist::detail::trigamma_cpp;
    out.s0 = m * std::log(h) + std::lgamma(z + k) - std::lgamma(z + 1.0);
    if (order >= 1) {
      out.s10 = (digamma_cpp(z + k) - digamma_cpp(z + 1.0)) / h;
      out.s11 = m / h - z * out.s10;
    }
    if (order >= 2) {
      out.s20 = (trigamma_cpp(z + 1.0) - trigamma_cpp(z + k)) / (h * h);
      out.s21 = out.s10 / h - z * out.s20;
      out.s22 = m / (h * h) - 2.0 * z * out.s10 / h + z * z * out.s20;
    }
    return out;
  }
  // Slowly varying factors (relative change below 0.5): midpoint Euler-Maclaurin formula,
  // sum f(j) = int_{1/2}^{k-1/2} f - [f'(k - 1/2) - f'(1/2)] / 24, with 8-point Gauss-Legendre
  static const double gx[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
  static const double gw[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
  const double half = 0.5 * m, mid = 0.5 * k;
  for (int q = 0; q < 8; ++q) {
    const double x = mid + ((q & 1) ? half : -half) * gx[q >> 1];
    const double w = half * gw[q >> 1], t = 1.0 / (A + h * x);
    out.s0 += w * std::log(A + h * x);
    out.s10 += w * t;
    out.s11 += w * x * t;
    out.s20 += w * t * t;
    out.s21 += w * x * t * t;
    out.s22 += w * x * x * t * t;
  }
  for (int e = 0; e < 2; ++e) {
    const double x = e ? k - 0.5 : 0.5, sg = (e ? -1.0 : 1.0) / 24.0, t = 1.0 / (A + h * x), t2 = t * t;
    out.s0 += sg * h * t;
    out.s10 -= sg * h * t2;
    out.s11 += sg * A * t2;
    out.s20 -= sg * 2.0 * h * t2 * t;
    out.s21 += sg * (A - h * x) * t2 * t;
    out.s22 += sg * 2.0 * A * x * t2 * t;
  }
  return out;
}

// Smallest factor E = A(y) + beta of the mass function, with its gradient and Hessian in (mu, phi, beta)
struct LastFactor {
  double E, g[3], h[6];
};

// Log-PMF and derivatives in (mu, phi, beta) at a count y, or at a real y > 32. The smallest factor
// E = A(y) + beta, A(y) = a + b y, comes from the kernel with full relative accuracy: it vanishes at
// the end of the support, where 1 / E dominates the derivatives. With `factor`, for y >= 2, the
// derivatives are those of log P - log E, and `factor` receives E.
inline ObsDerivs derivs(double y, const Kernel& kernel, int order, LastFactor* factor = nullptr) {
  using namespace lagrangedist::lkd;
  ObsDerivs out{};
  out.valid = false;
  out.ll = kernel.logpmf(y);
  if (std::isnan(out.ll) || (y >= 2.0 && out.ll == -kInfinity)) return out;
  out.valid = true;
  if (order < 1) return out;

  const double mu = kernel.mu, phi = kernel.phi, beta = kernel.bi;
  const double omb = 1.0 - beta, w = std::sqrt(omb / phi), ind = (y >= 1.0) ? 1.0 : 0.0;
  const double A = (y >= 1.0) ? kernel.point(y).A : mu * w;
  // Sums over j = 1, ..., y - 1 of j^s / (A + beta j)^r, written with the factors E + beta i, i = j - 1
  LinearProdEval ev{true, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  if (y >= 2.0) {
    const double E = (kernel.b < 0.0) ? kernel.near(DD{y, 0.0}, 1) : A + beta;
    const LinearProdEval t = (y > kSwitch || y != std::floor(y))
      ? linear_prod(E, beta, y - 1.0, order)
      : lagrangedist::detail::eval_linear_prod(E, beta, static_cast<int>(y) - 1, order);
    if (!t.valid || !(E > 0.0)) { out.valid = false; return out; }
    if (factor != nullptr) factor->E = E;
    ev.s10 = (factor != nullptr ? 0.0 : 1.0 / E) + t.s10;
    ev.s11 = ev.s10 + t.s11;
    ev.s20 = (factor != nullptr ? 0.0 : 1.0 / (E * E)) + t.s20;
    ev.s21 = ev.s20 + t.s21;
    ev.s22 = ev.s20 + 2.0 * t.s21 + t.s22;
  }

  const double r = mu - y, wp = -w / (2.0 * phi), wb = -w / (2.0 * omb);
  const double Ap = r * wp, Ab = r * wb - y, C = psi(beta) + ev.s10, d1 = dpsi(beta);
  if (factor != nullptr) {
    const double eg[3] = {w, Ap, Ab + 1.0};
    const double eh[6] = {0.0, wp, wb, r * 0.75 * w / (phi * phi), r * 0.25 * w / (phi * omb), -r * 0.25 * w / (omb * omb)};
    std::copy(eg, eg + 3, factor->g);
    std::copy(eh, eh + 6, factor->h);
  }
  out.g_mu = ind / mu + w * C;
  out.g_phi = -0.5 * ind / phi + Ap * C;
  out.g_beta = -0.5 * ind / omb + Ab * C + A * d1 + ev.s11;
  if (order < 2) return out;

  const double cb = d1 - Ab * ev.s20 - ev.s21;
  out.h_mumu = -ind / (mu * mu) - w * w * ev.s20;
  out.h_muphi = wp * C - w * Ap * ev.s20;
  out.h_mubeta = wb * C + w * cb;
  out.h_phiphi = 0.5 * ind / (phi * phi) + r * 0.75 * w / (phi * phi) * C - Ap * Ap * ev.s20;
  out.h_phibeta = r * 0.25 * w / (phi * omb) * C + Ap * cb;
  out.h_betabeta = -0.5 * ind / (omb * omb) - r * 0.25 * w / (omb * omb) * C + 2.0 * Ab * d1
                   + A * d2psi(beta) - (Ab * Ab * ev.s20 + 2.0 * Ab * ev.s21 + ev.s22);
  return out;
}

// Mass, means and covariances of (x, score) and mean Hessian over a set of counts
struct Moments {
  double mass = 0.0;
  double mean = 0.0, var = 0.0;
  double g[3] = {0.0, 0.0, 0.0};
  double h[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  double c[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  bool ok = true;

  // Pooled moments of two disjoint sets, free of cancellation
  void merge(const Moments& o) {
    if (!o.ok) { ok = false; return; }
    if (!(o.mass > 0.0)) return;
    mass += o.mass;
    const double q = o.mass / mass, p = 1.0 - q;
    const double dm = o.mean - mean;
    double d[3];
    for (int k = 0; k < 3; ++k) d[k] = o.g[k] - g[k];
    mean += q * dm;
    var = p * var + q * o.var + p * q * dm * dm;
    for (int k = 0, i = 0; i < 3; ++i) {
      g[i] += q * d[i];
      for (int j = i; j < 3; ++j, ++k) c[k] = p * c[k] + q * o.c[k] + p * q * d[i] * d[j];
    }
    for (int k = 0; k < 6; ++k) h[k] += q * (o.h[k] - h[k]);
  }

  // One count with probability p
  void add(double x, double p, const ObsDerivs& d) {
    if (!d.valid) { ok = false; return; }
    if (!(p > 0.0)) return;
    mass += p;
    const double q = p / mass, r = 1.0 - q, dm = x - mean;
    const double u[3] = {d.g_mu - g[0], d.g_phi - g[1], d.g_beta - g[2]};
    const double v[6] = {d.h_mumu, d.h_muphi, d.h_mubeta, d.h_phiphi, d.h_phibeta, d.h_betabeta};
    mean += q * dm;
    var = r * (var + q * dm * dm);
    for (int k = 0, i = 0; i < 3; ++i) {
      g[i] += q * u[i];
      for (int j = i; j < 3; ++j, ++k) c[k] = r * (c[k] + q * u[i] * u[j]);
    }
    for (int k = 0; k < 6; ++k) h[k] += q * (v[k] - h[k]);
  }
};

// Gaussian rule for the counting measure on {0, ..., L - 1}, L = 2^m: exact for polynomials of
// degree 31 (discrete Chebyshev recurrence, Golub-Welsch algorithm)
struct Rule { arma::vec x, w; };
inline const Rule& rule(int m) {
  static Rule cache[54];
  Rule& r = cache[m];
  if (r.x.n_elem == 0) {
    const arma::uword n = 16;
    const double L = std::ldexp(1.0, m);
    arma::mat T(n, n, arma::fill::zeros), Q;
    for (arma::uword k = 0; k < n; ++k) {
      T(k, k) = 0.5 * (L - 1.0);
      if (k > 0) {
        const double dk = static_cast<double>(k);
        T(k, k - 1) = T(k - 1, k) = 0.5 * dk * std::sqrt((L * L - dk * dk) / (4.0 * dk * dk - 1.0));
      }
    }
    arma::eig_sym(r.x, Q, T);
    r.w = L * arma::square(Q.row(0).t());
  }
  return r;
}

// Stops R code that was interrupted while a sum of lagrangedist or of this file was running
inline void check_interrupt() {
  if (lagrangedist::detail::interrupted(0)) throw Rcpp::internal::InterruptedException();
}

// Evaluations of the score allowed in one expectation, about ten seconds; past them the likelihood is
// treated as undefined at these parameters
const double kMaxNodes = 5e7;

struct Summation {
  const Law& law;
  int order;
  double nodes = 0.0;

  void count(double n) {
    nodes += n;
    if (lagrangedist::detail::interrupted(static_cast<unsigned>(n))) check_interrupt();
  }
  void add(Moments& s, double x, double weight) const {
    const ObsDerivs d = derivs(x, law.k, order);
    s.add(x, weight * std::exp(law.normalized(x, d.ll)), d);
  }
  Moments exact(double lo, double hi) {
    Moments s;
    count(hi - lo + 1.0);
    for (double x = lo; x <= hi && s.ok; x += 1.0) add(s, x, 1.0);
    return s;
  }
  Moments gauss(double lo, int m) {
    const Rule& r = rule(m);
    Moments s;
    count(r.x.n_elem);
    for (arma::uword i = 0; i < r.x.n_elem && s.ok; ++i) add(s, lo + r.x[i], r.w[i]);
    return s;
  }
  // Panel {lo, ..., lo + 2^m - 1}, halved until both levels agree. All masses are probabilities, so the
  // mass is compared to 1, moments to the scale of the counts and scores to their own size.
  Moments panel(double lo, int m, const Moments& whole) {
    if (m <= 5) return exact(lo, lo + std::ldexp(1.0, m) - 1.0);
    const double mid = lo + std::ldexp(1.0, m - 1);
    Moments a = (m > 6) ? gauss(lo, m - 1) : exact(lo, mid - 1.0);
    Moments b = (m > 6) ? gauss(mid, m - 1) : exact(mid, mid + std::ldexp(1.0, m - 1) - 1.0);
    Moments two = a;
    two.merge(b);
    if (m <= 6) return two;
    if (nodes > kMaxNodes) { two.ok = false; return two; }
    // Relative rounding error of a probability P is about eps |log P|, below 1e-13 where P > 1e-30
    const double tol = 1e-12, qa = whole.mass, qb = two.mass, scale = std::max(1.0, two.mean);
    bool agree = whole.ok && two.ok && std::abs(qa - qb) < tol
      && std::abs(qa * whole.mean - qb * two.mean) < tol * scale
      && std::abs(qa * whole.var - qb * two.var) < 10.0 * tol * scale * scale;
    // The score has a pole just beyond the end of the support, which the moments of x do not show
    for (int k = 0; k < 3 && agree; ++k) {
      agree = std::abs(qa * whole.g[k] - qb * two.g[k]) < 1e-10 * (1.0 + std::abs(two.g[k]));
    }
    if (agree) return two;
    Moments s = panel(lo, m - 1, a);
    if (s.ok) s.merge(panel(mid, m - 1, b));
    return s;
  }
};

// TRUE when sum_{k > x} (k + 1)^4 P(k) < e^-39 for a normalized law with 0 <= beta < 1, by a geometric
// bound of the ratios P(k + 1) / P(k), k >= x. For b < 0 they decrease while A(k) >= beta, and later a
// multiple of beta bounds them; for b >= 0 they are at most exp(-J'(x)), J the rate function. The fourth
// power covers the square of a score term of order k^2; e^-39 is below half a unit of rounding of 1.
inline bool tail_done(double x, double lp, double lp_prev, const Kernel& k) {
  if (x < 2.0 || x <= k.mu || lp > -39.0) return false;
  if (lp == -kInfinity) return lp_prev == lp;
  double rho = (k.b >= 0.0) ? std::exp(-k.rate_d1(k.point(x)))
    : std::max(std::exp(lp - lp_prev), k.bi * std::max(1.0, 3.0 / ((1.0 - k.bi) * (x + 2.0))));
  const double g = (x + 2.0) / (x + 1.0);
  rho *= g * g * g * g;
  return rho < 1.0 && lp + 4.0 * std::log1p(x) + std::log(rho) - std::log1p(-rho) < -39.0;
}

// TRUE when the sums of one observation may run over many support points. The tail has scale
// sqrt(phi mu) around the mean and phi beyond it, and is close to a power law when beta nears 1.
inline bool is_large(double mu, double phi, double beta) {
  return mu + 10.0 * std::sqrt(phi * mu) + 10.0 * phi > kSwitch || (1.0 - beta) * kSwitch < 10.0;
}

// Normalizer of a truncated law and moments of its score: log Z, E[U] and E[H] + Cov(U), U and H the
// score and the Hessian of log P in (mu, phi, beta)
struct TruncMoments {
  bool valid = false;
  int order = -1;
  Law law;
  double g[3] = {0.0, 0.0, 0.0}, hc[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

  TruncMoments() = default;
  TruncMoments(double mu, double phi, double beta, int order_, int t_cap) : order(order_) {
    using namespace lagrangedist::lkd;
    if (!logpmf_args_valid(mu, phi, beta)) return;
    // For a sum over single counts the normalizer comes from the pass that forms the moments
    const bool large = is_large(mu, phi, beta);
    law = Law(mu, phi, beta, true, t_cap, order < 1 || large);
    if (std::isnan(law.log_z)) return;
    if (order < 1 || !(law.xm < kInf)) { valid = true; return; }
    const bool one_pass = !large;

    Moments s;  // masses relative to exp(ref)
    Summation sum{law, order};
    // Counts above 2^53 are not all doubles
    const double end = std::min(law.xm, 0x1p53);
    // The last count is added apart: its score is unbounded as its factor vanishes
    const double stop = (law.xm >= 2.0 && end == law.xm) ? end - 1.0 : end;
    const double x0 = first_count(to_count(end), mu, law.k.b, beta);
    const double single = large ? std::min(stop, std::max(x0, 256.0) - 1.0) : stop;
    double ref = one_pass ? -kInf : law.log_z, rest = 0.0, top = -1.0;
    double lp_prev = -kInf, lo = x0;
    // Relative mass of a count; the largest term is the reference, so that its log-probability is
    // -log(1 + rest) without cancellation
    const auto mass = [&](double x, double lp) {
      if (!one_pass) return std::exp(law.normalized(x, lp));
      if (lp > ref) {
        const double f = std::exp(ref - lp);
        rest = (top < 0.0) ? 0.0 : (1.0 + rest) * f;
        s.mass *= f;
        ref = lp;
        top = x;
        return 1.0;
      }
      const double p = std::exp(lp - ref);
      rest += p;
      return p;
    };
    bool done = false;
    // The PMF need not be smooth in x near the origin
    for (; lo <= single && s.ok && !done; lo += 1.0) {
      const ObsDerivs u = derivs(lo, law.k, order);
      const double p = mass(lo, u.ll);
      s.add(lo, p, u);
      const double lp = one_pass ? u.ll - ref - std::log1p(rest) : law.normalized(lo, u.ll);
      done = tail_done(lo, lp, lp_prev, law.k);
      lp_prev = lp;
      sum.count(1.0);
      if (sum.nodes > kMaxNodes) return;
    }
    double width = std::max(64.0, 2.0 * std::sqrt(phi * mu));
    while (s.ok && lo <= stop && !done) {
      const double len = std::min(std::min(width, std::max(lo, 64.0)), stop - lo + 1.0);
      const int m = std::ilogb(len);
      s.merge((m <= 5) ? sum.exact(lo, lo + std::ldexp(1.0, m) - 1.0) : sum.panel(lo, m, sum.gauss(lo, m)));
      lo += std::ldexp(1.0, m);
      if (lo > mu) width *= 2.0;  // past the mean the panels may grow; halving controls the error
      done = tail_done(lo - 1.0, law.logpmf(lo - 1.0), law.logpmf(lo - 2.0), law.k);
    }
    if (!s.ok || (!done && end < law.xm)) return;
    for (int k = 0; k < 3; ++k) g[k] = s.g[k];
    for (int k = 0; k < 6; ++k) hc[k] = s.h[k] + s.c[k];
    if (!done && stop < end) add_last(s, end, mass);
    if (one_pass) {
      law.log_z = ref + std::log1p(rest);
      law.top = top;
      law.lp_top = -std::log1p(rest);
    }
    valid = true;
  }

private:
  // Last count, with probability p = kappa E and score U = e / E + v, e the gradient of its last factor E.
  // With Q = 1 - p, r = v - E0[U] and moments E0 over the other counts,
  //   E[U] = E0[U] + kappa e + p r,
  //   E[H] + Cov(U) = Q (E0[H] + Cov0(U)) + kappa (E'' + Q (e r' + r e')) - kappa^2 e e' + p (F + Q r r'),
  // F the Hessian of log P - log E: the terms -+ kappa e e' / E of E[H] and Cov(U) cancel exactly.
  template <class M>
  void add_last(Moments& s, double x, M& mass) {
    LastFactor f;
    const ObsDerivs d = derivs(x, law.k, order, &f);
    if (!d.valid) {
      // Below the smallest double the last probability is zero
      return;
    }
    double p = mass(x, d.ll);
    const double total = s.mass + p;
    const double kappa = p / f.E / total, Q = s.mass / total;
    p /= total;
    const double v[3] = {d.g_mu, d.g_phi, d.g_beta};
    const double F[6] = {d.h_mumu, d.h_muphi, d.h_mubeta, d.h_phiphi, d.h_phibeta, d.h_betabeta};
    double r[3];
    for (int k = 0; k < 3; ++k) r[k] = v[k] - g[k];
    for (int k = 0, i = 0; i < 3; ++i) {
      for (int j = i; j < 3; ++j, ++k) {
        hc[k] = Q * hc[k] + kappa * (f.h[k] + Q * (f.g[i] * r[j] + r[i] * f.g[j])) - (kappa * f.g[i]) * (kappa * f.g[j])
                + p * (F[k] + Q * r[i] * r[j]);
      }
    }
    for (int k = 0; k < 3; ++k) g[k] += kappa * f.g[k] + p * r[k];
  }
};

// Log-probability of the law restricted to its support (and to t_cap, if positive) and normalized, with
// derivatives: score = U(y) - E[U], Hessian = H(y) - E[H] - Cov(U). `t_used` is -1 for an infinite support.
inline TruncEval eval_trunc(int y, const TruncMoments& M) {
  using namespace lagrangedist::lkd;
  TruncEval out{};
  out.valid = false;
  out.ll_trunc = -kInfinity;
  if (!M.valid) return out;
  const double dy = static_cast<double>(y);
  out.ll_trunc = M.law.logpmf(dy);
  out.log_Kt = M.law.log_z;
  out.t_used = (M.law.xm < kInf) ? to_count(M.law.xm) : -1;
  if (std::isnan(out.ll_trunc) || out.ll_trunc == -kInfinity) return out;
  if (M.order < 1) { out.valid = true; return out; }
  const ObsDerivs d = derivs(dy, M.law.k, M.order);
  if (!d.valid) return out;
  out.valid = true;
  out.g_mu = d.g_mu - M.g[0];
  out.g_phi = d.g_phi - M.g[1];
  out.g_beta = d.g_beta - M.g[2];
  out.h_mumu = d.h_mumu - M.hc[0];
  out.h_muphi = d.h_muphi - M.hc[1];
  out.h_mubeta = d.h_mubeta - M.hc[2];
  out.h_phiphi = d.h_phiphi - M.hc[3];
  out.h_phibeta = d.h_phibeta - M.hc[4];
  out.h_betabeta = d.h_betabeta - M.hc[5];
  return out;
}

// Moments of the laws met in one pass over the data: observations with equal parameters share them
class MomentCache {
public:
  const TruncMoments& get(double mu, double phi, double beta, int order, int t_cap) {
    const std::size_t h = std::hash<double>()(mu) ^ (std::hash<double>()(phi) * 1099511628211u) ^
      static_cast<std::size_t>(t_cap + 1);
    Slot& s = slots_[(h ^ (h >> 17) ^ (h >> 41)) % kSlots];
    if (!s.used || s.mu != mu || s.phi != phi || s.beta != beta || s.t_cap != t_cap || s.m.order != order) {
      s.m = TruncMoments(mu, phi, beta, order, t_cap);
      s.mu = mu; s.phi = phi; s.beta = beta; s.t_cap = t_cap;
      s.used = true;
    }
    return s.m;
  }
private:
  static const std::size_t kSlots = 61;  // memory only; the results do not depend on it
  struct Slot { bool used = false; double mu = 0.0, phi = 0.0, beta = 0.0; int t_cap = 0; TruncMoments m; };
  std::vector<Slot> slots_ = std::vector<Slot>(kSlots);
};

} // namespace lkdlarge

#endif
