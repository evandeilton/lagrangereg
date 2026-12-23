#ifndef LAGRANGEREG_LKD_LARGE_H
#define LAGRANGEREG_LKD_LARGE_H

#include <RcppArmadillo.h>
#include <lagrangedist.h>
#include <algorithm>
#include <cmath>
#include <limits>

// LKD derivatives and truncated normalizing sums for large counts.
// The per-observation cost of the exact sums grows with the support size (and, for a small shape
// parameter, with its square). Here the log-PMF is evaluated at real arguments and the sums over the
// support use Gaussian rules for equally spaced points, so the cost grows with its logarithm.
// Measured absolute error of the log normalizer against exact sums: at most 6e-12 for means near
// the switch and 5e-9 at a mean of 1e6.
namespace lkdlarge {

using lagrangedist::lkd::ObsDerivs;
using lagrangedist::lkd::TruncEval;
using lagrangedist::detail::LinearProdEval;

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

// Log-PMF and derivatives in (mu, phi, beta) at a real count y > 2, for 0 <= beta < 1 (Theorem 6)
inline ObsDerivs derivs(double y, double mu, double phi, double beta, int order) {
  using namespace lagrangedist::lkd;
  ObsDerivs out{};
  out.valid = false;
  out.ll = -std::numeric_limits<double>::infinity();
  const double omb = 1.0 - beta, w = std::sqrt(omb / phi), a = mu * w;
  const double A = a + (omb - w) * y, ps = psi(beta);
  const LinearProdEval ev = linear_prod(A, beta, y, order);
  if (!ev.valid) return out;
  out.valid = true;
  out.ll = A * ps - std::lgamma(y + 1.0) + log_a(a, mu, w) + ev.s0;
  if (order < 1) return out;

  const double r = mu - y, wp = -w / (2.0 * phi), wb = -w / (2.0 * omb);
  const double Ap = r * wp, Ab = r * wb - y, C = ps + ev.s10, d1 = dpsi(beta);
  out.g_mu = 1.0 / mu + w * C;
  out.g_phi = -0.5 / phi + Ap * C;
  out.g_beta = -0.5 / omb + Ab * C + A * d1 + ev.s11;
  if (order < 2) return out;

  const double cb = d1 - Ab * ev.s20 - ev.s21;
  out.h_mumu = -1.0 / (mu * mu) - w * w * ev.s20;
  out.h_muphi = wp * C - w * Ap * ev.s20;
  out.h_mubeta = wb * C + w * cb;
  out.h_phiphi = 0.5 / (phi * phi) + r * 0.75 * w / (phi * phi) * C - Ap * Ap * ev.s20;
  out.h_phibeta = r * 0.25 * w / (phi * omb) * C + Ap * cb;
  out.h_betabeta = -0.5 / (omb * omb) - r * 0.25 * w / (omb * omb) * C + 2.0 * Ab * d1 + A * d2psi(beta)
                   - (Ab * Ab * ev.s20 + 2.0 * Ab * ev.s21 + ev.s22);
  return out;
}

// Mass (log scale), means and covariances of (x, score) and mean Hessian over a set of counts
struct Moments {
  double lk = -std::numeric_limits<double>::infinity();
  double mean = 0.0, var = 0.0;
  double g[3] = {0.0, 0.0, 0.0};
  double h[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  double c[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  bool ok = true;

  // Pooled moments of two disjoint sets, free of cancellation
  void merge(const Moments& o) {
    if (!o.ok) { ok = false; return; }
    if (o.lk == -std::numeric_limits<double>::infinity()) return;
    lk = lagrangedist::detail::log_sum_exp2(lk, o.lk);
    const double q = std::min(1.0, std::exp(o.lk - lk)), p = 1.0 - q;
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

  void add(double x, double log_w, const ObsDerivs& d) {
    Moments o;
    o.ok = d.valid;
    o.lk = d.ll + log_w;
    o.mean = x;
    o.g[0] = d.g_mu; o.g[1] = d.g_phi; o.g[2] = d.g_beta;
    o.h[0] = d.h_mumu; o.h[1] = d.h_muphi; o.h[2] = d.h_mubeta;
    o.h[3] = d.h_phiphi; o.h[4] = d.h_phibeta; o.h[5] = d.h_betabeta;
    merge(o);
  }
};

// Gaussian rule for the counting measure on {0, ..., L - 1}, L = 2^m: exact for polynomials of
// degree 31 (discrete Chebyshev recurrence, Golub-Welsch algorithm)
struct Rule { arma::vec x, lw; };
inline const Rule& rule(int m) {
  static Rule cache[31];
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
    r.lw = std::log(L) + 2.0 * arma::log(arma::abs(Q.row(0).t()));
  }
  return r;
}

struct Summation {
  double mu, phi, beta;
  int order;

  Moments exact(double lo, double hi) const {
    Moments s;
    for (double x = lo; x <= hi && s.ok; x += 1.0) s.add(x, 0.0, derivs(x, mu, phi, beta, order));
    return s;
  }
  Moments gauss(double lo, int m) const {
    const Rule& r = rule(m);
    Moments s;
    for (arma::uword i = 0; i < r.x.n_elem && s.ok; ++i) {
      s.add(lo + r.x[i], r.lw[i], derivs(lo + r.x[i], mu, phi, beta, order));
    }
    return s;
  }
  // Panel {lo, ..., lo + 2^m - 1}, halved until both levels agree relative to the mass log_ref
  Moments panel(double lo, int m, const Moments& whole, double log_ref) const {
    if (m <= 5) return exact(lo, lo + std::ldexp(1.0, m) - 1.0);
    const double mid = lo + std::ldexp(1.0, m - 1);
    Moments a = (m > 6) ? gauss(lo, m - 1) : exact(lo, mid - 1.0);
    Moments b = (m > 6) ? gauss(mid, m - 1) : exact(mid, mid + std::ldexp(1.0, m - 1) - 1.0);
    Moments two = a;
    two.merge(b);
    const double ref = lagrangedist::detail::log_sum_exp2(log_ref, two.lk);
    // Rounding error of the log-gamma differences in the log-PMF
    const double tol = 1e-12 + 4.0 * std::numeric_limits<double>::epsilon() * std::lgamma(3.0 * lo + 1.0);
    const double qa = std::exp(whole.lk - ref), qb = std::exp(two.lk - ref);
    const double scale = std::max(1.0, two.mean);
    bool agree = std::abs(qa - qb) < tol && std::abs(qa * whole.mean - qb * two.mean) < tol * scale
      && std::abs(qa * whole.var - qb * two.var) < 10.0 * tol * scale * scale;
    if (!whole.ok || !two.ok) agree = false;
    if (agree || m <= 6) return two;
    Moments s = panel(lo, m - 1, a, ref);
    if (s.ok) s.merge(panel(mid, m - 1, b, ref));
    return s;
  }
};

// TRUE when the sums of one observation may run over many support points. The tail has scale
// sqrt(phi mu) around the mean and phi beyond it, and is close to a power law when beta nears 1.
inline bool is_large(double mu, double phi, double beta) {
  return mu + 10.0 * std::sqrt(phi * mu) + 10.0 * phi > kSwitch || (1.0 - beta) * kSwitch < 10.0;
}

// Counterpart of lagrangedist::lkd::eval_trunc_orth for large supports (0 <= beta < 1)
inline TruncEval eval_trunc(int y, double mu, double phi, double beta, int order, int t_cap) {
  using namespace lagrangedist::lkd;
  const double omb = 1.0 - beta, w = std::sqrt(omb / phi), a = mu * w, b = omb - w;
  const int xm = xmax_support(a, b, beta);
  int last = xm;
  if (t_cap > 0 && (xm < 0 || t_cap < xm)) last = t_cap;
  if (last >= 0 && last < kSwitch) return eval_trunc_orth(y, mu, phi, beta, order, t_cap);

  TruncEval out{};
  out.valid = false;
  out.ll_trunc = -std::numeric_limits<double>::infinity();
  const ObsDerivs d = (y > 1000) ? derivs(y, mu, phi, beta, order) : derivs_orth(y, mu, phi, beta, order);
  if (!d.valid || (last >= 0 && y > last)) return out;

  Moments s;
  if (last >= 0) {
    const Summation sum{mu, phi, beta, order};
    const int x0 = first_count(last, mu, b, beta);
    const double end = static_cast<double>(last);
    double lo = x0;
    if (x0 < 256) {
      // The PMF need not be smooth in x near the origin
      for (int x = x0; x < 256; ++x) s.add(x, 0.0, derivs_orth(x, mu, phi, beta, order));
      lo = 256.0;
    }
    double width = std::max(64.0, 2.0 * std::sqrt(phi * mu));
    while (s.ok && lo <= end) {
      const double len = std::min(std::min(width, std::max(lo, 64.0)), end - lo + 1.0);
      const int m = static_cast<int>(std::floor(std::log2(len)));
      Moments p = (m <= 5) ? sum.exact(lo, lo + std::ldexp(1.0, m) - 1.0)
                           : sum.panel(lo, m, sum.gauss(lo, m), s.lk);
      s.merge(p);
      lo += std::ldexp(1.0, m);
      if (lo > mu) width *= 2.0;  // past the mean the panels may grow; halving controls the error
      const int x = static_cast<int>(lo - 1.0);
      const double lp = derivs(x, mu, phi, beta, 0).ll, lp_prev = derivs(x - 1.0, mu, phi, beta, 0).ll;
      if (tail_negligible(x, lp, lp_prev, s.lk, a, b, beta)) break;
    }
    if (!s.ok || !std::isfinite(s.lk)) return out;
  }

  out.valid = true;
  out.t_used = last;
  out.log_Kt = (last >= 0) ? s.lk : 0.0;
  out.mu_t = (last >= 0) ? s.mean : mu;
  out.var_t = (last >= 0) ? s.var : phi * mu;
  out.ll_trunc = d.ll - out.log_Kt;
  out.g_mu = d.g_mu - s.g[0];
  out.g_phi = d.g_phi - s.g[1];
  out.g_beta = d.g_beta - s.g[2];
  // Theorem 4(c): H_trunc = H_y - E[H_X] - Cov(g_X)
  out.h_mumu = d.h_mumu - s.h[0] - s.c[0];
  out.h_muphi = d.h_muphi - s.h[1] - s.c[1];
  out.h_mubeta = d.h_mubeta - s.h[2] - s.c[2];
  out.h_phiphi = d.h_phiphi - s.h[3] - s.c[3];
  out.h_phibeta = d.h_phibeta - s.h[4] - s.c[4];
  out.h_betabeta = d.h_betabeta - s.h[5] - s.c[5];
  return out;
}

} // namespace lkdlarge

#endif
