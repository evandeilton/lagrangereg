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
// Probabilities, normalizers and supports come from lagrangedist::lkd::Law and Kernel, and the derivatives
// at one count, or at a real node of a Gaussian rule, from derivs_orth_real. The score of the truncated law
// needs expectations of the score over the support: a sum over the counts, or, for large supports, Gaussian
// rules for equally spaced points, whose cost grows with the logarithm of the support size.
namespace lkdlarge {

using lagrangedist::lkd::Kernel;
using lagrangedist::lkd::Law;
using lagrangedist::lkd::ObsDerivs;
using lagrangedist::lkd::TruncEval;
using lagrangedist::lkd::VanishingFactor;
using lagrangedist::lkd::derivs_orth_real;

const double kInfinity = std::numeric_limits<double>::infinity();

const double kSwitch = 1000.0;  // support points above which the quadrature is used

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
    const ObsDerivs d = derivs_orth_real(x, law.k, order);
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

// First count of the sums of an underdispersed law whose mean and last count `end` exceed the int range of
// first_count(). The PMF is log-concave up to m = min(mu, end), so it increases before m, and the counts below s
// have probability at most s P(s). They are left out where this is negligible against P(m), with a factor m^4
// for the powers of the counts in the score.
inline double first_far(const Law& law, double end) {
  using namespace lagrangedist::lkd;
  const double mu = law.k.mu, m = std::floor(std::min(mu, end));
  if (!(law.k.b < 0.0) || !(m >= static_cast<double>(kMaxCount)) || !(law.k.a + law.k.b * m >= law.k.bi)) return 0.0;
  const double cut = law.logpmf(m) - 39.0 - 4.0 * std::log1p(m);
  for (double d = std::ceil(8.0 * std::sqrt(law.k.phi * mu)) + 1.0; d < m; d *= 2.0) {
    if (law.logpmf(m - d) + std::log1p(m - d) < cut) return m - d;
  }
  return 0.0;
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
    moments(mu, phi, beta, large);
  }
  // Moments of a law that has its normalizer
  TruncMoments(const Law& known, double mu, double phi, double beta, int order_) : order(order_), law(known) {
    moments(mu, phi, beta, true);
  }

private:
  void moments(double mu, double phi, double beta, bool large) {
    using namespace lagrangedist::lkd;
    if (order < 1 || !(law.xm < kInf)) { valid = true; return; }
    const bool one_pass = !large;

    Moments s;  // masses relative to exp(ref)
    Summation sum{law, order};
    // Counts above 2^53 are not all doubles
    const double end = std::min(law.xm, 0x1p53);
    // The last count is added apart: its score is unbounded as its factor vanishes
    const double stop = (law.xm >= 2.0 && end == law.xm) ? end - 1.0 : end;
    const double x0 = std::max<double>(first_count(to_count(end), mu, law.k.b, beta), first_far(law, end));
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
      const ObsDerivs u = derivs_orth_real(lo, law.k, order);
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

  // Last count, with probability p = kappa E and score U = e / E + v, e the gradient of the factor E that
  // vanishes at the support end; kappa = 0 where derivs_orth_real leaves no factor out.
  // With Q = 1 - p, r = v - E0[U] and moments E0 over the other counts,
  //   E[U] = E0[U] + kappa e + p r,
  //   E[H] + Cov(U) = Q (E0[H] + Cov0(U)) + kappa (E'' + Q (e r' + r e')) - kappa^2 e e' + p (F + Q r r'),
  // F the Hessian of log P - log E: the terms -+ kappa e e' / E of E[H] and Cov(U) cancel exactly.
  template <class M>
  void add_last(Moments& s, double x, M& mass) {
    VanishingFactor f{};
    const ObsDerivs d = derivs_orth_real(x, law.k, order, true, &f);
    if (!d.valid) {
      // Below the smallest double the last probability is zero
      return;
    }
    double p = mass(x, d.ll);
    const double total = s.mass + p;
    const double kappa = (f.f > 0.0) ? p / f.f / total : 0.0, Q = s.mass / total;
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
  const ObsDerivs d = derivs_orth_real(dy, M.law.k, M.order);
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

// Mean curvature c d d' of the log-likelihood of one observation in (eta_mu, eta_phi, eta_beta) that comes from the
// kinks where the next counts m enter the support. With g_m = A(m) + beta, consecutive counts are b < 0 apart in g
// and each one lowers the slope of the log-likelihood along g by K_m / Z, K_m = a beta^(m - 2) / {m (m - 1) (1 - beta)}:
// over a distance with many of them this is the curvature K_m / (Z |b|) along g, d the gradient of g.
struct KinkCurvature { double c = 0.0, d[3] = {0.0, 0.0, 0.0}; };

const double kDenseKinks = 256.0;  // last count from which the kinks count as closely spaced

inline KinkCurvature kink_curvature(const Law& law, int t_cap) {
  KinkCurvature out;
  const Kernel& k = law.k;
  const double m = law.xm + 1.0;
  if (!(k.b < 0.0) || !(law.xm >= kDenseKinks) || !(law.xm < 0x1p53) || k.bi <= 1e-6 || (t_cap > 0 && m > t_cap)) return out;
  const double lc = k.la + (m - 2.0) * k.lbe - std::log(m) - std::log(m - 1.0) - std::log(k.om) - law.log_z
    - std::log(-k.b);
  const double r = k.w * (k.mu - m);
  out.d[0] = k.w * k.mu;
  out.d[1] = -0.5 * r;
  out.d[2] = -0.5 * k.bi * r - (m - 1.0) * k.bi * k.om;
  const double size = std::max(std::fabs(out.d[0]), std::max(std::fabs(out.d[1]), std::fabs(out.d[2])));
  // Curvatures below rounding are left out
  if (lc + 2.0 * std::log(size) > -30.0 && lc < 600.0) out.c = std::exp(lc);
  return out;
}

// Moments of the laws met in the evaluations of one run: observations with equal parameters share them, and a trial
// point keeps the normalizers of its long sums for the derivatives
class MomentCache {
public:
  // The number of slots affects only memory and time, not the results
  explicit MomentCache(std::size_t slots = 61) : slots_(slots) {}

  const TruncMoments& get(double mu, double phi, double beta, int order, int t_cap) {
    const std::size_t h = std::hash<double>()(mu) ^ (std::hash<double>()(phi) * 1099511628211u) ^
      (static_cast<std::size_t>(t_cap) + 1u);
    Slot& s = slots_[(h ^ (h >> 17) ^ (h >> 41)) % slots_.size()];
    const bool same = s.used && s.mu == mu && s.phi == phi && s.beta == beta && s.t_cap == t_cap;
    if (!same || s.m.order != order) {
      if (same && s.m.valid && s.m.order < 1 && order >= 1 && is_large(mu, phi, beta)) {
        s.m = TruncMoments(Law(s.m.law), mu, phi, beta, order);
      } else {
        s.m = TruncMoments(mu, phi, beta, order, t_cap);
      }
      s.mu = mu; s.phi = phi; s.beta = beta; s.t_cap = t_cap;
      s.used = true;
    }
    return s.m;
  }
private:
  struct Slot { bool used = false; double mu = 0.0, phi = 0.0, beta = 0.0; int t_cap = 0; TruncMoments m; };
  std::vector<Slot> slots_;
};

} // namespace lkdlarge

#endif
