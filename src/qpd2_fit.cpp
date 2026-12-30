// [[Rcpp::depends(RcppArmadillo, lagrangedist)]]
// Vector operations here are short; threads would only add overhead
#define ARMA_DONT_USE_OPENMP
#include <RcppArmadillo.h>
#include <lagrangedist.h>
#include <cstdint>
#include "newton_tr.h"
#include "profile.h"
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using namespace lagrangedist::qpd2;

namespace {

// Largest value of a dispersion predictor on a log-type link and on the identity link. A
// predictor that only enters through exp() may go far below zero.
const double kMaxEta = 30.0;
const double kFarEta = 1e5;  // s at its lower limit for part of the rows needs steep predictors
const double kMaxIdentity = 1e6;
const double kBoundTol = 1e-9;  // relative rounding allowance of a predictor on its bound

// Mean link functions: 0 = logit, 1 = probit, 2 = cloglog, 3 = cauchit
struct LinkEval {
  double p;
  double q;    // 1 - p, computed from the predictor without cancellation
  double dp;   // dp / d(eta1)
  double d2p;  // d^2 p / d(eta1)^2
};

// Range of the mean predictor; tails below kMinTail are handled by use_small_tail()
const double kMinTail = 1e-130;
inline void mean_link_range(int link_code, double& lo, double& hi) noexcept {
  lo = (link_code == 3) ? -1e8 : -1e4;
  hi = (link_code == 3) ? 1e8 : (link_code == 2 ? kMaxEta : 1e4);
}

inline LinkEval eval_mean_link(double eta, int link_code) noexcept {
  LinkEval out{};
  if (link_code == 0) {
    // logit
    out.p = 1.0 / (1.0 + std::exp(-eta));
    out.q = 1.0 / (1.0 + std::exp(eta));
    out.dp = out.p * out.q;
    out.d2p = out.dp * (1.0 - 2.0 * out.p);
  } else if (link_code == 1) {
    // probit
    const double phi = std::exp(-0.5 * eta * eta) / std::sqrt(2.0 * M_PI);
    out.p = 0.5 * std::erfc(-eta / std::sqrt(2.0));
    out.q = 0.5 * std::erfc(eta / std::sqrt(2.0));
    out.dp = phi;
    out.d2p = -eta * phi;
  } else if (link_code == 2) {
    // cloglog: p = 1 - exp(-exp(eta))
    const double ee = std::exp(eta);
    out.q = std::exp(-ee);
    out.p = -std::expm1(-ee);
    out.dp = ee * out.q;
    out.d2p = ee * out.q * (1.0 - ee);
  } else {
    // cauchit: p = 0.5 + atan(eta)/pi
    const double denom = 1.0 + eta * eta;
    out.p = (eta < -1.0) ? std::atan(-1.0 / eta) / M_PI : 0.5 + std::atan(eta) / M_PI;
    out.q = (eta > 1.0) ? std::atan(1.0 / eta) / M_PI : 0.5 - std::atan(eta) / M_PI;
    out.dp = 1.0 / (M_PI * denom);
    out.d2p = -2.0 * eta / (M_PI * denom * denom);
  }
  return out;
}

// P(y | n, p, s, r) = P(n - y | n, 1 - p, s, r): an observation with p > 1/2 is evaluated through
// its complement, which keeps full relative precision when p is close to 1. A tail probability
// below kMinTail has no effect on an observation without events in that tail; with events the
// log-likelihood is below -299 and the point is rejected (returns false).
inline bool use_small_tail(LinkEval& le, int& y, int n) noexcept {
  if (le.p > 0.5) {
    std::swap(le.p, le.q);
    le.dp = -le.dp;
    le.d2p = -le.d2p;
    y = n - y;
  }
  if (le.p >= kMinTail) return true;
  le.p = kMinTail;
  le.dp = le.d2p = 0.0;
  return y == 0;
}

// Multiplicative log-sum-exp stabilized soft-min m_tau(p) and its derivatives
struct SoftMinEval {
  double m;
  double dm;   // dm / dp
  double d2m;  // d^2 m / dp^2
};

inline SoftMinEval eval_softmin(double p, double tau) noexcept {
  SoftMinEval out{};
  const double q = 1.0 - p;
  if (std::abs(tau - 1.0) < 1e-12) {
    // Polynomial link tau = 1: m_1(p) = p * (1 - p)
    out.m = p * q;
    out.dm = 1.0 - 2.0 * p;
    out.d2m = -2.0;
    return out;
  }
  // min(p, q) is factored out, so p^(-tau) does not overflow
  const double lp = std::log(p);
  const double lq = std::log(q);
  const double diff = std::abs(lq - lp);
  const double min_pq = std::min(p, q);
  const double m = min_pq * std::exp(-(1.0 / tau) * std::log1p(std::exp(-tau * diff)));

  // Weights: w_p = expit(tau * (log(q) - log(p))), w_q = 1 - w_p
  const double z = tau * (lq - lp);
  double wp;
  if (z >= 0.0) {
    wp = 1.0 / (1.0 + std::exp(-z));
  } else {
    const double ez = std::exp(z);
    wp = ez / (1.0 + ez);
  }
  const double wq = 1.0 - wp;

  // First and second derivatives of m_tau(p):
  //   dm/dp = m * (wp / p - wq / q)
  //   d(wp)/dp = -tau * wp * wq / (p * q)
  const double g = wp / p - wq / q;
  const double dm = m * g;
  const double dwp_dp = -tau * wp * wq / (p * q);
  const double dg_dp = dwp_dp * (1.0 / p + 1.0 / q) - wp / (p * p) - wq / (q * q);
  const double d2m = dm * g + m * dg_dp;

  out.m = m;
  out.dm = dm;
  out.d2m = d2m;
  return out;
}

// Below this predictor of the softmin and polynomial links, the slack p + n s = (p - m) + m exp(eta) > 0 is computed as a
// sum of positive terms: from s = m (exp(eta) - 1) / n its relative error grows as exp(-eta), until its sign is lost.
const double kLostSlack = -9.0;

// s of the softmin and polynomial links for p <= 1/2, kept where min(p, q) + n s > 0
inline double scaled_s(double m, double p, double n, double eta, double expm1_eta) noexcept {
  const double s = (m / n) * expm1_eta;
  return (eta < kLostSlack) ? std::max(s, -(p / n) * (1.0 - 2.0 * std::numeric_limits<double>::epsilon())) : s;
}

// Log-probability of the count n >= 2 in (p, eta, r) for the softmin and polynomial (tau = 1) links, p <= 1/2
struct AllEvents {
  bool valid = false;
  double ll = 0.0, dp = 0.0, de = 0.0, dr = 0.0;
  double dpp = 0.0, dpe = 0.0, dpr = 0.0, dee = 0.0, der = 0.0, drr = 0.0;
};

// P(n) = p prod_{j=1}^{n-1} (c + j r) / (1 - p + c + j r) with the slack c = p + n s = (p - m) + m exp(eta), a sum of
// positive terms: m = p h, h = (1 + x)^(-1/tau), x = (p/q)^tau, and p - m = p (1 - h). es = exp(eta).
inline AllEvents all_events(int n, double p, double tau, double es, double r, int order) noexcept {
  AllEvents out;
  const double q = 1.0 - p, N = n - 1.0;
  const double x = std::exp(tau * (std::log(p) - std::log(q))), lh = -std::log1p(x) / tau;
  const double h = std::exp(lh), gap = -std::expm1(lh), wq = x / (1.0 + x);
  const double c = p * (gap + h * es);
  // Smallest factor, and the end point that follows the largest one. As in use_small_tail(), a point with a
  // probability of this size for an observed count is rejected.
  const double B = (r >= 0.0) ? c + r : c + N * r, M = (r >= 0.0) ? c + n * r : c;
  if (!(B >= kMinTail)) return out;
  out.valid = true;
  out.ll = std::log(p) + log_end_product(N, q, B, q + B, M, q + M, std::fabs(r));
  if (order < 1) return out;
  // Derivatives of c, those of p - m without cancellation
  const double g1 = gap + h * wq / q, m1 = 1.0 - g1, g2 = (1.0 + tau) * h * wq / (1.0 + x) / (p * q * q);
  const double cp = g1 + m1 * es, cpp = g2 * (1.0 - es), ce = p * h * es, cpe = m1 * es;
  const FactorSums f = factor_sums(B, r, n, order), g = factor_sums(q + B, r, n, order);
  const double d1 = f.s10 - g.s10;
  out.dp = 1.0 / p + f.s10 * cp + g.s10 * (1.0 - cp);
  out.de = d1 * ce;
  out.dr = f.s11 - g.s11;
  if (order < 2) return out;
  out.dpp = -1.0 / p / p - f.s20 * cp * cp + g.s20 * (1.0 - cp) * (1.0 - cp) + d1 * cpp;
  out.dpe = -(f.s20 * cp + g.s20 * (1.0 - cp)) * ce + d1 * cpe;
  out.dpr = -f.s21 * cp - g.s21 * (1.0 - cp);
  out.dee = (d1 - (f.s20 - g.s20) * ce) * ce;
  out.der = -(f.s21 - g.s21) * ce;
  out.drr = g.s22 - f.s22;
  return out;
}

struct QPD2EvalPack {
  bool valid;
  bool range;       // rejected because a predictor left its representable range
  double ll;
  arma::vec grad;
  arma::mat hess;   // Observed Hessian H = d^2 L / d theta d theta^T
  arma::mat fisher; // Expected Fisher Information (computed on demand)
  double noise;     // rounding error of ll
  double cmin;      // smallest slack of the admissible polytope
  double nu;        // total wall multiplier of the log-barrier
};

// Only identity dispersion links can reach the walls of the admissible polytope
inline bool qpd2_has_walls(int model_code, int link_s_code, int link_r_code) noexcept {
  return (model_code == 1 && link_s_code == 2) ||
         (model_code == 3 && (link_s_code == 2 || link_r_code == 0));
}

inline void dispersion_range(bool identity, double& lo, double& hi) noexcept {
  lo = identity ? -kMaxIdentity : -kFarEta;
  hi = identity ? kMaxIdentity : kMaxEta;
}

// Dispersion predictor and r parameter; false when one is outside its representable range, for the log-type links of s
// from -far
bool qpd2_dispersion_predictors(const arma::vec& par, const arma::mat& Z_s, arma::uword px,
                                int model_code, int link_s_code, int link_r_code,
                                arma::vec& eta2, double& eta_r, double far = kFarEta) {
  const arma::uword ps = Z_s.n_cols;
  if (model_code == 1 || model_code == 3) eta2 = Z_s * par.subvec(px, px + ps - 1);
  if (model_code == 2) eta_r = par[px];
  if (model_code == 3) eta_r = par[px + ps];
  double lo_s, hi_s, lo_r, hi_r;
  dispersion_range(link_s_code == 2, lo_s, hi_s);
  if (link_s_code != 2) lo_s = -far;
  dispersion_range(model_code == 3 && link_r_code == 0, lo_r, hi_r);
  auto inside = [](double a, double b, double lo, double hi) {
    return a >= lo * (1.0 + kBoundTol) && b <= hi * (1.0 + kBoundTol);
  };
  return inside(eta2.min(), eta2.max(), lo_s, hi_s) && inside(eta_r, eta_r, lo_r, hi_r);
}

// model_code: 0 = Binomial, 1 = QBD2, 2 = BetaBinomial, 3 = QPD2
// link_s_code: 0 = softmin, 1 = poly, 2 = identity, 3 = log
// link_r_code: 0 = identity, 1 = log
// mu_b > 0 adds the barrier of each slack of the polytope, with weight mu_b
QPD2EvalPack eval_qpd2_model(const arma::vec& par,
                             const arma::ivec& y,
                             const arma::ivec& size,
                             const arma::mat& X,
                             const arma::mat& Z_s,
                             const arma::vec& offset,
                             int model_code,
                             int link_code,
                             int link_s_code,
                             int link_r_code,
                             double tau,
                             int order,
                             bool need_fisher,
                             double mu_b = 0.0,
                             double far = kFarEta) {
  const arma::uword m = y.n_elem;
  const arma::uword px = X.n_cols;
  const arma::uword ps = Z_s.n_cols;
  const arma::uword npar = par.n_elem;

  QPD2EvalPack pack;
  pack.valid = false;
  pack.range = false;
  pack.noise = 0.0;
  pack.cmin = std::numeric_limits<double>::infinity();
  pack.nu = 0.0;
  pack.ll = -std::numeric_limits<double>::infinity();
  pack.grad.zeros(npar);
  if (order >= 2) pack.hess.zeros(npar, npar);
  // Derivatives of each row in (eta1, eta2, eta_r): G holds 1 2 3 and H holds 11 12 13 22 23 33
  arma::mat G, H;
  if (order >= 1) G.zeros(m, 3);
  if (order >= 2) H.zeros(m, 6);
  if (need_fisher) pack.fisher.zeros(npar, npar);

  arma::vec beta = par.subvec(0, px - 1);
  arma::vec eta1 = X * beta + offset;
  arma::vec eta2(m, arma::fill::zeros);
  double eta_r = 0.0;

  // Predictors outside the representable range are inadmissible: the likelihood is always
  // evaluated at the parameters that are reported
  if (!qpd2_dispersion_predictors(par, Z_s, px, model_code, link_s_code, link_r_code, eta2, eta_r, far)) {
    pack.range = true;
    return pack;
  }
  double lo1, hi1;
  mean_link_range(link_code, lo1, hi1);
  if (!(eta1.min() >= lo1 * (1.0 + kBoundTol) && eta1.max() <= hi1 * (1.0 + kBoundTol))) {
    pack.range = true;
    return pack;
  }
  const bool walls = qpd2_has_walls(model_code, link_s_code, link_r_code);

  double total_ll = 0.0, round2 = 0.0;

  for (arma::uword i = 0; i < m; ++i) {
    int yi = y[i];
    const int ni = size[i];
    if (ni == 0) continue;  // no trials, no information
    const double dn = static_cast<double>(ni);
    if ((i & 255) == 0) checkUserInterrupt();
    LinkEval le = eval_mean_link(eta1[i], link_code);
    if (!use_small_tail(le, yi, ni)) return pack;
    const double pi = le.p;

    double si = 0.0, ri = 0.0;
    double ds_dp = 0.0, d2s_dp2 = 0.0;
    double ds_de2 = 0.0, d2s_de22 = 0.0, d2s_dpde2 = 0.0;
    double dr_der = 0.0, d2r_der2 = 0.0;
    bool lost_slack = false;

    if (model_code == 1 || model_code == 3) {
      if (link_s_code == 0 || link_s_code == 1) {
        const double tau_use = (link_s_code == 1) ? 1.0 : tau;
        SoftMinEval sm = eval_softmin(pi, tau_use);
        const double es = std::exp(eta2[i]);
        const double esm1 = es - 1.0;
        si = scaled_s(sm.m, pi, dn, eta2[i], esm1);
        ds_dp = (sm.dm / dn) * esm1;
        d2s_dp2 = (sm.d2m / dn) * esm1;
        ds_de2 = (sm.m / dn) * es;
        d2s_de22 = ds_de2;
        d2s_dpde2 = (sm.dm / dn) * es;
        lost_slack = ni >= 2 && eta2[i] < kLostSlack;
      } else if (link_s_code == 2) {
        si = eta2[i];
        ds_de2 = 1.0;
      } else {
        si = std::exp(eta2[i]);
        ds_de2 = si;
        d2s_de22 = si;
      }
    }

    if (model_code == 2) {
      ri = std::exp(eta_r);
      dr_der = ri;
      d2r_der2 = ri;
    } else if (model_code == 3) {
      if (link_r_code == 0) {
        ri = eta_r;
        dr_der = 1.0;
      } else {
        ri = std::exp(eta_r);
        dr_der = ri;
        d2r_der2 = ri;
      }
    }

    // Derivatives in (p, s, r) in d, or those of the count n in (p, eta2, r) in e
    QPD2Deriv d{};
    AllEvents e;
    if (lost_slack && yi == ni) {
      e = all_events(ni, pi, (link_s_code == 1) ? 1.0 : tau, std::exp(eta2[i]), ri, order);
      if (!e.valid) return pack;
      d.ll = e.ll;
    } else {
      d = qpd2_deriv_scalar(yi, ni, pi, si, ri, order, true);
      if (!d.valid) return pack;
    }
    total_ll += d.ll;
    const double lg = std::lgamma(dn + 1.0);
    round2 += lg * lg;
    if (walls && ni >= 2) {
      // Numerator half-spaces {p, 1 - p} + k s + j r > 0 of the polytope
      const double kk[4] = {dn, dn, 2.0, dn - 1.0}, jj[4] = {1.0, dn - 1.0, 1.0, dn - 2.0};
      for (int side = 0; side < 2; ++side) {
        const double sg = (side == 0) ? 1.0 : -1.0, base = (side == 0) ? le.p : le.q;
        for (int v = 0; v < (ni >= 3 ? 4 : 3); ++v) {
          const double c = base + kk[v] * si + jj[v] * ri;
          pack.cmin = std::min(pack.cmin, c);
          if (mu_b <= 0.0) continue;
          if (!(c > 0.0)) return pack;
          const ltr::Barrier bar(c);
          const double w = mu_b * bar.d1, w2 = -mu_b * bar.d2;
          total_ll += mu_b * bar.v;
          pack.nu += w;
          d.dp += w * sg; d.ds += w * kk[v]; d.dr += w * jj[v];
          d.dpp -= w2; d.dps -= w2 * sg * kk[v]; d.dpr -= w2 * sg * jj[v];
          d.dss -= w2 * kk[v] * kk[v]; d.dsr -= w2 * kk[v] * jj[v]; d.drr -= w2 * jj[v] * jj[v];
        }
      }
    }

    if (order >= 1) {
      // Total derivatives wrt (eta1, eta2, eta_r)
      const double dl_dp_tot = d.dp + d.ds * ds_dp + e.dp;
      const double dl_dr_tot = d.dr + e.dr;
      G(i, 0) = dl_dp_tot * le.dp;
      G(i, 1) = d.ds * ds_de2 + e.de;
      G(i, 2) = dl_dr_tot * dr_der;
      if (order >= 2) {
        // 2nd derivatives wrt (eta1, eta2, eta_r) by the chain rule
        const double d2l_dp2_tot = d.dpp + 2.0 * d.dps * ds_dp + d.dss * ds_dp * ds_dp + d.ds * d2s_dp2 + e.dpp;
        H(i, 0) = d2l_dp2_tot * le.dp * le.dp + dl_dp_tot * le.d2p;
        H(i, 1) = ((d.dps + d.dss * ds_dp) * ds_de2 + d.ds * d2s_dpde2 + e.dpe) * le.dp;
        H(i, 2) = (d.dpr + d.dsr * ds_dp + e.dpr) * le.dp * dr_der;
        H(i, 3) = d.dss * ds_de2 * ds_de2 + d.ds * d2s_de22 + e.dee;
        H(i, 4) = (d.dsr * ds_de2 + e.der) * dr_der;
        H(i, 5) = (d.drr + e.drr) * dr_der * dr_der + dl_dr_tot * d2r_der2;
      }

      if (need_fisher) {
        // Exact O(n_i) canonical 3x3 Fisher transformed by Jacobian J_i = d(p, s, r) / d(eta1, eta2, eta_r)
        arma::mat33 J(arma::fill::zeros), Ie(arma::fill::zeros);
        J(0, 0) = le.dp;
        J(1, 0) = ds_dp * le.dp;
        J(1, 1) = ds_de2;
        J(2, 2) = dr_der;
        if (!lost_slack) {
          arma::mat33 Ic = qpd2_canonical_fisher_scalar(ni, pi, si, ri);
          Ie = J.t() * Ic * J;
        } else {
          // The same sum over the counts, with the score of the count n from all_events()
          for (int k = 0; k < ni; ++k) {
            const QPD2Deriv dk = qpd2_deriv_scalar(k, ni, pi, si, ri, 1, false);
            if (!dk.valid) continue;
            const arma::vec3 gk = J.t() * arma::vec3{dk.dp, dk.ds, dk.dr};
            Ie += std::exp(dk.ll) * (gk * gk.t());
          }
          const AllEvents en = all_events(ni, pi, (link_s_code == 1) ? 1.0 : tau, std::exp(eta2[i]), ri, 1);
          const arma::vec3 gn{en.dp * le.dp, en.de, en.dr * dr_der};
          if (en.valid) Ie += std::exp(en.ll) * (gn * gn.t());
        }

        const arma::rowvec xi = X.row(i);
        pack.fisher.submat(0, 0, px - 1, px - 1) += Ie(0, 0) * (xi.t() * xi);
        if (model_code == 1 || model_code == 3) {
          const arma::rowvec zi = Z_s.row(i);
          pack.fisher.submat(0, px, px - 1, px + ps - 1) += Ie(0, 1) * (xi.t() * zi);
          pack.fisher.submat(px, 0, px + ps - 1, px - 1) += Ie(1, 0) * (zi.t() * xi);
          pack.fisher.submat(px, px, px + ps - 1, px + ps - 1) += Ie(1, 1) * (zi.t() * zi);
        }
        if (model_code == 2) {
          pack.fisher.submat(0, px, px - 1, px) += Ie(0, 2) * xi.t();
          pack.fisher.submat(px, 0, px, px - 1) += Ie(2, 0) * xi;
          pack.fisher(px, px) += Ie(2, 2);
        } else if (model_code == 3) {
          const arma::uword ir = px + ps;
          const arma::rowvec zi = Z_s.row(i);
          pack.fisher.submat(0, ir, px - 1, ir) += Ie(0, 2) * xi.t();
          pack.fisher.submat(ir, 0, ir, px - 1) += Ie(2, 0) * xi;
          pack.fisher.submat(px, ir, px + ps - 1, ir) += Ie(1, 2) * zi.t();
          pack.fisher.submat(ir, px, ir, px + ps - 1) += Ie(2, 1) * zi;
          pack.fisher(ir, ir) += Ie(2, 2);
        }
      }
    }
  }

  // Blocks of the score and the Hessian of the submodels present
  const bool has_s = model_code == 1 || model_code == 3, has_r = model_code >= 2;
  if (order >= 1) {
    pack.grad.head(px) = X.t() * G.col(0);
    if (has_s) pack.grad.subvec(px, px + ps - 1) = Z_s.t() * G.col(1);
    if (has_r) pack.grad[npar - 1] = arma::accu(G.col(2));
  }
  if (order >= 2) {
    pack.hess.submat(0, 0, px - 1, px - 1) = X.t() * arma::mat(X.each_col() % H.col(0));
    if (has_s) {
      const arma::span sx(0, px - 1), ss(px, px + ps - 1);
      const arma::mat C = X.t() * arma::mat(Z_s.each_col() % H.col(1));
      pack.hess(sx, ss) = C;
      pack.hess(ss, sx) = C.t();
      pack.hess(ss, ss) = Z_s.t() * arma::mat(Z_s.each_col() % H.col(3));
    }
    if (has_r) {
      arma::vec c(npar, arma::fill::zeros);
      c.head(px) = X.t() * H.col(2);
      if (has_s) c.subvec(px, px + ps - 1) = Z_s.t() * H.col(4);
      c[npar - 1] = arma::accu(H.col(5));
      pack.hess.col(npar - 1) = c;
      pack.hess.row(npar - 1) = c.t();
    }
  }

  pack.ll = total_ll;
  pack.noise = 1e-15 * std::sqrt(round2);
  pack.valid = std::isfinite(total_ll) && pack.grad.is_finite() && pack.hess.is_finite();
  return pack;
}

// Null directions of the expected information of QPD-II among the parameters not in `dropped`.
// At r = 0 the score of r is half the score of s, and P(y | p, s, r) equals
// P(y | p, s + r, -r), so the observed information can be regular while the expected one is not.
arma::mat qpd2_null_directions(const arma::mat& fisher, const arma::uvec& dropped) {
  const arma::uvec keep = arma::find(dropped == 0);
  arma::mat out;
  if (keep.n_elem == 0) return out;
  arma::mat A = fisher.submat(keep, keep);
  const arma::vec d = arma::sqrt(A.diag());
  if (!A.is_finite() || !(d.min() > 0.0)) return out;
  A.each_col() /= d;
  A.each_row() /= d.t();
  arma::vec lam;
  arma::mat Q;
  if (!arma::eig_sym(lam, Q, A)) return out;
  const arma::uvec null = arma::find(lam < 1e-7);
  out.zeros(fisher.n_rows, null.n_elem);
  for (arma::uword j = 0; j < null.n_elem; ++j) {
    arma::vec v(fisher.n_rows, arma::fill::zeros);
    v.elem(keep) = Q.col(null[j]);
    out.col(j) = v;
  }
  return out;
}

// p x m matrix whose column i is the score of observation i; zero for rows without trials
arma::mat qpd2_score_matrix(const arma::vec& par,
                            const arma::ivec& y,
                            const arma::ivec& size,
                            const arma::mat& X,
                            const arma::mat& Z_s,
                            const arma::vec& offset,
                            int model_code,
                            int link_code,
                            int link_s_code,
                            int link_r_code,
                            double tau) {
  const arma::uword m = y.n_elem, px = X.n_cols, ps = Z_s.n_cols, npar = par.n_elem;
  arma::mat Delta(npar, m, arma::fill::zeros);
  arma::vec beta = par.subvec(0, px - 1);
  arma::vec eta1 = X * beta + offset;
  arma::vec eta2(m, arma::fill::zeros);
  double eta_r = 0.0;
  if (!qpd2_dispersion_predictors(par, Z_s, px, model_code, link_s_code, link_r_code, eta2, eta_r)) {
    stop("The model cannot be evaluated at the supplied parameters.");
  }

  for (arma::uword i = 0; i < m; ++i) {
    int yi = y[i];
    const int ni = size[i];
    if (ni == 0) continue;
    const double dn = static_cast<double>(ni);
    LinkEval le = eval_mean_link(eta1[i], link_code);
    if (!use_small_tail(le, yi, ni)) stop("The model cannot be evaluated at the supplied parameters.");
    const double pi = le.p;

    double si = 0.0, ri = 0.0, ds_dp = 0.0, ds_de2 = 0.0, dr_der = 0.0;
    bool lost_slack = false;
    if (model_code == 1 || model_code == 3) {
      if (link_s_code == 0 || link_s_code == 1) {
        SoftMinEval sm = eval_softmin(pi, (link_s_code == 1) ? 1.0 : tau);
        const double es = std::exp(eta2[i]);
        si = scaled_s(sm.m, pi, dn, eta2[i], es - 1.0);
        ds_dp = (sm.dm / dn) * (es - 1.0);
        ds_de2 = (sm.m / dn) * es;
        lost_slack = ni >= 2 && eta2[i] < kLostSlack;
      } else if (link_s_code == 2) {
        si = eta2[i]; ds_de2 = 1.0;
      } else {
        si = std::exp(eta2[i]); ds_de2 = si;
      }
    }
    if (model_code == 2) { ri = std::exp(eta_r); dr_der = ri; }
    else if (model_code == 3) {
      if (link_r_code == 0) { ri = eta_r; dr_der = 1.0; }
      else { ri = std::exp(eta_r); dr_der = ri; }
    }

    // As in eval_qpd2_model(): d in (p, s, r), e in (p, eta2, r)
    QPD2Deriv d{};
    AllEvents e;
    if (lost_slack && yi == ni) {
      e = all_events(ni, pi, (link_s_code == 1) ? 1.0 : tau, std::exp(eta2[i]), ri, 1);
    } else {
      d = qpd2_deriv_scalar(yi, ni, pi, si, ri, 1, false);
    }
    const double g1 = (d.dp + d.ds * ds_dp + e.dp) * le.dp;
    Delta.submat(0, i, px - 1, i) = g1 * X.row(i).t();
    if (model_code == 1) {
      Delta.submat(px, i, px + ps - 1, i) = (d.ds * ds_de2 + e.de) * Z_s.row(i).t();
    } else if (model_code == 2) {
      Delta(px, i) = d.dr * dr_der;
    } else if (model_code == 3) {
      Delta.submat(px, i, px + ps - 1, i) = (d.ds * ds_de2 + e.de) * Z_s.row(i).t();
      Delta(px + ps, i) = (d.dr + e.dr) * dr_der;
    }
  }
  return Delta;
}

} // anonymous namespace

// Fit of the QBD-II, QPD-II, beta-binomial and binomial models
// [[Rcpp::export]]
List qpd2_fit_cpp(const arma::vec& par_init,
                  const arma::ivec& y,
                  const arma::ivec& size,
                  const arma::mat& X,
                  const arma::mat& Z_s,
                  const arma::vec& offset,
                  int model_code,
                  int link_code,
                  int link_s_code,
                  int link_r_code,
                  double tau,
                  int maxit,
                  double reltol,
                  double gradtol,
                  bool compute_fisher,
                  bool trace,
                  double top = -1e300,
                  double top_limit = -1e300) {
  if (maxit < 0) {
    // The log-likelihood alone
    const QPD2EvalPack k = eval_qpd2_model(par_init, y, size, X, Z_s, offset, model_code, link_code, link_s_code,
                                           link_r_code, tau, 0, false);
    return List::create(_["valid"] = k.valid, _["par"] = par_init, _["ll"] = k.ll, _["iterations"] = 0,
                        _["convergence"] = static_cast<int>(k.valid ? ltr::MAXIT : ltr::BADSTART));
  }
  // Without iterations the designs keep their units: next to a wall of the domain the rounding of rescaled
  // parameters can move the point to the other side
  auto unit = [maxit](const arma::mat& M) {
    return maxit > 0 ? ltr::column_scale(M) : arma::vec(M.n_cols, arma::fill::ones);
  };
  arma::vec scale = unit(X);
  const arma::mat Xs = X.each_row() / scale.t();
  const arma::vec scale_s = unit(Z_s);
  const arma::mat Zs = Z_s.each_row() / scale_s.t();
  if (model_code == 1 || model_code == 3) scale = arma::join_cols(scale, scale_s);
  if (model_code >= 2) scale = arma::join_cols(scale, arma::vec(1, arma::fill::ones));

  auto obj = [&](const arma::vec& p, int order, double mu_b) {
    const QPD2EvalPack k = eval_qpd2_model(p, y, size, Xs, Zs, offset, model_code, link_code,
                                           link_s_code, link_r_code, tau, order, false, mu_b);
    ltr::Eval e;
    e.valid = k.valid; e.range = k.range; e.ll = k.ll; e.noise = k.noise;
    e.grad = k.grad; e.hess = k.hess; e.cmin = k.cmin; e.nu = k.nu;
    return e;
  };
  ltr::Options opt;
  opt.maxit = maxit;
  opt.dec_tol = 10.0 * reltol;
  opt.flat_tol = 100.0 * gradtol;
  opt.walls = qpd2_has_walls(model_code, link_s_code, link_r_code);
  opt.trace = trace;
  opt.top = top;
  opt.top_limit = top_limit;
  // Bounds of the predictors as rows on the parameter vector
  const arma::uword m = X.n_rows, px = X.n_cols, npar = scale.n_elem;
  const bool has_s = model_code == 1 || model_code == 3, has_r = model_code >= 2;
  ltr::Bounds B;
  B.C.zeros(m + (has_s ? m : 0) + (has_r ? 1 : 0), npar);
  B.lo.set_size(B.C.n_rows);
  B.hi.set_size(B.C.n_rows);
  double lo, hi;
  mean_link_range(link_code, lo, hi);
  B.C.submat(0, 0, m - 1, px - 1) = Xs;
  B.lo.head(m) = lo - offset;
  B.hi.head(m) = hi - offset;
  if (has_s) {
    dispersion_range(link_s_code == 2, lo, hi);
    B.C.submat(m, px, 2 * m - 1, px + Zs.n_cols - 1) = Zs;
    B.lo.subvec(m, 2 * m - 1).fill(lo);
    B.hi.subvec(m, 2 * m - 1).fill(hi);
  }
  if (has_r) {
    dispersion_range(model_code == 3 && link_r_code == 0, lo, hi);
    B.C(B.C.n_rows - 1, npar - 1) = 1.0;
    B.lo[B.C.n_rows - 1] = lo;
    B.hi[B.C.n_rows - 1] = hi;
  }
  ltr::Fit f = ltr::maximize(obj, par_init % scale, opt, static_cast<int>(m), B);
  if (f.code == ltr::BELOW) {
    return List::create(_["valid"] = false, _["below"] = true, _["par"] = f.par / scale, _["ll"] = f.ev.ll,
                        _["iterations"] = f.iter, _["convergence"] = static_cast<int>(ltr::STALL));
  }
  ltr::check_supremum(f);

  // Final evaluation with the original designs (and the exact expected Fisher matrix when needed)
  const arma::vec par = f.par / scale;
  const bool check_fold = model_code == 3 && (f.code == ltr::OK || f.code == ltr::LIMIT);
  QPD2EvalPack fin = eval_qpd2_model(par, y, size, X, Z_s, offset,
                                     model_code, link_code, link_s_code, link_r_code,
                                     tau, 2, compute_fisher || check_fold);
  const bool ok = f.code != ltr::BADSTART && fin.valid;

  // In QPD-II, r is the coordinate removed first on a flat direction of an interior point (see below)
  const int fold = model_code == 3 ? static_cast<int>(npar) - 1 : -1;
  arma::uvec affected, dropped;
  ltr::split_affected(f, affected, dropped, f.code == ltr::FLAT ? fold : -1);
  if (ok && check_fold) {
    const arma::mat null = qpd2_null_directions(fin.fisher, dropped);
    if (null.n_cols > 0) {
      ltr::Fit g = f;
      g.code = ltr::FLAT;
      g.dir = null;
      // At fixed s + r / 2 the likelihood is even in r, so r is the coordinate removed:
      // the information left is that of the model with r = 0
      arma::uvec a2, d2;
      ltr::split_affected(g, a2, d2, fold);
      affected = arma::max(affected, a2);
      dropped = arma::max(dropped, d2);
      f.code = ltr::FLAT;
    }
  }
  // The walls of the polytope involve p, s and r
  if (f.code == ltr::WALL) affected.ones();
  arma::mat hw = f.hess_wall;
  if (hw.n_elem > 0) hw %= scale * scale.t();

  return List::create(
    _["valid"] = ok,
    _["par"] = par,
    _["ll"] = fin.ll,
    _["grad"] = fin.grad,
    _["hess"] = fin.hess,
    _["fisher"] = compute_fisher ? fin.fisher : arma::mat(),
    _["cond.hess"] = ok ? arma::cond(-fin.hess) : NA_REAL,
    _["iterations"] = f.iter,
    _["convergence"] = f.code,
    _["decrement"] = f.decrement,
    _["wall.multiplier"] = f.wall_mult,
    _["hess.wall"] = hw,
    _["wall.score"] = f.wall_score,
    _["at.bound"] = f.held,
    _["affected"] = arma::conv_to<std::vector<int>>::from(affected),
    _["dropped"] = arma::conv_to<std::vector<int>>::from(dropped)
  );
}

// Log-likelihood of the QPD-II for r between 0 and its lower limit, at the coefficients v of the mean and of s. The limit
// is that of the domain, min(p, q) + size * s + (size - 1) * r > 0 in every row, up to a relative slack. Element k of the
// component ll has r = (1 - 2^-h[k]) * limit, and rows have the weights `count`. ok is FALSE where the limit is not usable.
// [[Rcpp::export]]
List qpd2_face_cpp(const arma::vec& v,
                   const arma::ivec& y,
                   const arma::ivec& size,
                   const arma::vec& count,
                   const arma::mat& X,
                   const arma::mat& Z_s,
                   const arma::vec& offset,
                   int link_code,
                   int link_s_code,
                   double tau,
                   const arma::vec& h,
                   double slack) {
  const arma::uword m = y.n_elem, px = X.n_cols;
  const double eps = std::numeric_limits<double>::epsilon();
  const arma::vec eta1 = X * v.head(px) + offset, eta2 = Z_s * v.subvec(px, px + Z_s.n_cols - 1);
  arma::vec p(m), s(m);
  double top = arma::datum::inf, least = arma::datum::inf, total = 0.0;
  bool ok = true;
  for (arma::uword i = 0; i < m; ++i) {
    const LinkEval le = eval_mean_link(eta1[i], link_code);
    const double n = size[i], low = std::min(le.p, le.q);
    p[i] = le.p;
    if (link_s_code == 2) {
      s[i] = eta2[i];
    } else if (link_s_code == 3) {
      s[i] = std::exp(eta2[i]);
    } else {
      const double unit = (link_s_code == 1) ? le.p * le.q :
        low * std::exp(-std::log1p(std::exp(-tau * std::fabs(std::log(le.q) - std::log(le.p)))) / tau);
      // s is kept inside the domain where the slack is lost in its rounding
      const double at = (le.q < 1e-6) ? le.q : std::min(low, 1.0 - le.p);
      s[i] = std::max(unit / n * (std::exp(eta2[i]) - 1.0), -(at / n) * (1.0 - 2.0 * eps));
    }
    top = std::min(top, (low + n * s[i]) / (n - 1.0));
    least = std::min(least, low);
    total += low;
    ok = ok && n * s[i] > -low;
  }
  const double gap = std::max(slack * least / arma::max(size), 1e-13 * top);
  // Beyond 2e3 the log-likelihood on the face is constant up to terms of order 1 / r
  ok = ok && std::isfinite(top) && top > 2.0 * gap && top < 2e3;
  arma::vec ll(h.n_elem);
  ll.fill(-arma::datum::inf);
  if (ok) {
    for (arma::uword k = 0; k < h.n_elem; ++k) {
      const double r = (1.0 - std::exp2(-h[k])) * (gap - top);
      double sum = 0.0;
      // Laws that rounding takes out of the domain give NaN and are discarded
      for (arma::uword i = 0; i < m && std::isfinite(sum); ++i) {
        sum += count[i] * qpd2_logpmf_scalar(y[i], size[i], p[i], s[i], r, true);
      }
      if (std::isfinite(sum)) ll[k] = sum;
    }
  }
  return List::create(_["ok"] = ok, _["r"] = gap - top, _["mean.low"] = total / m, _["ll"] = ll);
}

// Case-weight local influence (Cook, 1986) for the bounded models
// [[Rcpp::export]]
List qpd2_local_influence_cpp(const arma::vec& par,
                              const arma::ivec& y,
                              const arma::ivec& size,
                              const arma::mat& X,
                              const arma::mat& Z_s,
                              const arma::vec& offset,
                              const arma::mat& hess,
                              int model_code,
                              int link_code,
                              int link_s_code,
                              int link_r_code,
                              double tau) {
  const arma::uword m = y.n_elem;
  const arma::uword npar = par.n_elem;

  // Case-weight perturbation: column i of Delta is the score of observation i
  const arma::mat Delta = qpd2_score_matrix(par, y, size, X, Z_s, offset, model_code, link_code,
                                            link_s_code, link_r_code, tau);

  // Efficient p x p eigendecomposition: B = 2 * (-H)^{-1/2} Delta Delta^T (-H)^{-1/2}
  arma::mat A = -0.5 * (hess + hess.t());
  arma::vec eigval_A;
  arma::mat eigvec_A;
  arma::eig_sym(eigval_A, eigvec_A, A);
  arma::vec inv_sqrt_A = 1.0 / arma::sqrt(arma::clamp(eigval_A, 1e-12, 1e30));
  arma::mat A_inv_half = eigvec_A * arma::diagmat(inv_sqrt_A) * eigvec_A.t();
  arma::mat A_inv = eigvec_A * arma::diagmat(inv_sqrt_A % inv_sqrt_A) * eigvec_A.t();

  arma::mat W = A_inv_half * Delta; // p x m
  arma::mat B = 2.0 * (W * W.t());  // p x p symmetric
  arma::vec eigval_B;
  arma::mat eigvec_B;
  arma::eig_sym(eigval_B, eigvec_B, B);

  const double C_max = eigval_B[npar - 1];
  arma::vec u_max = eigvec_B.col(npar - 1);
  arma::vec l_max = W.t() * u_max;
  if (arma::norm(l_max, 2) > 0.0) l_max /= arma::norm(l_max, 2);

  // Diagonal total local influence C_i = 2 * Delta_i^T (-H)^{-1} Delta_i and conformal B_i
  arma::vec C_i(m);
  for (arma::uword i = 0; i < m; ++i) {
    arma::vec di = Delta.col(i);
    C_i[i] = 2.0 * arma::dot(di, A_inv * di);
  }
  const double tr_F = arma::accu(C_i);
  arma::vec B_i = (tr_F > 0.0) ? (C_i / tr_F) : arma::vec(m, arma::fill::zeros);

  return List::create(
    _["C.max"] = C_max,
    _["l.max"] = l_max,
    _["C.i"] = C_i,
    _["B.i"] = B_i,
    _["threshold"] = 2.0 / static_cast<double>(m)
  );
}

// Observation scores (one row per observation) of the bounded models
// [[Rcpp::export]]
arma::mat qpd2_scores_cpp(const arma::vec& par,
                          const arma::ivec& y,
                          const arma::ivec& size,
                          const arma::mat& X,
                          const arma::mat& Z_s,
                          const arma::vec& offset,
                          int model_code,
                          int link_code,
                          int link_s_code,
                          int link_r_code,
                          double tau) {
  return qpd2_score_matrix(par, y, size, X, Z_s, offset, model_code, link_code,
                           link_s_code, link_r_code, tau).t();
}

// Logarithmic, Brier and ranked probability scores of the bounded models
// [[Rcpp::export]]
List qpd2_scoring_rules_cpp(const arma::ivec& y,
                            const arma::ivec& size,
                            const arma::vec& prob,
                            const arma::vec& s,
                            const arma::vec& r) {
  const arma::uword m = y.n_elem;
  arma::vec log_score(m), brier(m), rps(m);

  for (arma::uword i = 0; i < m; ++i) {
    const int yi = y[i];
    const int ni = size[i];
    double ls_i = -qpd2_logpmf_scalar(yi, ni, prob[i], s[i], r[i], false);
    double br_i = 0.0;
    double rps_i = 0.0;
    double cdf = 0.0;
    // 64 bits, since k ends at n + 1
    for (std::int64_t k = 0; k <= ni; ++k) {
      const double pk = std::exp(qpd2_logpmf_scalar(static_cast<int>(k), ni, prob[i], s[i], r[i], false));
      const double ind_eq = (k == yi) ? 1.0 : 0.0;
      br_i += (pk - ind_eq) * (pk - ind_eq);
      cdf += pk;
      if (k < ni) {
        const double ind_le = (yi <= k) ? 1.0 : 0.0;
        rps_i += (cdf - ind_le) * (cdf - ind_le);
      }
    }
    log_score[i] = ls_i;
    brier[i] = br_i;
    rps[i] = rps_i;
  }

  return List::create(
    _["log.score"] = log_score,
    _["brier"] = brier,
    _["rps"] = rps,
    _["mean.log.score"] = arma::mean(log_score),
    _["mean.brier"] = arma::mean(brier),
    _["mean.rps"] = arma::mean(rps)
  );
}

// Maximum of the bounded models with the combination a'par of the parameters fixed at `value`. With `r_positive` the
// parameter r of the identity link is not negative; the predictor of s on a log-type link goes down to `-far`.
// Without iterations it evaluates the start, moved to that plane.
// [[Rcpp::export]]
List qpd2_profile_cpp(const arma::vec& par, const arma::vec& a, double value, const arma::ivec& y,
                      const arma::ivec& size, const arma::mat& X, const arma::mat& Z_s, const arma::vec& offset,
                      int model_code, int link_code, int link_s_code, int link_r_code, double tau, bool r_positive,
                      double far, int maxit, double reltol, double gradtol) {
  const arma::uword m = X.n_rows, px = X.n_cols, npar = par.n_elem;
  const bool has_s = model_code == 1 || model_code == 3, has_r = model_code >= 2;
  const arma::vec sx = ltr::column_scale(X), ss = ltr::column_scale(Z_s);
  const arma::mat Xs = X.each_row() / sx.t(), Zs = Z_s.each_row() / ss.t();
  arma::vec scale = sx;
  if (has_s) scale = arma::join_cols(scale, ss);
  if (has_r) scale = arma::join_cols(scale, arma::vec(1, arma::fill::ones));

  auto obj = [&](const arma::vec& p, int order, double mu_b) {
    const QPD2EvalPack k = eval_qpd2_model(p, y, size, Xs, Zs, offset, model_code, link_code, link_s_code,
                                           link_r_code, tau, order, false, mu_b, far);
    ltr::Eval e;
    e.valid = k.valid; e.range = k.range; e.ll = k.ll; e.noise = k.noise;
    e.grad = k.grad; e.hess = k.hess; e.cmin = k.cmin; e.nu = k.nu;
    return e;
  };
  ltr::Options opt;
  opt.maxit = maxit;
  opt.dec_tol = 10.0 * reltol;
  opt.flat_tol = 100.0 * gradtol;
  opt.walls = qpd2_has_walls(model_code, link_s_code, link_r_code);
  ltr::Bounds B;
  const arma::uword rows = m + (has_s ? m : 0) + (has_r ? 1 : 0);
  B.C.zeros(rows, npar);
  B.lo.set_size(rows);
  B.hi.set_size(rows);
  double lo, hi;
  mean_link_range(link_code, lo, hi);
  B.C.submat(0, 0, m - 1, px - 1) = Xs;
  B.lo.head(m) = lo - offset;
  B.hi.head(m) = hi - offset;
  if (has_s) {
    dispersion_range(link_s_code == 2, lo, hi);
    if (link_s_code != 2) lo = -far;
    B.C.submat(m, px, 2 * m - 1, px + Zs.n_cols - 1) = Zs;
    B.lo.subvec(m, 2 * m - 1).fill(lo);
    B.hi.subvec(m, 2 * m - 1).fill(hi);
  }
  if (has_r) {
    dispersion_range(model_code == 3 && link_r_code == 0, lo, hi);
    B.C(rows - 1, npar - 1) = 1.0;
    B.lo[rows - 1] = r_positive ? 0.0 : lo;
    B.hi[rows - 1] = hi;
  }
  // The edge r = 0 belongs to the parameter space: its row is not a numerical bound
  const lprof::PlaneFit f = lprof::maximize_on_plane(obj, par % scale, a / scale, value, opt, static_cast<int>(m), B,
                                                     r_positive ? rows - 1 : rows);
  return lprof::plane_result(f, scale);
}
