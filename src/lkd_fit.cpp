// [[Rcpp::depends(RcppArmadillo, lagrangedist)]]
// Vector operations here are short; threads would only add overhead
#define ARMA_DONT_USE_OPENMP
#include <RcppArmadillo.h>
#include <lagrangedist.h>
#include "lkd_large.h"
#include "newton_tr.h"
#include "lkd_limit.h"
#include "profile.h"
#include <map>
#include <memory>

using namespace Rcpp;
using namespace lagrangedist::lkd;
using lagrangedist::detail::log_sum_exp2;

namespace {

// Admissible range of the linear predictors. A predictor that only enters through exp() or a
// logistic function may go far below zero; the others stop where the PMF loses precision.
const double kMaxEta = 30.0;
const double kFarEta = 300.0;
const double kFarPi = 1e5;  // steep inflation predictors occur when the zeros are separated
const double kBoundTol = 1e-9;  // rounding allowance of a predictor on its bound

// Mean submodel in centered covariates. With m the centers and c the coefficients of the constant,
// X c = 1 and m'c = 0, the design Xc = X - 1 m' has X g = Xc b for b = (I + c m') g, g = (I - c m') b.
// Both designs are scaled, and `back` maps the scaled b to the scaled g.
struct Centering {
  arma::mat X;        // design of the reported coefficients g
  arma::mat back;     // g = back b
  arma::uvec unit;    // columns that hold the constant
  arma::uvec moved;   // columns with a center other than zero
};

// model: 0 = Poisson, 1 = GPD (beta = 0), 2 = NB1 (b = 0), 3 = LKD (mu, phi, beta)
// regime: 0 = auto, 1 = full (non-truncated), 2 = truncated
struct LKDData {
  const arma::ivec& y;
  const arma::mat& X;
  const arma::mat& Z;
  const arma::mat* V;  // zero-inflation design; nullptr for the count model
  const arma::vec& offset;
  const arma::vec& weights;
  int model, regime, t_cap;
  // Last count of each observation in place of the end of its support, where positive
  const std::vector<int>* caps = nullptr;
  const Centering* centering = nullptr;  // set when X is a centered design
  // Lower bound of the NB1 dispersion predictor. The law is the Poisson in double precision far above it
  double nb1_low = -kFarEta;
  // Laws kept between the evaluations of a run, if any
  lkdlarge::MomentCache* cache = nullptr;

  bool has_phi() const { return model >= 1; }
  bool has_beta() const { return model == 3; }
  // Only these models can reach phi (1 - beta) = 1 in the non-truncated domain
  bool has_walls() const { return regime == 1 && (model == 1 || model == 3); }
  arma::uword pz() const { return has_phi() ? Z.n_cols : 0; }
  double phi_low() const { return model == 2 ? nb1_low : -kMaxEta; }
  // Poisson and NB1 have b = 0, so only a user cap truncates them
  bool fixed_b() const { return model == 0 || model == 2; }
  // Truncated mass function, by the exact sign of b
  bool truncated(double phi, double beta) const {
    if (fixed_b()) return regime != 1 && t_cap > 0;
    return regime == 2 || (regime == 0 && (t_cap > 0 || is_truncated_orth(phi, beta)));
  }
  arma::uword count_par() const { return X.n_cols + pz() + (has_beta() ? 1 : 0); }
  // Rounding allowance of the slack z'delta - softp of each row, softp = log(1 / (1 - beta)): the coefficients, their
  // scaling and the sum of the terms give errors relative to |z|'|delta|, which is large far from the origin of z
  arma::vec wall_allowance(const arma::vec& delta, double softp, double least) const {
    const double k = (6.0 + static_cast<double>(Z.n_cols)) * arma::datum::eps;
    return arma::clamp(k * (arma::abs(Z) * arma::abs(delta) + softp), least, arma::datum::inf);
  }
};

// Log-likelihood, score and Hessian of the (zero-inflated) count model.
// Observation derivatives are formed in (eta_mu, eta_phi, eta_beta, eta_pi) and then assembled.
// mu_b > 0 adds the barrier of the slack eta_phi - log(1 / (1 - beta)) of the full domain.
// obs, when given, receives the n x 4 matrix of observation scores.
ltr::Eval eval_lkd(const arma::vec& par, const LKDData& D, int order, double mu_b,
                   arma::mat* obs = nullptr) {
  const arma::uword n = D.y.n_elem, px = D.X.n_cols, npar = par.n_elem, pz = D.pz();
  const bool has_beta = D.has_beta(), has_zi = D.V != nullptr, wall = D.has_walls();
  ltr::Eval E;

  const arma::vec eta_mu = D.X * par.head(px) + D.offset;
  arma::vec eta_phi(n, arma::fill::zeros), eta_pi;
  if (pz > 0) eta_phi = D.Z * par.subvec(px, px + pz - 1);
  if (has_zi) eta_pi = (*D.V) * par.tail(D.V->n_cols);
  double beta = 0.0, db = 0.0, d2b = 0.0, softp = 0.0;
  // Predictors outside the representable range are inadmissible: the likelihood is always
  // evaluated at the parameters that are reported
  auto inside = [](const arma::vec& eta, double lo, double hi, double tol = kBoundTol) {
    return eta.min() >= lo - tol && eta.max() <= hi + tol;
  };
  // Covariates far from their origin give the predictor a larger rounding error
  const bool mean_inside = inside(eta_mu, -kFarEta, kMaxEta) ||
    inside(eta_mu, -kFarEta, kMaxEta, std::max(kBoundTol, 8.0 * arma::datum::eps *
           arma::max(arma::abs(D.X) * arma::abs(par.head(px)) + arma::abs(D.offset))));
  E.range = !(mean_inside && inside(eta_phi, D.phi_low(), kMaxEta)) ||
            (has_zi && !inside(eta_pi, -kFarPi, kFarPi));
  if (has_beta) {
    const double eb = par[px + pz];
    if (!(std::abs(eb) <= kMaxEta + kBoundTol)) E.range = true;
    beta = 1.0 / (1.0 + std::exp(-eb));
    db = beta / (1.0 + std::exp(eb));
    d2b = db * (1.0 - 2.0 * beta);
    softp = std::log1p(std::exp(eb));  // log(1 / (1 - beta))
  }
  if (E.range) return E;
  arma::vec allow;
  if (wall) allow = D.wall_allowance(par.subvec(px, px + pz - 1), softp, 1e-12);

  // Column order of the packed Hessian: 11 12 13 14 22 23 24 33 34 44
  // K holds the mean curvature of the kinks, 11 12 13 22 23 33
  arma::mat G, H, K;
  if (order >= 1) G.zeros(n, 4);
  if (order >= 2) H.zeros(n, 10);
  double ll = 0.0, round2 = 0.0;
  lkdlarge::MomentCache own(D.cache != nullptr ? 1 : 61), values;
  lkdlarge::MomentCache& laws = D.cache != nullptr ? *D.cache : own;
  // The kinks are closely spaced only in laws with large counts
  const bool dense = order >= 2 && !D.fixed_b() && D.y.max() > static_cast<int>(lkdlarge::kSwitch);

  for (arma::uword i = 0; i < n; ++i) {
    const double wi = D.weights[i];
    if (wi <= 0.0) continue;
    const int yi = D.y[i];
    const double mui = std::exp(eta_mu[i]);
    double phi = 1.0, dp = 0.0, d2p = 0.0, be = beta, b_p = 0.0, b_pp = 0.0;
    if (D.model == 1 || D.model == 3) {
      phi = dp = d2p = std::exp(eta_phi[i]);
    } else if (D.model == 2) {
      // NB1: phi = 1 + exp(eta_phi) and beta = 1 - 1 / phi
      const double ep = std::exp(eta_phi[i]);
      phi = 1.0 + ep;
      dp = d2p = ep;
      be = 1.0 - 1.0 / phi;
      b_p = ep / (phi * phi);
      b_pp = ep * (1.0 - ep) / (phi * phi * phi);
    }
    double c = 0.0;
    if (wall) {
      c = eta_phi[i] - softp;
      // The slack of a point on the wall is zero up to rounding; the law is smooth across it and is evaluated as it is
      if (mu_b > 0.0 ? !(c > 0.0) : !(c >= -allow[i])) return E;
    }
    const int cap = (D.caps != nullptr && (*D.caps)[i] > 0) ? (*D.caps)[i] : 0;
    const bool trunc = cap > 0 || D.truncated(phi, be);
    if ((i & 63) == 0) checkUserInterrupt();
    lkdlarge::check_interrupt();

    double l, r[3], q[6];
    lkdlarge::KinkCurvature kc;
    if (trunc) {
      const int last = cap > 0 ? cap : D.t_cap;
      // A zero whose posterior weight in the count law underflows (log-odds below -750) has zero count
      // derivatives: the long sums of a law with a large mean are left out
      bool skip = false;
      if (order >= 1 && has_zi && yi == 0 && lkdlarge::is_large(mui, phi, be)) {
        const TruncEval v = lkdlarge::eval_trunc(0, values.get(mui, phi, be, 0, last));
        skip = v.valid && v.ll_trunc - eta_pi[i] < -750.0;
      }
      const lkdlarge::TruncMoments& law = skip ? values.get(mui, phi, be, 0, last) : laws.get(mui, phi, be, order, last);
      const TruncEval t = lkdlarge::eval_trunc(yi, law);
      if (!t.valid) return E;
      if (dense && !skip && cap == 0) kc = lkdlarge::kink_curvature(law.law, D.t_cap);
      l = t.ll_trunc;
      r[0] = t.g_mu; r[1] = t.g_phi; r[2] = t.g_beta;
      q[0] = t.h_mumu; q[1] = t.h_muphi; q[2] = t.h_mubeta;
      q[3] = t.h_phiphi; q[4] = t.h_phibeta; q[5] = t.h_betabeta;
    } else {
      const ObsDerivs t = derivs_orth(yi, Kernel(mui, phi, be, yi), order);
      if (!t.valid) return E;
      l = t.ll;
      r[0] = t.g_mu; r[1] = t.g_phi; r[2] = t.g_beta;
      q[0] = t.h_mumu; q[1] = t.h_muphi; q[2] = t.h_mubeta;
      q[3] = t.h_phiphi; q[4] = t.h_phibeta; q[5] = t.h_betabeta;
    }
    // Rounding error of the log-PMF, dominated by the log-gamma terms
    const double lg = wi * std::lgamma(yi + 1.0);
    round2 += lg * lg;

    double g[4] = {0.0, 0.0, 0.0, 0.0}, h[10] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (order >= 1) {
      g[0] = r[0] * mui;
      g[1] = r[1] * dp + r[2] * b_p;
      if (has_beta) g[2] = r[2] * db;
    }
    if (order >= 2) {
      h[0] = q[0] * mui * mui + r[0] * mui;
      h[1] = mui * (q[1] * dp + q[2] * b_p);
      h[4] = q[3] * dp * dp + 2.0 * q[4] * dp * b_p + q[5] * b_p * b_p + r[1] * d2p + r[2] * b_pp;
      if (has_beta) {
        h[2] = q[2] * mui * db;
        h[5] = q[4] * dp * db;
        h[7] = q[5] * db * db + r[2] * d2b;
      }
    }
    if (has_zi) {
      // Observed-data mixture with log pi and log(1 - pi) in stable form
      const double e = eta_pi[i];
      const double soft = std::log1p(std::exp(-std::abs(e)));
      const double lpi = std::min(e, 0.0) - soft, l1p = -std::max(e, 0.0) - soft;
      const double pi = std::exp(lpi), v = pi * std::exp(l1p);
      if (yi > 0) {
        l += l1p;
        g[3] = -pi;
        h[9] = -v;
      } else {
        // w0 = P(count component | y = 0) and z = 1 - w0, the posterior inflation probability
        const double lt = log_sum_exp2(lpi, l1p + l);
        const double w0 = std::exp(l1p + l - lt), z = std::exp(lpi - lt), wz = w0 * z;
        // z - pi = pi (1 - pi) (1 - P(0)) / P(y = 0): the difference itself cancels to zero as pi -> 1
        const double dz = -std::exp(lpi + l1p - lt) * std::expm1(std::min(l, 0.0));
        l = lt;
        h[0] = w0 * h[0] + wz * g[0] * g[0];
        h[1] = w0 * h[1] + wz * g[0] * g[1];
        h[2] = w0 * h[2] + wz * g[0] * g[2];
        h[4] = w0 * h[4] + wz * g[1] * g[1];
        h[5] = w0 * h[5] + wz * g[1] * g[2];
        h[7] = w0 * h[7] + wz * g[2] * g[2];
        h[3] = -wz * g[0];
        h[6] = -wz * g[1];
        h[8] = -wz * g[2];
        h[9] = wz - v;
        for (int k = 0; k < 3; ++k) g[k] *= w0;
        g[3] = dz;
        kc.c *= w0;
      }
    }
    ll += wi * l;
    if (order >= 1) for (int k = 0; k < 4; ++k) G(i, k) = wi * g[k];
    if (order >= 2) for (int k = 0; k < 10; ++k) H(i, k) = wi * h[k];
    if (kc.c > 0.0) {
      if (K.n_elem == 0) K.zeros(n, 6);
      for (int k = 0, a = 0; a < 3; ++a) for (int b = a; b < 3; ++b, ++k) K(i, k) = wi * kc.c * kc.d[a] * kc.d[b];
    }
    if (wall) {
      E.cmin = std::min(E.cmin, c);
      if (mu_b > 0.0) {
        const ltr::Barrier bar(c);
        const double m = mu_b * bar.d1, mc = -mu_b * bar.d2;
        ll += mu_b * bar.v;
        E.nu += m;
        if (order >= 1) { G(i, 1) += m; G(i, 2) -= m * beta; }
        if (order >= 2) {
          H(i, 4) -= mc;
          H(i, 5) += mc * beta;
          H(i, 7) -= mc * beta * beta + m * db;
        }
      }
    }
  }

  E.ll = ll;
  E.noise = 1e-15 * std::sqrt(round2);
  E.valid = std::isfinite(ll);
  if (order < 1 || !E.valid) return E;

  // Block assembly
  const arma::mat ones(n, 1, arma::fill::ones);
  const arma::mat* M[4] = {&D.X, pz > 0 ? &D.Z : nullptr, has_beta ? &ones : nullptr, D.V};
  const arma::uword at[4] = {0, px, px + pz, D.count_par()};
  static const int id[4][4] = {{0, 1, 2, 3}, {1, 4, 5, 6}, {2, 5, 7, 8}, {3, 6, 8, 9}};
  E.grad.zeros(npar);
  if (order >= 2) E.hess.zeros(npar, npar);
  static const int ik[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
  if (K.n_elem > 0) E.kink.zeros(npar, npar);
  for (int a = 0; a < 4; ++a) {
    if (M[a] == nullptr || M[a]->n_cols == 0) continue;
    const arma::span sa(at[a], at[a] + M[a]->n_cols - 1);
    E.grad(sa) = M[a]->t() * G.col(a);
    if (order < 2) continue;
    for (int b = a; b < 4; ++b) {
      if (M[b] == nullptr || M[b]->n_cols == 0) continue;
      const arma::span sb(at[b], at[b] + M[b]->n_cols - 1);
      const arma::mat W = M[b]->each_col() % H.col(id[a][b]);
      const arma::mat B = M[a]->t() * W;
      E.hess(sa, sb) = B;
      if (b > a) E.hess(sb, sa) = B.t();
      if (K.n_elem > 0 && b < 3) {
        const arma::mat C = M[a]->t() * arma::mat(M[b]->each_col() % K.col(ik[a][b]));
        E.kink(sa, sb) = C;
        if (b > a) E.kink(sb, sa) = C.t();
      }
    }
  }
  if (!E.grad.is_finite() || (order >= 2 && !E.hess.is_finite())) E.valid = false;
  if (obs != nullptr) *obs = G;
  return E;
}

// Bounds of eta_mu, eta_phi, eta_beta and eta_pi as rows on the parameter vector
ltr::Bounds lkd_bounds(const LKDData& D) {
  const arma::uword n = D.X.n_rows, px = D.X.n_cols, pz = D.pz(), nc = D.count_par();
  const arma::uword pv = (D.V != nullptr) ? D.V->n_cols : 0;
  const arma::uword rows = n + (pz > 0 ? n : 0) + (D.has_beta() ? 1 : 0) + (pv > 0 ? n : 0);
  ltr::Bounds B;
  B.C.zeros(rows, nc + pv);
  B.lo.set_size(rows);
  B.hi.set_size(rows);
  B.C.submat(0, 0, n - 1, px - 1) = D.X;
  B.lo.head(n) = -kFarEta - D.offset;
  B.hi.head(n) = kMaxEta - D.offset;
  arma::uword at = n;
  if (pz > 0) {
    B.C.submat(at, px, at + n - 1, px + pz - 1) = D.Z;
    B.lo.subvec(at, at + n - 1).fill(D.phi_low());
    B.hi.subvec(at, at + n - 1).fill(kMaxEta);
    at += n;
  }
  if (D.has_beta()) {
    B.C(at, px + pz) = 1.0;
    B.lo[at] = -kMaxEta;
    B.hi[at] = kMaxEta;
    ++at;
  }
  if (pv > 0) {
    B.C.submat(at, nc, at + n - 1, nc + pv - 1) = *D.V;
    B.lo.subvec(at, at + n - 1).fill(-kFarPi);
    B.hi.subvec(at, at + n - 1).fill(kFarPi);
  }
  return B;
}

ltr::Options lkd_options(const LKDData& D, int maxit, double reltol, double gradtol, bool trace) {
  ltr::Options opt;
  opt.maxit = maxit;
  opt.dec_tol = 10.0 * reltol;
  opt.flat_tol = 100.0 * gradtol;
  opt.walls = D.has_walls();
  opt.trace = trace;
  opt.direct = D.y.max() <= static_cast<int>(lkdlarge::kSwitch);
  return opt;
}

// Surfaces where a count m enters the support of an observation: g = A(m) + beta = w (mu - m) +
// (1 - beta) m + beta = 0, w = sqrt((1 - beta) / phi). For g -> 0+ the entering probability is
// P(m) = a g (g + beta) ... (g + (m - 2) beta) / {m! (1 - beta)} = K_m g + O(g^2),
// K_m = a beta^(m - 2) / {m (m - 1) (1 - beta)}, and the log-likelihood loses K_m g / Z, Z the normalizer
// without m. For m > 2 the slope K_m vanishes with beta, while P(m) still jumps when 1 / Z is huge: near
// beta = 0 the slope is taken at g = kKinkGap m, the closest to the surface that a solution can have.
class SupportKinks {
public:
  SupportKinks(const LKDData& data, double tol) : D(data), dec_tol(tol) {
    // Observations with equal designs and offset share their surfaces
    const arma::uword n = D.y.n_elem;
    std::map<std::vector<double>, int> seen;
    for (arma::uword i = 0; i < n; ++i) {
      if (D.weights[i] <= 0.0) continue;
      std::vector<double> key;
      for (arma::uword j = 0; j < D.X.n_cols; ++j) key.push_back(D.X(i, j));
      for (arma::uword j = 0; j < D.Z.n_cols; ++j) key.push_back(D.Z(i, j));
      key.push_back(D.offset[i]);
      const auto it = seen.emplace(key, static_cast<int>(rows.size()));
      if (it.second) rows.emplace_back();
      rows[it.first->second].push_back(i);
    }
    for (const auto& r : rows) {
      int top = 0;
      for (arma::uword i : r) top = std::max(top, D.y[i]);
      largest.push_back(top);
    }
  }

  ltr::Surfaces near(const arma::vec& par, const arma::mat* N, const arma::vec& scale, double radius) const {
    const Predictors q(D, par);
    std::vector<One> all;
    for (std::size_t s = 0; s < rows.size(); ++s) {
      const arma::uword i = rows[s][0];
      const double mu = std::exp(q.mu[i]), phi = std::exp(q.phi[i]);
      if (!D.truncated(phi, q.beta)) continue;
      const int last = xmax_support_orth(mu, phi, q.beta);
      if (last < 0 || last >= kMaxCount) continue;
      // The next count to enter and the last one present. An observed count bounds the domain of the
      // log-likelihood at its own surface, and a count up to max(mu, 1) is always in the support.
      for (int m : {last + 1, last}) {
        if (m < 2 || m <= mu || m <= largest[s] || (D.t_cap > 0 && m > D.t_cap)) continue;
        One o = one(q, static_cast<int>(s), m, N);
        const double len = arma::norm(o.grad / scale);
        o.dist = std::abs(o.g) / len;
        if (o.dist <= radius) all.push_back(o);
      }
    }
    // The kinks left out change the predicted gain by less than dec_tol in total
    const double k = static_cast<double>(all.size());
    std::vector<One> use;
    for (One& o : all) {
      o.c = slope(q, o.id);
      if (o.c * arma::norm(o.grad / scale) * k > std::sqrt(2.0 * dec_tol)) use.push_back(o);
    }
    // The cost of a step grows with the cube of the number of surfaces: the nearest ones are used,
    // within the distance they cover
    const std::size_t most = 200;
    std::sort(use.begin(), use.end(), [](const One& a, const One& b) { return a.dist < b.dist; });
    double reach = arma::datum::inf;
    if (use.size() > most) {
      reach = use[most].dist;
      use.resize(most);
    }
    return collect(use, reach);
  }

  ltr::Surfaces at(const arma::vec& par, const std::vector<std::pair<int, int>>& id) const {
    const Predictors q(D, par);
    std::vector<One> use;
    for (const auto& k : id) {
      use.push_back(one(q, k.first, k.second, nullptr));
      use.back().c = slope(q, k);
    }
    return collect(use, arma::datum::inf);
  }

  ltr::Eval branch(const arma::vec& par, const std::vector<std::pair<int, int>>& id, int order) const {
    std::vector<int> caps(D.y.n_elem, 0);
    // The smaller count when two of the same observations are removed
    for (const auto& k : id) {
      for (arma::uword i : rows[k.first]) caps[i] = (caps[i] > 0) ? std::min(caps[i], k.second - 1) : k.second - 1;
    }
    LKDData B = D;
    B.caps = &caps;
    return eval_lkd(par, B, order, 0.0);
  }

private:
  struct Predictors {
    arma::vec mu, phi, pi;
    const arma::vec par;
    arma::vec reported;  // absolute mean coefficients of the design that is reported
    double beta = 0.0;
    Predictors(const LKDData& D, const arma::vec& p) : par(p) {
      const arma::uword px = D.X.n_cols, pz = D.pz();
      mu = D.X * par.head(px) + D.offset;
      if (D.centering != nullptr) reported = arma::abs(D.centering->back * par.head(px));
      phi = D.Z * par.subvec(px, px + pz - 1);
      if (D.has_beta()) beta = 1.0 / (1.0 + std::exp(-par[px + pz]));
      if (D.V != nullptr) pi = (*D.V) * par.tail(D.V->n_cols);
    }
  };
  struct One {
    std::pair<int, int> id;
    double g, c, dist, err;
    arma::vec grad;
    arma::mat hess;
  };
  const LKDData D;
  double dec_tol;
  std::vector<std::vector<arma::uword>> rows;  // observations of each group
  std::vector<int> largest;                    // their largest count

  // g with its derivatives through (eta_mu, eta_phi, eta_beta)
  One one(const Predictors& q, int s, int m, const arma::mat* N) const {
    const arma::uword i = rows[s][0], px = D.X.n_cols, pz = D.pz(), p = px + pz;
    const arma::uword npar = D.count_par() + (D.V != nullptr ? D.V->n_cols : 0);
    const Kernel k(std::exp(q.mu[i]), std::exp(q.phi[i]), q.beta);
    const double w = k.w, b = q.beta, dm = m, r = w * (k.mu - dm), v = b * (1.0 - b);
    One o;
    o.id = {s, m};
    o.g = k.near(lagrangedist::detail::DD{dm, 0.0}, 1);
    o.c = o.dist = 0.0;
    arma::mat M(npar, 3, arma::fill::zeros);
    M.col(0).head(px) = D.X.row(i).t();
    M.col(1).subvec(px, p - 1) = D.Z.row(i).t();
    if (D.has_beta()) M(p, 2) = 1.0;
    const double wm = w * k.mu;
    const arma::vec d1 = {wm, -0.5 * r, -0.5 * b * r - (dm - 1.0) * v};
    // Rounding of the predictors, carried to g
    const arma::vec size = arma::abs(q.par);
    double emu = std::abs(D.offset[i]) + arma::dot(arma::abs(D.X.row(i)), size.head(px));
    // The solution stays on its side of the surface at the rounded predictors of the reported design
    if (D.centering != nullptr) emu += arma::dot(arma::abs(D.centering->X.row(i)), q.reported);
    const double ephi = arma::dot(arma::abs(D.Z.row(i)), size.subvec(px, p - 1));
    const double ebeta = D.has_beta() ? size[p] : 0.0;
    o.err = arma::datum::eps * (std::abs(d1[0]) * emu + std::abs(d1[1]) * ephi + std::abs(d1[2]) * ebeta);
    const double h02 = -0.5 * b * wm, h12 = 0.25 * b * r;
    const double h22 = (0.25 * b * b - 0.5 * v) * r - (dm - 1.0) * v * (1.0 - 2.0 * b);
    const arma::mat d2 = {{wm, -0.5 * wm, h02}, {-0.5 * wm, 0.25 * r, h12}, {h02, h12, h22}};
    if (N != nullptr) M = N->t() * M;
    o.grad = M * d1;
    o.hess = M * d2 * M.t();
    return o;
  }

  // log of d/dg {g (g + beta) ... (g + (m - 2) beta)} at g = kKinkGap m, for m > 2 and beta near 0
  static double log_rise(double m, double beta) {
    const double g = ltr::kKinkGap * m, u = g / beta;
    // The limit beta = 0, within m^2 / (2 u)
    if (!(u < 1e6 * m * m)) return std::log(m - 1.0) + (m - 2.0) * std::log(g);
    // The beta function keeps the accuracy of the ratio of gamma functions at large u
    return (m - 2.0) * std::log(beta) + std::lgamma(m - 2.0) - R::lbeta(u + 1.0, m - 2.0) +
      std::log1p(u * (R::digamma(u + m - 1.0) - R::digamma(u + 1.0)));
  }

  // sum_i weight_i K_m / Z_i; with zero inflation a zero count has the posterior weight of the count law
  double slope(const Predictors& q, const std::pair<int, int>& id) const {
    const arma::uword first = rows[id.first][0];
    const double b = q.beta, dm = id.second;
    const Law law(std::exp(q.mu[first]), std::exp(q.phi[first]), b, true, id.second - 1);
    // log{K_m m (m - 1) (1 - beta) / a}
    double rise = 0.0;
    if (id.second > 2) rise = (b > 1e-6) ? (dm - 2.0) * std::log(b) : log_rise(dm, b) - std::lgamma(dm - 1.0);
    const double lk = law.k.la + rise - std::log(dm * (dm - 1.0)) - std::log1p(-b) - law.log_z;
    double total = 0.0;
    for (arma::uword i : rows[id.first]) {
      double weight = D.weights[i];
      if (D.V != nullptr && D.y[i] == 0) {
        // P(count law | y = 0) = 1 / (1 + exp(logit(pi) - log p(0)))
        weight /= 1.0 + std::exp(q.pi[i] - law.logpmf(0.0));
      }
      total += weight;
    }
    // Any larger slope acts as the constraint g <= 0
    return total * std::exp(std::min(lk, 600.0));
  }

  static ltr::Surfaces collect(const std::vector<One>& use, double reach) {
    ltr::Surfaces S;
    const arma::uword k = use.size();
    S.reach = reach;
    S.g.set_size(k);
    S.c.set_size(k);
    S.err.set_size(k);
    if (k > 0) S.grad.set_size(use[0].grad.n_elem, k);
    for (arma::uword j = 0; j < k; ++j) {
      S.g[j] = use[j].g;
      S.c[j] = use[j].c;
      S.err[j] = use[j].err;
      S.grad.col(j) = use[j].grad;
      S.hess.push_back(use[j].hess);
      S.id.push_back(use[j].id);
    }
    return S;
  }
};

// Maximization on the wall phi (1 - beta) = 1 of the full domain. For the active rows the
// dispersion coefficients are eliminated through z'delta = log(1 + exp(eta_beta)), so the
// tangential score meets the same test as an interior solution. A row whose multiplier has the
// wrong sign is released, and a row that blocks the step is added. Code WALL is a KKT point.
ltr::Fit wall_phase(const LKDData& D, const ltr::Fit& start, const ltr::Options& opt) {
  using arma::uword;
  const uword p = start.par.n_elem, px = D.X.n_cols, pz = D.pz(), ib = px + pz;
  const bool beta = D.has_beta();
  auto plain = [&](const arma::vec& q, int o) { return eval_lkd(q, D, o, 0.0); };
  auto slack = [&](const arma::vec& q) {
    return arma::vec(D.Z * q.subvec(px, ib - 1) - (beta ? std::log1p(std::exp(q[ib])) : 0.0));
  };
  std::vector<uword> act;
  auto add_row = [&](uword row) {
    std::vector<uword> next = act;
    next.push_back(row);
    if (arma::rank(arma::mat(D.Z.rows(arma::uvec(next)))) < next.size()) return false;
    act = next;
    return true;
  };
  ltr::Fit out = start;
  out.code = ltr::STALL;
  arma::vec par = start.par;
  {
    const arma::vec c = slack(par);
    const arma::uvec ord = arma::sort_index(c);
    add_row(ord[0]);
    for (uword i = 1; i < ord.n_elem && act.size() < pz && c[ord[i]] < 1e-6; ++i) add_row(ord[i]);
  }
  int used = 0, dropped = 0;
  for (uword round = 0; round < 10 + 4 * pz; ++round) {
    // Pivot columns of Z for the active rows: delta[piv] = M^{-1} (softplus - Z_rest delta_rest)
    const uword m = act.size();
    const arma::mat Za = D.Z.rows(arma::uvec(act));
    arma::mat R = Za;
    std::vector<uword> piv;
    for (uword i = 0; i < m; ++i) {
      const uword j = arma::abs(R.row(i)).index_max();
      R.row(i) /= R(i, j);
      for (uword k = 0; k < m; ++k) if (k != i) R.row(k) -= R(k, j) * R.row(i);
      piv.push_back(j);
    }
    const arma::uvec pv(piv);
    const arma::mat Mi = arma::inv(arma::mat(Za.cols(pv)));
    const arma::vec lead = Mi * arma::ones<arma::vec>(m);  // d delta[piv] / d softplus
    std::vector<uword> freev;
    for (uword j = 0; j < p; ++j) {
      if (j < px || j >= ib || std::find(piv.begin(), piv.end(), j - px) == piv.end()) freev.push_back(j);
    }
    const arma::uvec fr(freev);
    auto expand = [&](const arma::vec& z) {
      arma::vec q(p, arma::fill::zeros);
      q.elem(fr) = z;
      const double sp = beta ? std::log1p(std::exp(q[ib])) : 0.0;
      q.elem(px + pv) = Mi * (sp - Za * q.subvec(px, ib - 1));
      // Close rows far from the origin give M a large inverse: this correction puts their slacks back at zero
      if (m > 1) q.elem(px + pv) += Mi * (sp - Za * q.subvec(px, ib - 1));
      return q;
    };
    auto jacobian = [&](const arma::vec& q) {
      arma::mat J(p, fr.n_elem, arma::fill::zeros);
      for (uword k = 0; k < fr.n_elem; ++k) {
        J(fr[k], k) = 1.0;
        if (fr[k] >= px && fr[k] < ib) {
          const arma::vec d = -Mi * Za.col(fr[k] - px);
          for (uword i = 0; i < m; ++i) J(px + piv[i], k) = d[i];
        } else if (beta && fr[k] == ib) {
          for (uword i = 0; i < m; ++i) J(px + piv[i], k) = lead[i] / (1.0 + std::exp(-q[ib]));
        }
      }
      return J;
    };
    auto reduced = [&](const arma::vec& z, int o) {
      const arma::vec q = expand(z);
      ltr::Eval e = plain(q, o);
      if (!e.valid || o < 1) return e;
      const arma::mat J = jacobian(q);
      if (o >= 2) {
        e.hess = J.t() * e.hess * J;
        if (beta) {
          // Curvature of the wall in eta_beta
          const double b = 1.0 / (1.0 + std::exp(-q[ib]));
          const uword k = arma::as_scalar(arma::find(fr == ib, 1));
          e.hess(k, k) += arma::dot(e.grad.elem(px + pv), lead) * b * (1.0 - b);
        }
      }
      e.grad = J.t() * e.grad;
      return e;
    };
    ltr::Options o = opt;
    o.maxit = std::max(1, opt.maxit - used);
    ltr::Fit q = ltr::tr_phase(reduced, arma::vec(par.elem(fr)), o, true, ltr::Bounds());
    used += q.iter;
    if (q.code == ltr::BADSTART) return out;
    par = expand(q.par);
    out.par = par;
    out.ev = plain(par, 2);
    out.iter = start.iter + used;
    out.decrement = q.decrement;
    if (used >= opt.maxit) { out.code = ltr::MAXIT; return out; }
    if (q.code == ltr::HITWALL) {
      const arma::vec c = slack(par);
      const arma::uvec ord = arma::sort_index(c);
      bool added = false;
      for (uword i = 0; i < ord.n_elem && !added && c[ord[i]] < 1e-2; ++i) added = add_row(ord[i]);
      if (!added) return out;
      continue;
    }
    if (q.code != ltr::OK && q.code != ltr::FLAT && q.code != ltr::LIMIT) return out;
    // Multipliers: score = -sum of lambda_i grad(c_i), lambda_i > 0 at a maximum
    const arma::vec lambda = -Mi.t() * out.ev.grad.elem(px + pv);
    const uword worst = lambda.index_min();
    // At a vertex more rows than needed can be tight and the multipliers are not unique: it is a
    // KKT point when some combination of nonnegative multipliers balances the score
    bool kkt = lambda[worst] >= 0.0;
    double total = arma::accu(lambda);
    if (!kkt && m == pz) {
      const double sp = beta ? std::log1p(std::exp(par[ib])) : 0.0;
      const arma::vec c = slack(par), near = D.wall_allowance(par.subvec(px, ib - 1), sp, 1e-9);
      const arma::mat Zt = D.Z.rows(arma::find(c < near));
      const arma::vec gd = out.ev.grad.subvec(px, ib - 1), x = ltr::nnls(Zt.t(), -gd);
      kkt = arma::norm(Zt.t() * x + gd) < 1e-8 * std::max(1.0, arma::norm(gd));
      total = arma::accu(x);
    }
    if (!kkt) {
      if (m == 1 || ++dropped > 3) return out;
      act.erase(act.begin() + worst);
      continue;
    }
    out.code = ltr::WALL;
    out.wall_mult = total;
    out.dir = (q.dir.n_cols > 0) ? arma::mat(jacobian(par) * q.dir) : arma::mat();
    // Hessian of the Lagrangian with a large curvature across the active walls
    arma::mat A(p, m, arma::fill::zeros);
    A.rows(px, ib - 1) = Za.t();
    out.hess_wall = out.ev.hess;
    if (beta) {
      const double b = 1.0 / (1.0 + std::exp(-par[ib]));
      A.row(ib).fill(-b);
      out.hess_wall(ib, ib) -= out.wall_mult * b * (1.0 - b);
    }
    out.hess_wall -= 1e6 * std::max(1.0, arma::abs(out.ev.hess.diag()).max()) * A * A.t();
    return out;
  }
  return out;
}

// Signal that a run of the truncated model ends, with the point it reached
struct EndRun {
  arma::vec par;
  ltr::Eval ev;
};

// 0, 5 and 6 describe a maximum in the interior. A solution with a linear predictor at the bound of its
// range is a limit: the parameters could still move beyond it, and at eta.beta = 30 the difference
// 1 - beta has few correct digits left to locate a support change. Within 1e-6 of a bound of 30 the
// scale of the parameter agrees with the one at the bound to a relative 1e-6.
void label_bounds(ltr::Fit& f, const ltr::Bounds& B) {
  if (f.code != ltr::OK && f.code != ltr::KINK && f.code != ltr::FLAT) return;
  const arma::vec at = B.C * f.par;
  const arma::uvec on = arma::find(at < B.lo + 1e-6 || at > B.hi - 1e-6);
  if (on.is_empty()) return;
  if (f.code == ltr::KINK) {
    // No normal theory at a kink: every parameter is without a standard error
    f.dir.eye(f.par.n_elem, f.par.n_elem);
  } else {
    const arma::mat U = B.C.rows(on).t();
    f.dir = (f.dir.n_cols > 0) ? arma::mat(arma::join_rows(U, f.dir)) : U;
    f.normals = U.n_cols;
  }
  f.code = ltr::LIMIT;
  f.held = true;
}

// Designs of the centered mean submodel; m has zeros for the columns that are not centered
Centering make_centering(const arma::mat& X, const arma::vec& m, const arma::vec& c, arma::mat& Xc) {
  const arma::uword p = X.n_cols;
  Xc = X.each_row() - m.t();
  const arma::vec sx = ltr::column_scale(X), sc = ltr::column_scale(Xc);
  Centering C;
  C.X = X.each_row() / sx.t();
  C.back = (arma::eye(p, p) - c * m.t()) % (sx * (1.0 / sc).t());
  C.unit = arma::find(c != 0.0);
  C.moved = arma::find(m != 0.0);
  return C;
}

// Maximization in the scaled coordinates par * scale; D holds the scaled designs. With the maximum
// `limit` of the limit law, a run that is below it at 1 - beta < 1e-6 ends there: the log-likelihood
// differs from the limit by terms of order sqrt(1 - beta), and a higher value is known.
ltr::Fit fit_lkd(const arma::vec& par, const LKDData& data, ltr::Options opt, double limit = -arma::datum::inf) {
  arma::vec start = par;
  LKDData D = data;
  lkdlarge::MomentCache cache(std::min<std::size_t>(61 + 2 * data.y.n_elem, 8191));
  if (D.model != 0) D.cache = &cache;
  // The support depends on the parameters only under truncation with b < 0
  if (D.regime != 1 && !D.fixed_b() && opt.maxit > 0) {
    const auto K = std::make_shared<SupportKinks>(D, opt.dec_tol);
    opt.kinks.near = [K](const arma::vec& q, const arma::mat* N, const arma::vec& d, double r) { return K->near(q, N, d, r); };
    opt.kinks.at = [K](const arma::vec& q, const std::vector<std::pair<int, int>>& id) { return K->at(q, id); };
    opt.kinks.branch = [K](const arma::vec& q, const std::vector<std::pair<int, int>>& id, int o) {
      return K->branch(q, id, o);
    };
  }
  if (D.has_walls() && opt.maxit > 0) {
    // A start on the wall is moved inside through the dispersion predictor
    const arma::uword px = D.X.n_cols, pz = D.pz();
    const double sp = D.has_beta() ? std::log1p(std::exp(par[px + pz])) : 0.0;
    const double c = arma::min(D.Z * par.subvec(px, px + pz - 1)) - sp;
    const double z0 = D.Z.col(0).min();
    if (c < 1e-3 && z0 > 0.0) start[px] += (1e-3 - c) / z0;
  }
  const ltr::Bounds B = lkd_bounds(D);
  const arma::uword ib = D.X.n_cols + D.pz();
  ltr::Fit f;
  try {
    f = ltr::maximize([&](const arma::vec& p, int o, double m) {
      const ltr::Eval e = eval_lkd(p, D, o, m);
      if (o == 2 && e.valid && limit > -1e299 && p[ib] > 14.0 && e.ll < limit) throw EndRun{p, e};
      return e;
    }, start, opt, static_cast<int>(D.y.n_elem), B);
  } catch (const EndRun& s) {
    f.par = s.par;
    f.ev = s.ev;
    f.code = ltr::STALL;
  }
  // The barrier path ends next to the wall; the solution is then found on the wall itself
  if (f.code == ltr::WALL || (f.code == ltr::STALL && D.has_walls())) {
    const ltr::Fit w = wall_phase(D, f, opt);
    if (w.code == ltr::WALL && w.ev.ll >= f.ev.ll - 1e-6) f = w;
    else if (f.code == ltr::WALL) {
      if (w.ev.valid && w.ev.ll > f.ev.ll) f = w;
      f.code = ltr::STALL;
    }
  }
  ltr::check_supremum(f);
  if (opt.maxit > 0) label_bounds(f, B);
  return f;
}

// Return to the original coordinates and evaluate there with the original designs D. With C, f is in
// centered coordinates, where the flags and the free directions do not depend on the origins.
List lkd_result(ltr::Fit& f, const arma::vec& scale, const LKDData& D, const Centering* C = nullptr) {
  arma::uvec affected, dropped;
  ltr::split_affected(f, affected, dropped);
  if (f.code == ltr::FLAT && f.dir.n_cols > 0) affected = arma::max(dropped, ltr::unidentified(f));
  if (f.code == ltr::WALL) {
    // The wall phi (1 - beta) = 1 restricts the dispersion and shape parameters
    affected.subvec(D.X.n_cols, D.count_par() - 1).ones();
  }
  arma::mat free;
  if (C != nullptr) {
    free = ltr::free_directions(f);
    if (free.n_cols > 0) {
      free.head_rows(D.X.n_cols) = C->back * free.head_rows(D.X.n_cols);
      free.each_col() /= scale;
    }
    // g = (I - c m') b: the coefficients of the constant take the undefined slopes with them
    if (arma::any(affected.elem(C->moved))) affected.elem(C->unit).ones();
    f.par.head(D.X.n_cols) = C->back * f.par.head(D.X.n_cols);
  }
  const arma::vec par = f.par / scale;
  const ltr::Eval e = eval_lkd(par, D, 2, 0.0);
  const bool ok = f.code != ltr::BADSTART && e.valid;
  arma::mat hw = f.hess_wall;
  if (hw.n_elem > 0) hw %= scale * scale.t();
  return List::create(
    _["valid"] = ok, _["par"] = par, _["ll"] = e.ll, _["grad"] = e.grad, _["hess"] = e.hess,
    _["cond.hess"] = ok ? arma::cond(-e.hess) : NA_REAL,
    _["iterations"] = f.iter, _["convergence"] = f.code, _["decrement"] = f.decrement,
    _["wall.multiplier"] = f.wall_mult, _["hess.wall"] = hw, _["at.bound"] = f.held, _["free"] = free,
    _["affected"] = arma::conv_to<std::vector<int>>::from(affected),
    _["dropped"] = arma::conv_to<std::vector<int>>::from(dropped));
}

// A run that was left because it ends at or below a maximum that is known already
List lkd_below(const ltr::Fit& f, const arma::vec& scale) {
  return List::create(_["valid"] = false, _["par"] = arma::vec(f.par / scale), _["ll"] = f.ev.ll,
                      _["iterations"] = f.iter, _["convergence"] = static_cast<int>(ltr::STALL));
}

// Evaluation of the point `par` itself, without iterations. Next to an edge of the support the rounding of rescaled
// parameters can move a point to the other side, so the designs D of the reported coefficients alone admit it.
List lkd_point(const arma::vec& par, const LKDData& data) {
  LKDData D = data;
  lkdlarge::MomentCache cache(std::min<std::size_t>(61 + 2 * data.y.n_elem, 8191));
  D.cache = &cache;
  ltr::Fit f;
  f.par = par;
  f.ev = eval_lkd(par, D, 2, 0.0);
  f.code = f.ev.valid ? ltr::MAXIT : ltr::BADSTART;
  ltr::check_supremum(f);
  return lkd_result(f, arma::vec(par.n_elem, arma::fill::ones), D);
}

// Log-likelihood at `par` alone: the derivatives of laws with a large support cost much more
List lkd_value(const arma::vec& par, const LKDData& D) {
  const ltr::Eval e = eval_lkd(par, D, 0, 0.0);
  return List::create(_["valid"] = e.valid, _["par"] = par, _["ll"] = e.ll, _["iterations"] = 0,
                      _["convergence"] = static_cast<int>(e.valid ? ltr::MAXIT : ltr::BADSTART));
}

arma::vec par_scale(const LKDData& D) {
  arma::vec s = ltr::column_scale(D.X);
  if (D.has_phi()) s = arma::join_cols(s, ltr::column_scale(D.Z));
  if (D.has_beta()) s = arma::join_cols(s, arma::vec(1, arma::fill::ones));
  if (D.V != nullptr) s = arma::join_cols(s, ltr::column_scale(*D.V));
  return s;
}

// Newton-Raphson for the weighted logistic regression of the M-step
arma::vec fit_weighted_logit_cpp(const arma::vec& z_post,
                                 const arma::mat& V,
                                 const arma::vec& alpha_init,
                                 int maxit = 30) {
  arma::vec alpha = alpha_init;
  for (int it = 0; it < maxit; ++it) {
    arma::vec pi = 1.0 / (1.0 + arma::exp(-V * alpha));
    arma::vec g = V.t() * (z_post - pi);
    if (arma::max(arma::abs(g)) < 1e-10) break;
    arma::vec w = arma::clamp(pi % (1.0 - pi), 1e-10, 0.25);
    arma::mat H = V.t() * (V.each_col() % w);
    H.diag() += 1e-9;
    arma::vec step = arma::solve(H, g, arma::solve_opts::likely_sympd);
    alpha += step;
    if (arma::max(arma::abs(step)) < 1e-9) break;
  }
  return alpha;
}

// n x p matrix of the observation scores in the coefficients
arma::mat score_matrix(const arma::vec& par, const LKDData& D) {
  arma::mat obs;
  if (!eval_lkd(par, D, 1, 0.0, &obs).valid) stop("The model cannot be evaluated at the supplied parameters.");
  arma::mat S = D.X.each_col() % obs.col(0);
  if (D.has_phi()) S = arma::join_rows(S, D.Z.each_col() % obs.col(1));
  if (D.has_beta()) S = arma::join_rows(S, obs.col(2));
  if (D.V != nullptr) S = arma::join_rows(S, D.V->each_col() % obs.col(3));
  return S;
}

// Law of one count without zero inflation, with its mean and variance
struct CountLaw {
  bool valid = false;
  double mean = NA_REAL, var = NA_REAL;
  Law law;
};

CountLaw count_law(double mu, double phi, double beta, bool truncate, int t_cap) {
  CountLaw L;
  if (!logpmf_args_valid(mu, phi, beta)) return L;
  L.law = Law(mu, phi, beta, truncate, t_cap);
  double m, v;
  L.law.moments(m, v);
  if (std::isnan(m) || std::isnan(v)) return L;
  L.valid = true;
  L.mean = m;
  L.var = v;
  return L;
}

// Terms of one ranked probability score, about 20 seconds; a longer sum gives NA
const double kMaxScoreTerms = 1e9;

} // anonymous namespace

// Fit of the LKD, GPD, NB1 and Poisson models
// [[Rcpp::export]]
List lkd_fit_cpp(const arma::vec& par_init,
                 const arma::ivec& y,
                 const arma::mat& X,
                 const arma::mat& Z_phi,
                 const arma::vec& offset,
                 int model_code,
                 int regime_code,
                 int t_cap,
                 int maxit,
                 double reltol,
                 double gradtol,
                 bool trace,
                 double limit = -1e300,
                 double known = -1e300,
                 double known_limit = -1e300,
                 double nb1_low = -300.0) {
  const lagrangedist::detail::InterruptScope scope;
  const arma::vec w(y.n_elem, arma::fill::ones);
  LKDData D{y, X, Z_phi, nullptr, offset, w, model_code, regime_code, t_cap};
  D.nb1_low = nb1_low;
  if (maxit < 0) return lkd_value(par_init, D);
  if (maxit == 0) return lkd_point(par_init, D);
  const arma::vec scale = par_scale(D);
  const arma::mat Xs = X.each_row() / ltr::column_scale(X).t();
  const arma::mat Zs = Z_phi.each_row() / ltr::column_scale(Z_phi).t();
  LKDData S{y, Xs, Zs, nullptr, offset, w, model_code, regime_code, t_cap};
  S.nb1_low = nb1_low;
  ltr::Options opt = lkd_options(S, maxit, reltol, gradtol, trace);
  opt.known = opt.top = known;
  opt.top_limit = known_limit;
  ltr::Fit f = fit_lkd(par_init % scale, S, opt,
                       (model_code == 3 && Z_phi.n_cols > 0) ? limit : R_NegInf);
  if (f.code == ltr::BELOW) return lkd_below(f, scale);
  return lkd_result(f, scale, D);
}

// Maximum of the limit law of the LKD as beta -> 1 in (g, d): log(u) = X g + offset, k = Z d
// [[Rcpp::export]]
List lkd_limit_cpp(const arma::vec& par, const arma::ivec& y, const arma::mat& X, const arma::mat& Z,
                   const arma::vec& offset, int maxit, double reltol, double gradtol) {
  const lagrangedist::detail::InterruptScope scope;
  const arma::vec sx = ltr::column_scale(X), sz = ltr::column_scale(Z), scale = arma::join_cols(sx, sz);
  ltr::Options opt;
  opt.maxit = maxit;
  opt.dec_tol = 10.0 * reltol;
  opt.flat_tol = 100.0 * gradtol;
  const ltr::Fit f = ltr::fit_limit(par % scale, y, X.each_row() / sx.t(), Z.each_row() / sz.t(), offset, opt);
  const arma::vec p = f.par / scale;
  const ltr::Eval e = ltr::LimitLaw(y, X, Z, offset, opt.dec_tol).eval(p, 2);
  return List::create(_["valid"] = f.code != ltr::BADSTART && e.valid, _["par"] = p, _["ll"] = e.ll,
                      _["grad"] = e.grad, _["hess"] = e.hess, _["convergence"] = f.code, _["iterations"] = f.iter);
}

// Fit of the zero-inflated models: EM iterations, then Newton on the observed-data likelihood.
// With `center` the search uses the covariates X - 1 center'; `unit` are the coefficients of the constant,
// X unit = 1, zero where `center` is not. The parameters enter in the centered design; the solution is
// returned in the design X, and as `searched` in the centered one, where a new search can start from it.
// [[Rcpp::export]]
List zilkd_fit_cpp(const arma::vec& count_par_init,
                   const arma::vec& alpha_init,
                   const arma::ivec& y,
                   const arma::mat& X,
                   const arma::mat& Z_phi,
                   const arma::mat& V_zi,
                   const arma::vec& offset,
                   int model_code,
                   int regime_code,
                   int t_cap,
                   int maxit,
                   double reltol,
                   double gradtol,
                   int em_iter,
                   bool trace,
                   Rcpp::Nullable<Rcpp::NumericVector> center = R_NilValue,
                   Rcpp::Nullable<Rcpp::NumericVector> unit = R_NilValue,
                   double known = -1e300,
                   double known_limit = -1e300,
                   double nb1_low = -300.0) {
  const lagrangedist::detail::InterruptScope scope;
  const arma::uword nc = count_par_init.n_elem, pv = V_zi.n_cols;
  const arma::vec w(y.n_elem, arma::fill::ones);
  LKDData D{y, X, Z_phi, &V_zi, offset, w, model_code, regime_code, t_cap};
  D.nb1_low = nb1_low;
  const arma::vec scale = par_scale(D);
  arma::mat Xs = X.each_row() / ltr::column_scale(X).t();
  const arma::mat Zs = Z_phi.each_row() / ltr::column_scale(Z_phi).t();
  const arma::mat Vs = V_zi.each_row() / ltr::column_scale(V_zi).t();
  arma::vec par = arma::join_cols(count_par_init, alpha_init) % scale;
  Centering centering;
  const Centering* centered = nullptr;
  if (center.isNotNull() && unit.isNotNull()) {
    arma::mat Xc;
    centering = make_centering(X, as<arma::vec>(center.get()), as<arma::vec>(unit.get()), Xc);
    centered = &centering;
    Xs = Xc.each_row() / ltr::column_scale(Xc).t();
    par.head(X.n_cols) = count_par_init.head(X.n_cols) % ltr::column_scale(Xc);
  }
  LKDData S{y, Xs, Zs, &Vs, offset, w, model_code, regime_code, t_cap, nullptr, centered};
  S.nb1_low = nb1_low;

  if (maxit <= 0 && em_iter == 0) {
    // The point is evaluated in the design X, and `searched` returns it as given
    const arma::vec given = arma::join_cols(count_par_init, alpha_init);
    arma::vec at = given;
    if (centered != nullptr) at.head(X.n_cols) = (centering.back * par.head(X.n_cols)) / scale.head(X.n_cols);
    if (maxit < 0) return lkd_value(at, D);
    List out = lkd_point(at, D);
    if (centered != nullptr) out["searched"] = given;
    out["count.par"] = arma::vec(at.head(nc));
    out["alpha"] = arma::vec(at.tail(pv));
    return out;
  }

  arma::mat obs;
  ltr::Eval cur = eval_lkd(par, S, 1, 0.0, &obs);
  int em = 0;
  for (; em < em_iter && cur.valid; ++em) {
    // E-step: posterior inflation probability z = pi + dl / d eta_pi (zero for positive counts)
    const arma::vec alpha = par.tail(pv);
    arma::vec z = obs.col(3) + 1.0 / (1.0 + arma::exp(-Vs * alpha));
    z.elem(arma::find(y > 0)).zeros();
    // M-step: weighted count model and logistic regression
    const arma::vec wc = arma::clamp(1.0 - z, 0.0, 1.0);
    LKDData C{y, Xs, Zs, nullptr, offset, wc, model_code, regime_code, t_cap, nullptr, centered};
    C.nb1_low = nb1_low;
    const ltr::Fit m = fit_lkd(par.head(nc), C, lkd_options(C, 25, 1e-8, 1e-6, false));
    if (m.code == ltr::BADSTART) break;
    const arma::vec cand = arma::join_cols(m.par, fit_weighted_logit_cpp(z, Vs, alpha, 25));
    arma::mat obs_new;
    const ltr::Eval next = eval_lkd(cand, S, 1, 0.0, &obs_new);
    if (trace) Rprintf("EM iter %3d: marginal ll = %.8f\n", em, next.ll);
    if (!next.valid || !(next.ll > cur.ll)) break;
    par = cand;
    cur = next;
    obs = obs_new;
  }

  ltr::Options opt = lkd_options(S, maxit, reltol, gradtol, trace);
  opt.top = known;
  opt.top_limit = known_limit;
  ltr::Fit f = fit_lkd(par, S, opt);
  if (f.code == ltr::BELOW) return lkd_below(f, scale);
  f.iter += em;
  arma::vec searched;
  if (centered != nullptr) {
    searched = f.par;
    searched.head(X.n_cols) /= ltr::column_scale(X.each_row() - as<arma::rowvec>(center.get()));
    searched.tail(par.n_elem - X.n_cols) /= scale.tail(par.n_elem - X.n_cols);
  }
  List out = lkd_result(f, scale, D, centered);
  if (centered != nullptr) out["searched"] = searched;
  const arma::vec full = as<arma::vec>(out["par"]);
  out["count.par"] = arma::vec(full.head(nc));
  out["alpha"] = arma::vec(full.tail(pv));
  return out;
}

// Case-weight local influence (Cook, 1986) for the count models
// [[Rcpp::export]]
List lkd_local_influence_cpp(const arma::vec& par,
                             const arma::ivec& y,
                             const arma::mat& X,
                             const arma::mat& Z_phi,
                             const arma::vec& offset,
                             const arma::mat& hess,
                             int model_code,
                             int regime_code,
                             int t_cap) {
  const lagrangedist::detail::InterruptScope scope;
  const arma::uword n = y.n_elem;
  const arma::uword npar = par.n_elem;

  // Case-weight perturbation: column i of Delta is the score of observation i
  const arma::vec w(n, arma::fill::ones);
  LKDData D{y, X, Z_phi, nullptr, offset, w, model_code, regime_code, t_cap};
  D.nb1_low = -arma::datum::inf;
  const arma::mat Delta = score_matrix(par, D).t();

  arma::mat A = -0.5 * (hess + hess.t());
  arma::vec eigval_A;
  arma::mat eigvec_A;
  arma::eig_sym(eigval_A, eigvec_A, A);
  arma::vec inv_sqrt_A = 1.0 / arma::sqrt(arma::clamp(eigval_A, 1e-12, 1e30));
  arma::mat A_inv_half = eigvec_A * arma::diagmat(inv_sqrt_A) * eigvec_A.t();
  arma::mat A_inv = eigvec_A * arma::diagmat(inv_sqrt_A % inv_sqrt_A) * eigvec_A.t();

  arma::mat W = A_inv_half * Delta;
  arma::mat B = 2.0 * (W * W.t());
  arma::vec eigval_B;
  arma::mat eigvec_B;
  arma::eig_sym(eigval_B, eigvec_B, B);

  const double C_max = eigval_B[npar - 1];
  arma::vec l_max = W.t() * eigvec_B.col(npar - 1);
  if (arma::norm(l_max, 2) > 0.0) l_max /= arma::norm(l_max, 2);

  arma::vec C_i(n);
  for (arma::uword i = 0; i < n; ++i) {
    arma::vec di = Delta.col(i);
    C_i[i] = 2.0 * arma::dot(di, A_inv * di);
  }
  const double tr_F = arma::accu(C_i);
  arma::vec B_i = (tr_F > 0.0) ? (C_i / tr_F) : arma::vec(n, arma::fill::zeros);

  return List::create(
    _["C.max"] = C_max,
    _["l.max"] = l_max,
    _["C.i"] = C_i,
    _["B.i"] = B_i,
    _["threshold"] = 2.0 / static_cast<double>(n)
  );
}

// Observation scores of the count models; V_zi without columns means no zero inflation
// [[Rcpp::export]]
arma::mat lkd_scores_cpp(const arma::vec& par,
                         const arma::ivec& y,
                         const arma::mat& X,
                         const arma::mat& Z_phi,
                         const arma::mat& V_zi,
                         const arma::vec& offset,
                         int model_code,
                         int regime_code,
                         int t_cap) {
  const lagrangedist::detail::InterruptScope scope;
  const arma::vec w(y.n_elem, arma::fill::ones);
  LKDData D{y, X, Z_phi, V_zi.n_cols > 0 ? &V_zi : nullptr, offset, w, model_code, regime_code, t_cap};
  // Any finite predictor of a reported solution is admissible
  D.nb1_low = -arma::datum::inf;
  return score_matrix(par, D);
}

// TRUE for phi < phi_min(beta), by the exact sign of b
// [[Rcpp::export]]
LogicalVector lkd_truncated_cpp(const NumericVector& phi, const NumericVector& beta) {
  const R_xlen_t n = phi.size();
  LogicalVector out(n);
  for (R_xlen_t i = 0; i < n; ++i) {
    out[i] = logpmf_args_valid(1.0, phi[i], beta[i]) ? static_cast<int>(is_truncated_orth(phi[i], beta[i])) : NA_LOGICAL;
  }
  return out;
}

// Mean, variance and end of the support (NA when it is not finite) of the count distribution of each
// observation, without zero inflation. A law whose sums cannot be evaluated has NA moments.
// [[Rcpp::export]]
List lkd_law_cpp(const arma::vec& mu,
                 const arma::vec& phi,
                 const arma::vec& beta,
                 const LogicalVector& truncate,
                 int t_cap) {
  const int n = mu.n_elem;
  NumericVector mean(n), var(n), last(n, NA_REAL);
  const lagrangedist::detail::InterruptScope scope;
  for (int i = 0; i < n; ++i) {
    if ((i & 63) == 0) checkUserInterrupt();
    const CountLaw L = count_law(mu[i], phi[i], beta[i], truncate[i] == TRUE, t_cap);
    lkdlarge::check_interrupt();
    mean[i] = L.mean;
    var[i] = L.var;
    if (truncate[i] == TRUE && std::isfinite(L.law.xm) && !std::isnan(L.mean)) last[i] = L.law.xm;
  }
  return List::create(_["mean"] = mean, _["var"] = var, _["last"] = last);
}

// Logarithmic, ranked probability and Dawid-Sebastiani scores of the (zero-inflated) count models.
// eta_pi is the logit of the inflation probability, -Inf when there is none.
// [[Rcpp::export]]
List lkd_scoring_rules_cpp(const arma::ivec& y,
                           const arma::vec& mu,
                           const arma::vec& phi,
                           const arma::vec& beta,
                           const arma::vec& eta_pi,
                           const LogicalVector& truncate,
                           int t_cap) {
  const arma::uword n = y.n_elem;
  arma::vec log_score(n), rps(n), dss(n);
  const lagrangedist::detail::InterruptScope scope;

  for (arma::uword i = 0; i < n; ++i) {
    checkUserInterrupt();
    const int yi = y[i];
    const CountLaw L = count_law(mu[i], phi[i], beta[i], truncate[i] == TRUE, t_cap);
    lkdlarge::check_interrupt();
    if (!L.valid) {
      log_score[i] = rps[i] = dss[i] = NA_REAL;
      continue;
    }
    // log pi and log(1 - pi) without cancellation
    const double e = eta_pi[i], soft = std::log1p(std::exp(-std::abs(e)));
    const double lpi = std::min(e, 0.0) - soft, l1p = -std::max(e, 0.0) - soft;
    auto logpmf = [&](int k) {
      const double lp = l1p + L.law.logpmf(k);
      return (k == 0) ? log_sum_exp2(lpi, lp) : lp;
    };
    log_score[i] = -logpmf(yi);

    const double omp = std::exp(l1p), pi = std::exp(lpi), dy = static_cast<double>(yi);
    const double pred_mean = omp * L.mean;
    const double pred_var = std::max(1e-12, omp * (L.var + pi * L.mean * L.mean));
    dss[i] = std::log(pred_var) + (dy - pred_mean) * (dy - pred_mean) / pred_var;

    // RPS = sum_{k=0}^{K} (F(k) - I(y <= k))^2
    const double K_lim = std::max(dy + 15.0, std::ceil(pred_mean + 8.0 * std::sqrt(pred_var)));
    double rps_i = (K_lim < kMaxScoreTerms) ? 0.0 : NA_REAL, cdf = 0.0;
    for (int k = 0; !std::isnan(rps_i) && k <= K_lim; ++k) {
      if ((k & 65535) == 65535) checkUserInterrupt();
      cdf = std::min(1.0, cdf + std::exp(logpmf(k)));
      const double d = cdf - ((yi <= k) ? 1.0 : 0.0);
      rps_i += d * d;
      if (k >= yi && (1.0 - cdf) < 1e-8) break;
    }
    rps[i] = rps_i;
  }

  return List::create(
    _["log.score"] = log_score,
    _["rps"] = rps,
    _["dss"] = dss,
    _["mean.log.score"] = arma::mean(log_score),
    _["mean.rps"] = arma::mean(rps),
    _["mean.dss"] = arma::mean(dss)
  );
}

// Maximum of the count models with the combination a'par of the parameters fixed at `value`; V_zi without columns means
// no zero inflation. Without iterations it evaluates the start, moved to that plane.
// [[Rcpp::export]]
List lkd_profile_cpp(const arma::vec& par, const arma::vec& a, double value, const arma::ivec& y, const arma::mat& X,
                     const arma::mat& Z_phi, const arma::mat& V_zi, const arma::vec& offset, int model_code,
                     int regime_code, int t_cap, int maxit, double reltol, double gradtol, double nb1_low = -300.0) {
  const lagrangedist::detail::InterruptScope scope;
  const arma::vec w(y.n_elem, arma::fill::ones);
  const arma::mat* V = V_zi.n_cols > 0 ? &V_zi : nullptr;
  const LKDData D{y, X, Z_phi, V, offset, w, model_code, regime_code, t_cap};
  const arma::vec scale = par_scale(D);
  const arma::mat Xs = X.each_row() / ltr::column_scale(X).t(), Zs = Z_phi.each_row() / ltr::column_scale(Z_phi).t();
  const arma::mat Vs = V_zi.each_row() / ltr::column_scale(V_zi).t();
  LKDData S{y, Xs, Zs, V != nullptr ? &Vs : nullptr, offset, w, model_code, regime_code, t_cap};
  S.nb1_low = nb1_low;
  ltr::Options opt = lkd_options(S, maxit, reltol, gradtol, false);
  if (S.regime != 1 && !S.fixed_b() && maxit > 0) {
    const auto K = std::make_shared<SupportKinks>(S, opt.dec_tol);
    using Ids = std::vector<std::pair<int, int>>;
    opt.kinks.near = [K](const arma::vec& q, const arma::mat* N, const arma::vec& d, double r) { return K->near(q, N, d, r); };
    opt.kinks.at = [K](const arma::vec& q, const Ids& id) { return K->at(q, id); };
    opt.kinks.branch = [K](const arma::vec& q, const Ids& id, int o) { return K->branch(q, id, o); };
  }
  const ltr::Bounds B = lkd_bounds(S);
  const lprof::PlaneFit f = lprof::maximize_on_plane(
    [&](const arma::vec& p, int o, double m) { return eval_lkd(p, S, o, m); },
    par % scale, a / scale, value, opt, static_cast<int>(y.n_elem), B, B.C.n_rows);
  return lprof::plane_result(f, scale);
}
