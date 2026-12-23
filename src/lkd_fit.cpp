// [[Rcpp::depends(RcppArmadillo, lagrangedist)]]
// Vector operations here are short; threads would only add overhead
#define ARMA_DONT_USE_OPENMP
#include <RcppArmadillo.h>
#include <lagrangedist.h>
#include "lkd_large.h"
#include "newton_tr.h"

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

  bool has_phi() const { return model >= 1; }
  bool has_beta() const { return model == 3; }
  // Only these models can reach phi (1 - beta) = 1 in the non-truncated domain
  bool has_walls() const { return regime == 1 && (model == 1 || model == 3); }
  arma::uword pz() const { return has_phi() ? Z.n_cols : 0; }
  double phi_low() const { return model == 2 ? -kFarEta : -kMaxEta; }
  arma::uword count_par() const { return X.n_cols + pz() + (has_beta() ? 1 : 0); }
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
  auto inside = [](const arma::vec& eta, double lo, double hi) {
    return eta.min() >= lo - kBoundTol && eta.max() <= hi + kBoundTol;
  };
  E.range = !(inside(eta_mu, -kFarEta, kMaxEta) && inside(eta_phi, D.phi_low(), kMaxEta)) ||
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

  // Column order of the packed Hessian: 11 12 13 14 22 23 24 33 34 44
  arma::mat G, H;
  if (order >= 1) G.zeros(n, 4);
  if (order >= 2) H.zeros(n, 10);
  double ll = 0.0, round2 = 0.0;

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
      if (mu_b > 0.0 ? !(c > 0.0) : !(c >= -1e-12)) return E;
    }
    // Poisson and NB1 have b = 0, so only a user cap truncates them
    const bool fixed_b = D.model == 0 || D.model == 2;
    const bool trunc = fixed_b ? (D.regime != 1 && D.t_cap > 0) : D.regime == 2 ||
      (D.regime == 0 && (phi < phi_min_full(be) - 1e-12 || D.t_cap > 0));
    const bool large = yi > 1000 || lkdlarge::is_large(mui, phi, be);
    if (large || (i & 63) == 0) checkUserInterrupt();

    double l, r[3], q[6];
    if (trunc) {
      const TruncEval t = large ? lkdlarge::eval_trunc(yi, mui, phi, be, order, D.t_cap)
                                : eval_trunc_orth(yi, mui, phi, be, order, D.t_cap);
      if (!t.valid) return E;
      E.support += t.t_used;
      l = t.ll_trunc;
      r[0] = t.g_mu; r[1] = t.g_phi; r[2] = t.g_beta;
      q[0] = t.h_mumu; q[1] = t.h_muphi; q[2] = t.h_mubeta;
      q[3] = t.h_phiphi; q[4] = t.h_phibeta; q[5] = t.h_betabeta;
    } else {
      const ObsDerivs t = (yi > 1000) ? lkdlarge::derivs(yi, mui, phi, be, order)
                                      : derivs_orth(yi, mui, phi, be, order);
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
        g[3] = z - pi;
      }
    }
    ll += wi * l;
    if (order >= 1) for (int k = 0; k < 4; ++k) G(i, k) = wi * g[k];
    if (order >= 2) for (int k = 0; k < 10; ++k) H(i, k) = wi * h[k];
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
  // The support size depends on the parameters only under truncation with b < 0
  opt.kinks = D.regime != 1 && (D.model == 1 || D.model == 3);
  opt.trace = trace;
  return opt;
}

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
      const arma::mat Zt = D.Z.rows(arma::find(slack(par) < 1e-9));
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

// Maximization in the scaled coordinates par * scale; D holds the scaled designs
ltr::Fit fit_lkd(const arma::vec& par, const LKDData& D, const ltr::Options& opt) {
  arma::vec start = par;
  if (D.has_walls() && opt.maxit > 0) {
    // A start on the wall is moved inside through the dispersion predictor
    const arma::uword px = D.X.n_cols, pz = D.pz();
    const double sp = D.has_beta() ? std::log1p(std::exp(par[px + pz])) : 0.0;
    const double c = arma::min(D.Z * par.subvec(px, px + pz - 1)) - sp;
    const double z0 = D.Z.col(0).min();
    if (c < 1e-3 && z0 > 0.0) start[px] += (1e-3 - c) / z0;
  }
  ltr::Fit f = ltr::maximize([&](const arma::vec& p, int o, double m) { return eval_lkd(p, D, o, m); },
                             start, opt, static_cast<int>(D.y.n_elem), lkd_bounds(D));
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
  return f;
}

// Return to the original coordinates and evaluate there with the original designs D
List lkd_result(ltr::Fit& f, const arma::vec& scale, const LKDData& D) {
  arma::uvec affected, dropped;
  ltr::split_affected(f, affected, dropped);
  if (f.code == ltr::WALL) {
    // The wall phi (1 - beta) = 1 restricts the dispersion and shape parameters
    affected.subvec(D.X.n_cols, D.count_par() - 1).ones();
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
    _["wall.multiplier"] = f.wall_mult, _["hess.wall"] = hw, _["at.bound"] = f.held,
    _["affected"] = arma::conv_to<std::vector<int>>::from(affected),
    _["dropped"] = arma::conv_to<std::vector<int>>::from(dropped));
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

// Distribution of one count without zero inflation: moments, normalizer and end of the support
// (-1 when it is not truncated). The branches are those of the likelihood in eval_lkd().
struct CountLaw {
  bool valid = false;
  int last = -1;
  double mean = NA_REAL, var = NA_REAL, log_k = 0.0;
};

CountLaw count_law(double mu, double phi, double beta, bool truncate, int t_cap, bool large) {
  CountLaw L;
  if (!(mu > 0.0 && phi > 0.0 && beta < 1.0) || !std::isfinite(mu) || !std::isfinite(phi)) return L;
  L.valid = true;
  L.mean = mu;
  L.var = phi * mu;
  if (!truncate) return L;
  const TruncEval t = (large || lkdlarge::is_large(mu, phi, beta))
    ? lkdlarge::eval_trunc(0, mu, phi, beta, 0, t_cap) : eval_trunc_orth(0, mu, phi, beta, 0, t_cap);
  L.valid = t.valid;
  L.last = t.t_used;
  L.mean = t.valid ? t.mu_t : NA_REAL;
  L.var = t.valid ? t.var_t : NA_REAL;
  L.log_k = t.log_Kt;
  return L;
}

double count_logpmf(int y, double mu, double phi, double beta, const CountLaw& L) {
  if (L.last >= 0 && y > L.last) return R_NegInf;
  const double lp = (y > 1000) ? lkdlarge::derivs(y, mu, phi, beta, 0).ll : logpmf_orth(y, mu, phi, beta);
  return lp - L.log_k;
}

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
                 bool trace) {
  const arma::vec w(y.n_elem, arma::fill::ones);
  const LKDData D{y, X, Z_phi, nullptr, offset, w, model_code, regime_code, t_cap};
  const arma::vec scale = par_scale(D);
  const arma::mat Xs = X.each_row() / ltr::column_scale(X).t();
  const arma::mat Zs = Z_phi.each_row() / ltr::column_scale(Z_phi).t();
  const LKDData S{y, Xs, Zs, nullptr, offset, w, model_code, regime_code, t_cap};
  ltr::Fit f = fit_lkd(par_init % scale, S, lkd_options(S, maxit, reltol, gradtol, trace));
  return lkd_result(f, scale, D);
}

// Fit of the zero-inflated models: EM iterations, then Newton on the observed-data likelihood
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
                   bool trace) {
  const arma::uword nc = count_par_init.n_elem, pv = V_zi.n_cols;
  const arma::vec w(y.n_elem, arma::fill::ones);
  const LKDData D{y, X, Z_phi, &V_zi, offset, w, model_code, regime_code, t_cap};
  const arma::vec scale = par_scale(D);
  const arma::mat Xs = X.each_row() / ltr::column_scale(X).t();
  const arma::mat Zs = Z_phi.each_row() / ltr::column_scale(Z_phi).t();
  const arma::mat Vs = V_zi.each_row() / ltr::column_scale(V_zi).t();
  const LKDData S{y, Xs, Zs, &Vs, offset, w, model_code, regime_code, t_cap};
  arma::vec par = arma::join_cols(count_par_init, alpha_init) % scale;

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
    const LKDData C{y, Xs, Zs, nullptr, offset, wc, model_code, regime_code, t_cap};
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

  ltr::Fit f = fit_lkd(par, S, lkd_options(S, maxit, reltol, gradtol, trace));
  f.iter += em;
  List out = lkd_result(f, scale, D);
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
  const arma::uword n = y.n_elem;
  const arma::uword npar = par.n_elem;

  // Case-weight perturbation: column i of Delta is the score of observation i
  const arma::vec w(n, arma::fill::ones);
  const LKDData D{y, X, Z_phi, nullptr, offset, w, model_code, regime_code, t_cap};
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
  const arma::vec w(y.n_elem, arma::fill::ones);
  const LKDData D{y, X, Z_phi, V_zi.n_cols > 0 ? &V_zi : nullptr, offset, w, model_code, regime_code, t_cap};
  return score_matrix(par, D);
}

// Mean, variance and end of the support (NA when it is not truncated) of the count distribution
// of each observation, without zero inflation
// [[Rcpp::export]]
List lkd_law_cpp(const arma::vec& mu,
                 const arma::vec& phi,
                 const arma::vec& beta,
                 const LogicalVector& truncate,
                 int t_cap) {
  const int n = mu.n_elem;
  NumericVector mean(n), var(n);
  IntegerVector last(n, NA_INTEGER);
  for (int i = 0; i < n; ++i) {
    if ((i & 63) == 0) checkUserInterrupt();
    const CountLaw L = count_law(mu[i], phi[i], beta[i], truncate[i] == TRUE, t_cap, false);
    mean[i] = L.mean;
    var[i] = L.var;
    if (L.last >= 0) last[i] = L.last;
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

  for (arma::uword i = 0; i < n; ++i) {
    checkUserInterrupt();
    const int yi = y[i];
    const CountLaw L = count_law(mu[i], phi[i], beta[i], truncate[i] == TRUE, t_cap, yi > 1000);
    if (!L.valid) {
      log_score[i] = rps[i] = dss[i] = NA_REAL;
      continue;
    }
    // log pi and log(1 - pi) without cancellation
    const double e = eta_pi[i], soft = std::log1p(std::exp(-std::abs(e)));
    const double lpi = std::min(e, 0.0) - soft, l1p = -std::max(e, 0.0) - soft;
    auto logpmf = [&](int k) {
      const double lp = l1p + count_logpmf(k, mu[i], phi[i], beta[i], L);
      return (k == 0) ? log_sum_exp2(lpi, lp) : lp;
    };
    log_score[i] = -logpmf(yi);

    const double omp = std::exp(l1p), pi = std::exp(lpi), dy = static_cast<double>(yi);
    const double pred_mean = omp * L.mean;
    const double pred_var = std::max(1e-12, omp * (L.var + pi * L.mean * L.mean));
    dss[i] = std::log(pred_var) + (dy - pred_mean) * (dy - pred_mean) / pred_var;

    // RPS = sum_{k=0}^{K} (F(k) - I(y <= k))^2
    const int K_lim = std::max(yi + 15, static_cast<int>(std::ceil(pred_mean + 8.0 * std::sqrt(pred_var))));
    double rps_i = 0.0, cdf = 0.0;
    for (int k = 0; k <= K_lim; ++k) {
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
