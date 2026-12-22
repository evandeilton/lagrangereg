// [[Rcpp::depends(RcppArmadillo, lagrangedist)]]
#include <RcppArmadillo.h>
#include <lagrangedist.h>

using namespace Rcpp;
using namespace lagrangedist::lkd;
using lagrangedist::detail::log_sum_exp2;

namespace {

struct LKDEvalPack {
  bool valid;
  double ll;
  arma::vec grad;
  arma::mat hess;
};

// model_code: 0 = Poisson, 1 = GPD (beta = 0), 2 = NB1 (b = 0), 3 = LKD (orthogonal mu, phi, beta)
// regime_code: 0 = auto, 1 = full (non-truncated), 2 = truncated
LKDEvalPack eval_lkd_model(const arma::vec& par,
                           const arma::ivec& y,
                           const arma::mat& X,
                           const arma::mat& Z_phi,
                           const arma::vec& offset,
                           const arma::vec& weights,
                           int model_code,
                           int regime_code,
                           int t_cap,
                           int order) {
  const arma::uword n = y.n_elem;
  const arma::uword px = X.n_cols;
  const arma::uword pphi = Z_phi.n_cols;
  const arma::uword npar = par.n_elem;

  LKDEvalPack pack;
  pack.valid = false;
  pack.ll = -std::numeric_limits<double>::infinity();
  pack.grad.zeros(npar);
  if (order >= 2) pack.hess.zeros(npar, npar);

  arma::vec eta_mu = arma::clamp(X * par.subvec(0, px - 1) + offset, -20.0, 20.0);
  arma::vec mu = arma::exp(eta_mu);

  arma::vec eta_phi(n, arma::fill::zeros);
  double eta_beta = 0.0;
  double beta_val = 0.0;
  double dbeta_deb = 0.0, d2beta_deb2 = 0.0;

  if (model_code == 1 || model_code == 2 || model_code == 3) {
    eta_phi = arma::clamp(Z_phi * par.subvec(px, px + pphi - 1), -12.0, 12.0);
  }
  if (model_code == 3) {
    // Canonical fold-broken branch beta in (0, 1) via beta = 1 - exp(-exp(eta_xi)) or
    // beta = expit(eta_beta) in (0, 1) (covers 100% of all distinct LKDs by Theorem 1 involution!)
    eta_beta = std::max(-18.0, std::min(18.0, par[px + pphi]));
    beta_val = 1.0 / (1.0 + std::exp(-eta_beta));
    dbeta_deb = beta_val * (1.0 - beta_val);
    d2beta_deb2 = dbeta_deb * (1.0 - 2.0 * beta_val);
  }

  double total_ll = 0.0;

  for (arma::uword i = 0; i < n; ++i) {
    const double wi = weights[i];
    if (wi <= 0.0) continue;

    const int yi = y[i];
    const double mui = mu[i];
    double phii = 1.0, dphi_de = 0.0, d2phi_de2 = 0.0;
    double betai = beta_val;
    double db_dephi = 0.0, d2b_dephi2 = 0.0;

    if (model_code == 1 || model_code == 3) {
      phii = std::exp(eta_phi[i]);
      dphi_de = phii;
      d2phi_de2 = phii;
    } else if (model_code == 2) {
      // NB1: phi_i = 1 + exp(eta_phi_i) > 1, beta_i = 1 - 1/phi_i
      const double ep = std::exp(eta_phi[i]);
      phii = 1.0 + ep;
      dphi_de = ep;
      d2phi_de2 = ep;
      betai = 1.0 - 1.0 / phii;
      db_dephi = ep / (phii * phii);
      d2b_dephi2 = ep * (1.0 - ep) / (phii * phii * phii);
    }

    const bool use_trunc = (regime_code == 2) ||
                           (regime_code == 0 && (phii < phi_min_full(betai) - 1e-12 || t_cap > 0));

    double ll_i = 0.0;
    double g_mu = 0.0, g_phi = 0.0, g_beta = 0.0;
    double h_mumu = 0.0, h_muphi = 0.0, h_mubeta = 0.0;
    double h_phiphi = 0.0, h_phibeta = 0.0, h_betabeta = 0.0;

    if (use_trunc) {
      TruncEval tv = eval_trunc_orth(yi, mui, phii, betai, order, t_cap);
      if (!tv.valid) return pack;
      ll_i = tv.ll_trunc;
      g_mu = tv.g_mu; g_phi = tv.g_phi; g_beta = tv.g_beta;
      h_mumu = tv.h_mumu; h_muphi = tv.h_muphi; h_mubeta = tv.h_mubeta;
      h_phiphi = tv.h_phiphi; h_phibeta = tv.h_phibeta; h_betabeta = tv.h_betabeta;
    } else {
      if (regime_code == 1 && phii < phi_min_full(betai) - 1e-12) return pack;
      ObsDerivs d = derivs_orth(yi, mui, phii, betai, order);
      if (!d.valid) return pack;
      ll_i = d.ll;
      g_mu = d.g_mu; g_phi = d.g_phi; g_beta = d.g_beta;
      h_mumu = d.h_mumu; h_muphi = d.h_muphi; h_mubeta = d.h_mubeta;
      h_phiphi = d.h_phiphi; h_phibeta = d.h_phibeta; h_betabeta = d.h_betabeta;
    }

    total_ll += wi * ll_i;

    if (order >= 1) {
      const arma::rowvec xi = X.row(i);
      const double g1 = wi * (g_mu * mui);
      pack.grad.subvec(0, px - 1) += g1 * xi.t();

      if (model_code == 1 || model_code == 3) {
        const arma::rowvec zi = Z_phi.row(i);
        const double g2 = wi * (g_phi * dphi_de);
        pack.grad.subvec(px, px + pphi - 1) += g2 * zi.t();
        if (model_code == 3) {
          pack.grad[px + pphi] += wi * (g_beta * dbeta_deb);
        }
      } else if (model_code == 2) {
        const arma::rowvec zi = Z_phi.row(i);
        const double g2 = wi * (g_phi * dphi_de + g_beta * db_dephi);
        pack.grad.subvec(px, px + pphi - 1) += g2 * zi.t();
      }

      if (order >= 2) {
        const double h11 = wi * (h_mumu * mui * mui + g_mu * mui);
        pack.hess.submat(0, 0, px - 1, px - 1) += h11 * (xi.t() * xi);

        if (model_code == 1 || model_code == 3) {
          const arma::rowvec zi = Z_phi.row(i);
          const double h12 = wi * (h_muphi * mui * dphi_de);
          const double h22 = wi * (h_phiphi * dphi_de * dphi_de + g_phi * d2phi_de2);
          pack.hess.submat(0, px, px - 1, px + pphi - 1) += h12 * (xi.t() * zi);
          pack.hess.submat(px, 0, px + pphi - 1, px - 1) += h12 * (zi.t() * xi);
          pack.hess.submat(px, px, px + pphi - 1, px + pphi - 1) += h22 * (zi.t() * zi);

          if (model_code == 3) {
            const arma::uword ib = px + pphi;
            const double h13 = wi * (h_mubeta * mui * dbeta_deb);
            const double h23 = wi * (h_phibeta * dphi_de * dbeta_deb);
            const double h33 = wi * (h_betabeta * dbeta_deb * dbeta_deb + g_beta * d2beta_deb2);
            pack.hess.submat(0, ib, px - 1, ib) += h13 * xi.t();
            pack.hess.submat(ib, 0, ib, px - 1) += h13 * xi;
            pack.hess.submat(px, ib, px + pphi - 1, ib) += h23 * zi.t();
            pack.hess.submat(ib, px, ib, px + pphi - 1) += h23 * zi;
            pack.hess(ib, ib) += h33;
          }
        } else if (model_code == 2) {
          const arma::rowvec zi = Z_phi.row(i);
          const double h12 = wi * mui * (h_muphi * dphi_de + h_mubeta * db_dephi);
          const double h22 = wi * (h_phiphi * dphi_de * dphi_de
                                   + 2.0 * h_phibeta * dphi_de * db_dephi
                                   + h_betabeta * db_dephi * db_dephi
                                   + g_phi * d2phi_de2 + g_beta * d2b_dephi2);
          pack.hess.submat(0, px, px - 1, px + pphi - 1) += h12 * (xi.t() * zi);
          pack.hess.submat(px, 0, px + pphi - 1, px - 1) += h12 * (zi.t() * xi);
          pack.hess.submat(px, px, px + pphi - 1, px + pphi - 1) += h22 * (zi.t() * zi);
        }
      }
    }
  }

  pack.valid = true;
  pack.ll = total_ll;
  return pack;
}

// Reusable internal damped Newton / Levenberg-Marquardt solver
List run_lkd_newton(const arma::vec& par_init,
                    const arma::ivec& y,
                    const arma::mat& X,
                    const arma::mat& Z_phi,
                    const arma::vec& offset,
                    const arma::vec& weights,
                    int model_code,
                    int regime_code,
                    int t_cap,
                    int maxit,
                    double reltol,
                    double gradtol,
                    bool trace) {
  arma::vec par = par_init;
  const arma::uword npar = par.n_elem;

  LKDEvalPack cur = eval_lkd_model(par, y, X, Z_phi, offset, weights,
                                   model_code, regime_code, t_cap, 2);
  if (!cur.valid) {
    return List::create(_["valid"] = false, _["par"] = par,
                        _["ll"] = -std::numeric_limits<double>::infinity(),
                        _["convergence"] = 2);
  }

  double lambda = 1e-6;
  int converged = 1;
  int iter = 0;

  for (; iter < maxit; ++iter) {
    const double g_inf = arma::max(arma::abs(cur.grad));
    const double scale_ll = std::max(1.0, std::abs(cur.ll));
    if (trace) {
      Rprintf("iter %3d: ll = %.8f, ||grad||_inf = %.3e, lambda = %.2e\n",
              iter, cur.ll, g_inf, lambda);
    }
    if (g_inf < gradtol || (g_inf / scale_ll) < gradtol) {
      converged = 0;
      break;
    }

    arma::mat A = -0.5 * (cur.hess + cur.hess.t());
    arma::vec diag_scale = arma::clamp(arma::abs(A.diag()), 1.0, 1e8);
    arma::vec step(npar, arma::fill::zeros);
    bool solved = false;

    for (int damp = 0; damp < 18; ++damp) {
      arma::mat A_reg = A;
      if (damp > 0) A_reg.diag() += lambda * diag_scale;
      arma::mat R_chol;
      if (arma::chol(R_chol, A_reg) && arma::rcond(A_reg) > 1e-13) {
        step = arma::solve(arma::trimatu(R_chol),
                           arma::solve(arma::trimatl(R_chol.t()), cur.grad));
        if (arma::dot(cur.grad, step) > 0.0) {
          solved = true;
          break;
        }
      }
      lambda = std::min(1e10, std::max(1e-6, lambda * 10.0));
    }

    if (!solved) {
      step = cur.grad / std::max(1.0, arma::norm(cur.grad, 2));
    }

    // Fast Armijo line search using order = 0 (log-likelihood only!)
    double alpha = 1.0;
    const double slope = arma::dot(cur.grad, step);
    bool accepted = false;
    arma::vec cand_best = par;
    double ll_next = cur.ll;

    for (int ls = 0; ls < 30; ++ls) {
      arma::vec cand = par + alpha * step;
      LKDEvalPack trial = eval_lkd_model(cand, y, X, Z_phi, offset, weights,
                                         model_code, regime_code, t_cap, 0);
      if (trial.valid && trial.ll >= cur.ll + 1e-4 * alpha * slope) {
        cand_best = cand;
        ll_next = trial.ll;
        accepted = true;
        break;
      }
      alpha *= 0.5;
    }

    if (!accepted) {
      if ((g_inf / scale_ll) < 1e-5) converged = 0;
      break;
    }

    const double step_inf = arma::max(arma::abs(alpha * step));
    const double rel_imp = std::abs(ll_next - cur.ll) / scale_ll;
    par = cand_best;
    cur = eval_lkd_model(par, y, X, Z_phi, offset, weights,
                         model_code, regime_code, t_cap, 2);
    lambda = std::max(1e-9, lambda * 0.25);

    if (rel_imp < reltol && ((arma::max(arma::abs(cur.grad)) / scale_ll) < 1e-6 || step_inf < 1e-9)) {
      converged = 0;
      ++iter;
      break;
    }
  }

  return List::create(
    _["valid"] = true,
    _["par"] = par,
    _["ll"] = cur.ll,
    _["grad"] = cur.grad,
    _["hess"] = cur.hess,
    _["cond.hess"] = arma::cond(-cur.hess),
    _["iterations"] = iter,
    _["convergence"] = converged
  );
}

// Weighted logistic Newton-Raphson for ZILKD M-step (Theorem 5(b))
arma::vec fit_weighted_logit_cpp(const arma::vec& z_post,
                                 const arma::mat& V,
                                 const arma::vec& alpha_init,
                                 int maxit = 30) {
  arma::vec alpha = alpha_init;
  for (int it = 0; it < maxit; ++it) {
    arma::vec eta = arma::clamp(V * alpha, -18.0, 18.0);
    arma::vec pi = 1.0 / (1.0 + arma::exp(-eta));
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

} // anonymous namespace

// Native C++ Orthogonal LKD / GPD / NB1 / Poisson Solver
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
  arma::vec ones_w(y.n_elem, arma::fill::ones);
  return run_lkd_newton(par_init, y, X, Z_phi, offset, ones_w,
                        model_code, regime_code, t_cap, maxit, reltol, gradtol, trace);
}

// Native C++ Monotonic EM Solver for ZILKD (Theorem 5)
// [[Rcpp::export]]
List zilkd_em_fit_cpp(const arma::vec& count_par_init,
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
                      bool trace) {
  const arma::uword n = y.n_elem;
  const arma::uword px = X.n_cols;
  const arma::uword pphi = Z_phi.n_cols;
  const arma::uword pv = V_zi.n_cols;

  arma::vec cpar = count_par_init;
  arma::vec alpha = alpha_init;

  auto eval_marginal_ll = [&](const arma::vec& cp, const arma::vec& al) -> double {
    arma::vec mu = arma::exp(arma::clamp(X * cp.subvec(0, px - 1) + offset, -20.0, 20.0));
    arma::vec eta_phi(n, arma::fill::zeros);
    if (model_code >= 1) eta_phi = arma::clamp(Z_phi * cp.subvec(px, px + pphi - 1), -12.0, 12.0);
    double beta_v = (model_code == 3) ? (1.0 / (1.0 + std::exp(-std::max(-18.0, std::min(18.0, cp[px + pphi]))))) : 0.0;
    arma::vec pi_v = 1.0 / (1.0 + arma::exp(-arma::clamp(V_zi * al, -18.0, 18.0)));

    double ll = 0.0;
    for (arma::uword i = 0; i < n; ++i) {
      double phii = 1.0, betai = beta_v;
      if (model_code == 1 || model_code == 3) phii = std::exp(eta_phi[i]);
      else if (model_code == 2) { phii = 1.0 + std::exp(eta_phi[i]); betai = 1.0 - 1.0 / phii; }
      const bool use_t = (regime_code == 2) || (regime_code == 0 && (phii < phi_min_full(betai) - 1e-12 || t_cap > 0));
      double lpi = zilkd_logpmf_scalar(y[i], mu[i], phii, betai, pi_v[i], use_t, t_cap);
      if (!std::isfinite(lpi)) return -std::numeric_limits<double>::infinity();
      ll += lpi;
    }
    return ll;
  };

  double ll_cur = eval_marginal_ll(cpar, alpha);
  int converged = 1;
  int iter = 0;

  for (; iter < maxit; ++iter) {
    // E-step: closed-form posterior structural-zero probabilities z_i^{(t)}
    arma::vec mu = arma::exp(arma::clamp(X * cpar.subvec(0, px - 1) + offset, -20.0, 20.0));
    arma::vec eta_phi(n, arma::fill::zeros);
    if (model_code >= 1) eta_phi = arma::clamp(Z_phi * cpar.subvec(px, px + pphi - 1), -12.0, 12.0);
    double beta_v = (model_code == 3) ? (1.0 / (1.0 + std::exp(-std::max(-18.0, std::min(18.0, cpar[px + pphi]))))) : 0.0;
    arma::vec pi_v = 1.0 / (1.0 + arma::exp(-arma::clamp(V_zi * alpha, -18.0, 18.0)));

    arma::vec z_post(n, arma::fill::zeros);
    for (arma::uword i = 0; i < n; ++i) {
      if (y[i] == 0) {
        double phii = 1.0, betai = beta_v;
        if (model_code == 1 || model_code == 3) phii = std::exp(eta_phi[i]);
        else if (model_code == 2) { phii = 1.0 + std::exp(eta_phi[i]); betai = 1.0 - 1.0 / phii; }
        const bool use_t = (regime_code == 2) || (regime_code == 0 && (phii < phi_min_full(betai) - 1e-12 || t_cap > 0));
        double lp0 = use_t ? eval_trunc_orth(0, mu[i], phii, betai, 0, t_cap).ll_trunc
                           : logpmf_orth(0, mu[i], phii, betai);
        double log_num = std::log(std::max(1e-15, pi_v[i]));
        double log_den = log_sum_exp2(log_num, std::log(std::max(1e-15, 1.0 - pi_v[i])) + lp0);
        z_post[i] = std::exp(log_num - log_den);
      }
    }

    // M-step 1: Decoupled weighted logistic NR for alpha
    arma::vec alpha_new = fit_weighted_logit_cpp(z_post, V_zi, alpha, 25);

    // M-step 2: Weighted LKD damped Newton for count parameters with weights w_i = 1 - z_i
    arma::vec w_count = 1.0 - z_post;
    List mfit = run_lkd_newton(cpar, y, X, Z_phi, offset, w_count,
                               model_code, regime_code, t_cap, 15, 1e-9, 1e-7, false);
    arma::vec cpar_new = as<bool>(mfit["valid"]) ? as<arma::vec>(mfit["par"]) : cpar;

    double ll_new = eval_marginal_ll(cpar_new, alpha_new);
    if (trace) {
      Rprintf("EM iter %3d: marginal ll = %.8f (delta = %.3e)\n", iter, ll_new, ll_new - ll_cur);
    }

    if (ll_new >= ll_cur - 1e-11) {
      const double rel_imp = std::abs(ll_new - ll_cur) / (1.0 + std::abs(ll_cur));
      cpar = cpar_new;
      alpha = alpha_new;
      ll_cur = ll_new;
      if (rel_imp < reltol) {
        converged = 0;
        ++iter;
        break;
      }
    } else {
      break;
    }
  }

  // Numerical central-difference Hessian of marginal ZILKD log-likelihood for valid asymptotic SEs
  const arma::uword nc = cpar.n_elem;
  const arma::uword ntot = nc + pv;
  arma::vec full_par(ntot);
  full_par.subvec(0, nc - 1) = cpar;
  full_par.subvec(nc, ntot - 1) = alpha;

  auto eval_full = [&](const arma::vec& p) -> double {
    return eval_marginal_ll(p.subvec(0, nc - 1), p.subvec(nc, ntot - 1));
  };

  arma::mat hess(ntot, ntot, arma::fill::zeros);
  const double eps = 1e-4;
  for (arma::uword j = 0; j < ntot; ++j) {
    arma::vec pp = full_par, pm = full_par;
    pp[j] += eps; pm[j] -= eps;
    hess(j, j) = (eval_full(pp) - 2.0 * ll_cur + eval_full(pm)) / (eps * eps);
    for (arma::uword k = j + 1; k < ntot; ++k) {
      arma::vec ppp = full_par, ppm = full_par, pmp = full_par, pmm = full_par;
      ppp[j] += eps; ppp[k] += eps;
      ppm[j] += eps; ppm[k] -= eps;
      pmp[j] -= eps; pmp[k] += eps;
      pmm[j] -= eps; pmm[k] -= eps;
      double hjk = (eval_full(ppp) - eval_full(ppm) - eval_full(pmp) + eval_full(pmm)) / (4.0 * eps * eps);
      hess(j, k) = hjk;
      hess(k, j) = hjk;
    }
  }

  return List::create(
    _["count.par"] = cpar,
    _["alpha"] = alpha,
    _["par"] = full_par,
    _["ll"] = ll_cur,
    _["hess"] = hess,
    _["cond.hess"] = arma::cond(-hess),
    _["iterations"] = iter,
    _["convergence"] = converged
  );
}

// Native C++ Local Influence (Cook 1986, Theorem 6) for LKD / GPD / NB1 / Poisson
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
  const arma::uword px = X.n_cols;
  const arma::uword pphi = Z_phi.n_cols;
  const arma::uword npar = par.n_elem;

  arma::mat Delta(npar, n, arma::fill::zeros);
  arma::vec mu = arma::exp(arma::clamp(X * par.subvec(0, px - 1) + offset, -20.0, 20.0));
  arma::vec eta_phi(n, arma::fill::zeros);
  if (model_code >= 1) eta_phi = arma::clamp(Z_phi * par.subvec(px, px + pphi - 1), -12.0, 12.0);
  double beta_v = 0.0, dbeta_deb = 0.0;
  if (model_code == 3) {
    beta_v = 1.0 / (1.0 + std::exp(-std::max(-18.0, std::min(18.0, par[px + pphi]))));
    dbeta_deb = beta_v * (1.0 - beta_v);
  }

  for (arma::uword i = 0; i < n; ++i) {
    double phii = 1.0, dphi_de = 0.0, betai = beta_v, db_dephi = 0.0;
    if (model_code == 1 || model_code == 3) { phii = std::exp(eta_phi[i]); dphi_de = phii; }
    else if (model_code == 2) {
      const double ep = std::exp(eta_phi[i]);
      phii = 1.0 + ep; dphi_de = ep; betai = 1.0 - 1.0 / phii; db_dephi = ep / (phii * phii);
    }
    const bool use_t = (regime_code == 2) || (regime_code == 0 && (phii < phi_min_full(betai) - 1e-12 || t_cap > 0));
    double g_mu = 0.0, g_phi = 0.0, g_beta = 0.0;
    if (use_t) {
      TruncEval tv = eval_trunc_orth(y[i], mu[i], phii, betai, 1, t_cap);
      g_mu = tv.g_mu; g_phi = tv.g_phi; g_beta = tv.g_beta;
    } else {
      ObsDerivs d = derivs_orth(y[i], mu[i], phii, betai, 1);
      g_mu = d.g_mu; g_phi = d.g_phi; g_beta = d.g_beta;
    }
    Delta.submat(0, i, px - 1, i) = (g_mu * mu[i]) * X.row(i).t();
    if (model_code == 1 || model_code == 3) {
      Delta.submat(px, i, px + pphi - 1, i) = (g_phi * dphi_de) * Z_phi.row(i).t();
      if (model_code == 3) Delta(px + pphi, i) = g_beta * dbeta_deb;
    } else if (model_code == 2) {
      Delta.submat(px, i, px + pphi - 1, i) = (g_phi * dphi_de + g_beta * db_dephi) * Z_phi.row(i).t();
    }
  }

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

// Native C++ Proper Scoring Rules for LKD / ZILKD (Log-Score, RPS, Dawid-Sebastiani Score)
// [[Rcpp::export]]
List lkd_scoring_rules_cpp(const arma::ivec& y,
                           const arma::vec& mu,
                           const arma::vec& phi,
                           const arma::vec& beta,
                           const arma::vec& pi,
                           bool truncate = false,
                           int t_cap = -1) {
  const arma::uword n = y.n_elem;
  arma::vec log_score(n), rps(n), dss(n);

  for (arma::uword i = 0; i < n; ++i) {
    const int yi = y[i];
    const double lp = zilkd_logpmf_scalar(yi, mu[i], phi[i], beta[i], pi[i], truncate, t_cap);
    log_score[i] = -lp;

    // Exact predictive mean & variance (accounting for truncation and zero-inflation)
    double m_base = mu[i], v_base = phi[i] * mu[i];
    if (truncate) {
      TruncEval tv = eval_trunc_orth(0, mu[i], phi[i], beta[i], 0, t_cap);
      if (tv.valid) { m_base = tv.mu_t; v_base = tv.var_t; }
    }
    const double omp = 1.0 - pi[i];
    const double pred_mean = omp * m_base;
    const double pred_var = std::max(1e-12, omp * (v_base + pi[i] * m_base * m_base));
    dss[i] = std::log(pred_var) + (static_cast<double>(yi) - pred_mean) * (static_cast<double>(yi) - pred_mean) / pred_var;

    // RPS = sum_{k=0}^{K} (F(k) - I(y <= k))^2
    const int K_lim = std::max(yi + 15, static_cast<int>(std::ceil(pred_mean + 8.0 * std::sqrt(pred_var))));
    double rps_i = 0.0;
    double cdf = 0.0;
    for (int k = 0; k <= K_lim; ++k) {
      const double pk = std::exp(zilkd_logpmf_scalar(k, mu[i], phi[i], beta[i], pi[i], truncate, t_cap));
      cdf = std::min(1.0, cdf + pk);
      const double ind_le = (yi <= k) ? 1.0 : 0.0;
      rps_i += (cdf - ind_le) * (cdf - ind_le);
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
