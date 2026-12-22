// [[Rcpp::depends(RcppArmadillo, lagrangedist)]]
#include <RcppArmadillo.h>
#include <lagrangedist.h>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using namespace lagrangedist::qpd2;

namespace {

// Mean link functions: 0 = logit, 1 = probit, 2 = cloglog, 3 = cauchit
struct LinkEval {
  double p;
  double dp;   // dp / d(eta1)
  double d2p;  // d^2 p / d(eta1)^2
};

inline LinkEval eval_mean_link(double eta, int link_code) noexcept {
  LinkEval out{};
  eta = std::max(-20.0, std::min(20.0, eta));
  if (link_code == 0) {
    // logit
    const double p = 1.0 / (1.0 + std::exp(-eta));
    const double q = 1.0 - p;
    out.p = p;
    out.dp = p * q;
    out.d2p = p * q * (1.0 - 2.0 * p);
  } else if (link_code == 1) {
    // probit
    const double p = 0.5 * std::erfc(-eta / std::sqrt(2.0));
    const double phi = std::exp(-0.5 * eta * eta) / std::sqrt(2.0 * M_PI);
    out.p = std::max(1e-12, std::min(1.0 - 1e-12, p));
    out.dp = phi;
    out.d2p = -eta * phi;
  } else if (link_code == 2) {
    // cloglog: p = 1 - exp(-exp(eta))
    const double ee = std::exp(std::min(eta, 3.5));
    const double q = std::exp(-ee);
    out.p = std::max(1e-12, std::min(1.0 - 1e-12, 1.0 - q));
    out.dp = ee * q;
    out.d2p = ee * q * (1.0 - ee);
  } else {
    // cauchit: p = 0.5 + atan(eta)/pi
    const double denom = 1.0 + eta * eta;
    out.p = std::max(1e-12, std::min(1.0 - 1e-12, 0.5 + std::atan(eta) / M_PI));
    out.dp = 1.0 / (M_PI * denom);
    out.d2p = -2.0 * eta / (M_PI * denom * denom);
  }
  return out;
}

// Multiplicative log-sum-exp stabilized soft-min m_tau(p) and exact derivatives (Theorem 4)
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
  // Multiplicative log-sum-exp stabilization (Gate G1 Sec. 3.2):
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

  // Theorem 4 exact 1st & 2nd derivatives of m_tau(p):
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

struct QPD2EvalPack {
  bool valid;
  double ll;
  arma::vec grad;
  arma::mat hess;   // Observed Hessian H = d^2 L / d theta d theta^T
  arma::mat fisher; // Expected Fisher Information (computed on demand)
};

// model_code: 0 = Binomial, 1 = QBD2, 2 = BetaBinomial, 3 = QPD2
// link_s_code: 0 = softmin, 1 = poly, 2 = identity, 3 = log
// link_r_code: 0 = identity, 1 = log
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
                             bool need_fisher) {
  const arma::uword m = y.n_elem;
  const arma::uword px = X.n_cols;
  const arma::uword ps = Z_s.n_cols;
  const arma::uword npar = par.n_elem;

  QPD2EvalPack pack;
  pack.valid = false;
  pack.ll = -std::numeric_limits<double>::infinity();
  pack.grad.zeros(npar);
  if (order >= 2) pack.hess.zeros(npar, npar);
  if (need_fisher) pack.fisher.zeros(npar, npar);

  arma::vec beta = par.subvec(0, px - 1);
  arma::vec eta1 = X * beta + offset;
  arma::vec eta2(m, arma::fill::zeros);
  double eta_r = 0.0;

  if (model_code == 1) {
    eta2 = arma::clamp(Z_s * par.subvec(px, px + ps - 1), -20.0, 12.0);
  } else if (model_code == 2) {
    eta_r = std::max(-20.0, std::min(12.0, par[px]));
  } else if (model_code == 3) {
    eta2 = arma::clamp(Z_s * par.subvec(px, px + ps - 1), -20.0, 12.0);
    eta_r = std::max(-20.0, std::min(12.0, par[px + ps]));
  }

  double total_ll = 0.0;

  for (arma::uword i = 0; i < m; ++i) {
    const int yi = y[i];
    const int ni = size[i];
    const double dn = static_cast<double>(ni);
    LinkEval le = eval_mean_link(eta1[i], link_code);
    const double pi = le.p;

    double si = 0.0, ri = 0.0;
    double ds_dp = 0.0, d2s_dp2 = 0.0;
    double ds_de2 = 0.0, d2s_de22 = 0.0, d2s_dpde2 = 0.0;
    double dr_der = 0.0, d2r_der2 = 0.0;

    if (model_code == 1 || model_code == 3) {
      if (link_s_code == 0 || link_s_code == 1) {
        const double tau_use = (link_s_code == 1) ? 1.0 : tau;
        SoftMinEval sm = eval_softmin(pi, tau_use);
        const double es = std::exp(eta2[i]);
        const double esm1 = es - 1.0;
        si = (sm.m / dn) * esm1;
        ds_dp = (sm.dm / dn) * esm1;
        d2s_dp2 = (sm.d2m / dn) * esm1;
        ds_de2 = (sm.m / dn) * es;
        d2s_de22 = ds_de2;
        d2s_dpde2 = (sm.dm / dn) * es;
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

    QPD2Deriv d = qpd2_deriv_scalar(yi, ni, pi, si, ri, order, true);
    if (!d.valid) return pack;
    total_ll += d.ll;

    if (order >= 1) {
      // Total derivatives wrt (eta1, eta2, eta_r)
      const double dl_dp_tot = d.dp + d.ds * ds_dp;
      const double g1 = dl_dp_tot * le.dp;
      const double g2 = d.ds * ds_de2;
      const double g3 = d.dr * dr_der;

      const arma::rowvec xi = X.row(i);
      pack.grad.subvec(0, px - 1) += g1 * xi.t();

      if (model_code == 1) {
        pack.grad.subvec(px, px + ps - 1) += g2 * Z_s.row(i).t();
      } else if (model_code == 2) {
        pack.grad[px] += g3;
      } else if (model_code == 3) {
        pack.grad.subvec(px, px + ps - 1) += g2 * Z_s.row(i).t();
        pack.grad[px + ps] += g3;
      }

      if (order >= 2) {
        // 2nd derivatives wrt (eta1, eta2, eta_r) via exact chain rule (Theorem 4 & 5):
        const double d2l_dp2_tot = d.dpp + 2.0 * d.dps * ds_dp + d.dss * ds_dp * ds_dp + d.ds * d2s_dp2;
        const double h11 = d2l_dp2_tot * le.dp * le.dp + dl_dp_tot * le.d2p;

        pack.hess.submat(0, 0, px - 1, px - 1) += h11 * (xi.t() * xi);

        if (model_code == 1 || model_code == 3) {
          const arma::rowvec zi = Z_s.row(i);
          const double h12 = ((d.dps + d.dss * ds_dp) * ds_de2 + d.ds * d2s_dpde2) * le.dp;
          const double h22 = d.dss * ds_de2 * ds_de2 + d.ds * d2s_de22;

          pack.hess.submat(0, px, px - 1, px + ps - 1) += h12 * (xi.t() * zi);
          pack.hess.submat(px, 0, px + ps - 1, px - 1) += h12 * (zi.t() * xi);
          pack.hess.submat(px, px, px + ps - 1, px + ps - 1) += h22 * (zi.t() * zi);
        }

        if (model_code == 2) {
          const double h13 = (d.dpr + d.dsr * ds_dp) * le.dp * dr_der;
          const double h33 = d.drr * dr_der * dr_der + d.dr * d2r_der2;
          pack.hess.submat(0, px, px - 1, px) += h13 * xi.t();
          pack.hess.submat(px, 0, px, px - 1) += h13 * xi;
          pack.hess(px, px) += h33;
        } else if (model_code == 3) {
          const arma::uword ir = px + ps;
          const arma::rowvec zi = Z_s.row(i);
          const double h13 = (d.dpr + d.dsr * ds_dp) * le.dp * dr_der;
          const double h23 = d.dsr * ds_de2 * dr_der;
          const double h33 = d.drr * dr_der * dr_der + d.dr * d2r_der2;
          pack.hess.submat(0, ir, px - 1, ir) += h13 * xi.t();
          pack.hess.submat(ir, 0, ir, px - 1) += h13 * xi;
          pack.hess.submat(px, ir, px + ps - 1, ir) += h23 * zi.t();
          pack.hess.submat(ir, px, ir, px + ps - 1) += h23 * zi;
          pack.hess(ir, ir) += h33;
        }
      }

      if (need_fisher) {
        // Exact O(n_i) canonical 3x3 Fisher transformed by Jacobian J_i = d(p, s, r) / d(eta1, eta2, eta_r)
        arma::mat33 Ic = qpd2_canonical_fisher_scalar(ni, pi, si, ri);
        arma::mat33 J(arma::fill::zeros);
        J(0, 0) = le.dp;
        J(1, 0) = ds_dp * le.dp;
        J(1, 1) = ds_de2;
        J(2, 2) = dr_der;
        arma::mat33 Ie = J.t() * Ic * J;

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

  pack.valid = true;
  pack.ll = total_ll;
  return pack;
}

} // anonymous namespace

// Native C++ Damped Newton-Raphson / Levenberg-Marquardt Solver for QBD-II / QPD-II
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
                  bool trace) {
  arma::vec par = par_init;
  const arma::uword npar = par.n_elem;

  QPD2EvalPack cur = eval_qpd2_model(par, y, size, X, Z_s, offset,
                                     model_code, link_code, link_s_code, link_r_code,
                                     tau, 2, false);
  if (!cur.valid) {
    stop("Initial parameter values are outside the admissible QPD-II/QBD-II domain.");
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

    // Attempt Cholesky on A = -H; fall back to Levenberg-Marquardt damping if indefinite / ill-conditioned
    arma::mat A = -cur.hess;
    A = 0.5 * (A + A.t());
    arma::vec diag_scale = arma::clamp(arma::abs(A.diag()), 1.0, 1e8);
    arma::vec step(npar, arma::fill::zeros);
    bool solved = false;

    for (int damp_try = 0; damp_try < 18; ++damp_try) {
      arma::mat A_reg = A;
      if (damp_try > 0) {
        A_reg.diag() += lambda * diag_scale;
      }
      arma::mat R_chol;
      if (arma::chol(R_chol, A_reg)) {
        if (arma::rcond(A_reg) > 1e-13) {
          step = arma::solve(arma::trimatu(R_chol),
                             arma::solve(arma::trimatl(R_chol.t()), cur.grad));
          if (arma::dot(cur.grad, step) > 0.0) {
            solved = true;
            break;
          }
        }
      }
      lambda = std::min(1e10, std::max(1e-6, lambda * 10.0));
    }

    if (!solved) {
      // Steepest ascent fallback
      step = cur.grad / std::max(1.0, arma::norm(cur.grad, 2));
    }

    // Fast Armijo + Polytope Feasibility Backtracking Line Search (order = 0 only!)
    double alpha = 1.0;
    const double slope = arma::dot(cur.grad, step);
    bool accepted = false;
    arma::vec cand_best = par;
    double ll_next = cur.ll;

    for (int ls = 0; ls < 30; ++ls) {
      arma::vec cand = par + alpha * step;
      QPD2EvalPack trial = eval_qpd2_model(cand, y, size, X, Z_s, offset,
                                           model_code, link_code, link_s_code, link_r_code,
                                           tau, 0, false);
      if (trial.valid && trial.ll >= cur.ll + 1e-4 * alpha * slope) {
        cand_best = cand;
        ll_next = trial.ll;
        accepted = true;
        break;
      }
      alpha *= 0.5;
    }

    if (!accepted) {
      if ((g_inf / scale_ll) < 1e-5) {
        converged = 0;
      }
      break;
    }

    const double step_inf = arma::max(arma::abs(alpha * step));
    const double rel_imp = std::abs(ll_next - cur.ll) / scale_ll;
    par = cand_best;
    cur = eval_qpd2_model(par, y, size, X, Z_s, offset,
                          model_code, link_code, link_s_code, link_r_code,
                          tau, 2, false);
    lambda = std::max(1e-9, lambda * 0.25);

    if (rel_imp < reltol && ((arma::max(arma::abs(cur.grad)) / scale_ll) < 1e-6 || step_inf < 1e-9)) {
      converged = 0;
      ++iter;
      break;
    }
  }

  // Final evaluation (with optional exact expected Fisher matrix)
  QPD2EvalPack fin = eval_qpd2_model(par, y, size, X, Z_s, offset,
                                     model_code, link_code, link_s_code, link_r_code,
                                     tau, 2, compute_fisher);

  double cond_hess = arma::cond(-fin.hess);
  return List::create(
    _["par"] = par,
    _["ll"] = fin.ll,
    _["grad"] = fin.grad,
    _["hess"] = fin.hess,
    _["fisher"] = fin.fisher,
    _["cond.hess"] = cond_hess,
    _["iterations"] = iter,
    _["convergence"] = converged
  );
}

// Native C++ Local Influence (Cook 1986, Theorem 6) via arma::eig_sym
// pert_type: 0 = case_weight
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
  const arma::uword px = X.n_cols;
  const arma::uword ps = Z_s.n_cols;
  const arma::uword npar = par.n_elem;

  // Build p x m perturbation matrix Delta (for case-weight perturbation, col i = U_i(theta_hat))
  arma::mat Delta(npar, m, arma::fill::zeros);
  arma::vec beta = par.subvec(0, px - 1);
  arma::vec eta1 = X * beta + offset;
  arma::vec eta2(m, arma::fill::zeros);
  double eta_r = 0.0;
  if (model_code == 1) eta2 = arma::clamp(Z_s * par.subvec(px, px + ps - 1), -20.0, 12.0);
  else if (model_code == 2) eta_r = std::max(-20.0, std::min(12.0, par[px]));
  else if (model_code == 3) {
    eta2 = arma::clamp(Z_s * par.subvec(px, px + ps - 1), -20.0, 12.0);
    eta_r = std::max(-20.0, std::min(12.0, par[px + ps]));
  }

  for (arma::uword i = 0; i < m; ++i) {
    const int yi = y[i];
    const int ni = size[i];
    const double dn = static_cast<double>(ni);
    LinkEval le = eval_mean_link(eta1[i], link_code);
    const double pi = le.p;

    double si = 0.0, ri = 0.0, ds_dp = 0.0, ds_de2 = 0.0, dr_der = 0.0;
    if (model_code == 1 || model_code == 3) {
      if (link_s_code == 0 || link_s_code == 1) {
        SoftMinEval sm = eval_softmin(pi, (link_s_code == 1) ? 1.0 : tau);
        const double es = std::exp(eta2[i]);
        si = (sm.m / dn) * (es - 1.0);
        ds_dp = (sm.dm / dn) * (es - 1.0);
        ds_de2 = (sm.m / dn) * es;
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

    QPD2Deriv d = qpd2_deriv_scalar(yi, ni, pi, si, ri, 1, false);
    const double g1 = (d.dp + d.ds * ds_dp) * le.dp;
    Delta.submat(0, i, px - 1, i) = g1 * X.row(i).t();
    if (model_code == 1) {
      Delta.submat(px, i, px + ps - 1, i) = (d.ds * ds_de2) * Z_s.row(i).t();
    } else if (model_code == 2) {
      Delta(px, i) = d.dr * dr_der;
    } else if (model_code == 3) {
      Delta.submat(px, i, px + ps - 1, i) = (d.ds * ds_de2) * Z_s.row(i).t();
      Delta(px + ps, i) = d.dr * dr_der;
    }
  }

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

// Native C++ Proper Scoring Rules for QPD-II / QBD-II (Log-Score, Brier, RPS)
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
    for (int k = 0; k <= ni; ++k) {
      const double pk = std::exp(qpd2_logpmf_scalar(k, ni, prob[i], s[i], r[i], false));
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
