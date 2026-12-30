#ifndef LAGRANGEREG_PROFILE_H
#define LAGRANGEREG_PROFILE_H

#include "newton_tr.h"

// Maximization of a log-likelihood on the plane a'par = value, for profile likelihood intervals
namespace lprof {

// Basis N of the directions with a'd = 0: the parameter with the largest weight follows the others. For a single
// parameter a = e_j, N leaves par[j] exactly as given.
inline arma::mat plane_basis(const arma::vec& a, arma::uword& pivot) {
  const arma::uword p = a.n_elem;
  pivot = arma::abs(a).index_max();
  arma::mat N(p, p - 1, arma::fill::zeros);
  arma::uword c = 0;
  for (arma::uword l = 0; l < p; ++l) {
    if (l == pivot) continue;
    N(l, c) = 1.0;
    N(pivot, c++) = -a[l] / a[pivot];
  }
  return N;
}

// Kinks in the coordinates z of par = base + N z. The driver can restrict z further, z = b + M u, and then asks for
// derivatives in u through M.
inline ltr::Kinks plane_kinks(const ltr::Kinks& full, const arma::vec& base, const arma::mat& N) {
  ltr::Kinks k = full.project(base, N);
  if (!full.active()) return k;
  k.near = [full, base, N](const arma::vec& z, const arma::mat* M, const arma::vec& D, double radius) {
    const arma::mat C = (M != nullptr) ? arma::mat(N * (*M)) : N;
    return full.near(base + N * z, &C, D, radius);
  };
  return k;
}

struct PlaneFit {
  ltr::Fit fit;       // in the coordinates of par
  bool held = false;  // the log-likelihood still rises across a numerical bound of a predictor
};

// TRUE when the score at the solution, along the plane, points out of an active bound among the first `rows`
inline bool rises_across(const ltr::Eval& e, const arma::vec& par, const arma::mat& N, const ltr::Bounds& B,
                         arma::uword rows) {
  if (!e.valid || rows == 0) return false;
  const arma::vec at = B.C * par;
  std::vector<arma::uword> on;
  std::vector<double> side;
  for (arma::uword i = 0; i < rows; ++i) {
    if (at[i] < B.lo[i] + 1e-6) { on.push_back(i); side.push_back(-1.0); }
    else if (at[i] > B.hi[i] - 1e-6) { on.push_back(i); side.push_back(1.0); }
  }
  if (on.empty()) return false;
  arma::mat U = N.t() * B.C.rows(arma::uvec(on)).t();
  U.each_row() %= arma::rowvec(side);
  // Bounds that the plane itself fixes have no multiplier
  U = U.cols(arma::find(arma::sum(arma::abs(U), 0) > 1e-10));
  return U.n_cols > 0 && ltr::nnls(U, N.t() * e.grad).max() > 1e-4;
}

// g(par, order, mu) as in ltr::maximize. The start is moved to the plane along the pivot. `rows` counts the bounds
// that are numerical limits; the others belong to the parameter space.
template <class G>
PlaneFit maximize_on_plane(G g, arma::vec par, const arma::vec& a, double value, const ltr::Options& opt, int nobs,
                           const ltr::Bounds& B, arma::uword rows) {
  arma::uword pivot = 0;
  const arma::mat N = plane_basis(a, pivot);
  par[pivot] = 0.0;
  par[pivot] = (value - arma::dot(a, par)) / a[pivot];
  PlaneFit out;
  out.fit.par = par;
  out.fit.ev = g(par, 2, 0.0);
  out.fit.code = out.fit.ev.valid ? ltr::MAXIT : ltr::BADSTART;
  const arma::vec at = B.C * par, slack = 1e-9 * (1.0 + arma::abs(at));
  if (arma::any(at < B.lo - slack) || arma::any(at > B.hi + slack)) {
    out.fit.code = ltr::BADSTART;
    out.fit.ev.valid = false;
    out.fit.ev.range = true;
  }
  if (!out.fit.ev.valid || opt.maxit == 0) return out;
  if (N.n_cols == 0) {
    out.fit.code = ltr::OK;
    return out;
  }
  auto on_plane = [&](const arma::vec& z, int order, double mu) {
    ltr::Eval e = g(par + N * z, order, mu);
    if (e.valid && order >= 1) e.grad = N.t() * e.grad;
    if (e.valid && order >= 2) e.hess = N.t() * e.hess * N;
    return e;
  };
  ltr::Options o = opt;
  o.kinks = plane_kinks(opt.kinks, par, N);
  const ltr::Bounds Z{B.C * N, B.lo - at, B.hi - at};
  const ltr::Fit f = ltr::maximize(on_plane, arma::vec(N.n_cols, arma::fill::zeros), o, nobs, Z);
  const arma::vec q = par + N * f.par;
  const ltr::Eval e = g(q, 2, 0.0);
  out.fit.iter = f.iter;
  if (e.valid && e.ll >= out.fit.ev.ll) {
    out.fit.par = q;
    out.fit.ev = e;
    out.fit.code = f.code;
  }
  out.held = rises_across(out.fit.ev, out.fit.par, N, B, rows);
  return out;
}

inline Rcpp::List plane_result(const PlaneFit& f, const arma::vec& scale) {
  const ltr::Eval& e = f.fit.ev;
  arma::mat H = e.valid ? arma::mat(e.hess % (scale * scale.t())) : arma::mat();
  return Rcpp::List::create(
    Rcpp::_["valid"] = e.valid, Rcpp::_["range"] = e.range, Rcpp::_["par"] = arma::vec(f.fit.par / scale),
    Rcpp::_["ll"] = e.ll, Rcpp::_["hess"] = H, Rcpp::_["convergence"] = f.fit.code,
    Rcpp::_["iterations"] = f.fit.iter, Rcpp::_["held"] = f.held);
}

} // namespace lprof

#endif
