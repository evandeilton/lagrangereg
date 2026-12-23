#ifndef LAGRANGEREG_NEWTON_TR_H
#define LAGRANGEREG_NEWTON_TR_H

#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

// Trust-region Newton maximizer shared by the LKD and QPD-II engines.
// Parameters are expected on a common scale (design columns with unit root mean square).
namespace ltr {

// Convergence codes returned to R (documented in lagrangereg.control)
enum Code {
  OK = 0,        // interior maximum: -H positive definite, Newton decrement below tolerance
  MAXIT = 1,     // iteration limit
  BADSTART = 2,  // inadmissible starting value
  STALL = 3,     // no further progress at a non-stationary point
  WALL = 4,      // constrained maximum on a wall of the parameter domain
  KINK = 5,      // maximum where a support size changes (log-likelihood not differentiable)
  FLAT = 6,      // stationary point with singular information
  LIMIT = 7,     // supremum approached as a parameter runs to its limit
  HITWALL = 99,  // internal: trial points keep leaving the domain
  HITBOUND = 98  // internal: the step ended on a predictor bound
};

struct Eval {
  bool valid = false;
  bool range = false;  // rejected because a predictor left its representable range
  double ll = -std::numeric_limits<double>::infinity();
  double noise = 0.0;  // rounding error of ll
  arma::vec grad;
  arma::mat hess;
  double cmin = std::numeric_limits<double>::infinity();  // smallest wall slack
  double nu = 0.0;                                        // total wall multiplier
  double support = 0.0;  // sum of the truncated support sizes; constant on each smooth piece
};

// Admissible range of the linear predictors: lo <= C par <= hi, row by row
struct Bounds {
  arma::mat C;
  arma::vec lo, hi;
};

struct Options {
  int maxit = 500;
  double dec_tol = 1e-9;   // predicted log-likelihood gain (half the squared Newton decrement)
  double wall_tol = 1e-3;  // scaled tangential score allowed at the end of a barrier path
  double flat_tol = 1e-6;  // scaled score allowed along directions without curvature
  double eig_tol = 1e-9;   // scaled eigenvalues below this value count as zero curvature
  bool walls = false;      // the domain has walls reachable by the parameters
  bool kinks = false;      // the log-likelihood has support-change kinks
  bool trace = false;
};

struct Fit {
  arma::vec par;
  Eval ev;
  int iter = 0;
  int code = MAXIT;
  double decrement = NA_REAL;
  double wall_mult = 0.0;
  arma::mat hess_wall;  // Hessian including the wall curvature (code WALL)
  arma::mat dir;        // flat or unbounded directions (codes FLAT and LIMIT), one per column
  arma::uword row = 0;  // bound reached (code HITBOUND)
  bool upper = false;
  bool held = false;    // a predictor bound is active and the log-likelihood still rises across it
  double wall_score = 0.0;  // largest scaled tangential score at a solution on a wall
};

// Exact trust-region step in eigen-coordinates: max g'u - u'Lu / 2 subject to |u| <= Delta
inline arma::vec tr_step(const arma::vec& lam, const arma::vec& g, double Delta, double eig_tol) {
  const double lmin = lam.min();
  if (lmin > eig_tol) {
    const arma::vec u = g / lam;
    if (arma::norm(u) <= Delta) return u;
  }
  double lo = std::max(0.0, -lmin), hi = lo + arma::norm(g) / Delta + 1e-12;
  if (lmin < -eig_tol) {
    // Hard case: negligible score along the most negative curvature
    arma::vec u = g / (lam + lo + 1e-10 * std::max(1.0, lo));
    if (arma::norm(u) < Delta) {
      const arma::uword j = lam.index_min();
      u[j] = 0.0;
      const double rest = arma::norm(u);
      u[j] = (g[j] >= 0.0 ? 1.0 : -1.0) * std::sqrt(std::max(0.0, Delta * Delta - rest * rest));
      return u;
    }
  }
  for (int k = 0; k < 80; ++k) {
    const double mid = 0.5 * (lo + hi);
    if (arma::norm(g / (lam + mid)) > Delta) lo = mid; else hi = mid;
    if (hi - lo < 1e-10 * std::max(1e-10, hi)) break;
  }
  return g / (lam + hi);
}

// First-order information at a trial point on another smooth piece of the log-likelihood
struct Piece {
  arma::vec par, grad;
  double ll, support;
};

// Step along support-change kinks. Near x the log-likelihood is the minimum of smooth pieces; each
// piece is modeled as b_i + h_i'v - v'Av / 2 with the curvature A of the current point. For each
// subset of pieces the quadratic is maximized on the surface where they tie, and the solution is
// kept when its multipliers are non-negative and sum to at most one (optimality of the min-model).
// Returns the step in eigen-coordinates; empty when no subset qualifies.
inline arma::vec kink_step(const std::vector<Piece>& pieces, const Fit& r, const arma::vec& lam,
                           const arma::vec& g, const arma::mat& Q, const arma::vec& D, double& gain) {
  const arma::uword p = g.n_elem;
  std::vector<arma::vec> J;  // score jumps
  std::vector<double> b;
  for (const Piece& pc : pieces) {
    if (pc.support == r.ev.support) continue;  // same smooth piece
    const arma::vec u = Q.t() * (D % (pc.par - r.par));
    if (arma::norm(u) > 0.5) continue;  // too far for the shared curvature
    const arma::vec h = Q.t() * (pc.grad / D) + lam % u;
    const arma::vec jump = g - h;
    if (arma::norm(jump) < 1e-6 * std::max(1.0, arma::norm(g))) continue;
    J.push_back(jump);
    b.push_back(pc.ll - r.ev.ll - arma::dot(h, u) + 0.5 * arma::dot(u, lam % u));
  }
  arma::vec best;
  double best_val = std::numeric_limits<double>::infinity();
  const int m = static_cast<int>(J.size());
  for (int set = 1; set < (1 << m); ++set) {
    std::vector<int> id;
    for (int i = 0; i < m; ++i) if (set & (1 << i)) id.push_back(i);
    const arma::uword k = id.size();
    if (k > p) continue;
    arma::mat C(p, k);
    arma::vec d(k);
    for (arma::uword i = 0; i < k; ++i) {
      const double s = arma::norm(J[id[i]]);
      C.col(i) = J[id[i]] / s;
      d[i] = b[id[i]] / s;
    }
    arma::mat U, V;
    arma::vec sv;
    if (!arma::svd(U, sv, V, C) || sv.min() < 1e-4) continue;
    arma::vec v = U.head_cols(k) * ((V.t() * d) / sv);
    if (k < p) {
      const arma::mat N = U.tail_cols(p - k);
      const arma::mat NtAN = N.t() * (N.each_col() % lam);
      arma::mat R;
      if (!arma::chol(R, NtAN) || arma::min(arma::abs(R.diag())) < 1e-5) continue;
      const arma::vec rhs = N.t() * (g - lam % v);
      v += N * arma::vec(arma::solve(arma::trimatu(R), arma::solve(arma::trimatl(R.t()), rhs)));
    }
    const arma::vec res = g - lam % v;
    const arma::vec w = V * ((U.head_cols(k).t() * res) / sv);
    double wsum = 0.0;
    bool dual = true;
    for (arma::uword i = 0; i < k; ++i) {
      const double wi = w[i] / arma::norm(J[id[i]]);
      if (wi < -1e-8) dual = false;
      wsum += wi;
    }
    if (!dual || wsum > 1.0 + 1e-8) continue;
    // Value of the min-model over all pieces; the best subset is the least optimistic one
    const double q = arma::dot(g, v) - 0.5 * arma::dot(v, lam % v);
    bool primal = true;
    for (int i = 0; i < m && primal; ++i) {
      if (b[i] - arma::dot(J[i], v) < -1e-9 - 1e-6 * std::abs(q)) primal = false;
    }
    if (primal && q < best_val) { best_val = q; best = v; }
  }
  if (best.n_elem > 0) gain = best_val;
  return best;
}

// Newton iterations on one smooth objective. F: Eval f(const arma::vec& par, int order)
// A step that would leave the bounds B is cut there and ends the phase with code HITBOUND.
template <class F>
Fit tr_phase(F f, const arma::vec& par0, const Options& opt, bool stop_at_wall, const Bounds& B) {
  Fit r;
  r.par = par0;
  r.ev = f(par0, 2);
  if (!r.ev.valid) { r.code = BADSTART; return r; }

  double Delta = -1.0;
  int n_wall = 0, n_small = 0, n_limit = 0;
  std::vector<Piece> pieces;

  for (r.iter = 0; r.iter < opt.maxit; ++r.iter) {
    Rcpp::checkUserInterrupt();
    const Eval& e = r.ev;
    arma::mat A = -0.5 * (e.hess + e.hess.t());
    // Diagonal scaling. The floor (rounding level of the information) and the off-diagonal terms keep
    // every scaled entry bounded; for a positive definite A the scale is the square root of its diagonal.
    const double floor2 = std::max(1e-13 * arma::abs(A.diag()).max(), 1e-13);
    arma::vec D2 = arma::clamp(arma::abs(A.diag()), floor2, arma::datum::inf);
    const arma::vec D1 = D2;
    for (arma::uword j = 0; j < A.n_cols; ++j)
      for (arma::uword i = 0; i < A.n_rows; ++i)
        if (i != j && D1[i] >= D1[j]) D2[j] = std::max(D2[j], A(i, j) * A(i, j) / D1[i]);
    const arma::vec D = arma::sqrt(D2);
    A.each_col() /= D;
    A.each_row() /= D.t();
    arma::vec lam;
    arma::mat Q;
    if (!arma::eig_sym(lam, Q, A)) { r.code = STALL; return r; }
    const arma::vec g = Q.t() * (e.grad / D);

    // Newton decrement over the curved subspace; directions without curvature are tested apart
    double dec = 0.0, flat_g = 0.0;
    bool neg = false;
    arma::vec un(lam.n_elem, arma::fill::zeros);
    std::vector<arma::uword> flat;
    for (arma::uword j = 0; j < lam.n_elem; ++j) {
      if (lam[j] < -opt.eig_tol) {
        neg = true;
      } else if (lam[j] <= opt.eig_tol) {
        flat.push_back(j);
        flat_g = std::max(flat_g, std::abs(g[j]));
      } else {
        un[j] = g[j] / lam[j];
        dec += 0.5 * g[j] * un[j];
      }
    }
    r.decrement = dec;
    if (opt.trace) {
      Rprintf("iter %3d: ll = %.8f, decrement = %.3e, ||grad||_inf = %.3e, min.eig = %.2e, radius = %.2e\n",
              r.iter, e.ll, dec, arma::max(arma::abs(e.grad)), lam.min(), Delta);
    }
    const bool curved = !neg && flat_g < opt.flat_tol;
    const arma::vec sn = (Q * un) / D;
    auto finish = [&](int code) {
      r.code = code;
      if (code == LIMIT) {
        r.dir = arma::mat(sn);
      } else if (code == FLAT) {
        r.dir.set_size(lam.n_elem, flat.size());
        for (arma::uword j = 0; j < flat.size(); ++j) r.dir.col(j) = Q.col(flat[j]) / D;
        // A long Newton step in the curved subspace: another parameter runs to its limit
        if (arma::max(arma::abs(sn)) > 0.05) {
          r.dir.insert_cols(r.dir.n_cols, sn);
          r.code = LIMIT;
        }
      }
    };
    if (curved && dec < opt.dec_tol) {
      if (!flat.empty()) { finish(FLAT); return r; }
      // A Newton step that stays long while the predicted gain is negligible means that a
      // parameter runs to its limit; at a regular maximum the next step is short
      if (arma::max(arma::abs(sn)) <= 0.05) {
        // One more full step: convergence is quadratic here, so it squares the remaining error
        const arma::vec cand = r.par + sn;
        const Eval t = f(cand, 2);
        if (t.valid && t.ll >= e.ll - e.noise - 1e-14 * std::abs(e.ll)) { r.par = cand; r.ev = t; }
        finish(OK);
        return r;
      }
      if (++n_limit >= 3) { finish(LIMIT); return r; }
    }
    if (Delta < 0.0) {
      Delta = arma::norm(g / arma::clamp(arma::abs(lam), 1e-2, arma::datum::inf));
      Delta = std::max(1.0, std::min(1e3, Delta));
    }

    const double noise = e.noise + 1e-14 * std::max(1.0, std::abs(e.ll));
    bool moved = false;
    double last_gain = 0.0;
    for (int k = 0; k < 60; ++k) {
      arma::vec u = tr_step(lam, g, Delta, opt.eig_tol);
      arma::vec s = (Q * u) / D;
      // Bound the change of each parameter: predictors act on an exponential scale
      const double cut = arma::min((8.0 + arma::abs(r.par)) / arma::clamp(arma::abs(s), 1e-300, arma::datum::inf));
      if (cut < 1.0) { s *= cut; u *= cut; }
      bool bound = false;
      if (B.C.n_rows > 0) {
        const arma::vec at = B.C * r.par, d = B.C * s;
        const double eps = 1e-12 * std::max(1e-3, arma::abs(d).max());
        double tmax = 1.0;
        for (arma::uword j = 0; j < d.n_elem; ++j) {
          if (std::abs(d[j]) <= eps) continue;
          const double t = std::max(0.0, ((d[j] > 0.0 ? B.hi[j] : B.lo[j]) - at[j]) / d[j]);
          if (t < tmax) { tmax = t; bound = true; r.row = j; r.upper = d[j] > 0.0; }
        }
        if (bound) {
          s *= tmax;
          u *= tmax;
          if (arma::max(arma::abs(s)) < 1e-10) { r.code = HITBOUND; return r; }
        }
      }
      const double pred = arma::dot(g, u) - 0.5 * arma::dot(u, lam % u);
      const double unorm = arma::norm(u);
      const arma::vec cand = r.par + s;
      const Eval t = f(cand, 0);
      if (!t.valid) {
        if (!t.range && stop_at_wall && ++n_wall >= 3) { r.code = HITWALL; return r; }
        Delta = 0.25 * unorm;
      } else {
        const double ared = t.ll - e.ll;
        const double rho = (ared + noise) / (pred + noise);
        const bool ok = rho > 1e-4 && ared > -noise;
        if (ok && rho > 0.75 && unorm > 0.99 * Delta) Delta = std::min(1e4, 2.5 * Delta);
        else if (!ok || rho < 0.25) Delta = 0.25 * unorm;
        // Poor agreement at a small radius: work with the pieces on both sides of the kinks. At a
        // kink the score of the current piece is not negligible.
        if (opt.kinks && rho < 0.1 && unorm < 0.5 && (neg || dec > opt.dec_tol)) {
          const Eval h = f(cand, 1);
          if (h.valid) {
            if (pieces.size() >= 6) pieces.erase(pieces.begin());
            pieces.push_back(Piece{cand, h.grad, h.ll, h.support});
          }
          double gain = 0.0;
          const arma::vec v = kink_step(pieces, r, lam, g, Q, D, gain);
          if (v.n_elem > 0) {
            if (std::abs(gain) < 1e-7) { r.decrement = std::abs(gain); r.code = KINK; return r; }
            const arma::vec cand2 = r.par + (Q * v) / D;
            const Eval t2 = f(cand2, 0);
            if (t2.valid && t2.ll > std::max(t.ll, e.ll) + std::max(1e-10, 0.05 * gain)) {
              Eval full = f(cand2, 2);
              if (full.valid) {
                Delta = std::max(Delta, arma::norm(v));
                last_gain = full.ll - e.ll;
                // The point left behind describes the piece it lies on
                pieces.push_back(Piece{r.par, e.grad, e.ll, e.support});
                r.par = cand2;
                r.ev = full;
                moved = true;
                break;
              }
            } else if (t2.valid) {
              const Eval h2 = f(cand2, 1);
              if (h2.valid) {
                if (pieces.size() >= 6) pieces.erase(pieces.begin());
                pieces.push_back(Piece{cand2, h2.grad, h2.ll, h2.support});
              }
            }
          }
        }
        if (ok) {
          Eval full = f(cand, 2);
          if (full.valid) {
            last_gain = ared;
            if (opt.kinks && !pieces.empty()) pieces.push_back(Piece{r.par, e.grad, e.ll, e.support});
            r.par = cand;
            r.ev = full;
            moved = true;
            if (bound) { r.code = HITBOUND; return r; }
            break;
          }
          Delta = 0.25 * unorm;
        }
      }
      if (arma::max(arma::abs(s)) < 1e-12) break;
    }
    while (pieces.size() > 6) pieces.erase(pieces.begin());
    // Ten consecutive negligible gains without meeting the test is a stall
    n_small = (moved && last_gain < 1e-9) ? n_small + 1 : 0;
    if (!moved || n_small >= 10) {
      if (curved && dec < 10.0 * opt.dec_tol + noise) finish(flat.empty() ? OK : FLAT);
      else r.code = STALL;
      return r;
    }
  }
  r.code = MAXIT;
  return r;
}

// Newton iterations under the predictor bounds, by an active set. Each active bound is an equality
// constraint: it is eliminated by expressing one parameter through the others, and the smooth
// problem is solved in the remaining ones. A bound is released when its multiplier has the wrong
// sign. A solution with active bounds has code LIMIT.
template <class F>
Fit bounded_phase(F f, const arma::vec& par0, const Options& opt, bool stop_at_wall, const Bounds& B) {
  const arma::uword p = par0.n_elem;
  std::vector<arma::uword> act;
  std::vector<double> side;
  std::vector<int> released(B.C.n_rows, 0);
  Fit out;
  out.par = par0;
  int used = 0;
  for (int round = 0; round < 40 + 4 * static_cast<int>(p); ++round) {
    // Reduced row echelon form of the active rows and basis N of the free parameters
    arma::mat R(act.size(), p);
    for (arma::uword i = 0; i < act.size(); ++i) R.row(i) = B.C.row(act[i]);
    std::vector<arma::uword> pivot;
    for (arma::uword i = 0; i < R.n_rows; ++i) {
      const arma::uword j = arma::abs(R.row(i)).index_max();
      R.row(i) /= R(i, j);
      for (arma::uword k = 0; k < R.n_rows; ++k) if (k != i) R.row(k) -= R(k, j) * R.row(i);
      pivot.push_back(j);
    }
    arma::mat N(p, p - act.size(), arma::fill::zeros);
    arma::uword c = 0;
    for (arma::uword l = 0; l < p; ++l) {
      if (std::find(pivot.begin(), pivot.end(), l) != pivot.end()) continue;
      N(l, c) = 1.0;
      for (arma::uword i = 0; i < pivot.size(); ++i) N(pivot[i], c) = -R(i, l);
      ++c;
    }

    const arma::vec base = out.par;
    Options o = opt;
    o.maxit = std::max(act.empty() ? 0 : 1, opt.maxit - used);
    Fit q;
    if (act.empty()) {
      q = tr_phase(f, base, o, stop_at_wall, B);
    } else {
      const arma::vec at = B.C * base;
      Bounds Z{B.C * N, B.lo - at, B.hi - at};
      Z.C.rows(arma::uvec(act)).zeros();
      auto fz = [&](const arma::vec& z, int order) {
        Eval e = f(base + N * z, order);
        if (e.valid && order >= 1) e.grad = N.t() * e.grad;
        if (e.valid && order >= 2) e.hess = N.t() * e.hess * N;
        return e;
      };
      if (N.n_cols > 0) {
        q = tr_phase(fz, arma::vec(N.n_cols, arma::fill::zeros), o, stop_at_wall, Z);
      } else {
        q.code = OK;
        q.iter = 0;
        q.decrement = 0.0;
      }
      q.par = (N.n_cols > 0) ? arma::vec(base + N * q.par) : base;
      if (q.dir.n_cols > 0) q.dir = N * q.dir;
      if (q.code != BADSTART) q.ev = f(q.par, 2);
    }
    used += q.iter;
    q.iter = used;
    const arma::uword row = q.row;
    const bool upper = q.upper;
    out = q;
    if (q.code == BADSTART) return out;
    if (q.code == HITBOUND) {
      if (used >= opt.maxit) { out.code = MAXIT; return out; }
      act.push_back(row);
      side.push_back(upper ? 1.0 : -1.0);
      continue;
    }
    if (act.empty()) return out;
    if (q.code == OK || q.code == FLAT || q.code == LIMIT || q.code == KINK) {
      // Multipliers: score = sum of lambda_i * (row i), with lambda_i pointing out of the domain
      const arma::mat A = B.C.rows(arma::uvec(act)).t();
      arma::vec lambda;
      if (arma::solve(lambda, A, out.ev.grad)) {
        lambda %= arma::vec(side);
        for (arma::uword i = 0; i < act.size(); ++i) if (released[act[i]] >= 2) lambda[i] = 0.0;
        const arma::uword worst = lambda.index_min();
        if (lambda[worst] < -1e-6 && used < opt.maxit) {
          ++released[act[worst]];
          act.erase(act.begin() + worst);
          side.erase(side.begin() + worst);
          continue;
        }
      }
      if (q.code != KINK) {
        // Moving a pivot parameter alone leaves the bound: these directions run to the limit
        arma::mat U(p, pivot.size(), arma::fill::zeros);
        for (arma::uword i = 0; i < pivot.size(); ++i) U.col(i) = B.C.row(act[i]).t();
        out.dir = (out.dir.n_cols > 0) ? arma::mat(arma::join_rows(U, out.dir)) : U;
        out.code = LIMIT;
        out.held = lambda.n_elem == act.size() && lambda.max() > 1e-4;
      }
    }
    return out;
  }
  out.code = STALL;
  return out;
}

// Squared norm of the shortest vector in the convex hull of the columns of G (Frank-Wolfe with
// exact line search and pairwise steps)
inline double hull_norm2(const arma::mat& G) {
  const arma::mat K = G.t() * G;
  arma::vec w(K.n_cols, arma::fill::zeros);
  w[arma::vec(K.diag()).index_min()] = 1.0;
  arma::vec Kw = K * w;
  for (int it = 0; it < 5000; ++it) {
    const arma::uword a = Kw.index_min();
    arma::uword b = a;
    for (arma::uword j = 0; j < w.n_elem; ++j) if (w[j] > 0.0 && Kw[j] > Kw[b]) b = j;
    const double gap = Kw[b] - Kw[a], curv = K(a, a) + K(b, b) - 2.0 * K(a, b);
    if (a == b || gap < 1e-12 || !(curv > 0.0)) break;
    const double t = std::min(w[b], gap / curv);
    w[a] += t;
    w[b] -= t;
    Kw += t * (K.col(a) - K.col(b));
  }
  return std::max(0.0, arma::dot(w, Kw));
}

// BFGS with a weak Wolfe line search, which also converges on nonsmooth functions (Lewis and
// Overton, 2013). It continues from a point where many support changes meet. At the end the
// scores in a small neighborhood are collected: when their convex hull contains a vector of
// negligible length the point is stationary in the sense of Clarke, and the code is KINK.
template <class F>
Fit nonsmooth_phase(F f, const Fit& start, const Bounds& B) {
  const arma::uword p = start.par.n_elem;
  Fit r = start;
  const arma::vec D = arma::sqrt(arma::clamp(arma::abs(start.ev.hess.diag()), 1e-6, arma::datum::inf));
  auto eval = [&](const arma::vec& z) {
    const arma::vec par = start.par + z / D, at = B.C * par;
    Eval e;
    if (arma::any(at < B.lo) || arma::any(at > B.hi)) return e;
    e = f(par, 1);
    if (e.valid) e.grad /= D;
    return e;
  };
  arma::vec z(p, arma::fill::zeros);
  arma::mat Hinv(p, p, arma::fill::eye);
  Eval cur = eval(z);
  if (!cur.valid) return r;
  int restarts = 0;
  for (int it = 0; it < 400; ++it) {
    Rcpp::checkUserInterrupt();
    arma::vec d = Hinv * cur.grad;
    double slope = arma::dot(cur.grad, d);
    if (!(slope > 0.0)) { Hinv.eye(); d = cur.grad; slope = arma::dot(d, d); }
    if (slope < 1e-14) break;
    double lo = 0.0, hi = arma::datum::inf, t = std::min(1.0, 2.0 / arma::norm(d));
    Eval next;
    bool ok = false;
    for (int k = 0; k < 50; ++k) {
      next = eval(z + t * d);
      if (!next.valid || next.ll < cur.ll + 1e-4 * t * slope) hi = t;
      else if (arma::dot(next.grad, d) > 0.5 * slope) { lo = t; ok = true; }
      else { ok = true; lo = t; break; }
      t = std::isfinite(hi) ? 0.5 * (lo + hi) : 2.0 * lo;
      if (std::isfinite(hi) && hi - lo < 1e-14) break;
    }
    if (!ok) {
      if (++restarts > 2) break;
      Hinv.eye();
      continue;
    }
    if (t != lo || !next.valid) { t = lo; next = eval(z + t * d); if (!next.valid) break; }
    const arma::vec s = t * d, y = cur.grad - next.grad;
    const double sy = arma::dot(s, y), gain = next.ll - cur.ll;
    z += s;
    cur = next;
    if (sy > 1e-14) {
      if (it == 0) Hinv *= sy / arma::dot(y, y);
      const arma::vec Hy = Hinv * y;
      Hinv += ((sy + arma::dot(y, Hy)) / (sy * sy)) * (s * s.t()) - (Hy * s.t() + s * Hy.t()) / sy;
    }
    if (gain < 1e-13 * std::max(1.0, std::abs(cur.ll)) && ++restarts > 5) break;
  }
  const arma::vec par = start.par + z / D;
  const Eval e = f(par, 2);
  if (!e.valid || e.ll < start.ev.ll) return r;
  r.par = par;
  r.ev = e;
  // Scores at fixed points around the solution, at three radii
  for (double radius : {1e-6, 1e-5, 1e-4}) {
    arma::mat G = cur.grad;
    arma::uword seed = 12345;
    for (arma::uword k = 0; k < 12 * p; ++k) {
      arma::vec h(p);
      for (arma::uword j = 0; j < p; ++j) {
        seed = (1103515245u * seed + 12345u) % 2147483648u;
        h[j] = static_cast<double>(seed) / 1073741824.0 - 1.0;
      }
      const Eval q = eval(z + radius * h);
      if (q.valid) G.insert_cols(G.n_cols, q.grad);
    }
    // Half the squared norm is the predicted gain in units of the information
    r.decrement = 0.5 * hull_norm2(G);
    if (r.decrement < 1e-6) { r.code = KINK; break; }
  }
  return r;
}

// Nonnegative least squares min |A x - b|, x >= 0 (Lawson and Hanson, 1974)
inline arma::vec nnls(const arma::mat& A, const arma::vec& b) {
  arma::vec x(A.n_cols, arma::fill::zeros);
  std::vector<arma::uword> P;
  const double tol = 1e-12 * std::max(1.0, arma::abs(A.t() * b).max());
  for (int it = 0; it < 100; ++it) {
    arma::vec w = A.t() * (b - A * x);
    for (arma::uword j : P) w[j] = -arma::datum::inf;
    const arma::uword enter = w.index_max();
    if (!(w[enter] > tol)) break;
    P.push_back(enter);
    while (!P.empty()) {
      const arma::uvec idx(P);
      arma::vec s;
      if (!arma::solve(s, A.cols(idx), b)) return x;
      if (s.min() > 0.0) { x.zeros(); x.elem(idx) = s; break; }
      double t = 1.0;
      for (arma::uword k = 0; k < s.n_elem; ++k) {
        if (s[k] <= 0.0) t = std::min(t, x[idx[k]] / (x[idx[k]] - s[k]));
      }
      for (arma::uword k = 0; k < s.n_elem; ++k) x[idx[k]] += t * (s[k] - x[idx[k]]);
      std::vector<arma::uword> keep;
      for (arma::uword j : P) { if (x[j] > 1e-15) keep.push_back(j); else x[j] = 0.0; }
      if (keep.size() == P.size()) return x;
      P = keep;
    }
  }
  return x;
}

// Largest scaled score along the walls at a point e of the barrier path; at is the evaluation with
// the barrier. The barrier curvature is large only across the active walls, which gives their
// normals; the score without the barrier is projected on the complement.
inline double tangential_score(const Eval& e, const Eval& at) {
  const arma::vec d = arma::sqrt(arma::clamp(arma::abs(e.hess.diag()), 1e-8, arma::datum::inf));
  arma::vec val;
  arma::mat vec;
  if (!e.valid || !arma::eig_sym(val, vec, arma::symmatu((e.hess - at.hess) / (d * d.t())))) {
    return arma::datum::inf;
  }
  const arma::mat T = vec.cols(arma::find(val < 1.0));
  if (T.n_cols == 0) return 0.0;
  return arma::max(arma::abs(T * (T.t() * (e.grad / d))));
}

// Full driver. G: Eval g(par, order, mu), where mu > 0 adds mu * sum(barrier(wall slack)).
// start_in is strictly inside the domain when it has walls.
template <class G>
Fit maximize(G g, const arma::vec& par0, const Options& opt, int nobs, const Bounds& B) {
  auto plain = [&](const arma::vec& p, int o) { return g(p, o, 0.0); };
  Fit r = bounded_phase(plain, par0, opt, opt.walls, B);
  if (r.code == STALL && opt.kinks) {
    for (int k = 0; k < 2 && r.code == STALL; ++k) {
      const double before = r.ev.ll;
      const int used = r.iter;
      r = nonsmooth_phase(plain, r, B);
      if (r.code == KINK || r.ev.ll < before + 1e-6) break;
      Fit q = bounded_phase(plain, r.par, opt, false, B);
      q.iter += used;
      if (q.ev.ll >= r.ev.ll) r = q;
    }
    return r;
  }
  if (r.code != HITWALL) return r;

  // Log-barrier path: follows the wall instead of shrinking the step against it.
  // Total barrier weight down to 1e-7, which bounds the log-likelihood given up on a wall.
  const double N = std::max(1, nobs);
  int used = r.iter;
  arma::vec start = g(r.par, 0, 1.0).valid ? r.par : par0;
  double ll_start = plain(start, 0).ll;
  Options bopt = opt;
  bopt.eig_tol = 1e-13;  // the curvature across an active wall is far larger than along it
  Fit b, p;
  // A large weight can push the path into the basin of a lower maximum. The path is then
  // followed again from the best point known, with smaller weights that stay closer to it.
  for (int round = 0; round < 5; ++round) {
    arma::vec par = start, drift(start.n_elem, arma::fill::zeros);
    double mu = std::pow(10.0, -std::min(round, 3)) / N;
    for (;; mu *= 0.1) {
      if (opt.trace) Rprintf("barrier weight = %.1e\n", mu * N);
      bopt.maxit = std::max(1, opt.maxit - used);
      bopt.dec_tol = std::max(opt.dec_tol, 0.05 * mu * N);
      const arma::vec last_par = par;
      b = bounded_phase([&](const arma::vec& q, int o) { return g(q, o, mu); }, par, bopt, false, B);
      used += b.iter;
      if (b.code == BADSTART) { b.par = par; b.code = STALL; }
      par = b.par;
      drift = par - last_par;
      if (b.code == MAXIT || b.code == STALL || mu * N < 2e-7) break;
    }
    const Eval at = g(par, 2, mu);
    b.ev = plain(par, 2);
    // The path is linear in the weight near its end, so its limit on the wall is extrapolated
    for (double t : {1.0, 0.999, 0.99, 0.9}) {
      const arma::vec lim = par + (t / 9.0) * drift;
      const Eval e = plain(lim, 2);
      if (e.valid && e.ll > b.ev.ll) { b.par = lim; b.ev = e; break; }
    }

    // An interior maximum needs no barrier
    Options popt = opt;
    popt.maxit = std::max(1, opt.maxit - used);
    p = bounded_phase(plain, par, popt, true, B);
    used += p.iter;
    p.iter = used;
    b.iter = used;
    const double ll_new = std::max(b.ev.ll, p.ev.ll);
    const bool interior = p.code == OK || p.code == FLAT || p.code == LIMIT;
    b.wall_score = at.valid ? tangential_score(plain(par, 2), at) : arma::datum::inf;
    const bool on_wall = (b.code == OK || b.code == FLAT || b.code == LIMIT) &&
                         at.valid && at.cmin < 1e-3 && at.nu > 0.0 &&
                         b.wall_score < opt.wall_tol;
    const bool lower = ll_new < ll_start - 1e-6;
    if (used >= opt.maxit) {
      if (p.code != OK) p.code = MAXIT;
      return p;
    }
    if (interior && !lower) return p;
    // First-order conditions on the wall: active slack and positive multiplier
    if (on_wall && !lower && p.ev.ll <= b.ev.ll + 1e-6) {
      b.code = WALL;
      b.wall_mult = at.nu;
      b.hess_wall = at.hess;
      return b;
    }
    if (p.ev.ll > ll_start) { start = p.par; ll_start = p.ev.ll; }
  }
  Fit& last = (p.ev.ll >= b.ev.ll) ? p : b;
  last.code = STALL;
  return last;
}

// The log-likelihood of counts is at most 0. A run that ends within 1e-5 of this supremum has
// reached it: the fitted distribution is degenerate and no parameter is identified.
inline void check_supremum(Fit& f) {
  if (f.ev.valid && (f.code == STALL || f.code == MAXIT) && f.ev.ll > -1e-5) {
    f.code = LIMIT;
    f.dir.eye(f.par.n_elem, f.par.n_elem);
  }
}

// Parameters with a loading on the flat or unbounded directions, and a minimal set whose removal
// leaves a nonsingular information matrix (Gaussian elimination with full pivoting)
inline void split_affected(const Fit& f, arma::uvec& affected, arma::uvec& dropped) {
  const arma::uword p = f.par.n_elem;
  affected.zeros(p);
  dropped.zeros(p);
  if (f.dir.n_cols == 0 || f.dir.n_rows != p) return;
  arma::mat V = f.dir;
  for (arma::uword j = 0; j < V.n_cols; ++j) {
    const double mx = arma::abs(V.col(j)).max();
    const double cut = (f.code == LIMIT) ? std::max(0.01, 1e-3 * mx) : 1e-3 * mx;
    affected.elem(arma::find(arma::abs(V.col(j)) > cut)).ones();
    if (mx > 0.0) V.col(j) /= mx;
  }
  for (arma::uword k = 0; k < V.n_cols; ++k) {
    const arma::mat rest = arma::abs(V.tail_cols(V.n_cols - k));
    const arma::uword at = rest.index_max(), i = at % p, j = at / p;
    if (!(rest(i, j) > 1e-10)) break;
    dropped[i] = 1;
    affected[i] = 1;
    V.swap_cols(k, k + j);
    for (arma::uword c = k + 1; c < V.n_cols; ++c) V.col(c) -= V.col(k) * (V(i, c) / V(i, k));
  }
}

// Wall barrier log(c / (1 + c)) of a slack c > 0 with its first two derivatives. It behaves as
// log(c) near the wall and is bounded, so it does not reward moving away from the wall.
struct Barrier {
  double v, d1, d2;
  explicit Barrier(double c) {
    const double a = 1.0 / c, b = 1.0 / (1.0 + c);
    v = -std::log1p(a);
    d1 = a - b;
    d2 = b * b - a * a;
  }
};

// Root mean square of each design column; 1 for a null column
inline arma::vec column_scale(const arma::mat& X) {
  arma::vec s = arma::sqrt(arma::mean(arma::square(X), 0)).t();
  s.elem(arma::find(s <= 0.0)).ones();
  return s;
}

} // namespace ltr

#endif
