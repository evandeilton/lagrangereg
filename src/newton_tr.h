#ifndef LAGRANGEREG_NEWTON_TR_H
#define LAGRANGEREG_NEWTON_TR_H

#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <vector>

// Trust-region Newton maximizer shared by the LKD and QPD-II engines.
// Parameters are expected on a common scale (design columns with unit root mean square).
namespace ltr {

// Least squares solution x of A x = b, of minimum norm when the columns of A are dependent
inline bool least_squares(arma::vec& x, const arma::mat& A, const arma::vec& b) {
  return arma::solve(x, A, b, arma::solve_opts::no_approx) || arma::solve(x, A, b, arma::solve_opts::force_approx);
}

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
  BELOW = 97,    // the run would end at or below a maximum that is known already
  HITBOUND = 98  // internal: the step ended on a predictor bound
};

struct Eval {
  bool valid = false;
  bool range = false;  // rejected because a predictor left its representable range
  double ll = -std::numeric_limits<double>::infinity();
  double noise = 0.0;  // rounding error of ll
  arma::vec grad;
  arma::mat hess;
  arma::mat kink;  // mean curvature of closely spaced kinks, which hess does not contain; empty without them
  double cmin = std::numeric_limits<double>::infinity();  // smallest wall slack
  double nu = 0.0;                                        // total wall multiplier
};

// Surfaces g_j = 0 on which a count enters the supports. With l0 the smooth log-likelihood without these
// counts, extended across the surfaces, l = l0 - sum_j c_j max(g_j, 0) to first order at g = 0, c_j > 0.
struct Surfaces {
  arma::vec g, c;
  arma::vec err;                  // rounding error of g_j
  arma::mat grad;                 // gradients of g_j in the parameters, one per column
  std::vector<arma::mat> hess;    // Hessians of g_j
  std::vector<std::pair<int, int>> id;  // group of equal observations and entering count
  double reach = arma::datum::inf;      // radius within which the list is complete

  arma::uword size() const { return g.n_elem; }
  Surfaces select(const std::vector<arma::uword>& j) const {
    Surfaces s;
    const arma::uvec at(j);
    s.g = g.elem(at);
    s.c = c.elem(at);
    s.err = err.elem(at);
    s.grad = grad.cols(at);
    for (arma::uword k : j) { s.hess.push_back(hess[k]); s.id.push_back(id[k]); }
    return s;
  }
  // The same in the coordinates z of par = base + N z
  void project(const arma::mat& N) {
    grad = N.t() * grad;
    for (arma::mat& h : hess) h = N.t() * h * N;
  }
};

// Access to the kinks of a log-likelihood
struct Kinks {
  // Surfaces with |g_j| <= radius |grad g_j / D|, whose kink is not negligible at the tolerance dec_tol.
  // With N, derivatives and D refer to the coordinates z of par = base + N z.
  std::function<Surfaces(const arma::vec& par, const arma::mat* N, const arma::vec& D, double radius)> near;
  // The surfaces `id` evaluated at another point
  std::function<Surfaces(const arma::vec& par, const std::vector<std::pair<int, int>>& id)> at;
  // The smooth log-likelihood l0 without the counts `id`, with derivatives up to `order`
  std::function<Eval(const arma::vec& par, const std::vector<std::pair<int, int>>& id, int order)> branch;
  bool active() const { return static_cast<bool>(near); }

  Kinks project(const arma::vec& base, const arma::mat& N) const {
    Kinks k;
    if (!active()) return k;
    const Kinks full = *this;
    k.near = [full, base, N](const arma::vec& z, const arma::mat*, const arma::vec& D, double radius) {
      return full.near(base + N * z, &N, D, radius);
    };
    k.at = [full, base, N](const arma::vec& z, const std::vector<std::pair<int, int>>& id) {
      Surfaces s = full.at(base + N * z, id);
      s.project(N);
      return s;
    };
    k.branch = [full, base, N](const arma::vec& z, const std::vector<std::pair<int, int>>& id, int order) {
      Eval e = full.branch(base + N * z, id, order);
      if (e.valid && order >= 1) e.grad = N.t() * e.grad;
      if (e.valid && order >= 2) e.hess = N.t() * e.hess * N;
      return e;
    };
    return k;
  }
};

// Admissible range of the linear predictors: lo <= C par <= hi, row by row
struct Bounds {
  arma::mat C;
  arma::vec lo, hi;
};

inline bool inside_bounds(const Bounds& B, const arma::vec& par) {
  if (B.C.n_rows == 0) return true;
  const arma::vec at = B.C * par;
  return !arma::any(at < B.lo) && !arma::any(at > B.hi);
}

struct Options {
  int maxit = 500;
  double dec_tol = 1e-9;   // predicted log-likelihood gain (half the squared Newton decrement)
  double known = -1e300;   // verified maximum from another start
  // Values of an interior maximum and of a supremum at a limit from other starts: a run that cannot end above them stops
  double top = -arma::datum::inf, top_limit = -arma::datum::inf;
  double wall_tol = 1e-3;  // scaled tangential score allowed at the end of a barrier path
  double flat_tol = 1e-6;  // scaled score allowed along directions without curvature
  double eig_tol = 1e-9;   // scaled eigenvalues below this value count as zero curvature
  bool direct = true;      // derivatives at trial points that are likely accepted; costly where a rejected one is expensive
  bool walls = false;      // the domain has walls reachable by the parameters
  Kinks kinks;             // support-change kinks of the log-likelihood, if any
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
  arma::uword normals = 0;  // leading columns of dir that are normals of active bounds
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

// Diagonal scaling of an information matrix A: A(i, j) / (D_i D_j) is bounded for every pair. The floor is
// the rounding level of the information; for a positive definite A, D is the square root of its diagonal.
inline arma::vec information_scale(const arma::mat& A) {
  const double floor2 = std::max(1e-13 * arma::abs(A.diag()).max(), 1e-13);
  arma::vec D2 = arma::clamp(arma::abs(A.diag()), floor2, arma::datum::inf);
  const arma::vec D1 = D2;
  for (arma::uword j = 0; j < A.n_cols; ++j)
    for (arma::uword i = 0; i < A.n_rows; ++i)
      if (i != j && D1[i] >= D1[j]) D2[j] = std::max(D2[j], A(i, j) * A(i, j) / D1[i]);
  return arma::sqrt(D2);
}

// Orthonormal bases of the column space of C and of its complement; FALSE when the columns are dependent
inline bool split_space(const arma::mat& C, arma::mat& Y, arma::mat& N) {
  const arma::uword p = C.n_rows, q = C.n_cols;
  if (q == 0) { Y.reset(); N.eye(p, p); return true; }
  if (q > p) return false;
  arma::mat Q, R;
  if (!arma::qr(Q, R, C)) return false;
  // Unit columns: a diagonal entry is the sine of the angle to the preceding ones. Below 1e-7 the
  // solutions keep fewer than the 9 digits asked of a position on the surfaces.
  if (arma::abs(arma::vec(arma::mat(R.rows(0, q - 1)).diag())).min() < 1e-7) return false;
  Y = Q.head_cols(q);
  N = (q < p) ? arma::mat(Q.tail_cols(p - q)) : arma::mat(p, 0);
  return true;
}

struct KinkStep {
  bool ok = false;
  arma::vec step;                // in units of 1 / D
  double value = 0.0;            // model of l at the end of the step minus l0 at its start
  std::vector<arma::uword> on;   // surfaces that hold the solution
};

// Maximizes the model q(d) = G'd - d'Ad/2 - sum_j c_j max(g_j + a_j'd, 0) over |d| <= radius, with G and
// -A the score and Hessian of l0. Each surface is below (term 0), above (linear term) or on (g_j + a_j'd
// = 0). The surfaces that hold a solution have multipliers lambda_j with
//   G - Ad - sum_{above} c_j a_j = sum_{on} lambda_j a_j,
// and it is a maximum when every lambda_j is in [0, c_j]: a negative one releases its surface to the side
// below, one larger than c_j to the side above. The bounds apply to each surface separately.
inline KinkStep kink_step(const Eval& l0, const Surfaces& S, const arma::vec& D, double radius) {
  using arma::uword;
  KinkStep out;
  const uword p = D.n_elem, k = S.size();
  arma::mat a(p, k);
  arma::vec len(k);
  for (uword j = 0; j < k; ++j) {
    a.col(j) = S.grad.col(j) / D;
    len[j] = arma::norm(a.col(j));
    if (!(len[j] > 0.0)) return out;
    a.col(j) /= len[j];
  }
  const arma::vec g = S.g / len, c = S.c % len, G = l0.grad / D;
  const arma::mat A = -0.5 * (l0.hess + l0.hess.t()) / (D * D.t());
  std::vector<int> state(k);
  for (uword j = 0; j < k; ++j) state[j] = (g[j] > 0.0) ? 1 : -1;
  arma::vec d(p, arma::fill::zeros);
  // Each pass moves one surface between the states; a cycle through ties ends at the limit
  for (uword it = 0; it < 50 + 10 * k; ++it) {
    std::vector<uword> on;
    arma::vec Gs = G;
    for (uword j = 0; j < k; ++j) {
      if (state[j] == 0) on.push_back(j);
      if (state[j] == 1) Gs -= c[j] * a.col(j);
    }
    arma::mat C(p, on.size()), Y, N;
    for (uword i = 0; i < on.size(); ++i) C.col(i) = a.col(on[i]);
    if (!split_space(C, Y, N)) return out;
    arma::vec target(p, arma::fill::zeros);
    if (!on.empty()) target = Y * arma::solve(arma::trimatl(arma::mat((Y.t() * C).t())), -g.elem(arma::uvec(on)));
    if (N.n_cols > 0) {
      arma::vec lam;
      arma::mat Q;
      if (!arma::eig_sym(lam, Q, arma::symmatu(N.t() * A * N))) return out;
      const double left = std::sqrt(std::max(1e-6 * radius * radius, radius * radius - arma::dot(target, target)));
      const arma::vec z = tr_step(lam, Q.t() * (N.t() * (Gs - A * target)), left, 1e-9);
      target += N * (Q * z);
    }
    // First surface crossed on the way to the target
    const arma::vec move = target - d, v = g + a.t() * d, slope = a.t() * move;
    double t = 1.0;
    uword hit = k;
    for (uword j = 0; j < k; ++j) {
      if (state[j] == 0 || state[j] * slope[j] >= 0.0) continue;
      const double tj = std::max(0.0, -v[j] / slope[j]);
      if (tj < t) { t = tj; hit = j; }
    }
    d += t * move;
    if (hit < k) {
      arma::vec rest = a.col(hit);
      if (Y.n_cols > 0) rest -= Y * (Y.t() * rest);
      // A surface parallel to those that hold the point is crossed, not added; the limit is above the
      // one of split_space, which then accepts the enlarged set
      state[hit] = (arma::norm(rest) > 1e-6) ? 0 : -state[hit];
      continue;
    }
    uword worst = k;
    if (!on.empty()) {
      const arma::vec res = Gs - A * d, w = arma::solve(arma::trimatu(arma::mat(Y.t() * C)), Y.t() * res);
      double most = 0.0;
      for (uword i = 0; i < on.size(); ++i) {
        const double excess = std::max(-w[i], w[i] - c[on[i]]);
        // Rounding of the multiplier
        if (excess > 1e-9 * (1.0 + std::abs(w[i])) && excess > most) {
          most = excess;
          worst = on[i];
          state[worst] = (w[i] < 0.0) ? -1 : 1;
        }
      }
      // Only the worst one is released
      for (uword i : on) if (i != worst) state[i] = 0;
    }
    if (worst < k) continue;
    out.ok = true;
    out.on = on;
    out.step = d;
    out.value = arma::dot(G, d) - 0.5 * arma::dot(d, A * d);
    for (uword j = 0; j < k; ++j) if (state[j] == 1) out.value -= c[j] * std::max(0.0, g[j] + arma::dot(a.col(j), d));
    return out;
  }
  return out;
}

// Distance kept from the surfaces that hold a maximum, on the side without the entering count, relative
// to the count m: a thousand times the rounding of g when the predictors are formed again from the reported
// coefficients. It costs lambda_j * 1e-12 * m in the log-likelihood. Other surfaces that meet within 1e-8
// standard errors of the point have it on either side: the cost is at most c_j |grad g_j / D| * 1e-8.
const double kKinkGap = 1e-12;

// The distance for each surface, at least 16 times the rounding of g, which is larger for steep predictors
inline arma::vec kink_gap(const Surfaces& S) {
  arma::vec gap(S.size());
  for (arma::uword j = 0; j < S.size(); ++j) gap[j] = std::max(kKinkGap * S.id[j].second, 16.0 * S.err[j]);
  return gap;
}

// Moves q to the surfaces `id`, on the side without the entering counts, by shortest steps in standard errors.
// With `row` the point is also kept at the value `end` of the predictor row'q, up to `slack`.
inline bool to_surfaces(const Kinks& kinks, const std::vector<std::pair<int, int>>& id, const arma::vec& D,
                        arma::vec& q, const arma::vec* row = nullptr, double end = 0.0, double slack = 0.0) {
  for (int it = 0; it < 20; ++it) {
    const Surfaces S = kinks.at(q, id);
    const arma::vec gap = kink_gap(S);
    arma::vec v = -(S.g + gap);
    if (!v.is_finite()) return false;
    bool done = !arma::any(arma::abs(v) > 0.5 * gap);
    arma::mat a = S.grad.each_col() / D;
    if (row != nullptr) {
      const double miss = end - arma::dot(*row, q);
      done = done && std::abs(miss) <= slack;
      a.insert_cols(0, *row / D);
      v.insert_rows(0, arma::vec(1).fill(miss));
    }
    if (done) return true;
    const arma::vec len = arma::sqrt(arma::sum(arma::square(a), 0)).t();
    if (!(len.min() > 0.0)) return false;
    a.each_row() /= len.t();
    v /= len;
    arma::mat Y, N;
    if (!split_space(a, Y, N)) return false;
    const arma::vec d = Y * arma::solve(arma::trimatl(arma::mat((Y.t() * a).t())), v);
    // Far from the surfaces the linearization is of no use
    if (!d.is_finite() || arma::norm(d) > 10.0) return false;
    q += d / D;
  }
  return false;
}

// The point where the segment from `par` along `step` meets a predictor bound, moved within that bound to
// the surfaces `id`. The distance kept from the bound is above its rounding error, and tr_phase takes it as
// zero. FALSE when there is no such point.
inline bool kink_at_bound(const Kinks& kinks, const std::vector<std::pair<int, int>>& id, const arma::vec& D,
                          const Bounds& B, const arma::vec& par, const arma::vec& step, arma::vec& out) {
  const arma::vec at = B.C * par, to = B.C * step;
  double t = 1.0, end = 0.0, slack = 0.0;
  arma::uword j = B.C.n_rows;
  for (arma::uword i = 0; i < to.n_elem; ++i) {
    if (to[i] == 0.0) continue;
    const double side = to[i] > 0.0 ? 1.0 : -1.0, lim = to[i] > 0.0 ? B.hi[i] : B.lo[i];
    const double ti = std::max(0.0, (lim - at[i]) / to[i]);
    if (ti < t) {
      t = ti;
      j = i;
      slack = 0.5e-13 * std::max(1.0, std::abs(lim));
      end = lim - 2.0 * side * slack;
    }
  }
  if (j == B.C.n_rows) return false;
  const arma::vec row = B.C.row(j).t();
  arma::vec q = par + t * step;
  if (!to_surfaces(kinks, id, D, q, &row, end, slack) || !inside_bounds(B, q)) return false;
  out = q;
  return true;
}

// Minimizer of |T lambda - h| over 0 <= lambda <= c, by cyclic coordinate descent. The minimum is
// unique in T lambda, not in lambda when the columns of T are dependent.
inline arma::vec box_multipliers(const arma::mat& T, const arma::vec& h, const arma::vec& c, arma::vec lambda) {
  lambda = arma::max(arma::zeros(c.n_elem), arma::min(lambda, c));
  arma::vec res = h - T * lambda;
  const arma::vec sq = arma::sum(arma::square(T), 0).t();
  for (int sweep = 0; sweep < 2000; ++sweep) {
    double change = 0.0;
    for (arma::uword j = 0; j < c.n_elem; ++j) {
      if (!(sq[j] > 0.0)) continue;
      const double v = std::max(0.0, std::min(c[j], lambda[j] + arma::dot(T.col(j), res) / sq[j]));
      const double d = v - lambda[j];
      if (d == 0.0) continue;
      res -= d * T.col(j);
      lambda[j] = v;
      change = std::max(change, std::abs(d) * std::sqrt(sq[j]));
    }
    if (change < 1e-12 * (1.0 + arma::norm(h))) break;
  }
  return lambda;
}

// Trust-region Newton iterations for a maximum of l0 on the surfaces `id`, which have independent
// gradients, started at r.par. The result is accepted, with code KINK or FLAT, only if it satisfies the
// conditions for a local maximum of l at a kink, over all the surfaces that meet at the point:
//   grad l0 = sum_j lambda_j grad g_j with 0 <= lambda_j <= c_j for each j, and the Hessian of
//   l0 - sum_j lambda_j g_j negative semidefinite on the directions tangent to all surfaces. A zero
//   eigenvalue means that the parameters are not identified along the surfaces.
template <class F>
bool settle_on_kink(F f, Fit& r, const std::vector<std::pair<int, int>>& id, const Options& opt, const Bounds& B) {
  arma::vec par = r.par, D = information_scale(-0.5 * (r.ev.hess + r.ev.hess.t()));
  const double tol = std::sqrt(2.0 * opt.dec_tol);  // scaled score whose predicted gain is dec_tol
  const arma::uword q = id.size();
  // State at the last accepted point; the radius is in standard errors
  arma::vec par0, w0, step0;
  double L0 = 0.0, pred0 = 0.0, normal0 = 0.0, radius = 2.0, best = arma::datum::inf;
  int slow = 0;
  // Without a verified maximum, r moves to the last accepted point when l is larger there. The steps follow
  // the tangents of the surfaces, so that point is first moved to the surfaces themselves.
  const auto leave = [&]() {
    if (par0.n_elem == 0) return false;
    arma::vec on = par0;
    if (to_surfaces(opt.kinks, id, D, on) && inside_bounds(B, on)) par0 = on;
    // The value first: far from the data the derivatives can take many more terms
    if (!(f(par0, 0).ll > r.ev.ll + 1e-10)) return false;
    const Eval e = f(par0, 2);
    if (e.valid && e.ll > r.ev.ll) { r.par = par0; r.ev = e; }
    return false;
  };
  for (int it = 0; it < 40 && r.iter < opt.maxit; ++it, ++r.iter) {
    // Other surfaces through the same point, up to ten times the accuracy asked of its position
    std::vector<std::pair<int, int>> all = id;
    const Surfaces close = opt.kinks.near(par, nullptr, D, 1e-8);
    for (const auto& k : close.id) if (std::find(id.begin(), id.end(), k) == id.end()) all.push_back(k);
    const Surfaces S = opt.kinks.at(par, all);
    // Agreement of the Lagrangian l0 - sum_j lambda_j g_j with its quadratic model over the last step
    double rise = 0.0;
    const auto agrees = [&](const Eval& e) {
      if (!e.valid || it == 0) return e.valid;
      rise = e.ll - arma::dot(w0, S.g.head(q)) - L0;
      const double noise = e.noise + 1e-14 * std::max(1.0, std::abs(e.ll));
      return rise >= normal0 - std::abs(normal0) + 0.1 * (pred0 - normal0) - noise;
    };
    // The value first: a step far from the data is refused without its derivatives
    Eval b;
    bool good = it == 0 || agrees(opt.kinks.branch(par, all, 0));
    if (good) {
      b = opt.kinks.branch(par, all, 2);
      good = agrees(b);
    }
    if (good && it > 0 && rise > 0.75 * pred0 && arma::norm(step0) > 0.99 * radius) radius *= 4.0;
    if (!good) {
      if (it == 0 || radius < 1e-6) return leave();
      radius = 0.25 * std::min(radius, arma::norm(step0));
      step0 *= 0.25;
      pred0 *= 0.25;
      normal0 *= 0.25;
      par = par0 + step0 / D;
      continue;
    }
    D = information_scale(-0.5 * (b.hess + b.hess.t()));
    arma::mat a = S.grad.each_col() / D;
    const arma::vec len = arma::sqrt(arma::sum(arma::square(a), 0)).t();
    if (!(len.min() > 0.0)) return leave();
    a.each_row() /= len.t();
    arma::mat Y, N;
    if (!split_space(a.head_cols(q), Y, N)) return leave();
    const arma::mat T = Y.t() * a;
    const arma::vec G = b.grad / D, c = S.c % len, h = Y.t() * G;
    arma::vec w(all.size(), arma::fill::zeros);
    w.head(q) = arma::solve(arma::trimatu(arma::mat(T.head_cols(q))), h);
    if (all.size() > q) w = box_multipliers(T, h, c, w);
    arma::mat A = -0.5 * (b.hess + b.hess.t());
    for (arma::uword j = 0; j < all.size(); ++j) A += (w[j] / len[j]) * S.hess[j];
    A /= D * D.t();
    const arma::vec gap = kink_gap(S).head(q);
    arma::vec dn = Y * arma::solve(arma::trimatl(arma::mat(T.head_cols(q).t())), -(S.g.head(q) + gap) / len.head(q));
    if (!dn.is_finite()) return leave();
    const double off = arma::norm(dn);
    if (off > 2.0) dn *= 2.0 / off;
    double dec = 0.0, lowest = 0.0;
    arma::vec dt(par.n_elem, arma::fill::zeros);
    if (N.n_cols > 0) {
      arma::vec lam;
      arma::mat Q;
      if (!arma::eig_sym(lam, Q, arma::symmatu(N.t() * A * N))) return leave();
      lowest = lam.min();
      arma::vec u = Q.t() * (N.t() * (G - A * dn));
      for (arma::uword j = 0; j < u.n_elem; ++j) {
        // Without curvature the score must vanish
        dec += 0.5 * u[j] * u[j] / ((std::abs(lam[j]) <= opt.eig_tol) ? 1.0 : std::abs(lam[j]));
        // The point is not moved along a direction with neither curvature nor score
        if (std::abs(lam[j]) <= opt.eig_tol && std::abs(u[j]) < tol) { u[j] = 0.0; lam[j] = 1.0; }
      }
      if (dec > 0.0) dt = N * (Q * tr_step(lam, u, radius, opt.eig_tol));
    }
    // The predictors act on an exponential scale: no parameter moves by more than 2 at once
    const double cut = arma::abs(dt / D).max();
    if (cut > 2.0) dt *= 2.0 / cut;
    const arma::vec d = dn + dt;
    if (!d.is_finite()) return leave();
    // At 1e-9 standard errors from the surfaces the first-order error of l is below dec_tol while
    // the scaled multipliers are of order 1
    if (dec < opt.dec_tol && off < 1e-9) {
      if (lowest < -opt.eig_tol) {
        // A saddle on the surfaces: the step along the negative curvature goes on
        if (0.5 * std::abs(lowest) * radius * radius < opt.dec_tol) return leave();
      } else {
        if (arma::norm(T * w - h) > tol) return leave();
        for (arma::uword j = 0; j < all.size(); ++j) if (w[j] < -tol || w[j] > c[j] + tol) return leave();
        // The components of the other surfaces across the tangent space vanish with their multipliers
        if (arma::norm(N.t() * (G - a * w)) > tol + 1e-6 * arma::norm(G)) return leave();
        // The last step gains less than dec_tol: it is left out where it crosses a predictor bound
        const arma::vec last = par + d / D;
        if (inside_bounds(B, last)) par = last;
        else if (!inside_bounds(B, par)) return leave();
        Eval e = f(par, 2);
        if (!e.valid || e.ll < r.ev.ll - e.noise - 1e-9) {
          // Along directions of little curvature the last step can be long enough to leave curved surfaces
          if (!to_surfaces(opt.kinks, id, D, par) || !inside_bounds(B, par)) return leave();
          e = f(par, 2);
          if (!e.valid || e.ll < r.ev.ll - e.noise - 1e-9) return leave();
        }
        r.par = par;
        r.ev = e;
        r.decrement = dec;
        r.code = KINK;
        // With zero multipliers the point is stationary for l0. If a ridge of l0 passes through it, the
        // point is one of a set of smooth stationary points: the information is singular.
        if (w.max() <= tol) {
          arma::vec lam;
          arma::mat Q;
          if (arma::eig_sym(lam, Q, arma::symmatu(A)) && std::abs(lam.min()) <= opt.eig_tol) {
            r.code = FLAT;
            r.dir = Q.cols(arma::find(lam <= opt.eig_tol)).eval().each_col() / D;
          }
        }
        return true;
      }
    }
    // Newton steps contract near a regular maximum. When neither the predicted gain nor the distance
    // to the surfaces halves in eight accepted steps, the point is not one.
    const double left = dec + off * off;
    if (left < 0.5 * best) { best = left; slow = 0; } else if (++slow >= 8) return leave();
    // A multiplier outside its interval by its whole length: the maximum is off the surfaces
    for (arma::uword j = 0; j < q; ++j) if (it >= 3 && (w[j] < -c[j] || w[j] > 2.0 * c[j])) return leave();
    par0 = par;
    w0 = w.head(q) / len.head(q);
    L0 = b.ll - arma::dot(w0, S.g.head(q));
    const arma::vec slope = G - a.head_cols(q) * w.head(q);
    normal0 = arma::dot(slope, dn) - 0.5 * arma::dot(dn, A * dn);
    pred0 = arma::dot(slope, d) - 0.5 * arma::dot(d, A * d);
    step0 = d;
    par = par0 + d / D;
    if (!inside_bounds(B, par)) {
      // The surfaces run to a predictor bound: bounded_phase continues from their intersection with it
      arma::vec edge;
      if (kink_at_bound(opt.kinks, id, D, B, par0, d / D, edge)) par0 = edge;
      return leave();
    }
  }
  return leave();
}

// Sets of surfaces along which no point better than the current one was found
using KinkSets = std::vector<std::vector<std::pair<int, int>>>;

// Kink step at the point r for surfaces within `radius`: `cand` receives the point that maximizes the
// model and `gain` its predicted gain. When the surfaces that hold it also hold a maximum of l nearby,
// r becomes that maximum, with code KINK.
template <class F>
bool try_kinks(F f, Fit& r, double radius, const Options& opt, const Bounds& B, arma::vec& cand, double& gain,
               KinkSets* tried = nullptr) {
  cand.reset();
  const arma::vec D = information_scale(-0.5 * (r.ev.hess + r.ev.hess.t()));
  const Surfaces S = opt.kinks.near(r.par, nullptr, D, radius);
  const Eval b = opt.kinks.branch(r.par, S.id, 2);
  if (!b.valid) return false;
  const KinkStep k = kink_step(b, S, D, std::min(radius, S.reach));
  if (!k.ok) return false;
  cand = r.par + k.step / D;
  gain = b.ll + k.value - r.ev.ll;
  if (k.on.empty()) return false;
  Fit q = r;
  q.par = cand;  // q.ev stays at r: the result may not be below it
  const Surfaces on = S.select(k.on);
  const std::vector<std::pair<int, int>> id = on.id;
  if (!inside_bounds(B, cand)) {
    // Without information on a parameter at its bound the candidate can be beyond it. A point that already
    // is on the surfaces, up to 1e-6 standard errors, is verified where it is.
    const arma::vec len = arma::sqrt(arma::sum(arma::square(arma::mat(on.grad.each_col() / D)), 0)).t();
    if (arma::all(arma::abs(on.g + kink_gap(on)) < 1e-6 * len)) {
      Fit here = r;
      if (settle_on_kink(f, here, id, opt, B)) { r = here; return true; }
    }
  }
  if (tried != nullptr && std::find(tried->begin(), tried->end(), id) != tried->end()) return false;
  const bool done = settle_on_kink(f, q, id, opt, B);
  if (done) { r = q; return true; }
  r.iter = q.iter;
  if (q.ev.ll > r.ev.ll) {
    cand = q.par;
    gain = q.ev.ll - r.ev.ll;
  } else if (tried != nullptr) {
    tried->push_back(id);
  }
  return false;
}

// Code of a maximum of the log-likelihood with the mean curvature of its closely spaced kinks. The smooth piece
// that holds it need not have a maximum there: where its own Hessian is not negative definite, or its Newton
// step still predicts a gain, the maximum is held by the kinks around it.
inline int piece_code(const Eval& e, const Options& opt, double tol) {
  if (e.kink.n_elem == 0) return OK;
  const arma::mat A = -0.5 * (e.hess + e.hess.t());
  const arma::vec D = information_scale(A);
  arma::vec lam;
  arma::mat Q;
  if (!arma::eig_sym(lam, Q, arma::symmatu(A / (D * D.t()))) || lam.min() <= opt.eig_tol) return KINK;
  const arma::vec g = Q.t() * (e.grad / D);
  return (0.5 * arma::accu(arma::square(g) / lam) < tol) ? OK : KINK;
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
  int n_wall = 0, n_small = 0, n_limit = 0, n_kink = 0, n_ok = 0, n_piece = 0;
  bool full_step = false;  // the last iteration took its first trial point
  double mark = r.ev.ll;      // log-likelihood 10 iterations ago

  for (r.iter = 0; r.iter < opt.maxit; ++r.iter) {
    Rcpp::checkUserInterrupt();
    const Eval& e = r.ev;
    arma::mat A = -0.5 * (e.hess + e.hess.t());
    if (e.kink.n_elem > 0) A += e.kink;
    const arma::vec D = information_scale(A);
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
    // Tolerance for negative eigenvalues only; positive ones count as zero below eig_tol.
    // Along a curved ridge a zero eigenvalue is moved by the score times the curvature of the ridge, of
    // the order of 1 in the predictors
    const double zero = opt.eig_tol + ((arma::norm(g) < opt.flat_tol) ?
      std::min(1e-5, 10.0 * arma::abs(e.grad).max() / std::pow(D.min(), 2)) : 0.0);
    for (arma::uword j = 0; j < lam.n_elem; ++j) {
      if (lam[j] < -zero) {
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
      // Differences below the rounding error of the log-likelihood do not count
      if (code == OK) code = piece_code(r.ev, opt, 10.0 * opt.dec_tol + r.ev.noise);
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
    // Short steps along a curved ridge: a run that stays below a known maximum at ten times its rate, up to the last
    // iteration, stops
    if (r.iter > 0 && r.iter % 10 == 0) {
      if (r.iter > 20 && !opt.kinks.active() &&
          e.ll + (e.ll - mark) * (opt.maxit - r.iter) < std::max(opt.top, opt.top_limit)) {
        r.code = BELOW;
        return r;
      }
      mark = e.ll;
    }
    if (curved && flat.empty() && dec < 1e-6) {
      // With a short step the remaining gain is the predicted one. It is twice as large where a parameter runs to its
      // limit, with a log-likelihood that approaches its supremum exponentially
      const bool near = arma::max(arma::abs(sn)) <= 0.05;
      const double end = e.ll + (near ? 1.0 : 2.0) * dec, top = std::max(opt.top, opt.top_limit);
      // A lower maximum next to kinks is left only if it is the known one: the predicted gain does not cover them
      if (end <= (near ? opt.top : opt.top_limit) + 1e-8 + (near ? 0.0 : 0.2 * dec) &&
          (!opt.kinks.active() || end > top - 1e-6)) {
        r.code = BELOW;
        return r;
      }
    }
    if (curved && dec < opt.dec_tol) {
      if (!flat.empty()) { finish(FLAT); return r; }
      // A Newton step that stays long while the predicted gain is negligible means that a
      // parameter runs to its limit; at a regular maximum the next step is short
      if (arma::max(arma::abs(sn)) <= 0.05) {
        // One more full step: convergence is quadratic here, so it squares the remaining error
        const arma::vec cand = r.par + sn;
        const Eval t = f(cand, 2);
        if (t.valid && t.ll >= e.ll - e.noise - 1e-14 * std::abs(e.ll)) { r.par = cand; r.ev = t; }
        // Between closely spaced kinks the score of the piece itself decreases with further steps
        if (r.ev.kink.n_elem > 0 && ++n_piece < 5 && piece_code(r.ev, opt, opt.dec_tol) == KINK) continue;
        // Near a ridge of the truncated log-likelihood the smallest eigenvalue vanishes only in the
        // limit: the iterations go on while it falls
        if (opt.kinks.active() && r.par.is_finite() && ++n_ok < 20) {
          arma::mat At = -0.5 * (r.ev.hess + r.ev.hess.t());
          if (r.ev.kink.n_elem > 0) At += r.ev.kink;
          const arma::vec Dt = information_scale(At);
          arma::vec now;
          if (arma::eig_sym(now, arma::symmatu(At / (Dt * Dt.t()))) && now.min() < 0.5 * lam.min()) continue;
        }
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
      // Where trial points are being accepted the derivatives are formed at once
      const bool direct = opt.direct && full_step && k == 0;
      Eval t = f(cand, direct ? 2 : 0);
      const bool has_hess = direct && t.valid;
      if (direct && !t.valid && !t.range) t = f(cand, 0);
      if (!t.valid) {
        if (!t.range && stop_at_wall && ++n_wall >= 3) { r.code = HITWALL; return r; }
        Delta = 0.25 * unorm;
      } else {
        const double ared = t.ll - e.ll;
        const double rho = (ared + noise) / (pred + noise);
        const bool ok = rho > 1e-4 && ared > -noise;
        if (ok && rho > 0.75 && unorm > 0.99 * Delta) Delta = std::min(1e4, 2.5 * Delta);
        else if (!ok || rho < 0.25) Delta = 0.25 * unorm;
        // Poor agreement at a small radius: model the kinks within reach. At a kink the score of the
        // current piece is not negligible.
        if (opt.kinks.active() && rho < 0.1 && unorm < 0.5 && (neg || dec > opt.dec_tol)) {
          arma::vec cand2;
          double gain = 0.0;
          if (try_kinks(f, r, 2.0 * unorm, opt, B, cand2, gain)) return r;
          // Many short steps along kinks: kink_phase takes longer ones. The limit affects time only up to
          // the choice among local maxima.
          if (++n_kink > 10) { r.code = STALL; return r; }
          if (cand2.n_elem > 0 && inside_bounds(B, cand2)) {
            const Eval t2 = f(cand2, 0);
            if (t2.valid && t2.ll > std::max(t.ll, e.ll) + std::max(1e-10, 0.05 * gain)) {
              const Eval full = f(cand2, 2);
              if (full.valid) {
                Delta = std::max(Delta, unorm);
                last_gain = full.ll - e.ll;
                r.par = cand2;
                r.ev = full;
                moved = true;
                full_step = false;
                break;
              }
            }
          }
        }
        if (ok) {
          const Eval full = has_hess ? t : f(cand, 2);
          if (full.valid) {
            full_step = k == 0;
            last_gain = ared;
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
    // Ten consecutive negligible gains without meeting the test is a stall. A gain below the rounding error of the
    // log-likelihood is negligible where the predicted gain is too and no parameter runs to its limit
    const bool rounding = curved && dec < noise && arma::max(arma::abs(sn)) <= 0.05;
    n_small = (moved && last_gain < (rounding ? noise : 1e-9)) ? n_small + 1 : 0;
    if (!moved) full_step = false;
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
    // The release of an active bound can raise the log-likelihood further
    if (!act.empty()) o.top = o.top_limit = -arma::datum::inf;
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
        if (e.valid && order >= 2) {
          e.hess = N.t() * e.hess * N;
          if (e.kink.n_elem > 0) e.kink = N.t() * e.kink * N;
        }
        return e;
      };
      if (N.n_cols > 0) {
        o.kinks = opt.kinks.project(base, N);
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
      if (least_squares(lambda, A, out.ev.grad)) {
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
        out.normals = U.n_cols;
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
// negligible length the point is stationary in the sense of Clarke. It is a maximum only if
// the surfaces that hold it are identified (kink_phase).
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
      if (!least_squares(s, A.cols(idx), b)) return x;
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

// Trust-region steps on the model with kinks, from a point where the smooth iterations stopped. It
// ends with code KINK at a verified maximum on surfaces, and with code STALL otherwise.
template <class F>
void kink_phase(F f, Fit& r, const Options& opt, const Bounds& B) {
  r.code = STALL;
  double radius = 0.1;
  KinkSets tried;
  // Failures alone end after 14 reductions of the radius; the limit bounds a sequence of small rises
  for (int it = 0; it < 60 && radius > 1e-8 && r.iter < opt.maxit; ++it) {
    Rcpp::checkUserInterrupt();
    arma::vec cand;
    double gain = 0.0;
    Fit q = r;
    if (try_kinks(f, q, radius, opt, B, cand, gain, &tried)) { r = q; return; }
    r.iter = q.iter;
    if (cand.n_elem == 0 || !inside_bounds(B, cand)) { radius *= 0.25; continue; }
    const double rise = f(cand, 0).ll - r.ev.ll;
    // A rise below the resolution of the log-likelihood is not progress
    if (!(rise > 1e-10 && rise > 0.1 * gain)) { radius *= 0.25; continue; }
    const Eval e = f(cand, 2);
    if (!e.valid) { radius *= 0.25; continue; }
    if (rise > 0.75 * gain) radius = std::min(1.0, 2.0 * radius);
    r.par = cand;
    r.ev = e;
    ++r.iter;
    tried.clear();
  }
}

// Full driver. G: Eval g(par, order, mu), where mu > 0 adds mu * sum(barrier(wall slack)).
// start_in is strictly inside the domain when it has walls.
template <class G>
Fit maximize(G g, const arma::vec& par0, const Options& opt, int nobs, const Bounds& B) {
  auto plain = [&](const arma::vec& p, int o) { return g(p, o, 0.0); };
  Fit r = bounded_phase(plain, par0, opt, opt.walls, B);
  if (r.code == STALL && opt.kinks.active()) {
    // A stall next to a kink. The model with kinks finds its maximum when few surfaces meet, and the
    // nonsmooth iterations approach it when there are many. Each result is a new start for the smooth
    // iterations, which verify a stationary point off the surfaces. A stall within 1e-4 below a verified
    // maximum of another start is on the way to that value: the slow phases are left out.
    if (r.ev.ll <= opt.known && r.ev.ll > opt.known - 1e-4) return r;
    for (int k = 0; k < 3 && r.code == STALL; ++k) {
      const double before = r.ev.ll;
      if (k > 0) r = nonsmooth_phase(plain, r, B);
      if (r.ev.valid) kink_phase(plain, r, opt, B);
      if (r.code == KINK || r.code == FLAT) break;
      Fit q = bounded_phase(plain, r.par, opt, false, B);
      q.iter += r.iter;
      if (q.ev.valid && q.ev.ll >= r.ev.ll - 1e-10) r = q;
      if (k > 0 && r.ev.ll < before + 1e-6) break;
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
  bopt.top = bopt.top_limit = -arma::datum::inf;
  bopt.eig_tol = 1e-13;  // the curvature across an active wall is far larger than along it
  Fit b, p;
  // A large weight can push the path into the basin of a lower maximum. The path is then
  // followed again from the best point known, with smaller weights that stay closer to it.
  for (int round = 0; round < 5; ++round) {
    arma::vec par = start, drift(start.n_elem, arma::fill::zeros);
    double mu = std::pow(10.0, -std::min(round, 3)) / N;
    for (;; mu *= 0.1) {
      if (opt.trace) Rprintf("barrier weight = %.1e\n", mu * N);
      bopt.dec_tol = std::max(opt.dec_tol, 0.05 * mu * N);
      const arma::vec last_par = par;
      const double top = std::max(opt.top, opt.top_limit);
      double mark = plain(par, 0).ll;
      for (arma::vec from = par;; from = b.par) {
        const int left = std::max(1, opt.maxit - used);
        // With a known maximum, a run that stays below it at ten times its rate stops, as in the smooth iterations
        bopt.maxit = std::isfinite(top) ? std::min(left, 40) : left;
        b = bounded_phase([&](const arma::vec& q, int o) { return g(q, o, mu); }, from, bopt, false, B);
        used += b.iter;
        if (b.code != MAXIT || used >= opt.maxit) break;
        const double now = plain(b.par, 0).ll;
        if (now + 10.0 * std::max(0.0, now - mark) / 40.0 * (opt.maxit - used) < top) {
          b.ev = plain(b.par, 2);
          b.code = BELOW;
          b.iter = used;
          return b;
        }
        mark = now;
      }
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
    popt.top = popt.top_limit = -arma::datum::inf;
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
// leaves a nonsingular information matrix (Gaussian elimination with full pivoting).
// With `first >= 0` that parameter is the first one removed when it is affected.
inline void split_affected(const Fit& f, arma::uvec& affected, arma::uvec& dropped, int first = -1) {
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
  const bool forced = first >= 0 && static_cast<arma::uword>(first) < p && affected[first] == 1;
  for (arma::uword k = 0; k < V.n_cols; ++k) {
    const arma::mat rest = arma::abs(V.tail_cols(V.n_cols - k));
    arma::uword at = rest.index_max();
    // The forced pivot takes the column where that parameter loads most
    if (k == 0 && forced) at = rest.row(first).index_max() * p + first;
    const arma::uword i = at % p, j = at / p;
    if (!(rest(i, j) > 1e-10)) break;
    dropped[i] = 1;
    affected[i] = 1;
    V.swap_cols(k, k + j);
    for (arma::uword c = k + 1; c < V.n_cols; ++c) V.col(c) -= V.col(k) * (V(i, c) / V(i, k));
  }
}

// Parameters not identified at a point with singular information. A parameter is identified when its
// coordinate vector is orthogonal to the null space of the information. The loadings are compared in units
// of standard errors: an eigenvalue accepted as zero is below 1e-5, and the others are far larger, so the
// computed null vectors are accurate to about 1e-4.
inline arma::uvec unidentified(const Fit& f) {
  arma::mat V = f.dir;
  V.each_col() %= information_scale(-0.5 * (f.ev.hess + f.ev.hess.t()));
  for (arma::uword j = 0; j < V.n_cols; ++j) V.col(j) /= std::max(arma::norm(V.col(j)), 1e-300);
  const arma::vec most = arma::max(arma::abs(V), 1);
  return arma::conv_to<arma::uvec>::from(most > 1e-4);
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

// Basis of the directions in which a solution on predictor bounds is a regular maximum: they are tangent to
// the active bounds, and one parameter is held for each flat direction. Unlike a set of parameters held
// fixed, the tangent space does not depend on the origins of the covariates. Empty without active bounds.
inline arma::mat free_directions(const Fit& f) {
  const arma::uword p = f.par.n_elem;
  if (f.code != LIMIT || f.normals == 0 || f.dir.n_rows != p) return arma::mat();
  arma::mat K = f.dir.head_cols(f.normals);
  if (f.dir.n_cols > f.normals) {
    Fit flat = f;
    flat.dir = f.dir.tail_cols(f.dir.n_cols - f.normals);
    arma::uvec affected, held;
    split_affected(flat, affected, held);
    const arma::mat I(p, p, arma::fill::eye);
    K = arma::join_rows(K, I.cols(arma::find(held)));
  }
  return arma::null(K.t());
}

// Root mean square of each design column; 1 for a null column
inline arma::vec column_scale(const arma::mat& X) {
  arma::vec s = arma::sqrt(arma::mean(arma::square(X), 0)).t();
  s.elem(arma::find(s <= 0.0)).ones();
  return s;
}

} // namespace ltr

#endif
