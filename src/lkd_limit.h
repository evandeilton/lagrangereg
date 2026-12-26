#ifndef LAGRANGEREG_LKD_LIMIT_H
#define LAGRANGEREG_LKD_LIMIT_H

// Limit of the truncated LKD as beta -> 1 with support {0, 1, 2}. With e = sqrt(1 - beta), mu = 2 u e and
// phi = 4 e^2 (1 + 2 k e), the probabilities tend to those with
//   P(1) / P(0) = u,  P(2) / P(1) = max(u + k, 0) / 2,
// and the log-likelihood to that of this law, with an error that vanishes with e (observed of order
// e log(1/e)). Its maximum over log(u) = X g +
// offset, k = Z d is therefore a lower bound of the supremum of the LKD log-likelihood.

#include "newton_tr.h"
#include <map>
#include <memory>

namespace ltr {

class LimitLaw {
public:
  LimitLaw(const arma::ivec& y_, const arma::mat& X_, const arma::mat& Z_, const arma::vec& offset_, double tol)
    : y(y_), X(X_), Z(Z_), offset(offset_), dec_tol(tol), group(y_.n_elem) {
    std::map<std::vector<double>, int> seen;
    for (arma::uword i = 0; i < y.n_elem; ++i) {
      std::vector<double> key;
      for (arma::uword j = 0; j < X.n_cols; ++j) key.push_back(X(i, j));
      for (arma::uword j = 0; j < Z.n_cols; ++j) key.push_back(Z(i, j));
      key.push_back(offset[i]);
      const auto it = seen.emplace(key, static_cast<int>(first.size()));
      if (it.second) { first.push_back(i); size.push_back(0.0); open.push_back(true); }
      group[i] = it.first->second;
      size[group[i]] += 1.0;
      if (y[i] == 2) open[group[i]] = false;
    }
  }

  // Log-likelihood; without the count 2 in the groups marked in `cut`
  Eval eval(const arma::vec& par, int order, const std::vector<char>* cut = nullptr) const {
    Eval e;
    const arma::uword n = y.n_elem, px = X.n_cols, p = px + Z.n_cols;
    const arma::vec t = X * par.head(px) + offset, k = Z * par.tail(Z.n_cols);
    if (!t.is_finite() || !k.is_finite() || t.max() > 300.0) { e.range = true; return e; }
    arma::mat G, H;
    if (order >= 1) G.zeros(n, 2);
    if (order >= 2) H.zeros(n, 3);
    double ll = 0.0;
    for (arma::uword i = 0; i < n; ++i) {
      const double u = std::exp(t[i]), s = u + k[i];
      if (y[i] == 2 && !(s > 0.0)) return e;
      const bool two = s > 0.0 && (cut == nullptr || !(*cut)[group[i]]);
      const double D = 1.0 + u + (two ? 0.5 * u * s : 0.0);
      ll += (y[i] > 0 ? t[i] : 0.0) + (y[i] == 2 ? std::log(0.5 * s) : 0.0) - std::log(D);
      if (order < 1) continue;
      const double a = (u + (two ? 0.5 * u * (s + u) : 0.0)) / D, b = two ? 0.5 * u / D : 0.0;
      G(i, 0) = (y[i] > 0 ? 1.0 : 0.0) - a;
      G(i, 1) = -b;
      if (y[i] == 2) { G(i, 0) += u / s; G(i, 1) += 1.0 / s; }
      if (order < 2) continue;
      H(i, 0) = a * a - (u + (two ? 0.5 * u * (s + 3.0 * u) : 0.0)) / D;
      H(i, 1) = a * b - b;
      H(i, 2) = b * b;
      if (y[i] == 2) { H(i, 0) += u * k[i] / (s * s); H(i, 1) -= u / (s * s); H(i, 2) -= 1.0 / (s * s); }
    }
    if (!std::isfinite(ll)) return e;
    e.valid = true;
    e.ll = ll;
    e.noise = 1e-15 * (std::abs(ll) + static_cast<double>(n));
    if (order >= 1) e.grad = arma::join_cols(X.t() * G.col(0), Z.t() * G.col(1));
    if (order >= 2) {
      e.hess.set_size(p, p);
      const arma::mat XZ = X.t() * (Z.each_col() % H.col(1));
      e.hess.submat(0, 0, px - 1, px - 1) = X.t() * (X.each_col() % H.col(0));
      e.hess.submat(0, px, px - 1, p - 1) = XZ;
      e.hess.submat(px, 0, p - 1, px - 1) = XZ.t();
      e.hess.submat(px, px, p - 1, p - 1) = Z.t() * (Z.each_col() % H.col(2));
    }
    return e;
  }

  // Surfaces u + k = 0, where the count 2 enters the support of a group without observed counts 2. The
  // log-likelihood loses n log(1 + u (u + k) / {2 (1 + u)}) there.
  Surfaces near(const arma::vec& par, const arma::mat* N, const arma::vec& scale, double radius) const {
    std::vector<std::pair<double, int>> hit;
    std::vector<double> force;
    for (std::size_t j = 0; j < first.size(); ++j) {
      if (!open[j]) continue;
      const Surfaces s = at(par, {{static_cast<int>(j), 2}});
      const arma::vec d = (N != nullptr) ? arma::vec(N->t() * s.grad.col(0)) : arma::vec(s.grad.col(0));
      const double len = arma::norm(d / scale);
      if (!(std::abs(s.g[0]) <= radius * len)) continue;
      hit.emplace_back(std::abs(s.g[0]) / len, static_cast<int>(j));
      force.push_back(s.c[0] * len);
    }
    // The kinks left out change the predicted gain by less than dec_tol in total
    std::vector<std::pair<double, int>> use;
    for (std::size_t j = 0; j < hit.size(); ++j)
      if (force[j] * static_cast<double>(hit.size()) > std::sqrt(2.0 * dec_tol)) use.push_back(hit[j]);
    std::sort(use.begin(), use.end());
    // The cost of a step grows with the cube of the number of surfaces
    const std::size_t most = 200;
    double reach = arma::datum::inf;
    if (use.size() > most) { reach = use[most].first; use.resize(most); }
    std::vector<std::pair<int, int>> id;
    for (const auto& h : use) id.emplace_back(h.second, 2);
    Surfaces S = at(par, id);
    S.reach = reach;
    if (N != nullptr && S.size() > 0) S.project(*N);
    return S;
  }

  Surfaces at(const arma::vec& par, const std::vector<std::pair<int, int>>& id) const {
    const arma::uword px = X.n_cols, p = px + Z.n_cols;
    Surfaces S;
    S.id = id;
    S.g.set_size(id.size());
    S.c.set_size(id.size());
    S.err.zeros(id.size());
    S.grad.set_size(p, id.size());
    for (std::size_t j = 0; j < id.size(); ++j) {
      const arma::uword i = first[id[j].first];
      const double u = std::exp(arma::dot(X.row(i), par.head(px)) + offset[i]);
      S.g[j] = u + arma::dot(Z.row(i), par.tail(Z.n_cols));
      S.c[j] = 0.5 * size[id[j].first] * u / (1.0 + u);
      S.grad.col(j) = arma::join_cols(u * X.row(i).t(), Z.row(i).t());
      arma::mat h(p, p, arma::fill::zeros);
      h.submat(0, 0, px - 1, px - 1) = u * X.row(i).t() * X.row(i);
      S.hess.push_back(h);
    }
    return S;
  }

  Eval branch(const arma::vec& par, const std::vector<std::pair<int, int>>& id, int order) const {
    std::vector<char> cut(first.size(), 0);
    for (const auto& k : id) cut[k.first] = 1;
    return eval(par, order, &cut);
  }

private:
  const arma::ivec y;
  const arma::mat X, Z;
  const arma::vec offset;
  double dec_tol;
  std::vector<int> group;        // group of equal designs of each observation
  std::vector<arma::uword> first;  // first observation of each group
  std::vector<double> size;
  std::vector<char> open;        // no observed count 2
};

inline Fit fit_limit(const arma::vec& start, const arma::ivec& y, const arma::mat& X, const arma::mat& Z,
                     const arma::vec& offset, Options opt) {
  const auto L = std::make_shared<LimitLaw>(y, X, Z, offset, opt.dec_tol);
  opt.kinks.near = [L](const arma::vec& q, const arma::mat* N, const arma::vec& d, double r) { return L->near(q, N, d, r); };
  opt.kinks.at = [L](const arma::vec& q, const std::vector<std::pair<int, int>>& id) { return L->at(q, id); };
  opt.kinks.branch = [L](const arma::vec& q, const std::vector<std::pair<int, int>>& id, int o) {
    return L->branch(q, id, o);
  };
  // The limit holds for k e small: |k| <= 1e4 keeps 2 k e below 0.01 at eta.beta = 30
  const arma::uword n = y.n_elem;
  Bounds B;
  B.C.zeros(2 * n, X.n_cols + Z.n_cols);
  B.C.submat(0, 0, n - 1, X.n_cols - 1) = X;
  B.C.submat(n, X.n_cols, 2 * n - 1, B.C.n_cols - 1) = Z;
  B.lo = arma::join_cols(arma::vec(-270.0 - offset), arma::vec(n).fill(-1e4));
  B.hi = arma::join_cols(arma::vec(30.0 - offset), arma::vec(n).fill(1e4));
  return maximize([L](const arma::vec& q, int o, double) { return L->eval(q, o); }, start, opt, static_cast<int>(n), B);
}

} // namespace ltr

#endif
