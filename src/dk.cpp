// Durbin-Koopman 模拟平滑：状态为随机游走或时变转移的线性高斯模型
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace arma;

// b_t = b_{t-1} + eta_t, eta~N(0,Q), b_1~N(b0,V0); y_t = Z_t b_t + e_t, e_t~N(0,H_t)
// Y: p x T;  Z: p x m x T;  H: p x p x T
// [[Rcpp::export]]
arma::mat draw_rw(const arma::mat& Y, const arma::cube& Z, const arma::cube& H,
                  const arma::mat& Q, const arma::vec& b0, const arma::mat& V0) {
  int p = Y.n_rows, T = Y.n_cols, m = b0.n_elem;
  mat LQ = chol(symmatu(Q), "lower"), LV = chol(symmatu(V0), "lower");
  mat bp(m, T), ys(p, T);
  vec s = LV * randn<vec>(m);
  for (int t = 0; t < T; t++) {
    if (t > 0) s += LQ * randn<vec>(m);
    bp.col(t) = s;
    ys.col(t) = Y.col(t) - Z.slice(t) * s - chol(symmatu(H.slice(t)), "lower") * randn<vec>(p);
  }
  vec a = b0; mat P = V0;
  cube K(m, p, T), Fi(p, p, T); mat v(p, T);
  for (int t = 0; t < T; t++) {
    const mat& z = Z.slice(t);
    mat PZ = P * z.t();
    Fi.slice(t) = inv_sympd(symmatu(z * PZ + H.slice(t)));
    K.slice(t) = PZ * Fi.slice(t);
    v.col(t) = ys.col(t) - z * a;
    a += K.slice(t) * v.col(t);
    P -= K.slice(t) * PZ.t();
    P = 0.5 * (P + P.t()) + Q;
  }
  mat r(m, T + 1, fill::zeros);
  for (int t = T - 1; t >= 0; t--)
    r.col(t) = r.col(t + 1) + Z.slice(t).t() * (Fi.slice(t) * v.col(t) - K.slice(t).t() * r.col(t + 1));
  vec ah = b0 + V0 * r.col(0);
  mat out(m, T);
  for (int t = 0; t < T; t++) {
    if (t > 0) ah += Q * r.col(t);
    out.col(t) = bp.col(t) + ah;
  }
  return out;
}

// 卡尔曼滤波加 RTS 平滑：s_t = c_t + A_t s_{t-1} + u_t, y_t = L s_t + e_t
// [[Rcpp::export]]
arma::mat smooth_factor(const arma::mat& Y, const arma::mat& L, const arma::mat& R,
                        const arma::mat& B, const arma::cube& H) {
  int k = L.n_cols, T = Y.n_cols;
  mat sf(k, T), sp(k, T); cube Pf(k, k, T), Pp(k, k, T), A(k, k, T);
  vec s(k, fill::zeros); mat P = eye(k, k) * 4;
  for (int t = 0; t < T; t++) {
    vec c = B.col(t).head(k);
    A.slice(t) = reshape(B.col(t).tail(k * k), k, k).t();   // 系数按方程逐行排列
    sp.col(t) = c + A.slice(t) * s;
    Pp.slice(t) = symmatu(A.slice(t) * P * A.slice(t).t() + H.slice(t));
    mat PL = Pp.slice(t) * L.t();
    mat G = solve(symmatu(L * PL + R), PL.t()).t();
    s = sp.col(t) + G * (Y.col(t) - L * sp.col(t));
    P = Pp.slice(t) - G * PL.t(); P = 0.5 * (P + P.t());
    sf.col(t) = s; Pf.slice(t) = P;
  }
  mat out = sf;
  for (int t = T - 2; t >= 0; t--) {
    mat J = solve(Pp.slice(t + 1), A.slice(t + 1) * Pf.slice(t)).t();
    out.col(t) = sf.col(t) + J * (out.col(t + 1) - sp.col(t + 1));
  }
  return out;
}
