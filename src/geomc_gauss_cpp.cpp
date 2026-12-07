// Compiled geomc() sampler for the case where the base density is the default
// N(x, v I) and the approximate target is a mixture of k Gaussians with FIXED
// means and covariances (the default set-up, or mean.ap.tar / var.ap.tar given
// as lists).  The only call back into R per iteration is log.target.
#include <RcppArmadillo.h>
#include <R_ext/Utils.h>   // revsort
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;

namespace {

struct Comp {
  arma::vec mu;
  arma::mat R;        // upper Cholesky of Sigma (sampling + density, non-diagonal case)
  arma::vec var;      // diag(Sigma)
  bool diag;          // Sigma exactly diagonal 
  double logdet;      
  // Bhattacharyya pieces (non-diagonal formula)
  arma::mat Ravg; double bc_cst;
};

struct Model {
  int d, k;
  double v_base, s_base, c0_base, eps;
  bool both_missing;  
  bool diag_var;      // diag.v.ap passed to bc()
  std::vector<Comp> comp;
  arma::vec a;
  // sample.int(k, 1, prob = a)
  std::vector<double> a_cum; std::vector<int> a_perm;
};

inline double unif() { return unif_rand(); }

arma::vec samp_base(const Model& M, const arma::vec& x) {
  arma::vec y(M.d);
  for (int i = 0; i < M.d; i++) { double z = norm_rand(); y[i] = x[i] + M.s_base * z; }
  return y;
}

arma::vec samp_ap(const Model& M, int j) {
  const Comp& c = M.comp[j];
  if (M.both_missing) {                 // m + crossprod(chol, rnorm(d)): R's normals
    arma::vec z(M.d);
    for (int i = 0; i < M.d; i++) z[i] = norm_rand();
    if (M.d == 1) return c.mu + c.R(0, 0) * z;
    return c.mu + c.R.t() * z;
  }
  // rmvnorm(): RcppArmadillo's randn (polar method on R's uniforms)
  arma::vec z = arma::randn<arma::vec>(M.d);
  if (M.d == 1) return c.mu + std::sqrt(c.var[0]) * z;   // rmvnorm()
  if (c.diag) { arma::vec r = c.mu; for (int i = 0; i < M.d; i++) r[i] += std::sqrt(c.var[i]) * z[i]; return r; }
  return c.mu + c.R.t() * z;
}

double ldens_base(const Model& M, const arma::vec& y, const arma::vec& x) {
  long double s = 0.0;
  for (int i = 0; i < M.d; i++) { double d = y[i] - x[i]; s += d * d; }
  return -0.5 * (double) s / M.v_base - M.c0_base;
}

double ldens_comp(const Model& M, const arma::vec& y, int j) {
  const Comp& c = M.comp[j];
  arma::vec diff = y - c.mu;
  if (M.both_missing) {
    if (M.d == 1) return R::dnorm(y[0], c.mu[0], c.R(0, 0), 1);
    arma::vec z = arma::solve(arma::trimatl(c.R.t()), diff);
    return -c.logdet - 0.5 * arma::dot(z, z) - 0.5 * M.d * std::log(2.0 * M_PI);
  }
  double quad;
  if (c.diag) {
    quad = 0.0;
    for (int i = 0; i < M.d; i++) quad += (diff[i] * diff[i]) / c.var[i];
  } else {
    arma::vec z = arma::solve(arma::trimatl(c.R.t()), diff);
    quad = arma::dot(z, z);
  }
  return -c.logdet - 0.5 * (quad + M.d * std::log(2.0 * M_PI));
}

arma::vec ldens_ap(const Model& M, const arma::vec& y) {
  arma::vec out(M.k);
  for (int j = 0; j < M.k; j++) out[j] = ldens_comp(M, y, j);
  return out;
}

// prod_j = BC(N(x, vI), comp j), theta_j = acos(clamped prod_j)
void prod_theta(const Model& M, const arma::vec& x, arma::vec& prod, arma::vec& theta) {
  prod.set_size(M.k); theta.set_size(M.k);
  for (int j = 0; j < M.k; j++) {
    const Comp& c = M.comp[j];
    double p;
    if (M.d == 1) {
      double s1 = M.v_base, s2 = c.var[0], diff = x[0] - c.mu[0], ss = s1 + s2;
      p = std::exp(-diff * diff / (4.0 * ss) - 0.5 * (std::log(ss) - std::log(2.0 * std::sqrt(s1 * s2))));
    } else if (M.diag_var) {
      arma::vec d1(M.d); d1.fill(M.v_base);
      arma::vec sig = 0.5 * (d1 + c.var);
      arma::vec diff = x - c.mu;
      double sum_term = arma::sum(arma::square(diff) / sig);
      double sum_log_sig = arma::sum(arma::log(sig));
      double sum_log12 = arma::sum(arma::log(d1) + arma::log(c.var));
      p = std::exp(-sum_term / 8.0 - 0.5 * (sum_log_sig - 0.5 * sum_log12));
    } else {
      arma::vec z = arma::solve(arma::trimatl(c.Ravg.t()), arma::vec(x - c.mu));
      p = std::exp(-arma::dot(z, z) / 8.0 - c.bc_cst);
    }
    prod[j] = p;
    theta[j] = std::acos(std::max(std::numeric_limits<double>::epsilon(), std::min(p, 1.0 - 1e-16)));
  }
}

inline double log_h1(double lf, double lg, double p) {
  if (!(p < 1)) return R_NegInf;
  double A = 0.5 * lg, B = std::log(p) + 0.5 * lf, m = std::max(A, B);
  if (m == R_NegInf) return R_NegInf;
  return 2.0 * (m + std::log1p(-std::exp(-std::fabs(A - B)))) - std::log(1.0 - p * p);
}

// log phi(y|x) = log sum_j a_j [ c_j f + (1 - c_j) h_j ],  one c_j per component
double log_phi(const Model& M, double lf, const arma::vec& lg, const arma::vec& prod, const arma::vec& theta) {
  std::vector<double> w; w.reserve(M.k);
  double W = R_NegInf;
  for (int j = 0; j < M.k; j++) {
    if (!(M.a[j] > 0)) continue;
    double c = (M.eps == 1) ? prod[j] * prod[j] : std::pow(std::cos(M.eps * theta[j]), 2);
    c = std::min(std::max(c, 0.0), 1.0);
    double lc1 = c > 0 ? std::log(c) : R_NegInf, lc2 = c < 1 ? std::log(1 - c) : R_NegInf;
    double lh = log_h1(lf, lg[j], prod[j]);
    double u = lc1 + lf, v = lc2 + lh, m = std::max(u, v);
    double lphi = (m == R_NegInf) ? R_NegInf : m + std::log(std::exp(u - m) + std::exp(v - m));
    double wj = std::log(M.a[j]) + lphi;
    w.push_back(wj);
    if (wj > W) W = wj;
  }
  if (W == R_NegInf) return R_NegInf;
  double s = 0.0;
  for (double wj : w) s += std::exp(wj - W);
  return W + std::log(s);
}

int draw_component(const Model& M) {        // sample.int(k, 1L, prob = a)
  const double rU = unif();
  const int nm1 = M.k - 1;
  int j = 0;
  for (; j < nm1; j++) if (rU <= M.a_cum[j]) break;
  return M.a_perm[j] - 1;
}

} // namespace

// [[Rcpp::export]]
List geomc_gauss_cpp(Function log_target, NumericVector initial, int n_iter, double eps,
                     double v_base, double s_base, List mus, List sigs, NumericVector a,
                     bool both_missing, bool diag_var, Nullable<Function> tick = R_NilValue) {
  Model M;
  M.d = initial.size(); M.k = mus.size(); M.eps = eps;
  M.v_base = v_base; M.s_base = s_base; M.both_missing = both_missing; M.diag_var = diag_var;
  M.c0_base = 0.5 * M.d * std::log(2 * M_PI * v_base);
  M.a = as<arma::vec>(a);
  for (int j = 0; j < M.k; j++) {
    Comp c;
    c.mu = as<arma::vec>(mus[j]);
    arma::mat S = as<arma::mat>(sigs[j]);
    c.var = S.diag();
    c.diag = arma::approx_equal(S, arma::diagmat(S), "absdiff", 1e-16);
    if (!arma::chol(c.R, S)) stop("approximate-target covariance is not positive definite");
    if (both_missing) c.logdet = arma::sum(arma::log(c.R.diag()));
    else if (c.diag) { double ld = 0; for (int i = 0; i < M.d; i++) ld += std::log(c.var[i]); c.logdet = 0.5 * ld; }
    else c.logdet = arma::sum(arma::log(c.R.diag()));
    if (M.d > 1 && !diag_var) {
      arma::mat Sb = v_base * arma::eye(M.d, M.d);
      arma::mat R1 = arma::chol(Sb), R2 = arma::chol(S);
      c.Ravg = arma::chol(arma::mat(0.5 * (Sb + S)));
      c.bc_cst = arma::sum(arma::log(c.Ravg.diag())) -
        0.5 * (arma::sum(arma::log(R1.diag())) + arma::sum(arma::log(R2.diag())));
    }
    M.comp.push_back(c);
  }
  if (M.k > 1) {                            // set-up of R's size-1 weighted draw
    std::vector<double> p(M.k); double sum = 0.0;
    for (int j = 0; j < M.k; j++) if (a[j] > 0) sum += a[j];
    for (int j = 0; j < M.k; j++) p[j] = a[j] / sum;
    M.a_perm.resize(M.k); for (int j = 0; j < M.k; j++) M.a_perm[j] = j + 1;
    revsort(p.data(), M.a_perm.data(), M.k);
    M.a_cum.resize(M.k); M.a_cum[0] = p[0];
    for (int j = 1; j < M.k; j++) M.a_cum[j] = M.a_cum[j - 1] + p[j];
  }
  
  auto call_target = [&](const arma::vec& x) {
    PutRNGstate();                          // keep R's RNG in sync around the callback
    double v = as<double>(log_target(NumericVector(x.begin(), x.end())));
    GetRNGstate();
    return v;
  };
  
  arma::vec curr = as<arma::vec>(initial);
  double lt_curr = call_target(curr);
  arma::vec prod_c, theta_c, prod_p, theta_p;
  prod_theta(M, curr, prod_c, theta_c);
  NumericMatrix samps(n_iter, M.d);
  NumericVector logp(n_iter);
  int acc = 0;
  const int tick_every = std::max(1, n_iter / 100);
  Function* tk = tick.isNotNull() ? new Function(tick.get()) : nullptr;
  
  for (int it = 0; it < n_iter; it++) {
    // ---- propose (samp_phi) ----
    int s = (M.k > 1) ? draw_component(M) : 0;
    arma::vec prop; double lf_fw = 0; arma::vec lg_fw; bool have = false;
    if (prod_c[s] == 1) {
      prop = samp_base(M, curr);
    } else {
      double w = (eps == 1) ? prod_c[s] * prod_c[s] : std::pow(std::cos(eps * theta_c[s]), 2);
      if (unif() <= w) {
        prop = samp_base(M, curr);
      } else {                              // samp_h
        double mt = 200000;
        for (int j = 0; j < M.k; j++) mt = std::max(mt, 2000 * (1 + prod_c[j] * prod_c[j]) / (1 - prod_c[j] * prod_c[j]));
        const double p2 = prod_c[s] * prod_c[s], lp2 = std::log(p2), l1mp2 = std::log1p(-p2), thr = 1 / (1 + p2);
        double attempts = 0;
        while (true) {
          if (++attempts > mt) { delete tk; stop("Rejection sampler for h is taking too long to generate a proposal.\n        Try reducing eps, and adjusting other input functions,\n         or use a different starting vector."); }
          arma::vec x = (unif() <= thr) ? samp_ap(M, s) : samp_base(M, curr);
          double lf = ldens_base(M, x, curr);
          arma::vec lg = ldens_ap(M, x);
          double lh = log_h1(lf, lg[s], prod_c[s]);
          double m = std::max(lg[s], lp2 + lf);
          double rhs = lh + l1mp2 - (m + std::log(std::exp(lg[s] - m) + std::exp(lp2 + lf - m)));
          if (!std::isfinite(rhs)) rhs = R_NegInf;
          if (std::log(unif()) < rhs) { prop = x; lf_fw = lf; lg_fw = lg; have = true; break; }
        }
      }
    }
    if (!have) { lf_fw = ldens_base(M, prop, curr); lg_fw = ldens_ap(M, prop); }
    // ---- MH ratio ----
    double lt_prop = call_target(prop);
    prod_theta(M, prop, prod_p, theta_p);
    double logr = lt_prop + log_phi(M, ldens_base(M, curr, prop), ldens_ap(M, curr), prod_p, theta_p) -
      lt_curr - log_phi(M, lf_fw, lg_fw, prod_c, theta_c);
    if (std::isnan(logr)) logr = R_NegInf;
    if (logr >= 0 || std::log(unif()) < logr) {
      curr = prop; lt_curr = lt_prop; prod_c = prod_p; theta_c = theta_p; acc++;
    }
    for (int i = 0; i < M.d; i++) samps(it, i) = curr[i];
    logp[it] = lt_curr;
    if (tk && ((it + 1) % tick_every == 0 || it + 1 == n_iter)) { PutRNGstate(); (*tk)((it + 1.0) / n_iter); GetRNGstate(); }
  }
  delete tk;
  return List::create(_["samples"] = samps, _["log.p"] = logp, _["accepted"] = acc);
}
