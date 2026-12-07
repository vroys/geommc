// Fast neighbourhood kernel and precomputed weighted sampler for geomc.vs.
#include <RcppArmadillo.h>
#include <R_ext/Utils.h>   // revsort (part of the R API)
#ifdef _OPENMP
#include <omp.h>
#endif
#include <algorithm>
#include <vector>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;

// sum(exp(scale * ((x - a) - b))) accumulated in long double, as R's sum() does
static int g_threads = 1;
static std::vector<double> g_buf;
static inline double sumexp(const double* x, R_xlen_t n, double a, double b, double scale) {
  if ((R_xlen_t) g_buf.size() < n) g_buf.resize(n);
  double* e = g_buf.data();
  #pragma omp parallel for num_threads(g_threads) schedule(static) if(n > 20000)
  for (R_xlen_t i = 0; i < n; i++) e[i] = std::exp(scale * ((x[i] - a) - b));
  long double s = 0.0;                       // serial: same order => same result
  for (R_xlen_t i = 0; i < n; i++) s += e[i];
  return (double) s;
}
static inline double vmax(const double* x, R_xlen_t n) {
  double m = R_NegInf;
  for (R_xlen_t i = 0; i < n; i++) if (x[i] > m) m = x[i];
  return m;
}

// Everything geomc.vs needs about one model, in one pass.
//   Ct    : p x p0 matrix of standardized cross-products (column j = Xs' Xs_{model[j]})
//   model : 1-based variable indices (sorted)
// Returns add (p), del (p), swap (p x p0, or p-vector of -Inf if p0 = 0),
// logp, best, cc, w = (w_add, w_del, w_swap), prod, theta.
// [[Rcpp::export]]
List nbr_state_cpp(const arma::mat& Ct, IntegerVector model, const arma::vec& xty,
                   int n, double yty, double mult_c, double add_c, double lam, double logw,
                   bool symm, NumericVector move_prob, int threads = 1) {
  g_threads = std::max(1, threads);
  const arma::uword p = xty.n_elem;
  const int p0 = model.size();
  const double xtx = n - 1.0, loglam = std::log(lam), dlam = xtx + lam;

  NumericVector add(p), del(p, R_NegInf);
  NumericVector swap;
  double logp;

  // add-move values from the null model (also the swap column when p0 == 1)
  auto null_add = [&](double* out) {
    for (arma::uword k = 0; k < p; k++) {
      double RSS = yty - xty[k] * xty[k] / dlam + add_c;
      out[k] = 0.5 * loglam - 0.5 * std::log(dlam) - mult_c * std::log(RSS) + logw;
    }
  };

  if (p0 == 0) {
    null_add(add.begin());
    swap = NumericVector(p, R_NegInf);
    logp = -mult_c * std::log(add_c + yty);
  } else {
    arma::uvec idx(p0);
    for (int j = 0; j < p0; j++) idx[j] = model[j] - 1;
    arma::mat G = Ct.rows(idx);                 // p0 x p0 Gram
    G.diag() += lam;
    arma::mat R;
    if (!arma::chol(R, G)) stop("Cholesky failed in nbr_state_cpp");
    arma::mat Ri = arma::inv(arma::trimatu(R));
    arma::mat A = Ri * Ri.t();                  // G^{-1}
    double logdetG = 2.0 * arma::sum(arma::log(R.diag()));
    arma::vec b = xty.elem(idx);
    arma::vec Ab = A * b;
    double bAb = arma::dot(b, Ab);
    arma::mat M = Ct * A;                       // p x p0
    arma::vec q = arma::sum(Ct % M, 1);         // c_k' A c_k
    arma::vec cAb = Ct * Ab;                    // c_k' A b

    logp = 0.5 * p0 * loglam - 0.5 * logdetG - mult_c * std::log(yty - bAb + add_c) + p0 * logw;

    // add
    double* addp = add.begin();
    #pragma omp parallel for num_threads(g_threads) schedule(static) if(p > 20000)
    for (arma::uword k = 0; k < p; k++) {
      double s0 = std::sqrt(dlam - q[k]);
      double u = (xty[k] - cAb[k]) / s0;
      double RSS = (yty - bAb) - u * u + add_c;
      addp[k] = 0.5 * (p0 + 1) * loglam - (0.5 * logdetG + std::log(s0)) - mult_c * std::log(RSS) + (p0 + 1) * logw;
    }
    // delete
    arma::vec Ajj = A.diag();
    if (p0 == 1) {
      del[idx[0]] = -mult_c * std::log(add_c + yty);
    } else {
      for (int j = 0; j < p0; j++) {
        double RSS0 = yty - (bAb - Ab[j] * Ab[j] / Ajj[j]);
        if (RSS0 <= 0) RSS0 = DBL_EPSILON;
        del[idx[j]] = 0.5 * (p0 - 1) * loglam - 0.5 * (logdetG + std::log(Ajj[j])) -
          mult_c * std::log(RSS0 + add_c) + (p0 - 1) * logw;
      }
    }
    // swap
    swap = NumericVector(Dimension(p, p0));
    double* sw = swap.begin();
    if (p0 == 1) {
      null_add(sw);
    } else {
      for (int j = 0; j < p0; j++) {
        const double inv = 1.0 / Ajj[j], abj = Ab[j] * inv;
        const double bAbj = bAb - Ab[j] * Ab[j] * inv;
        const double ldR0 = 0.5 * (logdetG + std::log(Ajj[j]));
        const double c0 = 0.5 * p0 * loglam - ldR0 + p0 * logw;
        const double* Mj = M.colptr(j);
        double* out = sw + (R_xlen_t) j * p;
        #pragma omp parallel for num_threads(g_threads) schedule(static) if(p > 20000)
        for (arma::uword k = 0; k < p; k++) {
          double m = Mj[k];
          double s0 = std::sqrt(dlam - (q[k] - m * m * inv));
          double u = (xty[k] - (cAb[k] - m * abj)) / s0;
          double RSS = (yty - bAbj + add_c) - u * u;
          out[k] = c0 - std::log(s0) - mult_c * std::log(RSS);
        }
      }
    }
    for (int j = 0; j < p0; j++) {
      add[idx[j]] = R_NegInf;
      for (int jj = 0; jj < p0; jj++) sw[(R_xlen_t) jj * p + idx[j]] = R_NegInf;
    }
  }

  const R_xlen_t ns = swap.size();
  double best = std::max(vmax(add.begin(), p), std::max(vmax(del.begin(), p), vmax(swap.begin(), ns)));
  double w_add = sumexp(add.begin(), p, best, 0.0, 1.0);
  double w_del = sumexp(del.begin(), p, best, 0.0, 1.0);
  double w_swap = sumexp(swap.begin(), ns, best, 0.0, 1.0);
  double cc = std::log(w_add + w_del + w_swap);

  // thet_vs
  double ha = sumexp(add.begin(), p, best, cc, 0.5);
  double hd = sumexp(del.begin(), p, best, cc, 0.5);
  double hs = sumexp(swap.begin(), ns, best, cc, 0.5);
  double prod, P = (double) p, d = (double) p0;
  // at the null (full) model samp_f_vs adds (deletes) a variable w.p. 1/p
  if (p0 == 0) prod = ha / std::sqrt(P);
  else if (p0 == (int) p) prod = hd / std::sqrt(P);
  else if (symm) {
    double inv2 = 1.0 / std::sqrt(2.0 * P);
    prod = (ha + hd) * inv2 + hs / std::sqrt(2.0 * d * (P - d));
  } else {
    prod = ha * std::sqrt(move_prob[0] / (P - d)) + hd * std::sqrt(move_prob[1] / d) +
      hs * std::sqrt(move_prob[2] / (d * (P - d)));
  }
  double pc = std::max(std::min(prod, 1.0 - 1e-16), DBL_EPSILON);

  return List::create(_["add"] = add, _["del"] = del, _["swap"] = swap, _["logp"] = logp,
                      _["best"] = best, _["cc"] = cc,
                      _["w"] = NumericVector::create(w_add, w_del, w_swap),
                      _["prod"] = prod, _["theta"] = std::acos(pc));
}

// ---------------------------------------------------------------------------
// Precomputed version of  sample.int(n, 1, prob = exp(lp - max(lp))).
static void normalize(const double* lp, int n, std::vector<double>& p, int& npos) {
  const double mx = vmax(lp, n);
  p.resize(n); double sum = 0.0; npos = 0;
  for (int i = 0; i < n; i++) {
    p[i] = std::exp(lp[i] - mx);
    if (p[i] > 0.0) { npos++; sum += p[i]; }
  }
  if (npos == 0) stop("too few positive probabilities");
  for (int i = 0; i < n; i++) p[i] /= sum;
}
static List full_sampler(SEXP lp_) {
  NumericVector lp(lp_); const int n = lp.size();
  std::vector<double> p; int npos;
  normalize(lp.begin(), n, p, npos);
  IntegerVector perm(n);
  for (int i = 0; i < n; i++) perm[i] = i + 1;
  revsort(p.data(), perm.begin(), n);
  NumericVector cum(n);
  cum[0] = p[0];
  for (int i = 1; i < n; i++) cum[i] = cum[i - 1] + p[i];
  return List::create(_["cum"] = cum, _["perm"] = perm, _["n"] = n, _["full"] = true, _["lp"] = lp_);
}

// [[Rcpp::export]]
List prep_sampler(NumericVector lp, int K = 4096) {
  const int n = lp.size();
  if (n <= 4 * K) return full_sampler(lp);
  std::vector<double> p; int npos;
  normalize(lp.begin(), n, p, npos);
  K = std::min(K, npos);
  std::vector<int> idx(n);
  for (int i = 0; i < n; i++) idx[i] = i;
  auto gt = [&](int a, int b) { return p[a] > p[b]; };
  std::nth_element(idx.begin(), idx.begin() + (K - 1), idx.end(), gt);
  const double kth = p[idx[K - 1]];
  for (int i = K; i < n; i++) if (p[idx[i]] == kth) return full_sampler(lp);   // tie at boundary
  std::sort(idx.begin(), idx.begin() + K, gt);
  for (int i = 1; i < K; i++) if (p[idx[i]] == p[idx[i - 1]]) return full_sampler(lp); // tie inside
  NumericVector cum(K); IntegerVector perm(K);
  double m = 0.0;
  for (int i = 0; i < K; i++) { m = (i == 0) ? p[idx[0]] : m + p[idx[i]]; cum[i] = m; perm[i] = idx[i] + 1; }
  return List::create(_["cum"] = cum, _["perm"] = perm, _["n"] = n, _["full"] = false, _["lp"] = lp);
}

// draws once; the sampler list may be upgraded in place to the full version
// [[Rcpp::export]]
int draw_sampler(List s) {
  const int n = as<int>(s["n"]);
  const double rU = unif_rand();
  {
    NumericVector cum = s["cum"]; IntegerVector perm = s["perm"];
    const int len = cum.size();
    const int lim = std::min(len, n - 1);           // R scans j < n-1
    const double* beg = cum.begin();
    const double* it = std::lower_bound(beg, beg + lim, rU);
    if (it != beg + lim || len == n) return perm[(int)(it - beg)];
  }
  // beyond the sorted prefix: build the exact full sampler, reuse the same U
  List f = full_sampler(s["lp"]);
  s["cum"] = f["cum"]; s["perm"] = f["perm"]; s["full"] = true;
  NumericVector cum = s["cum"]; IntegerVector perm = s["perm"];
  const double* beg = cum.begin();
  const double* it = std::lower_bound(beg, beg + (n - 1), rU);
  return perm[(int)(it - beg)];
}

// column standard deviations of a dense matrix (two-pass)
// [[Rcpp::export]]
NumericVector colsd_dense(NumericMatrix X, int threads = 1) {
  const int n = X.nrow(), p = X.ncol();
  NumericVector out(p);
  const double* x = X.begin();
  #pragma omp parallel for num_threads(std::max(1, threads)) schedule(static)
  for (int j = 0; j < p; j++) {
    const double* c = x + (R_xlen_t) j * n;
    long double m = 0.0; for (int i = 0; i < n; i++) m += c[i]; m /= n;
    long double ss = 0.0; for (int i = 0; i < n; i++) { long double d = c[i] - m; ss += d * d; }
    out[j] = std::sqrt((double)(ss / (n - 1)));
  }
  return out;
}
