// Fast NDWT empirical-Bayes block and Poisson splitting kernels.
//
// Model:
// s ~ Uniform over the n circular shifts, theta_s = W P_s b with W an orthogonal
// periodic DWT (filters h, g of length L), ash prior per level, q(s) uniform.
// Everything works on the stationary (a trous) transform: the level-j
// coefficients of shift s are D_j[k] for k = s mod 2^j, so each of the n
// coefficients per level is shared by n / 2^j shifts. No n x n matrix is formed:
//   forward transform       O(n L log n)
//   shift-averaged mean     O(n L log n)
//   per-position variance   O(n L^2 log n)   (banded second-moment recursion)
//   sum of variances        O(n log n)       (Parseval, done in R)
// n is a power of two (data are padded with unobserved positions in R), so
// circular indices are bit masks. Optional OpenMP
// threads (set_ndwt_threads) for single large fits; default 1.
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

static int g_threads = 1;

// [[Rcpp::export]]
int set_ndwt_threads(int k) {
#ifdef _OPENMP
  g_threads = std::max(1, k);
#else
  g_threads = 1;
#endif
  return g_threads;
}

// Stationary transform: column j (0-based) holds the level-(j+1) details.
// A_j[k] = sum_t h[t] A_{j-1}[k + 2^{j-1} t],  D_j[k] = sum_t g[t] A_{j-1}[k + 2^{j-1} t].
// [[Rcpp::export]]
NumericMatrix swt_forward(NumericVector x, NumericVector h, NumericVector g, int J) {
  const long n = x.size(), mask = n - 1; const int L = h.size();
  NumericMatrix D(n, J);
  std::vector<double> A(x.begin(), x.end()), B(n);
  const double *hp = h.begin(), *gp = g.begin();
  double *Dp = D.begin();
  for (int j = 0; j < J; ++j) {
    const long step = 1L << j;
    double *Dj = Dp + (long)j*n; const double *Ap = A.data(); double *Bq = B.data();
    #pragma omp parallel for num_threads(g_threads) schedule(static)
    for (long k = 0; k < n; ++k) {
      double sa = 0.0, sd = 0.0;
      for (int t = 0; t < L; ++t) {
        const double a = Ap[(k + step*t) & mask];
        sa += hp[t]*a; sd += gp[t]*a;
      }
      Bq[k] = sa; Dj[k] = sd;
    }
    std::swap(A, B);
  }
  return D;
}

// Shift-averaged reconstruction E_s[W^T theta_s] with a zero scaling coefficient.
// [[Rcpp::export]]
NumericVector iswt_mean(NumericMatrix Dm, NumericVector h, NumericVector g) {
  const long n = Dm.nrow(), mask = n - 1; const int J = Dm.ncol(), L = h.size();
  std::vector<double> M(n, 0.0), Mn(n);
  const double *hp = h.begin(), *gp = g.begin(), *Dp = Dm.begin();
  for (int j = J; j >= 1; --j) {
    const long step = 1L << (j - 1);
    const double *Dj = Dp + (long)(j - 1)*n, *Mp = M.data(); double *Mq = Mn.data();
    #pragma omp parallel for num_threads(g_threads) schedule(static)
    for (long k = 0; k < n; ++k) {
      double s = 0.0;
      for (int t = 0; t < L; ++t) {
        const long q = (k - step*t) & mask;
        s += hp[t]*Mp[q] + gp[t]*Dj[q];
      }
      Mq[k] = 0.5*s;
    }
    std::swap(M, Mn);
  }
  return NumericVector(M.begin(), M.end());
}

// Exact per-position second moment E_s E_{theta|s}[(b_i - alpha)^2] by a banded
// recursion from the coarsest level down. S_j(q, o) = E[c_j[q] c_j[q + 2^j o] | s = q
// mod 2^j], where c_j is the level-j approximation of shift s. Going one level finer,
// the extra shift bit picks one of the two phases of the synthesis filters; the
// detail coefficients are independent of the coarser approximation within a shift.
// The band needed is |o| <= B_j = floor((B_{j-1} + L - 1)/2) <= L - 2.
// Returns list(mean = centred mean, second = centred second moment).
// [[Rcpp::export]]
List iswt_second(NumericMatrix Dm, NumericMatrix Dv, NumericVector h, NumericVector g) {
  const long n = Dm.nrow(), mask = n - 1; const int J = Dm.ncol(), L = h.size();
  const double *hp = h.begin(), *gp = g.begin(), *Dmp = Dm.begin(), *Dvp = Dv.begin();
  std::vector<int> B(J + 1, 0);
  for (int j = 1; j <= J; ++j) B[j] = (B[j - 1] + L - 1)/2;
  std::vector<double> M(n, 0.0), Mn(n);
  int Bc = B[J]; long Wc = 2*Bc + 1;
  std::vector<double> S(n*Wc, 0.0), Sn, X;
  std::vector<double> H0(n), H1(n), R0(n), R1(n);
  for (int j = J; j >= 1; --j) {
    const long step = 1L << (j - 1), Nprev = n/step;
    const int Bp = B[j - 1]; const long Wp = 2*Bp + 1, Rn = Bp + L;
    const double *Dj = Dmp + (long)(j - 1)*n, *Vj = Dvp + (long)(j - 1)*n, *Mp = M.data();
    double *h0p = H0.data(), *h1p = H1.data(), *r0p = R0.data(), *r1p = R1.data(), *Mq = Mn.data();
    // phase sums: H_p[k] = sum_{t = p mod 2} h_t M[k - step t], R_p = H_p + same with g, D
    #pragma omp parallel for num_threads(g_threads) schedule(static)
    for (long k = 0; k < n; ++k) {
      double a0 = 0, a1 = 0, b0 = 0, b1 = 0;
      for (int t = 0; t < L; t += 2) {
        const long q0 = (k - step*t) & mask, q1 = (k - step*(t + 1)) & mask;
        a0 += hp[t]*Mp[q0]; b0 += gp[t]*Dj[q0];
        a1 += hp[t + 1]*Mp[q1]; b1 += gp[t + 1]*Dj[q1];
      }
      h0p[k] = a0; h1p[k] = a1; r0p[k] = a0 + b0; r1p[k] = a1 + b1;
      Mq[k] = 0.5*(a0 + b0 + a1 + b1);
    }
    // X[q][r] = sum_{t' = r mod 2} h_t' S_j(q, (r - t')/2),  r = 0 .. Bp + L - 1
    X.resize(n*Rn);
    const double *Sp = S.data(); double *Xp = X.data();
    const long Wcc = Wc; const int Bcc = Bc;
    #pragma omp parallel for num_threads(g_threads) schedule(static)
    for (long q = 0; q < n; ++q) {
      const double *Sq = Sp + q*Wcc + Bcc;
      double *Xq = Xp + q*Rn;
      for (long r = 0; r < Rn; ++r) {
        double s = 0.0;
        for (int tp = (int)(r & 1); tp < L; tp += 2) s += hp[tp]*Sq[(r - tp)/2];
        Xq[r] = s;
      }
    }
    // detail-noise taps, stored [t][d]: c[t][d] = sum_{t' = t + d mod Nprev} g_t g_t'
    const long Bp1 = Bp + 1;
    std::vector<double> cv(Bp1*L, 0.0);
    for (int d = 0; d <= Bp; ++d)
      for (int t = 0; t < L; ++t)
        for (long tp = (t + d) % Nprev; tp < L; tp += Nprev) cv[(long)t*Bp1 + d] += gp[t]*gp[tp];
    Sn.resize(n*Wp);
    double *Snp = Sn.data(); const double *cvp = cv.data();
    #pragma omp parallel for num_threads(g_threads) schedule(static)
    for (long k = 0; k < n; ++k) {
      double acc[64];                       // Bp + 1 <= L - 1 <= 63
      for (int d = 0; d <= Bp; ++d) acc[d] = 0.0;
      for (int t = 0; t < L; ++t) {
        const long q = (k - step*t) & mask;
        const double *xr = Xp + q*Rn + t; const double ht = hp[t], vq = Vj[q];
        const double *ct = cvp + (long)t*Bp1;
        for (int d = 0; d <= Bp; ++d) acc[d] += ht*xr[d] + ct[d]*vq;
      }
      double *Sk = Snp + k*Wp + Bp;
      for (int d = 0; d <= Bp; ++d) {
        const long kp = (k + step*d) & mask;
        const double mp = (d & 1) ?
          r0p[k]*r1p[kp] + r1p[k]*r0p[kp] - h0p[k]*h1p[kp] - h1p[k]*h0p[kp] :
          r0p[k]*r0p[kp] + r1p[k]*r1p[kp] - h0p[k]*h0p[kp] - h1p[k]*h1p[kp];
        Sk[d] = 0.5*(acc[d] + mp);
      }
    }
    // symmetry: S(k, -d) = S(k - step d, d)
    #pragma omp parallel for num_threads(g_threads) schedule(static)
    for (long k = 0; k < n; ++k)
      for (int d = 1; d <= Bp; ++d)
        Snp[k*Wp + Bp - d] = Snp[((k - step*d) & mask)*Wp + Bp + d];
    std::swap(S, Sn); std::swap(M, Mn); Bc = Bp; Wc = Wp;
  }
  NumericVector mean(M.begin(), M.end()), second(n);
  for (long k = 0; k < n; ++k) second[k] = S[k*Wc + Bc];
  return List::create(_["mean"] = mean, _["second"] = second);
}

// Ash posterior for every level: zero-mean normal scale mixture prior with
// weights Pw[, j] and sds sd, likelihood N(z, t). Returns posterior means and
// variances (n x J), responsibility sums (K x J) and sum_i of the pi-free part
// of KL(q_i || g) per level, so that KL_j = klbase_j - sum_k rsum_kj log pi_kj.
// [[Rcpp::export]]
List ash_post_levels(NumericMatrix Z, double t, NumericMatrix Pw, NumericVector sd) {
  const long n = Z.nrow(); const int J = Z.ncol(), K = sd.size();
  if (K > 64) stop("at most 64 mixture components");
  NumericMatrix Dm(n, J), Dv(n, J), rsum(K, J);
  NumericVector klbase(J), ss(J);
  std::vector<double> s2(K), shrink(K), cvk(K), inv2v(K), nklc(K), nklz(K);
  for (int k = 0; k < K; ++k) {
    s2[k] = sd[k]*sd[k]; const double vk = t + s2[k]; shrink[k] = s2[k]/vk; cvk[k] = t*shrink[k];
    inv2v[k] = 0.5/vk;
    if (s2[k] > 0) { nklc[k] = 0.5*(std::log(s2[k]/cvk[k]) + cvk[k]/s2[k] - 1.0); nklz[k] = 0.5*shrink[k]*shrink[k]/s2[k]; }
    else { nklc[k] = 0.0; nklz[k] = 0.0; }
  }
  const double *Zp = Z.begin(); double *Dmp = Dm.begin(), *Dvp = Dv.begin(), *Rp = rsum.begin();
  for (int j = 0; j < J; ++j) {
    double lw0[64];
    for (int k = 0; k < K; ++k) lw0[k] = std::log(Pw(k, j)) - 0.5*std::log(2.0*M_PI*(t + s2[k]));
    const double *z = Zp + (long)j*n; double *pm = Dmp + (long)j*n, *pv = Dvp + (long)j*n;
    double kb = 0.0, sq = 0.0;
    std::vector<double> rs(K, 0.0);
    #pragma omp parallel num_threads(g_threads)
    {
      std::vector<double> rsl(K, 0.0); double kbl = 0.0, sql = 0.0;
      double lw[64], e[64];
      #pragma omp for schedule(static)
      for (long i = 0; i < n; ++i) {
        const double zi = z[i], z2 = zi*zi;
        double mx = -INFINITY;
        for (int k = 0; k < K; ++k) { lw[k] = lw0[k] - z2*inv2v[k]; if (lw[k] > mx) mx = lw[k]; }
        double se = 0.0;
        for (int k = 0; k < K; ++k) { e[k] = std::exp(lw[k] - mx); se += e[k]; }
        const double lse = std::log(se), ise = 1.0/se;
        double m1 = 0.0, m2 = 0.0, kbi = 0.0;
        for (int k = 0; k < K; ++k) {
          const double r = e[k]*ise;
          if (r <= 0.0) continue;
          const double cm = shrink[k]*zi;
          m1 += r*cm; m2 += r*(cvk[k] + cm*cm);
          kbi += r*((lw[k] - mx - lse) + nklc[k] + nklz[k]*z2);   // r log r + r KL_k
          rsl[k] += r;
        }
        const double vi = std::max(0.0, m2 - m1*m1);
        pm[i] = m1; pv[i] = vi; kbl += kbi; sql += m1*m1 + vi;
      }
      #pragma omp critical
      { for (int k = 0; k < K; ++k) rs[k] += rsl[k]; kb += kbl; sq += sql; }
    }
    for (int k = 0; k < K; ++k) Rp[(long)j*K + k] = rs[k];
    klbase[j] = kb; ss[j] = sq;
  }
  return List::create(_["Dm"] = Dm, _["Dv"] = Dv, _["rsum"] = rsum, _["klbase"] = klbase,
                      _["ss"] = ss);
}

// Exact Gaussian q(mu_i) update (same scalar equation as the reference uniroot),
// bracketed Newton per element.
// [[Rcpp::export]]
List local_poisson(NumericVector y, NumericVector m, double t, NumericVector exposure) {
  const long n = y.size();
  NumericVector a(n), v(n);
  const double lt = std::log(t);
  const double *yp = y.begin(), *mp = m.begin(), *ep = exposure.begin();
  double *ap = a.begin(), *vp = v.begin();
  #pragma omp parallel for num_threads(g_threads) schedule(static)
  for (long i = 0; i < n; ++i) {
    if (!(ep[i] > 0)) { ap[i] = mp[i]; vp[i] = t; continue; }   // unobserved: q(mu) = N(E b, t)
    const double le = std::log(ep[i]), yi = yp[i], mi = mp[i];
    double lo = std::min(std::min(-40.0, std::log(yi + 1) - 20), le + mi - 20);
    double hi = std::max(std::max(10.0, std::log(yi + 1) + 10), le + mi + 10);
    double h = std::min(hi, std::max(lo, std::log(yi + 0.5) - le));
    for (int it = 0; it < 200; ++it) {
      const double th = std::exp(std::min(lt + h, 690.0));
      const double fh = h - le - mi - t*yi + th - t/(2*(1 + th));
      const double fp = 1 + th + t*th/(2*(1 + th)*(1 + th));
      if (fh < 0) lo = h; else if (fh > 0) hi = h;
      double hn = h - fh/fp;
      if (!(hn > lo && hn < hi)) hn = 0.5*(lo + hi);
      const bool done = std::fabs(hn - h) < 1e-13;
      h = hn;
      if (done) break;
    }
    const double lambda = std::exp(h);
    ap[i] = mi + t*(yi - lambda); vp[i] = t/(1 + t*lambda);
  }
  return List::create(_["mean"] = a, _["var"] = v);
}

// sum_i E_{N(b; m_i, w_i)} log p(y_i | b; t), p(y | b; t) = int Pois(y; e^mu) N(mu; b, t) dmu.
// Outer Gauss-Hermite (xo, wo) over b, inner adaptive Gauss-Hermite (xi, wi) over mu.
// [[Rcpp::export]]
double collapsed_ell(NumericVector y, NumericVector m, NumericVector w, double t,
                     NumericVector exposure, NumericVector xo, NumericVector wo,
                     NumericVector xi, NumericVector wi) {
  const long n = y.size(); const int Ko = xo.size(), Ki = xi.size();
  if (Ki > 64) stop("at most 64 inner nodes");
  const double sqrt2 = std::sqrt(2.0), sqpi = std::sqrt(M_PI), lc = 0.5*std::log(2*M_PI*t);
  const double *yp = y.begin(), *mp = m.begin(), *wp = w.begin(), *ep = exposure.begin();
  const double *xop = xo.begin(), *wop = wo.begin(), *xip = xi.begin(), *wip = wi.begin();
  double total = 0.0;
  #pragma omp parallel for num_threads(g_threads) schedule(static) reduction(+:total)
  for (long i = 0; i < n; ++i) {
    if (!(ep[i] > 0)) continue;                 // unobserved: log int N(mu; b, t) dmu = 0
    double lt[64];
    const double yi = yp[i], le = std::log(ep[i]), lgy = std::lgamma(yi + 1);
    for (int o = 0; o < Ko; ++o) {
      const double b = mp[i] + std::sqrt(2*wp[i])*xop[o];
      double mu = b;
      for (int it = 0; it < 100; ++it) {
        const double e = std::exp(le + mu);
        double step = (yi - e - (mu - b)/t)/(e + 1/t);
        step = std::max(-2.0, std::min(2.0, step));
        mu += step;
        if (std::fabs(step) < 1e-12) break;
      }
      const double s = 1/std::sqrt(std::exp(le + mu) + 1/t);
      double mx = -INFINITY;
      for (int k = 0; k < Ki; ++k) {
        const double node = mu + sqrt2*s*xip[k];
        lt[k] = yi*(le + node) - std::exp(le + node) - lgy - (node - b)*(node - b)/(2*t) - lc +
                xip[k]*xip[k] + std::log(wip[k]);
        if (lt[k] > mx) mx = lt[k];
      }
      double se = 0.0;
      for (int k = 0; k < Ki; ++k) se += std::exp(lt[k] - mx);
      total += wop[o]/sqpi*(mx + std::log(se) + std::log(sqrt2*s));
    }
  }
  return total;
}
