/****************************************************************
 ** IDEAL_v6: row-fused, parameter-expanded Gibbs sampler for ideal().
 **
 ** Same model and conditionals as IDEAL.c, organised so that the
 ** n x m matrix ystar is never stored. In one pass per legislator i:
 **
 **   ystar[i,]  | x[i,], beta     (truncated normals, row buffer)
 **   x[i,]      | ystar[i,], beta
 **   accumulate x[i,] * ystar[i,] into X'ystar
 **
 ** followed by beta[j,] | ystar, x for every item. This is the usual
 ** ystar -> x -> beta scan, because ystar[i,] and x[i,] depend on the
 ** other legislators only through beta.
 **
 ** Two further moves improve mixing. Both leave the posterior invariant:
 **
 **  (1) Per-item rescaling of ystar[,j] (Liu & Wu 1999, PX-DA with Haar
 **      measure): with beta[j,] integrated out,
 **        g^2 ~ Gamma(n_j/2, rate = RSS_j/2),
 **        RSS_j = ystar'ystar - r'(X'X + V^-1)^-1 r,   r = X'ystar,
 **      and beta[j,] is then drawn given g * ystar[,j]. Rescaling keeps
 **      every sign constraint. Valid as written only for zero prior
 **      means, so items with non-zero prior means skip it.
 **
 **  (2) d = 1: Gibbs/slice updates along the two directions that leave
 **      the likelihood unchanged, x + a with difficulty + a * disc, and
 **      c * x with disc / c (c > 0, so polarity never flips). Skipped
 **      under use.voter, where the scan does not target a joint
 **      posterior for (x, beta).
 **
 ** RNG: one PCG32 stream per legislator and per item, seeded from R's
 ** RNG; the X'ystar accumulation uses a fixed number of blocks. Results
 ** are therefore identical for any number of threads.
 **
 ** All matrices are column-major, as passed from R. Memory is R_alloc'd,
 ** so it is released on error or user interrupt.
 ****************************************************************/

/* omp.h before any R header: see IDEAL_v5.c */
#ifdef _OPENMP
#include <omp.h>
#endif
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <R.h>
#include <Rmath.h>
#include <R_ext/Utils.h>
#include "pcg.h"
#include "dtnorm_omp.h"

#define V6_BLOCKS 32   /* fixed: changing it changes rounding, not validity */

static double *dalloc(size_t len)
{
  return (double *) R_alloc(len ? len : 1, sizeof(double));
}

/* In-place lower Cholesky of the p x p matrix A; returns 0 on failure. */
static int chol_lower(double *A, int p)
{
  int i, j, k;
  double s;
  for (i = 0; i < p; i++) {
    for (j = 0; j <= i; j++) {
      s = A[i*p+j];
      for (k = 0; k < j; k++) s -= A[i*p+k] * A[j*p+k];
      if (i == j) {
        if (!(s > 0.0)) return 0;
        A[i*p+i] = sqrt(s);
      } else {
        A[i*p+j] = s / A[j*p+j];
      }
    }
  }
  return 1;
}

/* u = L^-1 r */
static void forward_solve(const double *L, int p, const double *r, double *u)
{
  int i, k;
  double s;
  for (i = 0; i < p; i++) {
    s = r[i];
    for (k = 0; k < i; k++) s -= L[i*p+k] * u[k];
    u[i] = s / L[i*p+i];
  }
}

/* out ~ N(A^-1 r, A^-1), given A = LL' and u = L^-1 r; overwrites u */
static void draw_mvn(const double *L, int p, double *u, double *out, pcg_t *g)
{
  int i, k;
  double s;
  for (i = 0; i < p; i++) u[i] += pcg_norm(g);
  for (i = p - 1; i >= 0; i--) {
    s = u[i];
    for (k = i + 1; k < p; k++) s -= L[k*p+i] * out[k];
    out[i] = s / L[i*p+i];
  }
}

/* Gamma(shape a >= 1/2, rate 1): Marsaglia & Tsang (2000) */
static double pcg_gamma(pcg_t *g, double a)
{
  double boost = 1.0, D, C, z, v;
  if (a < 1.0) {
    boost = pow(pcg_unif(g), 1.0 / a);
    a += 1.0;
  }
  D = a - 1.0 / 3.0;
  C = 1.0 / sqrt(9.0 * D);
  for (;;) {
    z = pcg_norm(g);
    v = 1.0 + C * z;
    if (v <= 0.0) continue;
    v = v * v * v;
    if (log(pcg_unif(g)) < 0.5 * z * z + D - D * v + D * log(v))
      return boost * D * v;
  }
}

static void seed_stream(pcg_t *g, uint64_t stream)
{
  uint64_t hi = (uint64_t)(unif_rand() * 4294967296.0);
  uint64_t lo = (uint64_t)(unif_rand() * 4294967296.0);
  pcg_seed(g, (hi << 32) ^ lo, stream);
}

/* log density of u = log(c) for the move (c * x, disc / c), up to a constant */
static double scale_lp(double u, double nm, double Sx, double Lx,
                       double Sb, double Lb)
{
  double c = exp(u), ci = exp(-u);
  return nm * u - 0.5 * c * c * Sx + c * Lx - 0.5 * ci * ci * Sb + ci * Lb;
}

/* Move (2) in the header; d = 1 only. */
static void shift_and_scale(double *x, double *b, int n, int m,
                            const double *xp, const double *xpv,
                            const double *bp, const double *bpv, pcg_t *g)
{
  double *disc = b, *diff = b + m;
  double prec = 0.0, num = 0.0, a;
  double Sx = 0.0, Lx = 0.0, Sb = 0.0, Lb = 0.0, nm = (double)n - (double)m;
  double level, lo, hi, u, c, w = 0.1;
  int i, j;

  for (i = 0; i < n; i++) {
    prec += xpv[i];
    num  += xpv[i] * (xp[i] - x[i]);
  }
  for (j = 0; j < m; j++) {
    prec += bpv[j+m] * disc[j] * disc[j];
    num  += bpv[j+m] * disc[j] * (bp[j+m] - diff[j]);
  }
  if (prec > 0.0 && R_FINITE(prec) && R_FINITE(num)) {
    a = num / prec + pcg_norm(g) / sqrt(prec);
    for (i = 0; i < n; i++) x[i] += a;
    for (j = 0; j < m; j++) diff[j] += a * disc[j];
  }

  for (i = 0; i < n; i++) {
    Sx += xpv[i] * x[i] * x[i];
    Lx += xpv[i] * x[i] * xp[i];
  }
  for (j = 0; j < m; j++) {
    Sb += bpv[j] * disc[j] * disc[j];
    Lb += bpv[j] * disc[j] * bp[j];
  }
  /* Sx, Sb > 0 make the density vanish in both tails, so the slice is
     bounded and the loops below terminate. */
  if (!(Sx > 0.0 && Sb > 0.0 && R_FINITE(Sx) && R_FINITE(Sb) &&
        R_FINITE(Lx) && R_FINITE(Lb))) return;
  level = scale_lp(0.0, nm, Sx, Lx, Sb, Lb) - pcg_exp(g);
  lo = -w * pcg_unif(g);
  hi = lo + w;
  while (scale_lp(lo, nm, Sx, Lx, Sb, Lb) > level) lo -= w;
  while (scale_lp(hi, nm, Sx, Lx, Sb, Lb) > level) hi += w;
  for (;;) {
    u = lo + (hi - lo) * pcg_unif(g);
    if (scale_lp(u, nm, Sx, Lx, Sb, Lb) >= level) break;
    if (u < 0.0) lo = u; else hi = u;
    if (hi - lo < 1e-14) { u = 0.0; break; }
  }
  c = exp(u);
  for (i = 0; i < n; i++) x[i] *= c;
  for (j = 0; j < m; j++) disc[j] /= c;
}

void IDEAL_v6(int *n1, int *m1, int *d1, double *y, int *maxiter1, int *thin1,
              int *impute1, int *mda, double *xp,
              double *xpv, double *bp, double *bpv,
              double *xstart, double *bstart, double *xoutput, double *boutput,
              int *burnin1, int *usefile, int *bsave, char **filename1, int *verbose1,
              int *limitvoters1, int *usevoter, int *nthreads1)
{
  const int n = *n1, m = *m1, d = *d1, q = d + 1, w = q + 1;
  const int maxiter = *maxiter1, thin = *thin1, burnin = *burnin1;
  const int impute = *impute1, limit = *limitvoters1 > 0;
  const size_t xlen = (size_t)n * d, blen = (size_t)m * q;
  const size_t acclen = (size_t)w * m;
  const size_t wrk = (size_t)q * q + 3 * (size_t)q;
  int n_threads = *nthreads1, i, j, k, l, iter, inloop, nobs_all = 0, bad = 0;
  size_t e, xcur = 0, bcur = 0, nmiss = 0, c;
  double *x, *b, *s, *obs, *acc, *BB, *XX, *thr_mu, *thr_ys, *thr_wrk, pct;
  int *thr_rej;
  size_t *mi, *mj;
  int *mil, *mjl;
  pcg_t *rx, *rb, rg;
  FILE *ofp = NULL;

  (void) mda;
  if (n_threads < 1) n_threads = 1;

  x = dalloc(xlen);  memcpy(x, xstart, xlen * sizeof(double));
  b = dalloc(blen);  memcpy(b, bstart, blen * sizeof(double));

  /* Row-major sign of each vote: +1 yea, -1 nay, 0 missing. */
  s = dalloc((size_t)n * m);
  for (i = 0; i < n; i++)
    for (j = 0; j < m; j++) {
      double v = y[i + (size_t)j * n];
      if (v == 9.0) nmiss++;
      s[(size_t)i * m + j] = (v == 9.0) ? 0.0 : (v > 0.0 ? 1.0 : -1.0);
    }

  /* Missing cells by legislator (mi, mil) and by item (mj, mjl). */
  mi  = (size_t *) R_alloc((size_t)n + 1, sizeof(size_t));
  mj  = (size_t *) R_alloc((size_t)m + 1, sizeof(size_t));
  mil = (int *) R_alloc(nmiss + 1, sizeof(int));
  mjl = (int *) R_alloc(nmiss + 1, sizeof(int));
  for (c = 0, i = 0; i < n; i++) {
    mi[i] = c;
    for (j = 0; j < m; j++) if (s[(size_t)i * m + j] == 0.0) mil[c++] = j;
  }
  mi[n] = c;
  for (c = 0, j = 0; j < m; j++) {
    mj[j] = c;
    for (i = 0; i < n; i++) if (s[(size_t)i * m + j] == 0.0) mjl[c++] = i;
  }
  mj[m] = c;

  for (i = 0; i < n; i++) nobs_all += (!limit || usevoter[i] > 0);

  rx = (pcg_t *) R_alloc(n, sizeof(pcg_t));
  rb = (pcg_t *) R_alloc(m, sizeof(pcg_t));
  GetRNGstate();
  for (i = 0; i < n; i++) seed_stream(&rx[i], (uint64_t)i + 1);
  for (j = 0; j < m; j++) seed_stream(&rb[j], (uint64_t)n + j + 1);
  seed_stream(&rg, (uint64_t)n + m + 1);
  PutRNGstate();

  acc     = dalloc(V6_BLOCKS * acclen);
  BB      = dalloc((size_t)d * d);
  XX      = dalloc((size_t)q * q);
  obs     = dalloc(m);              /* all-ones row, for impute = TRUE */
  for (j = 0; j < m; j++) obs[j] = 1.0;
  thr_mu  = dalloc((size_t)n_threads * m);
  thr_ys  = dalloc((size_t)n_threads * m);
  thr_wrk = dalloc((size_t)n_threads * wrk);
  thr_rej = (int *) R_alloc((size_t)n_threads * m, sizeof(int));

  if (*usefile) {
    ofp = fopen(R_ExpandFileName(*filename1), "a");
    if (ofp == NULL) error("Can't open outfile file!\n");
  }
  if (burnin == 0 && !*usefile) {   /* start values are the first record */
    memcpy(xoutput, x, xlen * sizeof(double));
    xcur = xlen;
    if (*bsave) {
      memcpy(boutput, b, blen * sizeof(double));
      bcur = blen;
    }
  }

  iter = 0;
  while (iter < maxiter) {
    for (inloop = 0; inloop < thin && iter < maxiter; inloop++) {
      iter++;
      if (*verbose1) {
        pct = iter / (maxiter * 1.0) * 20.0;
        if (pct == round(pct))
          Rprintf("\nCurrent Iteration: %d (%.0lf%% of %d iterations requested)",
                  iter, round(pct * 5.0), maxiter);
      }

      /* B'B over all items; missing items are subtracted per legislator */
      for (k = 0; k < d; k++)
        for (l = 0; l <= k; l++) {
          double t = 0.0;
          for (j = 0; j < m; j++) t += b[j + (size_t)k*m] * b[j + (size_t)l*m];
          BB[k*d+l] = BB[l*d+k] = t;
        }

#ifdef _OPENMP
      #pragma omp parallel num_threads(n_threads) private(i, j, k, l)
#endif
      {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        double *mu = thr_mu + (size_t)tid * m, *ys = thr_ys + (size_t)tid * m;
        double *P = thr_wrk + (size_t)tid * wrk;
        double *r = P + q*q, *u = r + q, *out = u + q;
        int *rej = thr_rej + (size_t)tid * m;
        const double *diff = b + (size_t)d * m;
        int blk, t, nr;
        size_t z;

#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 1)
#endif
        for (blk = 0; blk < V6_BLOCKS; blk++) {
          double *A = acc + blk * acclen;
          double *Ad = A + (size_t)d * m, *As = A + (size_t)q * m;
          const int i0 = (int)((int64_t)blk * n / V6_BLOCKS);
          const int i1 = (int)((int64_t)(blk + 1) * n / V6_BLOCKS);
          memset(A, 0, acclen * sizeof(double));

          for (i = i0; i < i1; i++) {
            const double *si = s + (size_t)i * m;
            pcg_t g = rx[i];            /* local copy: no false sharing */

            for (j = 0; j < m; j++) mu[j] = -diff[j];
            for (k = 0; k < d; k++) {
              const double xk = x[i + (size_t)k*n], *bk = b + (size_t)k*m;
              #pragma omp simd
              for (j = 0; j < m; j++) mu[j] += xk * bk[j];
            }

            /* ystar = sign * t with t = sign*mu + z, z ~ N(0,1), t > 0.
               Try one draw everywhere, then redo only the rejections
               with the tail-safe truncated normal sampler. */
            for (j = 0; j < m; j++) ys[j] = pcg_norm(&g);
            #pragma omp simd
            for (j = 0; j < m; j++) ys[j] += si[j] * mu[j];
            nr = 0;
            for (j = 0; j < m; j++) {
              rej[nr] = j;
              nr += (ys[j] <= 0.0) & (si[j] != 0.0);
            }
            for (t = 0; t < nr; t++) {
              double a;
              j = rej[t];
              a = si[j] * mu[j];
              ys[j] = a + dtnorm_std_omp(&g, -a);
            }
            if (impute) {               /* missing: untruncated N(mu, 1) */
              for (z = mi[i]; z < mi[i+1]; z++) ys[mil[z]] += mu[mil[z]];
              #pragma omp simd
              for (j = 0; j < m; j++) ys[j] *= (si[j] < 0.0) ? -1.0 : 1.0;
            } else {                    /* missing: contributes nothing */
              #pragma omp simd
              for (j = 0; j < m; j++) ys[j] *= si[j];
            }

            /* x[i,] | ystar[i,], beta */
            {
              const double *o = impute ? obs : si;   /* o^2 = 1 if used */
              for (k = 0; k < d; k++) {
                const double *bk = b + (size_t)k*m;
                double sum = 0.0;
                #pragma omp simd reduction(+:sum)
                for (j = 0; j < m; j++)
                  sum += bk[j] * (ys[j] + o[j] * o[j] * diff[j]);
                r[k] = sum + xpv[i + (size_t)k*n] * xp[i + (size_t)k*n];
              }
            }
            for (k = 0; k < d*d; k++) P[k] = BB[k];
            if (!impute)
              for (z = mi[i]; z < mi[i+1]; z++) {
                j = mil[z];
                for (k = 0; k < d; k++)
                  for (l = 0; l < d; l++)
                    P[k*d+l] -= b[j + (size_t)k*m] * b[j + (size_t)l*m];
              }
            for (k = 0; k < d; k++) P[k*d+k] += xpv[i + (size_t)k*n];
            if (!chol_lower(P, d)) {
#ifdef _OPENMP
              #pragma omp atomic write
#endif
              bad = 1;
            } else {
              forward_solve(P, d, r, u);
              draw_mvn(P, d, u, out, &g);
              for (k = 0; k < d; k++) x[i + (size_t)k*n] = out[k];
            }
            rx[i] = g;

            /* X'ystar and ystar'ystar, for the item updates */
            if (!limit || usevoter[i] > 0) {
              for (k = 0; k < d; k++) {
                const double xk = x[i + (size_t)k*n];
                double *Ak = A + (size_t)k*m;
                #pragma omp simd
                for (j = 0; j < m; j++) Ak[j] += xk * ys[j];
              }
              #pragma omp simd
              for (j = 0; j < m; j++) {
                Ad[j] -= ys[j];
                As[j] += ys[j] * ys[j];
              }
            }
          }
        }

        /* Sum the blocks into block 0, always in the same order */
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (t = 0; t < w; t++) {
          double *a = acc + (size_t)t * m;
          for (blk = 1; blk < V6_BLOCKS; blk++) {
            const double *f = acc + blk * acclen + (size_t)t * m;
            for (j = 0; j < m; j++) a[j] += f[j];
          }
        }

#ifdef _OPENMP
        #pragma omp single
#endif
        {
          for (k = 0; k < q; k++)
            for (l = 0; l <= k; l++) {
              double sum = 0.0;
              for (i = 0; i < n; i++) {
                if (limit && usevoter[i] <= 0) continue;
                sum += (k < d ? x[i + (size_t)k*n] : -1.0) *
                       (l < d ? x[i + (size_t)l*n] : -1.0);
              }
              XX[k*q+l] = XX[l*q+k] = sum;
            }
        }

        /* beta[j,] | ystar, x */
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (j = 0; j < m; j++) {
          int zero_mean = 1, nobs = nobs_all;
          for (k = 0; k < q*q; k++) P[k] = XX[k];
          if (!impute)
            for (z = mj[j]; z < mj[j+1]; z++) {
              i = mjl[z];
              if (limit && usevoter[i] <= 0) continue;
              nobs--;
              for (k = 0; k < q; k++) {
                const double xk = k < d ? x[i + (size_t)k*n] : -1.0;
                for (l = 0; l < q; l++)
                  P[k*q+l] -= xk * (l < d ? x[i + (size_t)l*n] : -1.0);
              }
            }
          for (k = 0; k < q; k++) {
            const size_t jk = j + (size_t)k*m;
            P[k*q+k] += bpv[jk];
            r[k] = acc[jk] + bpv[jk] * bp[jk];
            if (bp[jk] != 0.0) zero_mean = 0;
          }
          if (!chol_lower(P, q)) {
#ifdef _OPENMP
            #pragma omp atomic write
#endif
            bad = 1;
            continue;
          }
          forward_solve(P, q, r, u);

          if (zero_mean && nobs > 0) {  /* PX-DA rescaling of ystar[,j] */
            double rss = acc[j + (size_t)q*m];
            for (k = 0; k < q; k++) rss -= u[k] * u[k];
            if (rss > 0.0) {
              const double scale = sqrt(2.0 * pcg_gamma(&rb[j], 0.5 * nobs) / rss);
              for (k = 0; k < q; k++) u[k] *= scale;
            }
          }
          draw_mvn(P, q, u, out, &rb[j]);
          for (k = 0; k < q; k++) b[j + (size_t)k*m] = out[k];
        }
      } /* end parallel */

      if (bad) {
        if (ofp != NULL) fclose(ofp);
        error("ideal: posterior precision matrix not positive definite at iteration %d\n",
              iter);
      }

      if (d == 1 && !limit)
        shift_and_scale(x, b, n, m, xp, xpv, bp, bpv, &rg);

      R_CheckUserInterrupt();
    }

    if (iter >= burnin) {
      if (*usefile) {
        fprintf(ofp, "%d", iter);
        for (e = 0; e < xlen; e++) fprintf(ofp, ",%f", x[e]);
        if (*bsave) for (e = 0; e < blen; e++) fprintf(ofp, ",%f", b[e]);
        fprintf(ofp, "\n");
      } else {
        memcpy(xoutput + xcur, x, xlen * sizeof(double));
        xcur += xlen;
        if (*bsave) {
          memcpy(boutput + bcur, b, blen * sizeof(double));
          bcur += blen;
        }
      }
    }
  }

  if (ofp != NULL) fclose(ofp);
}
