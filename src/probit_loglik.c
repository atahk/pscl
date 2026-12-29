/****************************************************************
 ** probit_loglik.c -- vectorisable probit log-likelihood for one row
 ** of the roll call matrix, used by IDEAL_v6.
 **
 ** With a = |z| and R(a) = exp(a^2/2) * Phi(-a),
 **   log Phi(z) = -a^2/2 + log R(a)               z < 0
 **              = log(1 - exp(-a^2/2) * R(a))     z >= 0
 ** R(a) = t * P(2t - 1), t = 1/(1 + 0.2a), with P a degree-14 Chebyshev
 ** fit: relative error below 2e-11 for all a >= 0. R(a) decays only
 ** like 1/a, so products of PER_LOG factors do not underflow however
 ** extreme z is, and log() is called once per product.
 ****************************************************************/

#include <math.h>
#include <stdint.h>
#include <string.h>
#include "probit_loglik.h"

#define BLOCK 256     /* fits in L1 */
#define PER_LOG 16    /* factors multiplied together per log() */

/* exp(x) for -700 <= x <= 0; relative error about 1e-13 */
static inline double exp_neg(double x)
{
  const double magic = 6755399441055744.0;            /* 1.5 * 2^52 */
  double k = x * 1.4426950408889634 + magic, r, p;
  int64_t bits;
  memcpy(&bits, &k, sizeof bits);                     /* low bits hold round(x/log 2) */
  k -= magic;
  r = (x - k * 6.93147180369123816490e-01) - k * 1.90821492927058770002e-10;
  p = 1.0/39916800;
  p = p * r + 1.0/3628800;
  p = p * r + 1.0/362880;
  p = p * r + 1.0/40320;
  p = p * r + 1.0/5040;
  p = p * r + 1.0/720;
  p = p * r + 1.0/120;
  p = p * r + 1.0/24;
  p = p * r + 1.0/6;
  p = p * r + 0.5;
  p = p * r + 1.0;
  p = p * r + 1.0;
  bits = (int64_t)((uint64_t)(bits + 1023) << 52);    /* 2^k */
  memcpy(&r, &bits, sizeof r);
  return p * r;
}

static inline double mills_ratio(double a)
{
  const double t = 1.0 / (1.0 + 0.2 * a), u = 2.0 * t - 1.0;
  double p = -3.1847352743931179e-07;
  p = p * u - 5.9508471143861923e-07;
  p = p * u + 3.022074178839737e-06;
  p = p * u + 9.6723362841349447e-06;
  p = p * u - 1.1648469629732852e-05;
  p = p * u - 0.00010877294871072945;
  p = p * u - 0.00015966368861835558;
  p = p * u + 0.00059859229002847162;
  p = p * u + 0.0041590318673547988;
  p = p * u + 0.013823744998012937;
  p = p * u + 0.033004071538559825;
  p = p * u + 0.062706629745900896;
  p = p * u + 0.099061123239200383;
  p = p * u + 0.13307650062045442;
  p = p * u + 0.15383860995001303;
  return t * p;
}

/* Overwrites f[0..m-1] with the factors R or 1 - exp(-h)R described
 * above, returning the sum of the a^2/2 terms. */
static double factors(int m, const double *s, const double *mu, double *f)
{
  double quad = 0.0;
  int j;
  #pragma omp simd reduction(+:quad)
  for (j = 0; j < m; j++) {
    const double z = s[j] * mu[j], a = fabs(z), h = 0.5 * a * a;
    const double R = mills_ratio(a);
    const double up = 1.0 - exp_neg(h < 700.0 ? -h : -700.0) * R;
    const double v = (z < 0.0) ? R : up;
    f[j] = (s[j] == 0.0) ? 1.0 : v;
    quad += (z < 0.0) ? h : 0.0;
  }
  return quad;
}

double probit_loglik(int m, const double *s, const double *mu)
{
  double ll = 0.0, f[BLOCK];
  int j, c, e, len;

  for (c = 0; c < m; c += BLOCK) {
    len = (m - c < BLOCK) ? m - c : BLOCK;
    ll -= factors(len, s + c, mu + c, f);
    for (j = len; j % PER_LOG != 0; j++) f[j] = 1.0;   /* BLOCK is a multiple */
    for (e = 0; e < len; e += PER_LOG) {
      double p0 = 1.0, p1 = 1.0, p2 = 1.0, p3 = 1.0;   /* break the chain */
      for (j = e; j < e + PER_LOG; j += 4) {
        p0 *= f[j]; p1 *= f[j+1]; p2 *= f[j+2]; p3 *= f[j+3];
      }
      ll += log((p0 * p1) * (p2 * p3));
    }
  }
  return ll;
}

/* .C wrapper, registered so that tests/ can check accuracy */
void probit_loglik_test(int *m, double *s, double *mu, double *out)
{
  *out = probit_loglik(*m, s, mu);
}
