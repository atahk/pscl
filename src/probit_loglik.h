#ifndef PROBIT_LOGLIK_H
#define PROBIT_LOGLIK_H

/* sum over j of log Phi(s[j] * mu[j]), where s[j] is +1 (yea), -1 (nay)
 * or 0 (missing, contributes nothing). Thread-safe. */
double probit_loglik(int m, const double *s, const double *mu);

#endif
