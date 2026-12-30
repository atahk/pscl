#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

#include "IDEAL_C.h"
#include "pi.h"

/* same signature as IDEAL */
void IDEAL_v2(int *n1, int *m1, int *d1, double *y1, int *maxiter1, int *thin1,
	      int *impute1, int *mda, double *xpriormeans1,
	      double *xpriorprec1, double *bpriormeans1, double *bpriorprec1,
	      double *xstart1, double *bstart1, double *xoutput, double *boutput,
	      int *burnin1, int *usefile, int *bsave, char **filename1, int *verbose1,
	      int *limitvoters1, int *usevoter);

void IDEAL_v3(int *n1, int *m1, int *d1, double *y1, int *maxiter1, int *thin1,
	      int *impute1, int *mda, double *xpriormeans1,
	      double *xpriorprec1, double *bpriormeans1, double *bpriorprec1,
	      double *xstart1, double *bstart1, double *xoutput, double *boutput,
	      int *burnin1, int *usefile, int *bsave, char **filename1, int *verbose1,
	      int *limitvoters1, int *usevoter);

void IDEAL_v4(int *n1, int *m1, int *d1, double *y1, int *maxiter1, int *thin1,
	      int *impute1, int *mda, double *xpriormeans1,
	      double *xpriorprec1, double *bpriormeans1, double *bpriorprec1,
	      double *xstart1, double *bstart1, double *xoutput, double *boutput,
	      int *burnin1, int *usefile, int *bsave, char **filename1, int *verbose1,
	      int *limitvoters1, int *usevoter);

void IDEAL_v5(int *n1, int *m1, int *d1, double *y1, int *maxiter1, int *thin1,
	      int *impute1, int *mda, double *xpriormeans1,
	      double *xpriorprec1, double *bpriormeans1, double *bpriorprec1,
	      double *xstart1, double *bstart1, double *xoutput, double *boutput,
	      int *burnin1, int *usefile, int *bsave, char **filename1, int *verbose1,
	      int *limitvoters1, int *usevoter, int *nthreads1);

/* as IDEAL_v5, plus augment1 */
void IDEAL_v6(int *n1, int *m1, int *d1, double *y1, int *maxiter1, int *thin1,
	      int *impute1, int *mda, double *xpriormeans1,
	      double *xpriorprec1, double *bpriormeans1, double *bpriorprec1,
	      double *xstart1, double *bstart1, double *xoutput, double *boutput,
	      int *burnin1, int *usefile, int *bsave, char **filename1, int *verbose1,
	      int *limitvoters1, int *usevoter, int *nthreads1, int *augment1);

void pcg_norm_draws(int *n, int *seed, double *out);
void probit_loglik_test(int *m, double *s, double *mu, double *out);

static R_NativePrimitiveArgType IDEAL_t[] = {
  INTSXP, INTSXP, INTSXP, REALSXP, INTSXP, INTSXP,
  INTSXP, INTSXP, REALSXP,
  REALSXP, REALSXP, REALSXP,
  REALSXP, REALSXP, REALSXP, REALSXP,
  INTSXP, LGLSXP, LGLSXP, STRSXP, LGLSXP,
  LGLSXP, INTSXP
};

static R_NativePrimitiveArgType IDEAL_v5_t[] = {
  INTSXP, INTSXP, INTSXP, REALSXP, INTSXP, INTSXP,
  INTSXP, INTSXP, REALSXP,
  REALSXP, REALSXP, REALSXP,
  REALSXP, REALSXP, REALSXP, REALSXP,
  INTSXP, LGLSXP, LGLSXP, STRSXP, LGLSXP,
  LGLSXP, INTSXP, INTSXP
};

static R_NativePrimitiveArgType IDEAL_v6_t[] = {
  INTSXP, INTSXP, INTSXP, REALSXP, INTSXP, INTSXP,
  INTSXP, INTSXP, REALSXP,
  REALSXP, REALSXP, REALSXP,
  REALSXP, REALSXP, REALSXP, REALSXP,
  INTSXP, LGLSXP, LGLSXP, STRSXP, LGLSXP,
  LGLSXP, INTSXP, INTSXP, LGLSXP
};

static R_NativePrimitiveArgType pcg_norm_draws_t[] = {
  INTSXP, INTSXP, REALSXP
};

static R_NativePrimitiveArgType probit_loglik_test_t[] = {
  INTSXP, REALSXP, REALSXP, REALSXP
};

static R_NativePrimitiveArgType simpi_t[] = {
  INTSXP, INTSXP
};

static const R_CMethodDef cMethods[] = {
  {"IDEAL",    (DL_FUNC) &IDEAL,    23, IDEAL_t},
  {"IDEAL_v2", (DL_FUNC) &IDEAL_v2, 23, IDEAL_t},
  {"IDEAL_v3", (DL_FUNC) &IDEAL_v3, 23, IDEAL_t},
  {"IDEAL_v4", (DL_FUNC) &IDEAL_v4, 23, IDEAL_t},
  {"IDEAL_v5", (DL_FUNC) &IDEAL_v5, 24, IDEAL_v5_t},
  {"IDEAL_v6", (DL_FUNC) &IDEAL_v6, 25, IDEAL_v6_t},
  {"pcg_norm_draws", (DL_FUNC) &pcg_norm_draws, 3, pcg_norm_draws_t},
  {"probit_loglik_test", (DL_FUNC) &probit_loglik_test, 4, probit_loglik_test_t},
  {"simpi",    (DL_FUNC) &simpi,     2, simpi_t},
  {NULL, NULL, 0, NULL}
};

void R_init_pscl(DllInfo *dll)
{
  R_registerRoutines(dll, cMethods, NULL, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
