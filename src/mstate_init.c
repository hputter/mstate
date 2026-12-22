#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>

/* FIXME: 
Check these declarations against the C/Fortran source code.
*/

/* .C calls */
extern void agmssurv(int *sn, int *sp, int *svar, int *smethod, int *sH, int *sK, int *snt, double *y, double *score, double *xmat, double *varcov, int *strata, int *kstrata, double *unt, double *newx, double *newrisk, double *Haz, double *varHaz, double *d, double *work);

static const R_CMethodDef CEntries[] = {
  {"agmssurv", (DL_FUNC) &agmssurv, 20},
  {NULL, NULL, 0}
};

void R_init_mstate(DllInfo *dll)
{
  R_registerRoutines(dll, CEntries, NULL, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
