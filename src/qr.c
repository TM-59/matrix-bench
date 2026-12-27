/* Stub: every function refuses until the model is written. */
#include "qr.h"

#include <math.h>

int hessenberg(int n, double *a)
{
    (void)n;
    (void)a;
    return -1;
}

int qr_step(int n, double *a, double shift)
{
    (void)n;
    (void)a;
    (void)shift;
    return -1;
}

double wilkinson_shift(int n, const double *a)
{
    (void)n;
    (void)a;
    return NAN;
}

int qr_eigenvalues(int n, double *a, double re[], double im[])
{
    (void)n;
    (void)a;
    (void)re;
    (void)im;
    return -1;
}
