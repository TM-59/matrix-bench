/* Stub: every function refuses until the model is written. */
#include "cg.h"

#include <math.h>

int cg_start(CG *s, int n, const double *b)
{
    (void)s;
    (void)n;
    (void)b;
    return -1;
}

double cg_step(CG *s, const double *a)
{
    (void)s;
    (void)a;
    return NAN;
}

double steepest_step(int n, const double *a, const double *b, double *x)
{
    (void)n;
    (void)a;
    (void)b;
    (void)x;
    return NAN;
}

double a_norm(int n, const double *a, const double *e)
{
    (void)n;
    (void)a;
    (void)e;
    return NAN;
}

double cg_bound(double kappa, int k)
{
    (void)kappa;
    (void)k;
    return NAN;
}

double steepest_bound(double kappa, int k)
{
    (void)kappa;
    (void)k;
    return NAN;
}
