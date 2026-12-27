/* Stub: every function refuses until the model is written. */
#include "stationary.h"

#include <math.h>

int jacobi_step(int n, const double *a, const double *b, double *x)
{
    (void)n;
    (void)a;
    (void)b;
    (void)x;
    return -1;
}

int gauss_seidel_step(int n, const double *a, const double *b, double *x)
{
    (void)n;
    (void)a;
    (void)b;
    (void)x;
    return -1;
}

int iteration_matrix(int n, const double *a, int (*step)(int n, const double *a, const double *b, double *x), double *g)
{
    (void)n;
    (void)a;
    (void)step;
    (void)g;
    return -1;
}

double spectral_radius(int n, const double *g)
{
    (void)n;
    (void)g;
    return NAN;
}

double dominance(int n, const double *a)
{
    (void)n;
    (void)a;
    return NAN;
}
