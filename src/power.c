/* Power iteration and test matrices with a known spectrum. Theory: docs/theory/01-power-iteration.md. */
#include "power.h"

#include <math.h>

void mat_vec(int n, const double *a, const double *x, double *y)
{
    (void)a;
    (void)x;
    for (int i = 0; i < n; i++) {
        y[i] = NAN;
    }
}

double rayleigh_quotient(int n, const double *a, const double *x)
{
    (void)n;
    (void)a;
    (void)x;
    return NAN;
}

double power_step(int n, const double *a, double *x)
{
    (void)n;
    (void)a;
    (void)x;
    return 0;
}

int power_iteration(int n, const double *a, double *x, int max_steps, double tol, double *lambda,
                    double *residual)
{
    (void)n;
    (void)a;
    (void)x;
    (void)max_steps;
    (void)tol;
    if (lambda) {
        *lambda = NAN;
    }
    if (residual) {
        *residual = NAN;
    }
    return -1;
}

int reflector_spectrum(int n, const double *lambda, const double *u, double *a)
{
    (void)lambda;
    (void)u;
    for (int i = 0; i < n * n; i++) {
        a[i] = NAN;
    }
    return -1;
}

int similar_spectrum(int n, const double *mu, const double *s, double *a)
{
    (void)mu;
    (void)s;
    for (int i = 0; i < n * n; i++) {
        a[i] = NAN;
    }
    return -1;
}
