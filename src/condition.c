/* Stub: every function refuses until the model is written. */
#include "condition.h"

#include <math.h>

int lu_factor(int n, double *a, int row[])
{
    (void)n;
    (void)a;
    (void)row;
    return -1;
}

void lu_solve(int n, const double *lu, const int row[], const double *b, double *x)
{
    (void)n;
    (void)lu;
    (void)row;
    (void)b;
    (void)x;
}

double condition_number(int n, const double *a)
{
    (void)n;
    (void)a;
    return NAN;
}

int hilbert(int n, double *h)
{
    (void)n;
    (void)h;
    return -1;
}

int hilbert_inverse(int n, double *h)
{
    (void)n;
    (void)h;
    return -1;
}
