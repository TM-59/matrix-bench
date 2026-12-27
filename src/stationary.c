/* Jacobi and Gauss-Seidel iteration. */
#include "stationary.h"

#include "qr.h"

#include <math.h>
#include <string.h>

/* x_i from equation i with the other entries taken from y. */
static double solve_row(int n, const double *a, const double *b, const double *y, int i)
{
    double sum = b[i];
    for (int j = 0; j < n; j++) {
        sum -= j == i ? 0 : a[i * n + j] * y[j];
    }
    return sum / a[i * n + i];
}

static int solvable(int n, const double *a)
{
    if (n < 1 || n > STATIONARY_MAX) {
        return 0;
    }
    for (int i = 0; i < n; i++) {
        if (a[i * n + i] == 0) {
            return 0;
        }
    }
    return 1;
}

int jacobi_step(int n, const double *a, const double *b, double *x)
{
    double old[STATIONARY_MAX];
    if (!solvable(n, a)) {
        return -1;
    }
    memcpy(old, x, (size_t)n * sizeof *x);
    for (int i = 0; i < n; i++) {
        x[i] = solve_row(n, a, b, old, i);
    }
    return 0;
}

int gauss_seidel_step(int n, const double *a, const double *b, double *x)
{
    if (!solvable(n, a)) {
        return -1;
    }
    for (int i = 0; i < n; i++) {
        x[i] = solve_row(n, a, b, x, i);
    }
    return 0;
}

int iteration_matrix(int n, const double *a,
                     int (*step)(int n, const double *a, const double *b, double *x), double *g)
{
    const double zero[STATIONARY_MAX] = {0};
    if (n < 1 || n > STATIONARY_MAX) {
        return -1;
    }
    for (int j = 0; j < n; j++) { /* with b = 0 the solution is 0 and x is the error */
        double x[STATIONARY_MAX] = {0};
        x[j] = 1;
        if (step(n, a, zero, x) != 0) {
            return -1;
        }
        for (int i = 0; i < n; i++) {
            g[i * n + j] = x[i];
        }
    }
    return 0;
}

double spectral_radius(int n, const double *g)
{
    double h[STATIONARY_MAX * STATIONARY_MAX], re[STATIONARY_MAX], im[STATIONARY_MAX], best = 0;
    if (n < 1 || n > STATIONARY_MAX) {
        return NAN;
    }
    memcpy(h, g, (size_t)(n * n) * sizeof *g);
    if (qr_eigenvalues(n, h, re, im) < 0) {
        return NAN;
    }
    for (int i = 0; i < n; i++) {
        best = fmax(best, hypot(re[i], im[i]));
    }
    return best;
}

double dominance(int n, const double *a)
{
    double best = 0;
    if (n < 1 || n > STATIONARY_MAX) {
        return NAN;
    }
    for (int i = 0; i < n; i++) {
        double sum = 0;
        for (int j = 0; j < n; j++) {
            sum += j == i ? 0 : fabs(a[i * n + j]);
        }
        best = fmax(best, sum / fabs(a[i * n + i]));
    }
    return best;
}
