/* Power iteration and test matrices with a known spectrum. Theory: docs/theory/01-power-iteration.md. */
#include "power.h"

#include <math.h>

void mat_vec(int n, const double *a, const double *x, double *y)
{
    for (int i = 0; i < n; i++) {
        double sum = 0;
        for (int j = 0; j < n; j++) {
            sum += a[i * n + j] * x[j];
        }
        y[i] = sum;
    }
}

static double dot(int n, const double *x, const double *y)
{
    double sum = 0;
    for (int i = 0; i < n; i++) {
        sum += x[i] * y[i];
    }
    return sum;
}

double rayleigh_quotient(int n, const double *a, const double *x)
{
    double ax[POWER_MAX];
    mat_vec(n, a, x, ax);
    return dot(n, x, ax) / dot(n, x, x);
}

double power_step(int n, const double *a, double *x)
{
    double ax[POWER_MAX];
    mat_vec(n, a, x, ax);
    double norm = sqrt(dot(n, ax, ax));
    if (norm == 0) {
        return 0;
    }
    for (int i = 0; i < n; i++) {
        x[i] = ax[i] / norm;
    }
    return norm;
}

/* ||A x - rho x|| for the unit vector x, and rho in *rho. */
static double residual_of(int n, const double *a, const double *x, double *rho)
{
    double ax[POWER_MAX], sum = 0;
    mat_vec(n, a, x, ax);
    *rho = dot(n, x, ax);
    for (int i = 0; i < n; i++) {
        double d = ax[i] - *rho * x[i];
        sum += d * d;
    }
    return sqrt(sum);
}

int power_iteration(int n, const double *a, double *x, int max_steps, double tol, double *lambda,
                    double *residual)
{
    double rho = NAN, res = NAN;
    int steps = -1;
    if (n >= 1 && n <= POWER_MAX && max_steps >= 0 && tol > 0) {
        for (int k = 1; k <= max_steps; k++) {
            if (power_step(n, a, x) == 0) {
                break;
            }
            res = residual_of(n, a, x, &rho);
            if (res <= tol * fabs(rho)) {
                steps = k;
                break;
            }
        }
    }
    if (lambda) {
        *lambda = rho;
    }
    if (residual) {
        *residual = res;
    }
    return steps;
}

int reflector_spectrum(int n, const double *lambda, const double *u, double *a)
{
    if (n < 1 || n > POWER_MAX) {
        return -1;
    }
    double uu = dot(n, u, u);
    if (uu == 0) {
        return -1;
    }
    /* H = I - 2 u u^T / u^T u is symmetric, so A_ij = sum_k H_ik lambda_k H_jk. */
    double h[POWER_MAX * POWER_MAX];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            h[i * n + j] = (i == j) - 2 * u[i] * u[j] / uu;
        }
    }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double sum = 0;
            for (int k = 0; k < n; k++) {
                sum += h[i * n + k] * lambda[k] * h[j * n + k];
            }
            a[i * n + j] = a[j * n + i] = sum;
        }
    }
    return 0;
}

int similar_spectrum(int n, const double *mu, const double *s, double *a)
{
    if (n < 1 || n > POWER_MAX) {
        return -1;
    }
    /* Row i of S^-1 solves S^T w = e_i; with S unit upper triangular, S^T is unit lower
     * triangular and forward substitution needs no division. */
    double inv[POWER_MAX * POWER_MAX];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double w = (i == j);
            for (int k = 0; k < j; k++) {
                w -= s[k * n + j] * inv[i * n + k];
            }
            inv[i * n + j] = w;
        }
    }
    /* A = S diag(mu) S^-1, with S_ik = 0 below the diagonal and 1 on it. */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0;
            for (int k = i; k < n; k++) {
                sum += (k == i ? 1.0 : s[i * n + k]) * mu[k] * inv[k * n + j];
            }
            a[i * n + j] = sum;
        }
    }
    return 0;
}
