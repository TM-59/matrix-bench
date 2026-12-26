/* Power iteration against theory: docs/theory/01-power-iteration.md (S01-S03). The eigenvectors of
 * the test matrices, the angle and the rates are computed here again, independently of src/power.c,
 * so a wrong formula there cannot pass. */
#include "../src/power.h"
#include "check.h"

#include <math.h>

enum { N = 5, M = 4 };
static const double U[N] = {1, 2, 3, 4, 5};
static const double LAMBDA[N] = {10, 7, 3, 1, -0.5};
static const double MU[M] = {5, -4, 2, 1};

/* S_ij = 1 / (i + j) above the diagonal (1-based), 1 on it, 0 below. */
static void triangular(double s[M * M])
{
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < M; j++) {
            s[i * M + j] = j > i ? 1.0 / (i + j + 2) : (i == j ? 1.0 : 0.0);
        }
    }
}

/* Column i of H = I - 2 u u^T / u^T u. */
static void reflector_column(int i, double v[N])
{
    double uu = 0;
    for (int j = 0; j < N; j++) {
        uu += U[j] * U[j];
    }
    for (int j = 0; j < N; j++) {
        v[j] = (i == j) - 2 * U[j] * U[i] / uu;
    }
}

/* tan of the angle between x and v, from the part of x perpendicular to v (no cancellation). */
static double tan_angle(int n, const double *x, const double *v)
{
    double vv = 0, xv = 0, perp = 0;
    for (int j = 0; j < n; j++) {
        vv += v[j] * v[j];
        xv += x[j] * v[j];
    }
    for (int j = 0; j < n; j++) {
        double p = x[j] - xv / vv * v[j];
        perp += p * p;
    }
    return sqrt(perp) / (fabs(xv) / sqrt(vv));
}

/* The larger of m and d, and NaN when either is NaN (fmax would drop it and let a NaN pass). */
static double worse(double m, double d)
{
    return (isnan(m) || isnan(d)) ? NAN : (d <= m ? m : d);
}

/* worse keeps a NaN held in either argument, so an error seeded with NaN for a refused call stays
 * NaN after finite values are folded in. */
static void test_worse_keeps_nan(void)
{
    CHECK(isnan(worse(NAN, 1.0)));
    CHECK(isnan(worse(1.0, NAN)));
    CHECK(worse(1.0, 2.0) == 2.0);
    CHECK(worse(2.0, 1.0) == 2.0);
}

static void start(int n, double *x)
{
    for (int j = 0; j < n; j++) {
        x[j] = 1 / sqrt((double)n);
    }
}

/* Observed rate per step of tan(angle to v) between steps from and to. */
static double direction_rate(int n, const double *a, const double *v, int from, int to)
{
    double x[POWER_MAX], ta = NAN;
    start(n, x);
    for (int k = 1; k <= to; k++) {
        if (power_step(n, a, x) == 0) {
            return NAN;
        }
        if (k == from) {
            ta = tan_angle(n, x, v);
        }
    }
    return pow(tan_angle(n, x, v) / ta, 1.0 / (to - from));
}

/* Observed rate per step of |rho(x_k) - lambda| between steps from and to. */
static double rayleigh_rate(int n, const double *a, double lambda, int from, int to)
{
    double x[POWER_MAX], ea = NAN;
    start(n, x);
    for (int k = 1; k <= to; k++) {
        if (power_step(n, a, x) == 0) {
            return NAN;
        }
        if (k == from) {
            ea = fabs(rayleigh_quotient(n, a, x) - lambda);
        }
    }
    return pow(fabs(rayleigh_quotient(n, a, x) - lambda) / ea, 1.0 / (to - from));
}

/* S01: the test matrices have the eigenpairs they were built with. */
static void test_test_matrices_have_the_given_spectrum(void)
{
    double a[N * N], b[M * M], s[M * M], v[N], av[N], worst = 0;
    CHECK(reflector_spectrum(N, LAMBDA, U, a) == 0);
    int symmetric = 1;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            symmetric &= a[i * N + j] == a[j * N + i];
        }
        reflector_column(i, v);
        mat_vec(N, a, v, av);
        for (int j = 0; j < N; j++) {
            worst = worse(worst, fabs(av[j] - LAMBDA[i] * v[j]));
        }
    }
    CHECK(symmetric);
    triangular(s);
    CHECK(similar_spectrum(M, MU, s, b) == 0);
    for (int i = 0; i < M; i++) {
        double col[M], bc[M];
        for (int j = 0; j < M; j++) {
            col[j] = s[j * M + i];
        }
        mat_vec(M, b, col, bc);
        for (int j = 0; j < M; j++) {
            worst = worse(worst, fabs(bc[j] - MU[i] * col[j]));
        }
    }
    CHECK_LE(worst, 1e-13);
}

/* S01: tan(angle to v1) falls by |lambda2 / lambda1| per step. */
static void test_direction_error_falls_by_the_eigenvalue_ratio(void)
{
    double a[N * N], b[M * M], s[M * M], v1[N], e1[M] = {1, 0, 0, 0};
    reflector_column(0, v1);
    const double second[3] = {5, 7, 9};
    for (int k = 0; k < 3; k++) {
        double lambda[N] = {10, second[k], 3, 1, -0.5};
        reflector_spectrum(N, lambda, U, a);
        CHECK_REL(direction_rate(N, a, v1, 10, 40), second[k] / 10, 0.02);
    }
    triangular(s);
    similar_spectrum(M, MU, s, b);
    CHECK_REL(direction_rate(M, b, e1, 10, 40), 0.8, 0.02);
}

/* S02: for a symmetric matrix the Rayleigh quotient error falls by r^2 per step. */
static void test_rayleigh_error_falls_by_the_ratio_squared(void)
{
    double a[N * N], x[N] = {1, -2, 0.5, 3, 1};
    reflector_spectrum(N, LAMBDA, U, a);
    double xax = 0, xx = 0, ax[N];
    mat_vec(N, a, x, ax);
    for (int j = 0; j < N; j++) {
        xax += x[j] * ax[j];
        xx += x[j] * x[j];
    }
    CHECK_REL(rayleigh_quotient(N, a, x), xax / xx, 1e-14);
    CHECK_REL(rayleigh_rate(N, a, 10, 5, 25), 0.49, 0.02);
}

/* S02: for the non-symmetric matrix it falls only by r per step. */
static void test_rayleigh_error_falls_by_the_ratio_when_not_symmetric(void)
{
    double b[M * M], s[M * M];
    triangular(s);
    similar_spectrum(M, MU, s, b);
    CHECK_REL(rayleigh_rate(M, b, 5, 10, 40), 0.8, 0.02);
}

/* S03: |rho - lambda1| <= ||A x - rho x|| <= tol |rho| when power_iteration stops. */
static void test_residual_bounds_the_eigenvalue_error(void)
{
    double a[N * N];
    reflector_spectrum(N, LAMBDA, U, a);
    const double tols[3] = {1e-6, 1e-9, 1e-12};
    for (int k = 0; k < 3; k++) {
        double x[N], rho = NAN, res = NAN;
        start(N, x);
        int steps = power_iteration(N, a, x, 1000, tols[k], &rho, &res);
        printf("  tol %.0e: %d steps\n", tols[k], steps);
        CHECK(steps > 0);
        CHECK_LE(fabs(rho - 10), res);
        CHECK_LE(res, tols[k] * fabs(rho));
    }
}

int main(void)
{
    RUN(test_test_matrices_have_the_given_spectrum);
    RUN(test_direction_error_falls_by_the_eigenvalue_ratio);
    RUN(test_rayleigh_error_falls_by_the_ratio_squared);
    RUN(test_rayleigh_error_falls_by_the_ratio_when_not_symmetric);
    RUN(test_residual_bounds_the_eigenvalue_error);
    RUN(test_worse_keeps_nan);
    CHECK_DONE();
}
