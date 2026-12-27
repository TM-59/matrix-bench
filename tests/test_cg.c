/* Conjugate gradients against theory: docs/theory/05-conjugate-gradients.md (S13-S15). The solution x
 * is chosen first and b = a x, so the error is known without solving. */
#include "../src/cg.h"
#include "../src/condition.h"
#include "check.h"
#include "matrices.h"

#include <math.h>
#include <string.h>

static const double PI = 3.14159265358979323846;

/* ||x - y||_A / ||x||_A */
static double error_of(int n, const double *a, const double *x, const double *y)
{
    double e[CG_MAX];
    for (int i = 0; i < n; i++) {
        e[i] = x[i] - y[i];
    }
    return a_norm(n, a, e) / a_norm(n, a, x);
}

/* A symmetric matrix with the eigenvalues l, a random solution x and b = a x. */
static void problem(int n, const double *l, uint64_t *seed, double *a, double *x, double *b)
{
    static double q[CG_MAX * CG_MAX];
    random_orthogonal(n, seed, q);
    symmetric_spectrum(n, l, q, a);
    for (int i = 0; i < n; i++) {
        x[i] = random_unit(seed);
    }
    multiply(n, n, 1, a, x, b);
}

/* S13: m distinct eigenvalues need m steps, and not fewer. */
static void test_steps_equal_the_number_of_distinct_eigenvalues(void)
{
    enum { N = 40 };
    static double a[N * N];
    const double value[6] = {1, 2, 4, 7, 11, 16};
    double l[N], x[N], b[N];
    uint64_t seed = 41;
    CG s;
    for (int m = 1; m <= 6; m++) {
        for (int i = 0; i < N; i++) {
            l[i] = value[i % m];
        }
        problem(N, l, &seed, a, x, b);
        CHECK(cg_start(&s, N, b) == 0);
        for (int k = 1; k <= m; k++) {
            if (k == m) {
                CHECK(error_of(N, a, x, s.x) > 1e-6);
            }
            CHECK(cg_step(&s, a) > 0);
        }
        CHECK_LE(error_of(N, a, x, s.x), 1e-10);
    }
}

/* S14: the residuals are perpendicular and the directions conjugate. */
static void test_residuals_and_directions(void)
{
    enum { N = 30, STEPS = 12 };
    static double a[N * N], r[STEPS][N], p[STEPS][N], ap[STEPS][N];
    double l[N], x[N], b[N], worst_r = 0, worst_p = 0;
    uint64_t seed = 42;
    CG s;
    for (int i = 0; i < N; i++) {
        l[i] = 1 + 99.0 * i / (N - 1);
    }
    problem(N, l, &seed, a, x, b);
    CHECK(cg_start(&s, N, b) == 0);
    for (int k = 0; k < STEPS; k++) {
        memcpy(r[k], s.r, sizeof r[k]);
        memcpy(p[k], s.p, sizeof p[k]);
        multiply(N, N, 1, a, p[k], ap[k]);
        CHECK(cg_step(&s, a) > 0);
    }
    for (int i = 0; i < STEPS; i++) {
        for (int j = 0; j < i; j++) {
            double rr, pap, pp, qq;
            multiply(1, N, 1, r[i], r[j], &rr);
            multiply(1, N, 1, p[i], ap[j], &pap);
            multiply(1, N, 1, p[i], ap[i], &pp);
            multiply(1, N, 1, p[j], ap[j], &qq);
            worst_r = worse(worst_r, fabs(rr) / root_sum_square(N, r[i]) / root_sum_square(N, r[j]));
            worst_p = worse(worst_p, fabs(pap) / sqrt(pp * qq));
        }
    }
    CHECK_LE(worst_r, 1e-10);
    CHECK_LE(worst_p, 1e-10);
}

/* S14: x_k is the best point of the span of b, A b, ..., A^(k-1) b, found here from the normal
 * equations of that basis by elimination. */
static void test_best_point_of_the_krylov_space(void)
{
    enum { N = 30 };
    static double a[N * N];
    double l[N], x[N], b[N];
    uint64_t seed = 43;
    CG s;
    for (int i = 0; i < N; i++) {
        l[i] = 0.1 + 0.9 * i / (N - 1); /* norm 1, so that the powers keep their size */
    }
    problem(N, l, &seed, a, x, b);
    CHECK(cg_start(&s, N, b) == 0);
    for (int k = 1; k <= 5; k++) {
        double basis[6][N], g[25], rhs[5], c[5], y[N] = {0};
        int row[5];
        memcpy(basis[0], b, sizeof b);
        for (int j = 0; j < k; j++) {
            multiply(N, N, 1, a, basis[j], basis[j + 1]);
        }
        for (int i = 0; i < k; i++) {
            for (int j = 0; j < k; j++) {
                multiply(1, N, 1, basis[i], basis[j + 1], &g[i * k + j]);
            }
            multiply(1, N, 1, basis[i], b, &rhs[i]); /* basis^T a x = basis^T b */
        }
        CHECK(lu_factor(k, g, row) == 0);
        lu_solve(k, g, row, rhs, c);
        for (int j = 0; j < k; j++) {
            for (int i = 0; i < N; i++) {
                y[i] += c[j] * basis[j][i];
            }
        }
        CHECK(cg_step(&s, a) > 0);
        for (int i = 0; i < N; i++) {
            y[i] -= s.x[i];
        }
        CHECK_LE(a_norm(N, a, y) / a_norm(N, a, x), 1e-8);
    }
}

/* S15: the error stays below 2 q^k, for matrices with several spectra, and never grows. */
static void test_error_stays_below_the_bound(void)
{
    enum { N = CG_MAX };
    static double a[N * N];
    double l[N], x[N], b[N];
    uint64_t seed = 44;
    CG s;
    for (int kind = 0; kind < 4; kind++) {
        for (double kappa = 10; kappa < 2e4; kappa *= 10) {
            for (int i = 0; i < N; i++) {
                double t = (double)i / (N - 1);
                l[i] = kind == 0   ? 1 + (kappa - 1) * t                              /* even */
                       : kind == 1 ? pow(kappa, t)                                    /* geometric */
                                   : (kappa + 1) / 2 - (kappa - 1) / 2 * cos(PI * t); /* dense ends */
            }
            problem(N, l, &seed, a, x, b);
            if (kind == 3) { /* the second difference matrix in place of a full one */
                second_difference(N, a);
                kappa = 1 / pow(tan(PI / (2 * N + 2)), 2);
                multiply(N, N, 1, a, x, b);
            }
            CHECK(cg_start(&s, N, b) == 0);
            double before = 1, closest = 0;
            int k = 0;
            while (k < 2 * N && cg_bound(kappa, k + 1) > 1e-11) {
                cg_step(&s, a);
                k++;
                double e = error_of(N, a, x, s.x);
                CHECK(e <= cg_bound(kappa, k));
                CHECK(e <= before * (1 + 1e-12) || e < 1e-13);
                closest = worse(closest, e / cg_bound(kappa, k));
                before = e;
            }
            printf("  spectrum %d, kappa %.4g: error / bound <= %.3f over %d steps, last error %.1e\n",
                   kind, kappa, closest, k, before);
            CHECK(k > 0 && before < 0.5);
            if (kind == 3) {
                break;
            }
        }
    }
}

/* S15: for k + 1 eigenvalues at the extrema of the Chebyshev polynomial and the right start the error
 * after k steps is 1 / T_k((kappa + 1) / (kappa - 1)) = 2 / (q^k + q^-k): no better bound exists. */
static void test_chebyshev_spectrum_reaches_the_bound(void)
{
    const double kappa = 100;
    for (int k = 1; k <= 10; k++) {
        int n = k + 1;
        double l[11], a[121] = {0}, x[11], b[11];
        CG s;
        for (int i = 0; i < n; i++) {
            l[i] = (kappa + 1) / 2 + (kappa - 1) / 2 * cos(i * PI / k);
        }
        for (int i = 0; i < n; i++) {
            double w = l[i] * l[i];
            for (int j = 0; j < n; j++) {
                w *= j == i ? 1 : fabs(l[i] - l[j]) / (kappa / 4);
            }
            a[i * n + i] = l[i];
            x[i] = 1 / sqrt(w);
            b[i] = l[i] * x[i];
        }
        CHECK(cg_start(&s, n, b) == 0);
        for (int j = 0; j < k; j++) {
            CHECK(cg_step(&s, a) > 0);
        }
        double half = cg_bound(kappa, k) / 2;
        CHECK_REL(error_of(n, a, x, s.x), 2 / (half + 1 / half), 1e-8);
    }
}

/* S15: steepest descent loses the factor (kappa - 1) / (kappa + 1) in every step from its worst
 * start, and at least that from any other. */
static void test_steepest_descent_rate(void)
{
    enum { N = 20 };
    static double a[N * N];
    double l[N], x[N], b[N], y[N] = {0};
    const double kappa = 50;
    uint64_t seed = 45;
    for (int i = 0; i < N; i++) {
        l[i] = 1 + (kappa - 1) * i / (N - 1);
    }
    problem(N, l, &seed, a, x, b);
    double before = 1;
    for (int k = 1; k <= 200; k++) {
        CHECK(steepest_step(N, a, b, y) > 0);
        double e = error_of(N, a, x, y);
        CHECK(e <= before * steepest_bound(kappa, 1) * (1 + 1e-10));
        before = e;
    }
    double two[4] = {1, 0, 0, 50}, exact[2] = {50, 1}, rhs[2] = {50, 50}, z[2] = {0, 0};
    for (int k = 1; k <= 100; k++) {
        CHECK(steepest_step(2, two, rhs, z) > 0);
    }
    CHECK_REL(error_of(2, two, exact, z), steepest_bound(kappa, 100), 1e-10);
}

static void test_wrong_input(void)
{
    double a[4] = {1, 0, 0, -1}, b[2] = {0, 1}, zero[2] = {0, 0}, x[2] = {0, 0};
    CG s;
    CHECK(cg_start(&s, CG_MAX + 1, b) == -1);
    CHECK(cg_start(&s, 2, b) == 0 && isnan(cg_step(&s, a)));
    CHECK(cg_start(&s, 2, zero) == 0 && cg_step(&s, a) == 0);
    CHECK(isnan(steepest_step(2, a, b, x)));
    CHECK(steepest_step(2, a, zero, x) == 0);
}

int main(void)
{
    RUN(test_steps_equal_the_number_of_distinct_eigenvalues);
    RUN(test_residuals_and_directions);
    RUN(test_best_point_of_the_krylov_space);
    RUN(test_error_stays_below_the_bound);
    RUN(test_chebyshev_spectrum_reaches_the_bound);
    RUN(test_steepest_descent_rate);
    RUN(test_wrong_input);
    CHECK_DONE();
}
