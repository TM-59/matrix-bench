/* The condition number against theory: docs/theory/04-condition.md (S10-S12). */
#include "../src/condition.h"
#include "../src/svd.h"
#include "check.h"
#include "matrices.h"

#include <math.h>
#include <string.h>

enum { N = 8 };

/* a = p diag(s) q^T with s from 1 down to 1 / kappa in equal ratios. */
static void with_condition(double kappa, uint64_t *seed, double *p, double *q, double *a)
{
    random_orthogonal(N, seed, p);
    random_orthogonal(N, seed, q);
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            double sum = 0;
            for (int k = 0; k < N; k++) {
                sum += p[i * N + k] * pow(kappa, -(double)k / (N - 1)) * q[j * N + k];
            }
            a[i * N + j] = sum;
        }
    }
}

/* (||dx|| / ||x||) / (||db|| / ||b||) for a x = b, a dx = db. */
static double amplification(const double *lu, const int row[], const double *b, const double *db)
{
    double x[N], dx[N];
    lu_solve(N, lu, row, b, x);
    lu_solve(N, lu, row, db, dx);
    return root_sum_square(N, dx) / root_sum_square(N, x) /
           (root_sum_square(N, db) / root_sum_square(N, b));
}

/* S10: a change of the right side is never amplified by more than kappa, and by kappa in the worst
 * case. */
static void test_amplification_of_the_right_side(void)
{
    double p[N * N], q[N * N], a[N * N], b[N], db[N];
    int row[N];
    uint64_t seed = 31;
    for (double kappa = 1; kappa < 2e6; kappa *= 10) {
        with_condition(kappa, &seed, p, q, a);
        CHECK_REL(condition_number(N, a), kappa, 1e-6);
        CHECK(lu_factor(N, a, row) == 0);
        double largest = 0;
        for (int trial = 0; trial < 2000; trial++) {
            for (int i = 0; i < N; i++) {
                b[i] = random_unit(&seed);
                db[i] = 1e-3 * random_unit(&seed);
            }
            largest = worse(largest, amplification(a, row, b, db));
        }
        CHECK_LE(largest, kappa * (1 + 1e-6));
        for (int i = 0; i < N; i++) { /* b along the largest stretch, the change along the least */
            b[i] = p[i * N];
            db[i] = 1e-3 * p[i * N + N - 1];
        }
        double worst = amplification(a, row, b, db);
        printf("  kappa = %.0e: largest of 2000 random %.4g, worst case %.10g\n", kappa, largest, worst);
        CHECK_REL(worst, kappa, 1e-6);
    }
}

/* S11: a change of the matrix by the relative size e moves the solution by at most
 * kappa e / (1 - kappa e). */
static void test_perturbation_of_the_matrix(void)
{
    double p[N * N], q[N * N], a[N * N], c[N * N], da[N * N], u[N * N], v[N * N], s[N];
    double b[N], x[N], y[N];
    int row[N];
    uint64_t seed = 32;
    for (double kappa = 10; kappa < 2e4; kappa *= 10) {
        double nearest = 0;
        with_condition(kappa, &seed, p, q, a);
        memcpy(c, a, sizeof a);
        CHECK(lu_factor(N, c, row) == 0);
        double lu[N * N];
        int keep[N];
        memcpy(lu, c, sizeof c);
        memcpy(keep, row, sizeof row);
        for (int trial = 0; trial <= 500; trial++) {
            double e = 0.5 / kappa; /* kappa e = 1/2, so the bound is 1 */
            if (trial < 500) {
                for (int i = 0; i < N * N; i++) {
                    da[i] = random_unit(&seed);
                }
                CHECK(svd(N, N, da, u, s, v) > 0);
                for (int i = 0; i < N; i++) {
                    b[i] = random_unit(&seed);
                }
            } else { /* the worst change: it takes e from the least singular value */
                for (int i = 0; i < N; i++) {
                    for (int j = 0; j < N; j++) {
                        da[i * N + j] = -p[i * N + N - 1] * q[j * N + N - 1];
                    }
                    b[i] = p[i * N + N - 1];
                }
                s[0] = 1;
            }
            for (int i = 0; i < N * N; i++) {
                c[i] = a[i] + e * da[i] / s[0]; /* ||a|| = 1 */
            }
            CHECK(lu_factor(N, c, row) == 0);
            lu_solve(N, lu, keep, b, x);
            lu_solve(N, c, row, b, y);
            double size = root_sum_square(N, x);
            for (int i = 0; i < N; i++) {
                y[i] -= x[i];
            }
            double ratio = root_sum_square(N, y) / size;
            nearest = worse(nearest, ratio);
            if (trial == 500) {
                CHECK_REL(ratio, 1, 1e-6);
            }
        }
        printf("  kappa = %.0e: largest relative change %.6f, bound 1\n", kappa, nearest);
        CHECK_LE(nearest, 1 + 1e-6);
    }
}

/* S12: kappa of the Hilbert matrix from its singular values, and from the exact inverse. */
static void test_hilbert_condition_two_ways(void)
{
    double h[COND_MAX * COND_MAX], g[COND_MAX * COND_MAX], product[COND_MAX * COND_MAX];
    double u[COND_MAX * COND_MAX], v[COND_MAX * COND_MAX], s[COND_MAX], t[COND_MAX];
    for (int n = 2; n <= 8; n++) {
        CHECK(hilbert(n, h) == 0 && hilbert_inverse(n, g) == 0);
        multiply(n, n, n, h, g, product);
        CHECK(svd(n, n, h, u, s, v) > 0 && svd(n, n, g, u, t, v) > 0);
        CHECK_REL(condition_number(n, h), s[0] * t[0], 1e-4);
        double off = 0;
        for (int i = 0; i < n * n; i++) {
            off = worse(off, fabs(product[i] - (i % (n + 1) == 0)));
        }
        CHECK_LE(off, 1e-14 * s[0] * t[0]);
    }
    CHECK(hilbert(3, h) == 0 && hilbert_inverse(3, g) == 0);
    const double known[9] = {9, -36, 30, -36, 192, -180, 30, -180, 180};
    CHECK(memcmp(g, known, sizeof known) == 0);
}

/* S12: kappa grows by the factor (1 + sqrt 2)^4 = 33.97 per row, but for a power of n. */
static void test_hilbert_condition_grows_exponentially(void)
{
    double g[144], h[144], u[144], v[144], s[12], t[12], k[12] = {0};
    for (int n = 10; n <= 11; n++) {
        CHECK(hilbert(n, h) == 0 && hilbert_inverse(n, g) == 0);
        CHECK(svd(n, n, h, u, s, v) > 0 && svd(n, n, g, u, t, v) > 0);
        k[n] = s[0] * t[0];
    }
    /* kappa ~ C (1 + sqrt 2)^(4 n) / sqrt n */
    CHECK_REL(log(k[11] / k[10]) + 0.5 * log(1.1), 4 * log(1 + sqrt(2)), 0.01);
}

/* S12: elimination loses about log10(kappa) of the 16 digits, and never more than theory allows. */
static void test_digits_lost_by_elimination(void)
{
    double h[COND_MAX * COND_MAX], b[COND_MAX], x[COND_MAX];
    int row[COND_MAX];
    for (int n = 2; n <= 11; n++) {
        CHECK(hilbert(n, h) == 0);
        double kappa = condition_number(n, h);
        for (int i = 0; i < n; i++) {
            b[i] = 0;
            for (int j = 0; j < n; j++) {
                b[i] += h[i * n + j];
            }
        }
        CHECK(lu_factor(n, h, row) == 0);
        lu_solve(n, h, row, b, x);
        for (int i = 0; i < n; i++) {
            x[i] -= 1;
        }
        double error = root_sum_square(n, x) / sqrt(n);
        printf("  n = %2d: kappa %.2e, relative error %.1e\n", n, kappa, error);
        CHECK_LE(error, n * kappa * 2.220446049250313e-16);
    }
}

static void test_singular_and_wrong_input(void)
{
    double a[4] = {1, 2, 2, 4}, one[4] = {0, 1, 1, 0}, b[2] = {3, 5}, x[2];
    int row[2];
    CHECK(condition_number(2, a) > 1e15);
    CHECK(lu_factor(2, a, row) == -1);
    CHECK_REL(condition_number(2, one), 1, 1e-15);
    CHECK(lu_factor(2, one, row) == 0); /* needs the exchange of rows */
    lu_solve(2, one, row, b, x);
    CHECK(x[0] == 5 && x[1] == 3);
    CHECK(isnan(condition_number(0, a)));
    CHECK(hilbert(0, a) == -1 && hilbert_inverse(13, a) == -1);
}

int main(void)
{
    RUN(test_amplification_of_the_right_side);
    RUN(test_perturbation_of_the_matrix);
    RUN(test_hilbert_condition_two_ways);
    RUN(test_hilbert_condition_grows_exponentially);
    RUN(test_digits_lost_by_elimination);
    RUN(test_singular_and_wrong_input);
    CHECK_DONE();
}
