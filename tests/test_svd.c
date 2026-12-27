/* Singular values and low-rank approximation against theory: docs/theory/03-svd.md (S07-S09). The
 * 2-norm of an error matrix E is measured apart from the decomposition, as the square root of the
 * largest eigenvalue of E^T E by the QR algorithm. */
#include "../src/qr.h"
#include "../src/svd.h"
#include "check.h"
#include "matrices.h"

#include <math.h>

static const double PI = 3.14159265358979323846;

enum { M = 20, N = 12 };

static double norm2(int m, int n, const double *e)
{
    static double t[SVD_MAX * SVD_MAX], g[SVD_MAX * SVD_MAX];
    double re[SVD_MAX], im[SVD_MAX], best = 0;
    transpose(m, n, e, t);
    multiply(n, m, n, t, e, g);
    if (qr_eigenvalues(n, g, re, im) < 0) {
        return NAN;
    }
    for (int i = 0; i < n; i++) {
        best = worse(best, re[i]);
    }
    return sqrt(best);
}

/* Largest entry of q^T q - I for the columns of q (m x n). */
static double orthonormality(int m, int n, const double *q)
{
    static double t[SVD_MAX * SVD_MAX], g[SVD_MAX * SVD_MAX];
    double worst = 0;
    transpose(m, n, q, t);
    multiply(n, m, n, t, q, g);
    for (int i = 0; i < n * n; i++) {
        worst = worse(worst, fabs(g[i] - (i % (n + 1) == 0)));
    }
    return worst;
}

/* a = p diag(s) q^T, m x n, with random orthogonal p and q. */
static void known_singular_values(int m, int n, const double *s, uint64_t *seed, double *a)
{
    static double p[SVD_MAX * SVD_MAX], q[SVD_MAX * SVD_MAX];
    random_orthogonal(m, seed, p);
    random_orthogonal(n, seed, q);
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0;
            for (int k = 0; k < n; k++) {
                sum += p[i * m + k] * s[k] * q[j * n + k];
            }
            a[i * n + j] = sum;
        }
    }
}

static void random_matrix(int count, uint64_t *seed, double *a)
{
    for (int i = 0; i < count; i++) {
        a[i] = random_unit(seed);
    }
}

/* S07: the factors are orthonormal and give the matrix back. */
static void test_factors_multiply_back(void)
{
    static double a[SVD_MAX * SVD_MAX], u[SVD_MAX * SVD_MAX], v[SVD_MAX * SVD_MAX],
        b[SVD_MAX * SVD_MAX];
    const int shape[4][2] = {{1, 1}, {M, N}, {40, 40}, {SVD_MAX, 30}};
    double s[SVD_MAX];
    uint64_t seed = 11;
    for (int c = 0; c < 4; c++) {
        int m = shape[c][0], n = shape[c][1];
        random_matrix(m * n, &seed, a);
        int sweeps = svd(m, n, a, u, s, v);
        printf("  %d x %d: %d sweeps\n", m, n, sweeps);
        CHECK(sweeps > 0 && sweeps <= 15);
        CHECK_LE(orthonormality(m, n, u), 1e-12);
        CHECK_LE(orthonormality(n, n, v), 1e-12);
        CHECK(low_rank(m, n, n, u, s, v, b) == 0);
        for (int i = 0; i < m * n; i++) {
            b[i] -= a[i];
        }
        CHECK_LE(root_sum_square(m * n, b) / root_sum_square(m * n, a), 1e-12);
        int sorted = s[n - 1] >= 0;
        for (int i = 0; i + 1 < n; i++) {
            sorted &= s[i] >= s[i + 1];
        }
        CHECK(sorted);
    }
}

/* S07: the difference matrix with n + 1 rows and n columns has the singular values
 * 2 sin(k pi / (2 n + 2)); a matrix built from factors has the ones put in. */
static void test_known_singular_values(void)
{
    static double a[SVD_MAX * SVD_MAX], u[SVD_MAX * SVD_MAX], v[SVD_MAX * SVD_MAX];
    double s[SVD_MAX], known[N], worst = 0;
    uint64_t seed = 12;
    enum { K = 40 };
    for (int i = 0; i <= K; i++) {
        for (int j = 0; j < K; j++) {
            a[i * K + j] = i == j ? 1 : i == j + 1 ? -1 : 0;
        }
    }
    CHECK(svd(K + 1, K, a, u, s, v) > 0);
    for (int k = 0; k < K; k++) {
        worst = worse(worst, fabs(s[k] - 2 * sin((K - k) * PI / (2 * K + 2))));
    }
    CHECK_LE(worst, 1e-12);
    for (int k = 0; k < N; k++) {
        known[k] = pow(10, -k); /* 1 down to 1e-11 */
    }
    known_singular_values(M, N, known, &seed, a);
    CHECK(svd(M, N, a, u, s, v) > 0);
    worst = 0;
    for (int k = 0; k < N; k++) {
        worst = worse(worst, fabs(s[k] - known[k]));
    }
    CHECK_LE(worst, 1e-14);
}

/* S07: the squares of the singular values are the eigenvalues of a^T a. */
static void test_squares_are_eigenvalues_of_the_gram_matrix(void)
{
    double a[M * N], t[M * N], g[N * N], u[M * N], v[N * N], s[N], re[N], im[N];
    uint64_t seed = 13;
    random_matrix(M * N, &seed, a);
    transpose(M, N, a, t);
    multiply(N, M, N, t, a, g);
    CHECK(svd(M, N, a, u, s, v) > 0);
    CHECK(qr_eigenvalues(N, g, re, im) >= 0);
    for (int k = 0; k < N; k++) {
        double nearest = INFINITY;
        for (int i = 0; i < N; i++) {
            nearest = fmin(nearest, fabs(re[i] - s[k] * s[k]));
        }
        CHECK_LE(nearest, 1e-12 * s[0] * s[0]);
    }
}

/* S08: the error of the best approximation of rank k is sigma_{k+1} in the 2-norm and the root of
 * the sum of the squares of the rest in the Frobenius norm. */
static void test_eckart_young_error(void)
{
    double a[M * N], u[M * N], v[N * N], s[N], b[M * N];
    uint64_t seed = 14;
    random_matrix(M * N, &seed, a);
    CHECK(svd(M, N, a, u, s, v) > 0);
    for (int k = 0; k < N; k++) {
        CHECK(low_rank(M, N, k, u, s, v, b) == 0);
        for (int i = 0; i < M * N; i++) {
            b[i] = a[i] - b[i];
        }
        CHECK_LE(fabs(norm2(M, N, b) - s[k]), 1e-10);
        CHECK_LE(fabs(root_sum_square(M * N, b) - root_sum_square(N - k, s + k)), 1e-10);
    }
}

/* S09: no other matrix of rank k does better: random ones, and small changes of the best one with
 * the best coefficients for the changed columns. */
static void test_no_other_matrix_of_that_rank_is_closer(void)
{
    double a[M * N], u[M * N], v[N * N], s[N], x[M * N], c[N * N], e[M * N];
    uint64_t seed = 15;
    int worse_ones = 0, tried = 0;
    double closest = INFINITY;
    random_matrix(M * N, &seed, a);
    CHECK(svd(M, N, a, u, s, v) > 0);
    for (int k = 1; k <= 4; k++) {
        for (int trial = 0; trial < 200; trial++) {
            double size = trial % 4 == 0 ? 1 : pow(10, -(trial % 4));
            for (int j = 0; j < k; j++) { /* k orthonormal columns near u_1 .. u_k or anywhere */
                for (int i = 0; i < M; i++) {
                    x[i * k + j] = (trial % 4 == 0 ? 0 : u[i * N + j]) + size * random_unit(&seed);
                }
                for (int pass = 0; pass < 2; pass++) {
                    for (int l = 0; l < j; l++) {
                        double dot = 0;
                        for (int i = 0; i < M; i++) {
                            dot += x[i * k + l] * x[i * k + j];
                        }
                        for (int i = 0; i < M; i++) {
                            x[i * k + j] -= dot * x[i * k + l];
                        }
                    }
                }
                double length = 0;
                for (int i = 0; i < M; i++) {
                    length += x[i * k + j] * x[i * k + j];
                }
                for (int i = 0; i < M; i++) {
                    x[i * k + j] /= sqrt(length);
                }
            }
            double xt[M * N];
            transpose(M, k, x, xt);
            multiply(k, M, N, xt, a, c);
            multiply(M, k, N, x, c, e);
            for (int i = 0; i < M * N; i++) {
                e[i] = a[i] - e[i];
            }
            double two = norm2(M, N, e) / s[k];
            double frobenius = root_sum_square(M * N, e) / root_sum_square(N - k, s + k);
            worse_ones += two >= 1 - 1e-12 && frobenius >= 1 - 1e-12;
            closest = fmin(closest, frobenius);
            tried++;
        }
    }
    printf("  %d of %d are not closer; the closest is %.6f times as far\n", worse_ones, tried, closest);
    CHECK(worse_ones == tried);
    CHECK(closest < 1.01); /* the trials do come close */
}

/* S07: arguments out of range, a zero matrix and one of rank 1. */
static void test_singular_and_wrong_input(void)
{
    double a[6] = {1, 2, 2, 4, 3, 6}, zero[6] = {0}, u[6], v[4], s[2];
    CHECK(svd(3, 2, a, u, s, v) > 0);
    CHECK_REL(s[0], sqrt(70), 1e-14);
    CHECK_LE(s[1], 1e-14);
    CHECK(svd(3, 2, zero, u, s, v) > 0);
    CHECK(s[0] == 0 && s[1] == 0);
    CHECK(svd(2, 3, a, u, s, v) == -1);
    CHECK(svd(SVD_MAX + 1, 2, a, u, s, v) == -1);
    CHECK(low_rank(3, 2, 3, u, s, v, a) == -1);
}

int main(void)
{
    RUN(test_factors_multiply_back);
    RUN(test_known_singular_values);
    RUN(test_squares_are_eigenvalues_of_the_gram_matrix);
    RUN(test_eckart_young_error);
    RUN(test_no_other_matrix_of_that_rank_is_closer);
    RUN(test_singular_and_wrong_input);
    CHECK_DONE();
}
