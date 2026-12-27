/* The QR algorithm against theory: docs/theory/02-qr-algorithm.md (S04-S06). The spectra are known in
 * closed form or by construction. */
#include "../src/qr.h"
#include "check.h"
#include "matrices.h"

#include <math.h>
#include <string.h>

static const double PI = 3.14159265358979323846;

/* The largest distance when every known eigenvalue is matched with the nearest unused one. */
static double spectrum_error(int n, const double *re, const double *im, const double *kre,
                             const double *kim)
{
    int used[QR_MAX] = {0};
    double worst = 0;
    for (int i = 0; i < n; i++) {
        int best = -1;
        double d = INFINITY;
        for (int k = 0; k < n; k++) {
            double e = hypot(re[k] - kre[i], im[k] - (kim ? kim[i] : 0));
            if (!used[k] && e < d) {
                d = e;
                best = k;
            }
        }
        if (best < 0) {
            return NAN;
        }
        used[best] = 1;
        worst = worse(worst, d);
    }
    return worst;
}

/* The error of the computed spectrum, after checking the Schur form that is left in a. */
static double solve(int n, double *a, const double *kre, const double *kim)
{
    double re[QR_MAX], im[QR_MAX], trace = 0, left = 0, size = root_sum_square(n * n, a), below = 0;
    for (int i = 0; i < n; i++) {
        trace += a[i * n + i];
        re[i] = im[i] = NAN;
    }
    int steps = qr_eigenvalues(n, a, re, im);
    CHECK(steps >= 0 && steps <= 3 * n);
    for (int i = 0; i < n; i++) {
        left += a[i * n + i];
        for (int j = 0; j < i; j++) {
            if (i > j + 1 || (j > 0 && a[j * n + j - 1] != 0)) {
                below = worse(below, fabs(a[i * n + j]));
            }
        }
    }
    CHECK(below == 0); /* only separate 2 x 2 blocks below the diagonal */
    CHECK_LE(fabs(left - trace) / size, 1e-13);
    CHECK_LE(fabs(root_sum_square(n * n, a) - size) / size, 1e-13);
    printf("  n = %d, %d double steps\n", n, steps);
    return spectrum_error(n, re, im, kre, kim);
}

/* S04: without shifts the entry below the diagonal at i falls by l_{i+1} / l_i per step. */
static void test_plain_steps_converge_at_the_ratios(void)
{
    enum { N = 5 };
    const double l[N] = {16, 8, 5, 2.5, 1};
    double q[N * N], a[N * N], at20[N];
    uint64_t seed = 1;
    random_orthogonal(N, &seed, q);
    symmetric_spectrum(N, l, q, a);
    CHECK(hessenberg(N, a) == 0);
    for (int k = 1; k <= 60; k++) {
        CHECK(qr_step(N, a, 0) == 0);
        for (int i = 0; i + 1 < N; i++) {
            double b = fabs(a[(i + 1) * N + i]);
            if (k == 20) {
                at20[i] = b;
            }
            if (k == 30) {
                CHECK_REL(pow(b / at20[i], 0.1), l[i + 1] / l[i], 1e-3);
            }
        }
    }
    for (int i = 0; i < N; i++) {
        CHECK_REL(a[i * N + i], l[i], 1e-10); /* in descending order */
    }
}

/* S05: symmetric matrices. */
static void test_symmetric_spectra(void)
{
    static double a[QR_MAX * QR_MAX], q[QR_MAX * QR_MAX];
    double l[QR_MAX];
    uint64_t seed = 2;
    second_difference(50, a);
    for (int k = 0; k < 50; k++) {
        l[k] = 2 - 2 * cos((k + 1) * PI / 51);
    }
    CHECK_LE(solve(50, a, l, NULL), 1e-10);
    for (int k = 0; k < QR_MAX; k++) {
        l[k] = k - 20;
    }
    random_orthogonal(QR_MAX, &seed, q);
    symmetric_spectrum(QR_MAX, l, q, a);
    CHECK_LE(solve(QR_MAX, a, l, NULL), 1e-10);
}

/* S05: Rosser's matrix has a double eigenvalue, two at a distance of 0.02 and a zero one. */
static void test_rosser_matrix(void)
{
    double a[64] = {611, 196, -192, 407,  -8,  -52, -49, 29,  196, 899, 113, -192, -71,  -43, -8,  -44,
                    -192, 113, 899, 196,  61,  49,  8,   52,  407, -192, 196, 611, 8,    44,  59,  -23,
                    -8,  -71, 61,   8,    411, -599, 208, 208, -52, -43, 49,  44,   -599, 411, 208, 208,
                    -49, -8,  8,    59,   208, 208, 99,  -911, 29, -44, 52,  -23,  208,  208, -911, 99};
    const double known[8] = {-10 * sqrt(10405), 0,    510 - 100 * sqrt(26), 1000, 1000,
                             510 + 100 * sqrt(26), 1020, 10 * sqrt(10405)};
    CHECK_LE(solve(8, a, known, NULL), 1e-10);
}

/* S05: Q T Q^T with T triangular, the eigenvalues on its diagonal. */
static void test_triangular_matrix_in_disguise(void)
{
    enum { N = 30 };
    static double t[N * N], q[N * N], a[N * N];
    double l[N];
    uint64_t seed = 3;
    for (int i = 0; i < N; i++) {
        l[i] = i - 10;
        for (int j = 0; j < N; j++) {
            t[i * N + j] = i == j ? l[i] : j > i ? 0.1 * random_unit(&seed) : 0;
        }
    }
    random_orthogonal(N, &seed, q);
    congruence(N, q, t, a);
    CHECK_LE(solve(N, a, l, NULL), 1e-10);
}

/* S05: the eigenvalues of a circulant matrix are the discrete Fourier transform of its first row. */
static void test_complex_eigenvalues_of_a_circulant_matrix(void)
{
    enum { N = 32 };
    static double a[N * N];
    double c[N], re[N], im[N];
    uint64_t seed = 4;
    int complex_ones = 0;
    for (int i = 0; i < N; i++) {
        c[i] = random_unit(&seed);
    }
    for (int k = 0; k < N; k++) {
        re[k] = im[k] = 0;
        for (int j = 0; j < N; j++) {
            a[k * N + j] = c[(j - k + N) % N];
            re[k] += c[j] * cos(2 * PI * (j * k % N) / N);
            im[k] += c[j] * sin(2 * PI * (j * k % N) / N);
        }
        complex_ones += fabs(im[k]) > 0.01;
    }
    CHECK(complex_ones == 30);
    CHECK_LE(solve(N, a, re, im), 1e-10);
}

/* S06: with Wilkinson's shift the last entry e below the diagonal becomes less than e^2, for
 * eigenvalues 1, 2, ..., 12. */
static void test_wilkinson_shift_converges_faster_than_squares(void)
{
    enum { N = 12 };
    double l[N], q[N * N], a[N * N];
    uint64_t seed = 5;
    int seen = 0;
    for (int i = 0; i < N; i++) {
        l[i] = i + 1;
    }
    for (int m = 0; m < 5; m++) {
        random_orthogonal(N, &seed, q);
        symmetric_spectrum(N, l, q, a);
        CHECK(hessenberg(N, a) == 0);
        double e = fabs(a[N * N - 2]);
        int steps = 0;
        while (!(e < 1e-12) && steps < 30) {
            CHECK(qr_step(N, a, wilkinson_shift(N, a)) == 0);
            steps++;
            double next = fabs(a[N * N - 2]);
            if (e <= 0.1) {
                printf("  matrix %d: %.3e -> %.3e\n", m, e, next);
                CHECK(next <= e * e);
                seen++;
            }
            e = next;
        }
        CHECK(e < 1e-12);
        CHECK(steps <= 12);
        double last = a[N * N - 1];
        CHECK_LE(fabs(last - round(last)), 1e-10); /* an eigenvalue */
    }
    CHECK(seen >= 5);
}

int main(void)
{
    RUN(test_plain_steps_converge_at_the_ratios);
    RUN(test_symmetric_spectra);
    RUN(test_rosser_matrix);
    RUN(test_triangular_matrix_in_disguise);
    RUN(test_complex_eigenvalues_of_a_circulant_matrix);
    RUN(test_wilkinson_shift_converges_faster_than_squares);
    CHECK_DONE();
}
