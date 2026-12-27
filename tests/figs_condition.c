/* The figures of docs/theory/04-condition.md. */
#include "../src/condition.h"
#include "../src/svd.h"
#include "../src/svg.h"
#include "figs.h"
#include "matrices.h"

#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

enum { N = 8, TRIALS = 2000 };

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

static int ascending(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* S10: random and worst right sides. */
static int amplification(void)
{
    enum { M = 7 };
    static double lk[M], worst[M], largest[M], median[M], r[TRIALS + 1];
    double p[N * N], q[N * N], a[N * N], b[N], db[N], x[N], dx[N];
    int row[N];
    uint64_t seed = 31;
    for (int m = 0; m < M; m++) {
        with_condition(pow(10, m), &seed, p, q, a);
        lu_factor(N, a, row);
        for (int trial = 0; trial <= TRIALS; trial++) {
            for (int i = 0; i < N; i++) {
                b[i] = trial < TRIALS ? random_unit(&seed) : p[i * N];
                db[i] = trial < TRIALS ? random_unit(&seed) : p[i * N + N - 1];
            }
            lu_solve(N, a, row, b, x);
            lu_solve(N, a, row, db, dx);
            r[trial] = root_sum_square(N, dx) / root_sum_square(N, x) * root_sum_square(N, b) /
                       root_sum_square(N, db);
        }
        lk[m] = m;
        worst[m] = log10(r[TRIALS]);
        qsort(r, TRIALS, sizeof r[0], ascending);
        largest[m] = log10(r[TRIALS - 1]);
        median[m] = log10(r[TRIALS / 2]);
        fprintf(values,
                "| condition amplification | kappa = 1e%d | worst case %.10g, largest of %d random %.4g, "
                "median %.4g |\n",
                m, pow(10, worst[m]), TRIALS, r[TRIALS - 1], r[TRIALS / 2]);
    }
    Series s[4] = {{"bound kappa", lk, lk, M, "#aaaaaa", SVG_LINE},
                   {"worst case u_1, u_n", lk, worst, M, "#d62728", SVG_DOTS},
                   {"largest of 2000 random pairs", lk, largest, M, "#ff7f0e", SVG_LINE_DOTS},
                   {"median of 2000 random pairs", lk, median, M, "#1f77b4", SVG_LINE_DOTS}};
    Chart c = {"Amplification of a relative error in b", "log10 of kappa", "log10 of the amplification",
               -0.2, 6.2, -0.5, 6.5, NULL, 0, 0};
    return svg_plot(fig_path("condition-amplification.svg"), &c, s, 4);
}

/* S11: random and worst changes of a matrix with kappa = 100. */
static int matrix_change(void)
{
    enum { M = 19, B = 91 };
    static double ke[M], worst[M], largest[M], x_axis[B], bound[B];
    double p[N * N], q[N * N], a[N * N], lu[N * N], c[N * N], da[N * N], u[N * N], v[N * N], s[N];
    double b[N], x[N], y[N];
    int row[N], row2[N];
    uint64_t seed = 32;
    const double kappa = 100;
    with_condition(kappa, &seed, p, q, a);
    memcpy(lu, a, sizeof a);
    lu_factor(N, lu, row);
    for (int m = 0; m < M; m++) {
        ke[m] = 0.05 * m;
        largest[m] = 0;
        for (int trial = 0; trial <= 200; trial++) {
            for (int i = 0; i < N * N; i++) {
                da[i] = trial < 200 ? random_unit(&seed)
                                    : -p[i / N * N + N - 1] * q[i % N * N + N - 1];
            }
            svd(N, N, da, u, s, v);
            for (int i = 0; i < N * N; i++) {
                c[i] = a[i] + ke[m] / kappa * da[i] / s[0];
            }
            for (int i = 0; i < N; i++) {
                b[i] = trial < 200 ? random_unit(&seed) : p[i * N + N - 1];
            }
            lu_factor(N, c, row2);
            lu_solve(N, lu, row, b, x);
            lu_solve(N, c, row2, b, y);
            double size = root_sum_square(N, x);
            for (int i = 0; i < N; i++) {
                y[i] -= x[i];
            }
            double ratio = root_sum_square(N, y) / size;
            if (trial < 200) {
                largest[m] = fmax(largest[m], ratio);
            } else {
                worst[m] = ratio;
            }
        }
        if (m % 6 == 4) {
            fprintf(values,
                    "| condition matrix | kappa e = %.2f | bound %.6f, worst change %.6f, largest of 200 "
                    "random %.4f |\n",
                    ke[m], ke[m] / (1 - ke[m]), worst[m], largest[m]);
        }
    }
    for (int i = 0; i < B; i++) {
        x_axis[i] = 0.01 * i;
        bound[i] = x_axis[i] / (1 - x_axis[i]);
    }
    Series line[3] = {{"bound k e / (1 - k e)", x_axis, bound, B, "#aaaaaa", SVG_LINE},
                      {"worst change", ke, worst, M, "#d62728", SVG_DOTS},
                      {"largest of 200 random changes", ke, largest, M, "#1f77b4", SVG_LINE_DOTS}};
    Chart ch = {"Change of the solution when the matrix changes, kappa = 100",
                "kappa times the relative change of A", "relative change of x", 0, 0.92, 0, 10, NULL, 0,
                0};
    return svg_plot(fig_path("condition-matrix.svg"), &ch, line, 3);
}

/* S12: the Hilbert matrix. */
static int hilbert_growth(void)
{
    enum { M = 11 }; /* n = 2 .. 12 */
    static double n_axis[M], lk[M], theory[M], err[M];
    double h[144], g[144], u[144], v[144], s[12], t[12], b[12], x[12];
    int row[12];
    for (int m = 0; m < M; m++) {
        int n = m + 2;
        hilbert(n, h);
        hilbert_inverse(n, g);
        svd(n, n, h, u, s, v);
        svd(n, n, g, u, t, v);
        for (int i = 0; i < n; i++) {
            b[i] = 0;
            for (int j = 0; j < n; j++) {
                b[i] += h[i * n + j];
            }
        }
        lu_factor(n, h, row);
        lu_solve(n, h, row, b, x);
        for (int i = 0; i < n; i++) {
            x[i] -= 1;
        }
        n_axis[m] = n;
        lk[m] = log10(s[0] * t[0]);
        err[m] = log10(root_sum_square(n, x) / sqrt(n));
        fprintf(values, "| condition hilbert | n = %d | kappa %.4e, relative error of the solution %.1e |\n",
                n, s[0] * t[0], pow(10, err[m]));
    }
    for (int m = 0; m < M; m++) { /* through the last point */
        theory[m] = lk[M - 1] + 4 * log10(1 + sqrt(2)) * (n_axis[m] - n_axis[M - 1]) -
                    0.5 * log10(n_axis[m] / n_axis[M - 1]);
    }
    Series line[3] = {{"(1 + sqrt 2)^(4n) / sqrt n, through n = 12", n_axis, theory, M, "#aaaaaa", SVG_LINE},
                      {"kappa of the Hilbert matrix", n_axis, lk, M, "#d62728", SVG_DOTS},
                      {"relative error by elimination", n_axis, err, M, "#1f77b4", SVG_LINE_DOTS}};
    Chart c = {"The Hilbert matrix", "n", "log10", 1.5, 12.5, -17, 18, NULL, 0, 0};
    return svg_plot(fig_path("condition-hilbert.svg"), &c, line, 3);
}

int figs_condition(void)
{
    return amplification() | matrix_change() | hilbert_growth();
}
