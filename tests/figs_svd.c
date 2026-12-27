/* The figures of docs/theory/03-svd.md. */
#include "../src/qr.h"
#include "../src/svd.h"
#include "../src/svg.h"
#include "figs.h"
#include "matrices.h"

#include <math.h>
#include <stddef.h>

/* The 2-norm of e (m x n) as the root of the largest eigenvalue of e^T e. */
static double norm2(int m, int n, const double *e)
{
    static double t[SVD_MAX * SVD_MAX], g[SVD_MAX * SVD_MAX];
    double re[SVD_MAX], im[SVD_MAX], best = 0;
    transpose(m, n, e, t);
    multiply(n, m, n, t, e, g);
    qr_eigenvalues(n, g, re, im);
    for (int i = 0; i < n; i++) {
        best = fmax(best, re[i]);
    }
    return sqrt(best);
}

/* S07: singular values of three matrices with 30 columns. */
static int singular_values(void)
{
    enum { N = 30, ROWS = 31 };
    static double a[3][ROWS * N], u[ROWS * N], v[N * N], x[N], y[3][N];
    static const char *names[3] = {"kernel 1 / (1 + (x - y)^2)", "difference matrix", "random matrix"};
    static const char *colors[3] = {"#d62728", "#2ca02c", "#1f77b4"};
    double s[N];
    uint64_t seed = 21;
    Series line[3];
    for (int i = 0; i < ROWS; i++) {
        for (int j = 0; j < N; j++) {
            double d = (double)i / (ROWS - 1) - (double)j / (N - 1);
            a[0][i * N + j] = 1 / (1 + d * d);
            a[1][i * N + j] = i == j ? 1 : i == j + 1 ? -1 : 0;
            a[2][i * N + j] = random_unit(&seed);
        }
    }
    for (int m = 0; m < 3; m++) {
        int sweeps = svd(ROWS, N, a[m], u, s, v), above = 0;
        for (int k = 0; k < N; k++) {
            x[k] = k + 1;
            y[m][k] = log10(fmax(s[k], 1e-18));
            above += s[k] > 1e-10 * s[0];
        }
        fprintf(values, "| svd values | %s | %d sweeps, sigma_1 = %.4f, %d of %d above 1e-10 sigma_1 |\n",
                names[m], sweeps, s[0], above, N);
        line[m] = (Series){names[m], x, y[m], N, colors[m], SVG_LINE_DOTS};
    }
    Chart c = {"Singular values, 30 columns", "k", "log10 of the singular value", 0, 31, -18, 3, NULL,
               0, 0};
    return svg_plot(fig_path("svd-values.svg"), &c, line, 3);
}

/* S08: the measured errors on their predicted lines; S09: other matrices of rank 3. */
static int errors(void)
{
    enum { M = 20, N = 12, K = 3, H = 25 };
    static double k_axis[N + 1], two[N + 1], frob[N + 1], ptwo[N + 1], pfrob[N + 1];
    static double lx[H], ratio[2][H];
    double a[M * N], u[M * N], v[N * N], s[N], b[M * N], x[M * K], xt[M * K], c[N * K], worst = 0;
    uint64_t seed = 14;
    for (int i = 0; i < M * N; i++) {
        a[i] = random_unit(&seed);
    }
    svd(M, N, a, u, s, v);
    for (int k = 0; k <= N; k++) {
        low_rank(M, N, k, u, s, v, b);
        for (int i = 0; i < M * N; i++) {
            b[i] = a[i] - b[i];
        }
        k_axis[k] = k;
        two[k] = norm2(M, N, b);
        frob[k] = root_sum_square(M * N, b);
        ptwo[k] = k < N ? s[k] : 0;
        pfrob[k] = root_sum_square(N - k, s + k);
        worst = fmax(worst, fmax(fabs(two[k] - ptwo[k]), fabs(frob[k] - pfrob[k])));
        if (k % 3 == 0) {
            fprintf(values, "| svd error | k = %d | 2-norm %.6f, sigma_(k+1) %.6f, Frobenius %.6f |\n", k,
                    two[k], ptwo[k], frob[k]);
        }
    }
    fprintf(values, "| svd error | all k | largest distance from the theory %.1e |\n", worst);
    Series s1[4] = {{"sigma of k + 1", k_axis, ptwo, N + 1, "#1f77b4", SVG_LINE},
                    {"2-norm of A - A_k", k_axis, two, N + 1, "#1f77b4", SVG_DOTS},
                    {"root of the sum of the squares", k_axis, pfrob, N + 1, "#d62728", SVG_LINE},
                    {"Frobenius norm of A - A_k", k_axis, frob, N + 1, "#d62728", SVG_DOTS}};
    Chart c1 = {"Error of the best approximation, random 20 x 12 matrix", "rank k", "error", 0, 12.5, 0,
                10, NULL, 0, 0};
    int bad = svg_plot(fig_path("svd-error.svg"), &c1, s1, 4);
    for (int h = 0; h < H; h++) {
        lx[h] = -3 + 0.125 * h;
        for (int j = 0; j < K; j++) {
            for (int i = 0; i < M; i++) {
                x[i * K + j] = u[i * N + j] + pow(10, lx[h]) * random_unit(&seed);
            }
            for (int l = 0; l < 2 * j; l++) { /* two passes of Gram-Schmidt */
                double dot = 0;
                for (int i = 0; i < M; i++) {
                    dot += x[i * K + l % j] * x[i * K + j];
                }
                for (int i = 0; i < M; i++) {
                    x[i * K + j] -= dot * x[i * K + l % j];
                }
            }
            double length = 0;
            for (int i = 0; i < M; i++) {
                length += x[i * K + j] * x[i * K + j];
            }
            for (int i = 0; i < M; i++) {
                x[i * K + j] /= sqrt(length);
            }
        }
        transpose(M, K, x, xt);
        multiply(K, M, N, xt, a, c);
        multiply(M, K, N, x, c, b);
        for (int i = 0; i < M * N; i++) {
            b[i] = a[i] - b[i];
        }
        ratio[0][h] = log10(norm2(M, N, b) / ptwo[K] - 1);
        ratio[1][h] = log10(root_sum_square(M * N, b) / pfrob[K] - 1);
        if (h % 8 == 0) {
            fprintf(values, "| svd rivals | rank 3, h = %.0e | excess %.2e (2-norm), %.2e (Frobenius) |\n",
                    pow(10, lx[h]), pow(10, ratio[0][h]), pow(10, ratio[1][h]));
        }
    }
    Series s2[2] = {{"2-norm", lx, ratio[0], H, "#1f77b4", SVG_DOTS},
                    {"Frobenius norm", lx, ratio[1], H, "#d62728", SVG_DOTS}};
    Chart c2 = {"Other matrices of rank 3: excess over the smallest error", "log10 h",
                "log10 (error / smallest error - 1)", -3.1, 0.1, -9, 1, NULL, 0, 0};
    return bad | svg_plot(fig_path("svd-rivals.svg"), &c2, s2, 2);
}

int figs_svd(void)
{
    return singular_values() | errors();
}
