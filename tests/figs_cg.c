/* The figures of docs/theory/05-conjugate-gradients.md. */
#include "../src/cg.h"
#include "../src/svg.h"
#include "figs.h"
#include "matrices.h"

#include <math.h>
#include <stddef.h>
#include <string.h>

static double error_of(int n, const double *a, const double *x, const double *y)
{
    double e[CG_MAX];
    for (int i = 0; i < n; i++) {
        e[i] = x[i] - y[i];
    }
    return a_norm(n, a, e) / a_norm(n, a, x);
}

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

/* S13: 2, 4 and 6 distinct eigenvalues. */
static int distinct(void)
{
    enum { N = 40, M = 7 };
    static const double value[6] = {1, 2, 4, 7, 11, 16};
    static const char *names[3] = {"2 distinct eigenvalues", "4 distinct eigenvalues",
                                   "6 distinct eigenvalues"};
    static const char *colors[3] = {"#1f77b4", "#2ca02c", "#d62728"};
    static double a[N * N], k_axis[M], y[3][M];
    double l[N], x[N], b[N];
    uint64_t seed = 41;
    CG s;
    Series line[3];
    for (int c = 0; c < 3; c++) {
        int m = 2 * c + 2;
        for (int i = 0; i < N; i++) {
            l[i] = value[i % m];
        }
        problem(N, l, &seed, a, x, b);
        cg_start(&s, N, b);
        for (int k = 0; k <= m; k++) {
            double e = error_of(N, a, x, s.x);
            k_axis[k] = k;
            y[c][k] = log10(e);
            if (k >= m - 1) {
                fprintf(values, "| cg distinct | %d eigenvalues, step %d | relative error %.1e |\n", m, k,
                        e);
            }
            cg_step(&s, a);
        }
        line[c] = (Series){names[c], k_axis, y[c], m + 1, colors[c], SVG_LINE_DOTS};
    }
    Chart ch = {"Conjugate gradients with few distinct eigenvalues, n = 40", "step",
                "log10 of the relative error", 0, 6.2, -17, 1, NULL, 0, 0};
    return svg_plot(fig_path("cg-distinct.svg"), &ch, line, 3);
}

/* S14: loss of orthogonality. */
static int orthogonality(void)
{
    enum { N = 60, M = 60 };
    static double a[N * N], r[M + 1][N], k_axis[M], y[2][M];
    double l[N], x[N], b[N];
    uint64_t seed = 46;
    CG s;
    for (int c = 0; c < 2; c++) {
        double kappa = c ? 1e4 : 1e2;
        for (int i = 0; i < N; i++) {
            l[i] = pow(kappa, (double)i / (N - 1));
        }
        problem(N, l, &seed, a, x, b);
        cg_start(&s, N, b);
        memcpy(r[0], s.r, sizeof r[0]);
        for (int k = 1; k <= M; k++) {
            double worst = 1e-18;
            cg_step(&s, a);
            memcpy(r[k], s.r, sizeof r[k]);
            for (int j = 0; j < k; j++) {
                double dot = 0;
                multiply(1, N, 1, r[k], r[j], &dot);
                worst = fmax(worst, fabs(dot) / root_sum_square(N, r[k]) / root_sum_square(N, r[j]));
            }
            k_axis[k - 1] = k;
            y[c][k - 1] = log10(worst);
            if (k % 20 == 0) {
                fprintf(values,
                        "| cg orthogonal | kappa = %.0e, step %d | largest cosine %.1e, relative error "
                        "%.1e |\n",
                        kappa, k, worst, error_of(N, a, x, s.x));
            }
        }
    }
    Series line[2] = {{"kappa = 100", k_axis, y[0], M, "#1f77b4", SVG_LINE_DOTS},
                      {"kappa = 10000", k_axis, y[1], M, "#d62728", SVG_LINE_DOTS}};
    Chart ch = {"Loss of orthogonality of the residuals, n = 60", "step",
                "log10 of the largest cosine", 0, M + 1, -17, 1, NULL, 0, 0};
    return svg_plot(fig_path("cg-orthogonal.svg"), &ch, line, 2);
}

/* S15: both methods and their bounds for kappa = 100. */
static int bounds(void)
{
    enum { N = 64, M = 60 };
    static double a[N * N], k_axis[M + 1], y[4][M + 1];
    double l[N], x[N], b[N], z[N] = {0};
    const double kappa = 100;
    uint64_t seed = 44;
    CG s;
    for (int i = 0; i < N; i++) {
        l[i] = 1 + (kappa - 1) * i / (N - 1);
    }
    problem(N, l, &seed, a, x, b);
    cg_start(&s, N, b);
    for (int k = 0; k <= M; k++) {
        double e = error_of(N, a, x, s.x), d = error_of(N, a, x, z);
        k_axis[k] = k;
        y[0][k] = log10(cg_bound(kappa, k));
        y[1][k] = log10(e);
        y[2][k] = log10(steepest_bound(kappa, k));
        y[3][k] = log10(d);
        if (k % 20 == 0) {
            fprintf(values,
                    "| cg bound | kappa = 100, step %d | conjugate gradients %.2e, bound %.2e; steepest "
                    "descent %.2e, bound %.2e |\n",
                    k, e, cg_bound(kappa, k), d, steepest_bound(kappa, k));
        }
        cg_step(&s, a);
        steepest_step(N, a, b, z);
    }
    Series line[4] = {{"bound 2 q^k", k_axis, y[0], M + 1, "#d62728", SVG_LINE},
                      {"conjugate gradients", k_axis, y[1], M + 1, "#d62728", SVG_DOTS},
                      {"bound for steepest descent", k_axis, y[2], M + 1, "#1f77b4", SVG_LINE},
                      {"steepest descent", k_axis, y[3], M + 1, "#1f77b4", SVG_DOTS}};
    Chart ch = {"Error in the A-norm, 64 even eigenvalues, kappa = 100", "step",
                "log10 of the relative error", 0, M + 1, -17, 1, NULL, 0, 0};
    return svg_plot(fig_path("cg-bound.svg"), &ch, line, 4);
}

int figs_cg(void)
{
    return distinct() | orthogonality() | bounds();
}
