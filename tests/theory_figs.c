/* Regenerates the figures of docs/theory and the measured values quoted there:
 *   ./theory_figs docs/theory/figures
 * Every curve is computed by src/power.c; the other models are in tests/figs_*.c. */
#include "../src/power.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

enum { N = 5, M = 4, STEPS = 60 };
static const double U[N] = {1, 2, 3, 4, 5};
static const double MU[M] = {5, -4, 2, 1};
static char dir[512];
FILE *values;

const char *fig_path(const char *name)
{
    static char buf[600];
    snprintf(buf, sizeof buf, "%s/%s", dir, name);
    return buf;
}

static void symmetric(double second, double a[N * N])
{
    double lambda[N] = {10, second, 3, 1, -0.5};
    reflector_spectrum(N, lambda, U, a);
}

static void nonsymmetric(double b[M * M])
{
    double s[M * M];
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < M; j++) {
            s[i * M + j] = j > i ? 1.0 / (i + j + 2) : (i == j);
        }
    }
    similar_spectrum(M, MU, s, b);
}

/* The dominant eigenvector: column 1 of the reflector, or e1 for the non-symmetric matrix. */
static void dominant(int n, double *v)
{
    double uu = 0;
    for (int j = 0; j < N; j++) {
        uu += U[j] * U[j];
    }
    for (int j = 0; j < n; j++) {
        v[j] = n == M ? (j == 0) : (j == 0) - 2 * U[j] * U[0] / uu;
    }
}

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

/* Run STEPS steps from (1, ..., 1) / sqrt(n); store log10 tan(angle), log10 |rho - lambda1| and
 * log10 of the residual after each step (index k = step). */
static void run(int n, const double *a, double lambda1, double *lt, double *le, double *lr)
{
    double x[POWER_MAX], v[POWER_MAX], ax[POWER_MAX];
    dominant(n, v);
    for (int j = 0; j < n; j++) {
        x[j] = 1 / sqrt((double)n);
    }
    for (int k = 0; k <= STEPS; k++) {
        if (k > 0) {
            power_step(n, a, x);
        }
        double rho = rayleigh_quotient(n, a, x), res = 0;
        mat_vec(n, a, x, ax);
        for (int j = 0; j < n; j++) {
            res += (ax[j] - rho * x[j]) * (ax[j] - rho * x[j]);
        }
        lt[k] = log10(tan_angle(n, x, v));
        le[k] = log10(fabs(rho - lambda1));
        lr[k] = log10(sqrt(res));
    }
}

/* S01: log10 tan(angle) against the step for r = 0.5, 0.7, 0.9. */
static int convergence(void)
{
    const double second[3] = {5, 7, 9};
    const char *colors[3] = {"#2ca02c", "#1f77b4", "#d62728"};
    const char *names[3] = {"r = 0.5", "r = 0.7", "r = 0.9"};
    static double kx[STEPS + 1], lt[3][STEPS + 1], le[STEPS + 1], lr[STEPS + 1];
    static double gx[3][2], gy[3][2];
    static char gnames[3][32];
    Series s[6];
    for (int k = 0; k <= STEPS; k++) {
        kx[k] = k;
    }
    for (int c = 0; c < 3; c++) {
        double a[N * N];
        symmetric(second[c], a);
        run(N, a, 10, lt[c], le, lr);
        gx[c][0] = 10;
        gx[c][1] = STEPS;
        gy[c][0] = lt[c][10];
        gy[c][1] = lt[c][10] + (STEPS - 10) * log10(second[c] / 10);
        snprintf(gnames[c], sizeof gnames[c], "slope log10 %.1f", second[c] / 10);
        s[2 * c] = (Series){names[c], kx, lt[c], STEPS + 1, colors[c], SVG_DOTS};
        s[2 * c + 1] = (Series){gnames[c], gx[c], gy[c], 2, colors[c], SVG_LINE};
        fprintf(values, "| convergence | r = %.1f | tan angle at step 10 %.3e, 40 %.3e, rate %.9f |\n",
                second[c] / 10, pow(10, lt[c][10]), pow(10, lt[c][40]),
                pow(10, (lt[c][40] - lt[c][10]) / 30));
    }
    Chart c = {"Power iteration: error of the direction", "step k", "log10 tan(angle to v1)", 0,
               STEPS, -18, 14, NULL, 0, 8};
    return svg_plot(fig_path("convergence.svg"), &c, s, 6);
}

/* S01 and S02: observed rates against r. */
static int rate(void)
{
    enum { K = 5 };
    const double second[K] = {5, 6, 7, 8, 9};
    static double rx[K], dir_y[K], ray_y[K], nx[1], ny[1], line[2] = {0.4, 1}, qx[13], sq[13];
    static double lt[STEPS + 1], le[STEPS + 1], lr[STEPS + 1];
    for (int j = 0; j < 13; j++) {
        qx[j] = 0.4 + 0.05 * j;
        sq[j] = qx[j] * qx[j];
    }
    for (int k = 0; k < K; k++) {
        double a[N * N];
        symmetric(second[k], a);
        run(N, a, 10, lt, le, lr);
        rx[k] = second[k] / 10;
        dir_y[k] = pow(10, (lt[40] - lt[10]) / 30);
        ray_y[k] = pow(10, (le[15] - le[5]) / 10);
        fprintf(values, "| rate | symmetric, r = %.2f | direction %.6f (r), Rayleigh %.6f (r^2 = %.4f) |\n",
                rx[k], dir_y[k], ray_y[k], rx[k] * rx[k]);
    }
    double b[M * M];
    nonsymmetric(b);
    run(M, b, 5, lt, le, lr);
    nx[0] = 0.8;
    ny[0] = pow(10, (lt[40] - lt[10]) / 30);
    fprintf(values, "| rate | non-symmetric, r = 0.80 | direction %.6f, Rayleigh %.6f |\n", ny[0],
            pow(10, (le[40] - le[10]) / 30));
    Series s[5] = {{"r", line, line, 2, "#555555", SVG_LINE},
                   {"r^2", qx, sq, 13, "#aaaaaa", SVG_LINE},
                   {"direction, symmetric", rx, dir_y, K, "#1f77b4", SVG_DOTS},
                   {"Rayleigh, symmetric", rx, ray_y, K, "#d62728", SVG_DOTS},
                   {"direction, non-symmetric", nx, ny, 1, "#2ca02c", SVG_DOTS}};
    Chart c = {"Observed rate per step against r = |lambda2 / lambda1|", "r", "observed rate", 0.4,
               1.0, 0, 1.8, NULL, 0, 6};
    return svg_plot(fig_path("rate.svg"), &c, s, 5);
}

/* S02: log10 |rho - lambda1| for the symmetric and the non-symmetric matrix. */
static int rayleigh(void)
{
    static double kx[STEPS + 1], lt[STEPS + 1], le_s[STEPS + 1], le_n[STEPS + 1], lr[STEPS + 1];
    static double gx[2] = {5, 40}, gs[2], gn[2] = {0, 0};
    double a[N * N], b[M * M];
    for (int k = 0; k <= STEPS; k++) {
        kx[k] = k;
    }
    symmetric(7, a);
    run(N, a, 10, lt, le_s, lr);
    nonsymmetric(b);
    run(M, b, 5, lt, le_n, lr);
    gs[0] = le_s[5];
    gs[1] = le_s[5] + 35 * 2 * log10(0.7);
    gn[0] = le_n[5];
    gn[1] = le_n[5] + 35 * log10(0.8);
    for (int k = 5; k <= 40; k += 5) {
        fprintf(values, "| rayleigh | step %d | symmetric %.3e, non-symmetric %.3e |\n", k,
                pow(10, le_s[k]), pow(10, le_n[k]));
    }
    Series s[4] = {{"symmetric, r = 0.7", kx, le_s, 41, "#d62728", SVG_DOTS},
                   {"slope 2 log10 0.7", gx, gs, 2, "#d62728", SVG_LINE},
                   {"non-symmetric, r = 0.8", kx, le_n, 41, "#2ca02c", SVG_DOTS},
                   {"slope log10 0.8", gx, gn, 2, "#2ca02c", SVG_LINE}};
    Chart c = {"Error of the Rayleigh quotient", "step k", "log10 |rho - lambda1|", 0, 40, -16, 8,
               NULL, 0, 8};
    return svg_plot(fig_path("rayleigh.svg"), &c, s, 4);
}

/* S03: the true error and the residual bound against the step. */
static int residual(void)
{
    static double kx[STEPS + 1], lt[STEPS + 1], le[STEPS + 1], lr[STEPS + 1];
    double a[N * N];
    for (int k = 0; k <= STEPS; k++) {
        kx[k] = k;
    }
    symmetric(7, a);
    run(N, a, 10, lt, le, lr);
    /* The theorem bounds the distance to the nearest eigenvalue; lambda1 becomes the nearest one
     * once the iterate has turned towards v1. */
    const double lambda[N] = {10, 7, 3, 1, -0.5};
    double x[N];
    int nearest_ok = 1, from = -1;
    for (int j = 0; j < N; j++) {
        x[j] = 1 / sqrt((double)N);
    }
    for (int k = 0; k <= STEPS; k++) {
        if (k > 0) {
            power_step(N, a, x);
        }
        double rho = rayleigh_quotient(N, a, x), nearest = INFINITY;
        for (int i = 0; i < N; i++) {
            nearest = fmin(nearest, fabs(rho - lambda[i]));
        }
        nearest_ok &= log10(nearest) <= lr[k];
        if (le[k] > lr[k]) {
            from = -1;
        } else if (from < 0) {
            from = k;
        }
    }
    fprintf(values, "| residual | steps 0 to %d | distance to the nearest eigenvalue below the residual "
                    "at every step: %s; |rho - lambda1| below the residual from step %d on |\n",
            STEPS, nearest_ok ? "yes" : "no", from);
    int last = 0;
    while (last < STEPS && isfinite(le[last + 1])) {
        last++;
    }
    Series s[2] = {{"residual ||Ax - rho x||", kx, lr, STEPS + 1, "#1f77b4", SVG_LINE_DOTS},
                   {"error |rho - lambda1|", kx, le, last + 1, "#d62728", SVG_LINE_DOTS}};
    Chart c = {"Residual bound for the symmetric matrix, r = 0.7", "step k", "log10", 0, STEPS, -18,
               6, NULL, 0, 6};
    return svg_plot(fig_path("residual.svg"), &c, s, 2);
}

int main(int argc, char **argv)
{
    if (argc != 2 || strlen(argv[1]) >= sizeof dir) {
        fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
        return 2;
    }
    strcpy(dir, argv[1]);
    values = fopen(fig_path("values.md"), "w");
    if (!values) {
        perror("values.md");
        return 1;
    }
    fprintf(values, "# Measured values\n\nWritten by `make theory-figs` (tests/theory_figs.c); "
                    "do not edit by hand.\n\nSymmetric matrix H diag(10, lambda2, 3, 1, -0.5) H with "
                    "u = (1, 2, 3, 4, 5); non-symmetric S diag(5, -4, 2, 1) S^-1; start (1, ..., 1) "
                    "/ sqrt(n).\n\n| Figure | Point | Value |\n|---|---|---|\n");
    int bad = convergence() | rate() | rayleigh() | residual() |
              figs_qr() |
              figs_svd() |
              figs_condition() |
              figs_cg() |
              figs_stationary();
    if (fclose(values) != 0 || bad) {
        fprintf(stderr, "theory_figs: could not write every figure\n");
        return 1;
    }
    return 0;
}
