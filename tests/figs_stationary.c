/* The figures of docs/theory/06-stationary-iterations.md. */
#include "../src/stationary.h"
#include "../src/svg.h"
#include "figs.h"
#include "matrices.h"

#include <math.h>
#include <stddef.h>

static const double PI = 3.14159265358979323846;

typedef int Step(int n, const double *a, const double *b, double *x);

static double radius(int n, const double *a, Step *step)
{
    static double g[STATIONARY_MAX * STATIONARY_MAX];
    return iteration_matrix(n, a, step, g) == 0 ? spectral_radius(n, g) : NAN;
}

/* S16: errors for the second difference matrix and lines of the predicted slope. */
static int rate(void)
{
    enum { N = 20, M = 400, EVERY = 10, P = M / EVERY + 1 };
    static double a[N * N], k_axis[P], y[4][P];
    double x[N], b[N], z[2][N] = {{0}}, c = cos(PI / (N + 1));
    uint64_t seed = 51;
    second_difference(N, a);
    for (int i = 0; i < N; i++) {
        x[i] = random_unit(&seed);
    }
    multiply(N, N, 1, a, x, b);
    for (int k = 0; k <= M; k++) {
        for (int m = 0; m < 2; m++) {
            double e[N];
            for (int i = 0; i < N; i++) {
                e[i] = z[m][i] - x[i];
            }
            if (k % EVERY == 0) {
                k_axis[k / EVERY] = k;
                y[m][k / EVERY] = log10(root_sum_square(N, e) / root_sum_square(N, x));
            }
            (m ? gauss_seidel_step : jacobi_step)(N, a, b, z[m]);
        }
    }
    for (int i = 0; i < P; i++) { /* through the errors at step 200 */
        y[2][i] = y[0][P / 2] + (k_axis[i] - 200) * log10(c);
        y[3][i] = y[1][P / 2] + (k_axis[i] - 200) * 2 * log10(c);
    }
    for (int m = 0; m < 2; m++) {
        fprintf(values, "| stationary rate | %s, n = %d | rate over steps 200 to 400: %.9f, radius %.9f |\n",
                m ? "Gauss-Seidel" : "Jacobi", N, pow(10, (y[m][P - 1] - y[m][P / 2]) / 200),
                m ? c * c : c);
    }
    Series s[4] = {{"slope of cos(pi / 21)", k_axis, y[2], P, "#1f77b4", SVG_LINE},
                   {"Jacobi", k_axis, y[0], P, "#1f77b4", SVG_DOTS},
                   {"slope of cos^2(pi / 21)", k_axis, y[3], P, "#d62728", SVG_LINE},
                   {"Gauss-Seidel", k_axis, y[1], P, "#d62728", SVG_DOTS}};
    Chart ch = {"Second difference matrix, n = 20", "step", "log10 of the relative error", 0, 405, -5,
                0.5, NULL, 0, 0};
    return svg_plot(fig_path("stationary-rate.svg"), &ch, s, 4);
}

/* S17: radii for tridiagonal and for full matrices. */
static int square(void)
{
    enum { N = 6, M = 60, L = 61 };
    static double x[2][M], y[2][M], px[L], py[L];
    uint64_t seed = 56;
    double worst = 0;
    for (int kind = 0; kind < 2; kind++) {
        for (int m = 0; m < M; m++) {
            double a[N * N];
            for (int i = 0; i < N; i++) {
                for (int j = 0; j <= i; j++) {
                    double v = i == j            ? 1.4 + 0.6 * random_unit(&seed)
                               : kind || j == i - 1 ? (kind ? 0.6 : 0.8) * random_unit(&seed)
                                                 : 0;
                    a[i * N + j] = a[j * N + i] = v;
                }
            }
            x[kind][m] = radius(N, a, jacobi_step);
            y[kind][m] = radius(N, a, gauss_seidel_step);
            if (kind == 0) {
                worst = fmax(worst, fabs(y[0][m] / (x[0][m] * x[0][m]) - 1));
            }
        }
    }
    fprintf(values, "| stationary square | %d tridiagonal matrices, n = %d | largest relative distance "
                    "from the square %.1e |\n",
            M, N, worst);
    for (int i = 0; i < L; i++) {
        px[i] = 1.7 * i / (L - 1);
        py[i] = px[i] * px[i];
    }
    Series s[3] = {{"square of the radius of Jacobi", px, py, L, "#aaaaaa", SVG_LINE},
                   {"tridiagonal", x[0], y[0], M, "#d62728", SVG_DOTS},
                   {"full", x[1], y[1], M, "#1f77b4", SVG_DOTS}};
    Chart c = {"Spectral radii for random symmetric matrices, n = 6", "Jacobi", "Gauss-Seidel", 0, 1.7,
               0, 3, NULL, 0, 0};
    return svg_plot(fig_path("stationary-square.svg"), &c, s, 3);
}

/* S18: radii against the dominance. */
static int dominant(void)
{
    enum { N = 15, M = 80 };
    static double q[M], y[2][M];
    const double ends[2] = {0, 1};
    double a[N * N], largest[2] = {0};
    uint64_t seed = 57;
    for (int m = 0; m < M; m++) {
        double want = (m + 1.0) / (M + 1);
        for (int i = 0; i < N; i++) {
            double sum = 0;
            for (int j = 0; j < N; j++) { /* every other matrix has entries of one sign */
                double v = random_unit(&seed);
                a[i * N + j] = m % 2 ? fabs(v) : v;
                sum += j == i ? 0 : fabs(v);
            }
            a[i * N + i] = sum / want;
        }
        q[m] = dominance(N, a);
        y[0][m] = radius(N, a, jacobi_step);
        y[1][m] = radius(N, a, gauss_seidel_step);
        for (int k = 0; k < 2; k++) {
            largest[k] = fmax(largest[k], y[k][m] / q[m]);
        }
    }
    fprintf(values, "| stationary dominance | %d matrices, n = %d | largest radius / q: Jacobi %.6f, "
                    "Gauss-Seidel %.6f |\n",
            M, N, largest[0], largest[1]);
    Series s[3] = {{"radius = q", ends, ends, 2, "#aaaaaa", SVG_LINE},
                   {"Jacobi", q, y[0], M, "#1f77b4", SVG_DOTS},
                   {"Gauss-Seidel", q, y[1], M, "#d62728", SVG_DOTS}};
    Chart c = {"Diagonally dominant random matrices, n = 15", "q, the largest row sum",
               "spectral radius", 0, 1, 0, 1, NULL, 0, 0};
    return svg_plot(fig_path("stationary-dominance.svg"), &c, s, 3);
}

int figs_stationary(void)
{
    return rate() | square() | dominant();
}
