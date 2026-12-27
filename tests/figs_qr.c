/* The figures of docs/theory/02-qr-algorithm.md. */
#include "../src/qr.h"
#include "../src/svg.h"
#include "figs.h"
#include "matrices.h"

#include <math.h>
#include <stddef.h>

static const double PI = 3.14159265358979323846;

/* S04: the entries below the diagonal without shifts. */
static int plain(void)
{
    enum { N = 5, M = 40 };
    static const double l[N] = {16, 8, 5, 2.5, 1};
    static const char *colors[N - 1] = {"#1f77b4", "#2ca02c", "#ff7f0e", "#d62728"};
    static const char *names[N - 1] = {"column 1, ratio 0.5", "column 2, ratio 0.625",
                                       "column 3, ratio 0.5", "column 4, ratio 0.4"};
    static double x[M + 1], y[N - 1][M + 1];
    double q[N * N], a[N * N];
    uint64_t seed = 1;
    Series s[N - 1];
    random_orthogonal(N, &seed, q);
    symmetric_spectrum(N, l, q, a);
    hessenberg(N, a);
    for (int k = 0; k <= M; k++) {
        x[k] = k;
        for (int i = 0; i + 1 < N; i++) {
            y[i][k] = log10(fabs(a[(i + 1) * N + i]));
        }
        qr_step(N, a, 0);
    }
    for (int i = 0; i + 1 < N; i++) {
        s[i] = (Series){names[i], x, y[i], M + 1, colors[i], SVG_LINE_DOTS};
        fprintf(values, "| qr plain | column %d | rate over steps 20 to 30: %.9f, ratio %.4f |\n", i + 1,
                pow(10, (y[i][30] - y[i][20]) / 10), l[i + 1] / l[i]);
    }
    Chart c = {"QR steps without shifts, eigenvalues 16, 8, 5, 2.5, 1", "step",
               "log10 of the entry below the diagonal", 0, M, -18, 2, NULL, 0, 0};
    return svg_plot(fig_path("qr-plain.svg"), &c, s, N - 1);
}

/* S05: the spectrum of a circulant matrix. */
static int spectra(void)
{
    enum { N = 32 };
    static double a[N * N], re[N], im[N], kre[N + 1], kim[N + 1];
    double c[N], worst = 0;
    uint64_t seed = 4;
    for (int i = 0; i < N; i++) {
        c[i] = random_unit(&seed);
    }
    for (int k = 0; k < N; k++) {
        for (int j = 0; j < N; j++) {
            a[k * N + j] = c[(j - k + N) % N];
        }
    }
    int steps = qr_eigenvalues(N, a, re, im);
    for (int k = 0; k <= N; k++) {
        double nearest = INFINITY;
        kre[k] = kim[k] = 0;
        for (int j = 0; j < N; j++) {
            kre[k] += c[j] * cos(2 * PI * (j * k % N) / N);
            kim[k] += c[j] * sin(2 * PI * (j * k % N) / N);
        }
        for (int j = 0; j < N; j++) {
            nearest = fmin(nearest, hypot(re[j] - kre[k], im[j] - kim[k]));
        }
        worst = fmax(worst, nearest);
    }
    fprintf(values, "| qr spectra | circulant, n = %d | %d double steps, largest error %.1e |\n", N,
            steps, worst);
    Series s[2] = {{"Fourier transform of the first row", kre, kim, N + 1, "#aaaaaa", SVG_LINE},
                   {"QR algorithm", re, im, N, "#d62728", SVG_DOTS}};
    Chart ch = {"Eigenvalues of a random circulant matrix, n = 32", "real part", "imaginary part", -7, 5,
                -5, 5, NULL, 0, 0};
    return svg_plot(fig_path("qr-spectra.svg"), &ch, s, 2);
}

/* S06: the last entry below the diagonal with and without shifts. */
static int shifted(void)
{
    enum { N = 12, M = 30 };
    static double x[M + 1], y[2][M + 1];
    double l[N], q[N * N], a[2][N * N];
    int count[2] = {0};
    uint64_t seed = 5;
    for (int i = 0; i < N; i++) {
        l[i] = i + 1;
    }
    random_orthogonal(N, &seed, q);
    for (int m = 0; m < 2; m++) {
        symmetric_spectrum(N, l, q, a[m]);
        hessenberg(N, a[m]);
        for (int k = 0; k <= M; k++) {
            double e = fabs(a[m][N * N - 2]);
            x[k] = k;
            y[m][k] = log10(e);
            fprintf(values, "| qr shift | %s, step %d | %.3e |\n", m ? "no shift" : "Wilkinson", k, e);
            count[m]++;
            if (e < 1e-16) {
                break;
            }
            qr_step(N, a[m], m ? 0 : wilkinson_shift(N, a[m]));
        }
    }
    Series s[2] = {{"Wilkinson's shift", x, y[0], count[0], "#d62728", SVG_LINE_DOTS},
                   {"no shift", x, y[1], count[1], "#1f77b4", SVG_LINE_DOTS}};
    Chart c = {"Last entry below the diagonal, eigenvalues 1 to 12", "step", "log10 of the entry", 0, M,
               -18, 2, NULL, 0, 0};
    return svg_plot(fig_path("qr-shift.svg"), &c, s, 2);
}

int figs_qr(void)
{
    return plain() | spectra() | shifted();
}
