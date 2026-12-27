/* The QR algorithm. */
#include "qr.h"

#include <float.h>
#include <math.h>

/* The reflection I - tau v v^T, v[0] = 1, that maps x to a multiple of e_1. Returns tau (0 when x is
 * already one) and leaves v in x and the first entry of the image in *head. */
static double reflector(int len, double x[], double *head)
{
    double tail = 0;
    for (int i = 1; i < len; i++) {
        tail += x[i] * x[i];
    }
    *head = x[0];
    if (tail == 0) {
        return 0;
    }
    double beta = x[0] > 0 ? -sqrt(x[0] * x[0] + tail) : sqrt(x[0] * x[0] + tail);
    double tau = (beta - x[0]) / beta, scale = x[0] - beta;
    x[0] = 1;
    for (int i = 1; i < len; i++) {
        x[i] /= scale;
    }
    *head = beta;
    return tau;
}

/* a <- (I - tau v v^T) a on the rows from row, for the columns from .. to - 1. */
static void reflect_rows(int n, double *a, int row, int len, const double v[], double tau, int from,
                         int to)
{
    for (int j = from; j < to; j++) {
        double sum = 0;
        for (int i = 0; i < len; i++) {
            sum += v[i] * a[(row + i) * n + j];
        }
        for (int i = 0; i < len; i++) {
            a[(row + i) * n + j] -= tau * sum * v[i];
        }
    }
}

/* a <- a (I - tau v v^T) on the columns from col, for the rows 0 .. rows - 1. */
static void reflect_columns(int n, double *a, int col, int len, const double v[], double tau, int rows)
{
    for (int i = 0; i < rows; i++) {
        double sum = 0;
        for (int j = 0; j < len; j++) {
            sum += a[i * n + col + j] * v[j];
        }
        for (int j = 0; j < len; j++) {
            a[i * n + col + j] -= tau * sum * v[j];
        }
    }
}

int hessenberg(int n, double *a)
{
    if (n < 1 || n > QR_MAX) {
        return -1;
    }
    for (int k = 0; k + 2 < n; k++) {
        double v[QR_MAX], head;
        int len = n - k - 1;
        for (int i = 0; i < len; i++) {
            v[i] = a[(k + 1 + i) * n + k];
        }
        double tau = reflector(len, v, &head);
        if (tau == 0) {
            continue;
        }
        reflect_rows(n, a, k + 1, len, v, tau, k + 1, n);
        reflect_columns(n, a, k + 1, len, v, tau, n);
        a[(k + 1) * n + k] = head;
        for (int i = k + 2; i < n; i++) {
            a[i * n + k] = 0;
        }
    }
    return 0;
}

int qr_step(int n, double *a, double shift)
{
    double c[QR_MAX], s[QR_MAX];
    if (n < 1 || n > QR_MAX) {
        return -1;
    }
    for (int i = 0; i < n; i++) {
        a[i * n + i] -= shift;
    }
    for (int k = 0; k + 1 < n; k++) { /* R = G_{n-1} ... G_1 (a - shift I) */
        double x = a[k * n + k], y = a[(k + 1) * n + k], r = hypot(x, y);
        c[k] = r == 0 ? 1 : x / r;
        s[k] = r == 0 ? 0 : y / r;
        for (int j = k; j < n; j++) {
            double p = a[k * n + j], q = a[(k + 1) * n + j];
            a[k * n + j] = c[k] * p + s[k] * q;
            a[(k + 1) * n + j] = c[k] * q - s[k] * p;
        }
        a[(k + 1) * n + k] = 0;
    }
    for (int k = 0; k + 1 < n; k++) { /* R G_1^T ... G_{n-1}^T */
        for (int i = 0; i <= k + 1; i++) {
            double p = a[i * n + k], q = a[i * n + k + 1];
            a[i * n + k] = c[k] * p + s[k] * q;
            a[i * n + k + 1] = c[k] * q - s[k] * p;
        }
    }
    for (int i = 0; i < n; i++) {
        a[i * n + i] += shift;
    }
    return 0;
}

double wilkinson_shift(int n, const double *a)
{
    if (n < 2) {
        return n == 1 ? a[0] : NAN;
    }
    double p = a[(n - 2) * n + n - 2], q = a[(n - 1) * n + n - 1], b = a[(n - 1) * n + n - 2];
    double d = (p - q) / 2;
    if (b == 0) {
        return q;
    }
    return q - b * b / (d + (d < 0 ? -hypot(d, b) : hypot(d, b)));
}

/* The eigenvalues of (a b; c d). */
static void block_eigenvalues(double a, double b, double c, double d, double re[2], double im[2])
{
    double p = (a - d) / 2, q = p * p + b * c;
    if (q >= 0) {
        double z = p + (p < 0 ? -sqrt(q) : sqrt(q));
        re[0] = d + z;
        re[1] = z != 0 ? d - b * c / z : d;
        im[0] = im[1] = 0;
    } else {
        re[0] = re[1] = (a + d) / 2;
        im[0] = sqrt(-q);
        im[1] = -im[0];
    }
}

/* One implicit double step with the shifts whose sum is s and whose product is t, on the rows and
 * columns lo .. hi of the Hessenberg matrix a. The whole matrix is transformed. */
static void francis_step(int n, double *a, int lo, int hi, double s, double t)
{
#define A(i, j) a[(i) * n + (j)]
    /* The first column of (a - shift 1)(a - shift 2) has three entries. */
    double v[3] = {A(lo, lo) * A(lo, lo) + A(lo, lo + 1) * A(lo + 1, lo) - s * A(lo, lo) + t,
                   A(lo + 1, lo) * (A(lo, lo) + A(lo + 1, lo + 1) - s), A(lo + 1, lo) * A(lo + 2, lo + 1)};
    for (int k = lo; k < hi; k++) {
        int len = k + 2 <= hi ? 3 : 2;
        double head, tau = reflector(len, v, &head);
        if (tau != 0) {
            reflect_rows(n, a, k, len, v, tau, k > lo ? k - 1 : lo, n);
            reflect_columns(n, a, k, len, v, tau, (k + 3 <= hi ? k + 3 : hi) + 1);
        }
        if (k > lo) {
            for (int i = 1; i < len; i++) {
                A(k + i, k - 1) = 0;
            }
        }
        for (int i = 0; i < 3 && k + 1 + i <= hi; i++) {
            v[i] = A(k + 1 + i, k);
        }
    }
#undef A
}

int qr_eigenvalues(int n, double *a, double re[], double im[])
{
#define A(i, j) a[(i) * n + (j)]
    if (hessenberg(n, a) != 0) {
        return -1;
    }
    int total = 0, tries = 0, hi = n - 1;
    while (hi >= 0) {
        /* The start of the last block that no negligible entry divides. */
        int lo = hi;
        while (lo > 0) {
            double size = fabs(A(lo - 1, lo - 1)) + fabs(A(lo, lo));
            if (size == 0) {
                for (int i = 0; i < n; i++) {
                    size += fabs(A(lo, i));
                }
            }
            if (fabs(A(lo, lo - 1)) <= DBL_EPSILON * size) {
                A(lo, lo - 1) = 0;
                break;
            }
            lo--;
        }
        if (lo == hi) {
            re[hi] = A(hi, hi);
            im[hi] = 0;
            hi -= 1;
            tries = 0;
        } else if (lo == hi - 1) {
            block_eigenvalues(A(lo, lo), A(lo, hi), A(hi, lo), A(hi, hi), &re[lo], &im[lo]);
            hi -= 2;
            tries = 0;
        } else {
            if (++tries > 60) {
                return -1;
            }
            double s = A(hi - 1, hi - 1) + A(hi, hi);
            double t = A(hi - 1, hi - 1) * A(hi, hi) - A(hi - 1, hi) * A(hi, hi - 1);
            if (tries % 10 == 0) { /* shifts of another kind when the usual ones go in circles */
                double w = fabs(A(hi, hi - 1)) + fabs(A(hi - 1, hi - 2));
                s = 1.5 * w;
                t = w * w;
            }
            francis_step(n, a, lo, hi, s, t);
            total++;
        }
    }
#undef A
    return total;
}
