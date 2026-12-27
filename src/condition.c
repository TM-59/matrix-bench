/* Elimination and the condition number. */
#include "condition.h"

#include "svd.h"

#include <math.h>

int lu_factor(int n, double *a, int row[])
{
    if (n < 1 || n > COND_MAX) {
        return -1;
    }
    for (int i = 0; i < n; i++) {
        row[i] = i;
    }
    for (int k = 0; k < n; k++) {
        int p = k;
        for (int i = k + 1; i < n; i++) {
            p = fabs(a[i * n + k]) > fabs(a[p * n + k]) ? i : p;
        }
        if (!(fabs(a[p * n + k]) > 0)) {
            return -1;
        }
        if (p != k) {
            int r = row[k];
            row[k] = row[p];
            row[p] = r;
            for (int j = 0; j < n; j++) {
                double x = a[k * n + j];
                a[k * n + j] = a[p * n + j];
                a[p * n + j] = x;
            }
        }
        for (int i = k + 1; i < n; i++) {
            double m = a[i * n + k] /= a[k * n + k];
            for (int j = k + 1; j < n; j++) {
                a[i * n + j] -= m * a[k * n + j];
            }
        }
    }
    return 0;
}

void lu_solve(int n, const double *lu, const int row[], const double *b, double *x)
{
    for (int i = 0; i < n; i++) {
        x[i] = b[row[i]];
        for (int j = 0; j < i; j++) {
            x[i] -= lu[i * n + j] * x[j];
        }
    }
    for (int i = n - 1; i >= 0; i--) {
        for (int j = i + 1; j < n; j++) {
            x[i] -= lu[i * n + j] * x[j];
        }
        x[i] /= lu[i * n + i];
    }
}

double condition_number(int n, const double *a)
{
    double u[COND_MAX * COND_MAX], v[COND_MAX * COND_MAX], s[COND_MAX];
    if (n < 1 || n > COND_MAX || svd(n, n, a, u, s, v) < 0) {
        return NAN;
    }
    return s[n - 1] > 0 ? s[0] / s[n - 1] : INFINITY;
}

int hilbert(int n, double *h)
{
    if (n < 1 || n > COND_MAX) {
        return -1;
    }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            h[i * n + j] = 1.0 / (i + j + 1);
        }
    }
    return 0;
}

/* The binomial coefficient, exact while it is below 2^53. */
static double binomial(int n, int k)
{
    double b = 1;
    for (int i = 1; i <= k; i++) {
        b = b * (n - k + i) / i;
    }
    return b;
}

int hilbert_inverse(int n, double *h)
{
    if (n < 1 || n > 12) {
        return -1;
    }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double c = binomial(i + j, i);
            h[i * n + j] = ((i + j) % 2 ? -1 : 1) * (i + j + 1) * binomial(n + i, n - j - 1) *
                           binomial(n + j, n - i - 1) * c * c;
        }
    }
    return 0;
}
