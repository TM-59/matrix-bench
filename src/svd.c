/* One-sided Jacobi: rotate pairs of columns until all are orthogonal. */
#include "svd.h"

#include <float.h>
#include <math.h>

/* Make the columns p and q of w (m rows, n columns) orthogonal by a rotation, applied to v as well.
 * Returns 1 when they were not orthogonal to rounding before. */
static int rotate(int m, int n, double *w, double *v, int p, int q)
{
    double pp = 0, qq = 0, pq = 0;
    for (int i = 0; i < m; i++) {
        double x = w[i * n + p], y = w[i * n + q];
        pp += x * x;
        qq += y * y;
        pq += x * y;
    }
    if (pq == 0 || fabs(pq) <= m * DBL_EPSILON * sqrt(pp) * sqrt(qq)) {
        return 0;
    }
    double z = (qq - pp) / (2 * pq);
    double t = (z < 0 ? -1 : 1) / (fabs(z) + hypot(1, z));
    double c = 1 / hypot(1, t), s = c * t;
    for (int i = 0; i < m; i++) {
        double x = w[i * n + p], y = w[i * n + q];
        w[i * n + p] = c * x - s * y;
        w[i * n + q] = s * x + c * y;
    }
    for (int i = 0; i < n; i++) {
        double x = v[i * n + p], y = v[i * n + q];
        v[i * n + p] = c * x - s * y;
        v[i * n + q] = s * x + c * y;
    }
    return 1;
}

static void swap_columns(int rows, int n, double *a, int p, int q)
{
    for (int i = 0; i < rows; i++) {
        double x = a[i * n + p];
        a[i * n + p] = a[i * n + q];
        a[i * n + q] = x;
    }
}

int svd(int m, int n, const double *a, double *u, double sigma[], double *v)
{
    if (n < 1 || n > m || m > SVD_MAX) {
        return -1;
    }
    for (int i = 0; i < m * n; i++) {
        u[i] = a[i];
    }
    for (int i = 0; i < n * n; i++) {
        v[i] = i % (n + 1) == 0;
    }
    int sweeps = 0, turned = 1;
    while (turned) {
        if (sweeps == 60) {
            return -1;
        }
        turned = 0;
        for (int p = 0; p < n; p++) {
            for (int q = p + 1; q < n; q++) {
                turned |= rotate(m, n, u, v, p, q);
            }
        }
        sweeps++;
    }
    for (int j = 0; j < n; j++) {
        double sum = 0;
        for (int i = 0; i < m; i++) {
            sum += u[i * n + j] * u[i * n + j];
        }
        sigma[j] = sqrt(sum);
        for (int i = 0; i < m && sum > 0; i++) {
            u[i * n + j] /= sigma[j];
        }
    }
    for (int j = 0; j < n; j++) {
        int big = j;
        for (int k = j + 1; k < n; k++) {
            big = sigma[k] > sigma[big] ? k : big;
        }
        if (big != j) {
            double x = sigma[j];
            sigma[j] = sigma[big];
            sigma[big] = x;
            swap_columns(m, n, u, j, big);
            swap_columns(n, n, v, j, big);
        }
    }
    return sweeps;
}

int low_rank(int m, int n, int k, const double *u, const double sigma[], const double *v, double *b)
{
    if (n < 1 || n > m || m > SVD_MAX || k < 0 || k > n) {
        return -1;
    }
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0;
            for (int l = 0; l < k; l++) {
                sum += u[i * n + l] * sigma[l] * v[j * n + l];
            }
            b[i * n + j] = sum;
        }
    }
    return 0;
}
