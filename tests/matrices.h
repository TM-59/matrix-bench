/* Matrices with known properties for the tests and the figures; stored row by row. */
#ifndef MATRICES_H
#define MATRICES_H

#include <math.h>
#include <stdint.h>

/* A random number in [-1, 1): splitmix64. */
static inline double random_unit(uint64_t *state)
{
    uint64_t z = (*state += 0x9e3779b97f4a7c15u);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9u;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebu;
    return (double)((z ^ (z >> 31)) >> 11) / 4503599627370496.0 - 1;
}

/* c = a b for a (m x p) and b (p x n); c must not overlap them. */
static inline void multiply(int m, int p, int n, const double *a, const double *b, double *c)
{
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0;
            for (int k = 0; k < p; k++) {
                sum += a[i * p + k] * b[k * n + j];
            }
            c[i * n + j] = sum;
        }
    }
}

/* t = the transpose of a (m x n). */
static inline void transpose(int m, int n, const double *a, double *t)
{
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            t[j * m + i] = a[i * n + j];
        }
    }
}

/* q = the product of n reflections at random planes: orthogonal. */
static inline void random_orthogonal(int n, uint64_t *state, double *q)
{
    double u[64], w[64];
    for (int i = 0; i < n * n; i++) {
        q[i] = i % (n + 1) == 0;
    }
    for (int r = 0; r < n; r++) {
        double uu = 0;
        for (int i = 0; i < n; i++) {
            u[i] = random_unit(state);
            uu += u[i] * u[i];
        }
        for (int j = 0; j < n; j++) {
            w[j] = 0;
            for (int i = 0; i < n; i++) {
                w[j] += u[i] * q[i * n + j];
            }
        }
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                q[i * n + j] -= 2 * u[i] * w[j] / uu;
            }
        }
    }
}

/* a = q t q^T for the n x n matrices q (orthogonal) and t. */
static inline void congruence(int n, const double *q, const double *t, double *a)
{
    double qt[64 * 64], tr[64 * 64];
    multiply(n, n, n, q, t, qt);
    transpose(n, n, q, tr);
    multiply(n, n, n, qt, tr, a);
}

/* a = q diag(lambda) q^T, made exactly symmetric. */
static inline void symmetric_spectrum(int n, const double *lambda, const double *q, double *a)
{
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double sum = 0;
            for (int k = 0; k < n; k++) {
                sum += q[i * n + k] * lambda[k] * q[j * n + k];
            }
            a[i * n + j] = a[j * n + i] = sum;
        }
    }
}

/* The second difference matrix: 2 on the diagonal, -1 beside it; its eigenvalues are
 * 2 - 2 cos(k pi / (n + 1)), k = 1 .. n. */
static inline void second_difference(int n, double *a)
{
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            a[i * n + j] = i == j ? 2 : (i - j == 1 || j - i == 1) ? -1 : 0;
        }
    }
}

/* sqrt of the sum of the squares of count numbers. */
static inline double root_sum_square(int count, const double *a)
{
    double sum = 0;
    for (int i = 0; i < count; i++) {
        sum += a[i] * a[i];
    }
    return sqrt(sum);
}

#endif
