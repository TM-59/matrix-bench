/* Singular value decomposition by Jacobi rotations, and low-rank approximation. Matrices are m x n
 * with 1 <= n <= m <= SVD_MAX, stored row by row. Theory: docs/theory/03-svd.md. */
#ifndef SVD_H
#define SVD_H

enum { SVD_MAX = 64 };

/* a = u diag(sigma) v^T: u (m x n) with orthonormal columns, sigma[0] >= ... >= sigma[n - 1] >= 0,
 * v (n x n) orthogonal. Columns of u that belong to sigma = 0 are zero. Returns the number of
 * sweeps, or -1 when 60 are not enough or m, n are out of range. */
int svd(int m, int n, const double *a, double *u, double sigma[], double *v);

/* b = the sum of the first k terms sigma_i u_i v_i^T, 0 <= k <= n: the best approximation of rank k.
 * Returns 0, or -1 when an argument is out of range. */
int low_rank(int m, int n, int k, const double *u, const double sigma[], const double *v, double *b);

#endif
