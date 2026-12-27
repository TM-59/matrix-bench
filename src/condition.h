/* Linear systems by elimination with partial pivoting, and the condition number. Matrices are n x n
 * with n <= COND_MAX, stored row by row. Theory: docs/theory/04-condition.md. */
#ifndef CONDITION_H
#define CONDITION_H

enum { COND_MAX = 32 };

/* Factor P a = L U in place (L below the diagonal, without its ones); row[i] is the row of a that
 * became row i. Returns 0, or -1 when a pivot is 0 or n is out of range. */
int lu_factor(int n, double *a, int row[]);

/* Solve a x = b with the factors. b and x must not overlap. */
void lu_solve(int n, const double *lu, const int row[], const double *b, double *x);

/* The condition number sigma_1 / sigma_n in the 2-norm, by the singular value decomposition;
 * infinity when sigma_n is 0, NAN when n is out of range. */
double condition_number(int n, const double *a);

/* The Hilbert matrix h_ij = 1 / (i + j + 1), i and j from 0. Returns 0, or -1 when n is out of
 * range. */
int hilbert(int n, double *h);

/* Its inverse, whose entries are integers: exact for n <= 12. Returns 0, or
 * -1 when n is out of range. */
int hilbert_inverse(int n, double *h);

#endif
