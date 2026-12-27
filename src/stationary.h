/* Jacobi and Gauss-Seidel iteration for a x = b. Matrices are n x n with n <= STATIONARY_MAX, stored
 * row by row, with no zero on the diagonal. Theory: docs/theory/06-stationary-iterations.md. */
#ifndef STATIONARY_H
#define STATIONARY_H

enum { STATIONARY_MAX = 64 };

/* One step: every x_i solves its own equation with the others from before the step. Returns 0, or -1
 * when a diagonal entry is 0 or n is out of range. */
int jacobi_step(int n, const double *a, const double *b, double *x);

/* The same with the newest values of the others. */
int gauss_seidel_step(int n, const double *a, const double *b, double *x);

/* The matrix g that maps the error before a step to the error after it. Returns the status of the
 * step. */
int iteration_matrix(int n, const double *a,
                     int (*step)(int n, const double *a, const double *b, double *x), double *g);

/* The largest modulus of an eigenvalue of g, by the QR algorithm; NAN when that fails. */
double spectral_radius(int n, const double *g);

/* The largest sum of |a_ij| / |a_ii| over j != i. Below 1 the matrix is strictly diagonally
 * dominant. NAN when n is out of range. */
double dominance(int n, const double *a);

#endif
