/* Power iteration for the eigenvalue of largest modulus, and test matrices with a known spectrum.
 * Matrices are n x n with n <= POWER_MAX, stored row by row. Theory: docs/theory/01-power-iteration.md. */
#ifndef POWER_H
#define POWER_H

enum { POWER_MAX = 16 };

/* y = A x (y must not alias x). */
void mat_vec(int n, const double *a, const double *x, double *y);

/* The Rayleigh quotient x^T A x / x^T x. */
double rayleigh_quotient(int n, const double *a, const double *x);

/* One step of power iteration: x <- A x / ||A x||. Returns ||A x||, or 0 when A x = 0 (x is then
 * left unchanged). */
double power_step(int n, const double *a, double *x);

/* Power iteration from x until ||A x - rho x|| <= tol |rho| for the unit iterate x and its Rayleigh
 * quotient rho, or until max_steps steps. Stores rho in *lambda and the residual in *residual (either
 * may be NULL) and leaves the last iterate in x. Returns the number of steps taken when the residual
 * test was met, or -1 when it was not met or an argument is out of range. */
int power_iteration(int n, const double *a, double *x, int max_steps, double tol, double *lambda,
                    double *residual);

/* A = H diag(lambda) H with the elementary reflector H = I - 2 u u^T / u^T u: symmetric, with the
 * eigenvalues lambda and the eigenvectors the columns of H. Returns 0, or -1 when u = 0 or n is out
 * of range. */
int reflector_spectrum(int n, const double *lambda, const double *u, double *a);

/* A = S diag(mu) S^-1 with S unit upper triangular (s holds S row by row; only the part above the
 * diagonal is read): eigenvalues mu, eigenvectors the columns of S. Returns 0, or -1 when n is out of
 * range. */
int similar_spectrum(int n, const double *mu, const double *s, double *a);

#endif
