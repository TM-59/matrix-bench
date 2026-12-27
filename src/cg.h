/* Conjugate gradients and steepest descent for a x = b with a symmetric positive definite n x n
 * matrix, n <= CG_MAX, stored row by row. Theory: docs/theory/05-conjugate-gradients.md. */
#ifndef CG_H
#define CG_H

enum { CG_MAX = 64 };

typedef struct {
    int n;
    double x[CG_MAX]; /* the approximation */
    double r[CG_MAX]; /* the residual b - a x */
    double p[CG_MAX]; /* the next direction */
    double rr;        /* r^T r */
} CG;

/* Start at x = 0. Returns 0, or -1 when n is out of range. */
int cg_start(CG *s, int n, const double *b);

/* One step. Returns its length along p, 0 when the residual is 0 already, NAN when p^T a p <= 0
 * (a is not positive definite). */
double cg_step(CG *s, const double *a);

/* One step of steepest descent: x moves along the residual to the lowest point. Returns the length,
 * 0 when the residual is 0, NAN when a is not positive definite or n is out of range. */
double steepest_step(int n, const double *a, const double *b, double *x);

/* sqrt(e^T a e) */
double a_norm(int n, const double *a, const double *e);

/* Bounds on the A-norm of the error after k steps, relative to the start:
 * 2 q^k with q = (sqrt kappa - 1) / (sqrt kappa + 1), and ((kappa - 1) / (kappa + 1))^k. */
double cg_bound(double kappa, int k);
double steepest_bound(double kappa, int k);

#endif
