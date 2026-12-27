/* The QR algorithm for all eigenvalues of a real matrix. Matrices are n x n with n <= QR_MAX, stored
 * row by row. Theory: docs/theory/02-qr-algorithm.md. */
#ifndef QR_H
#define QR_H

enum { QR_MAX = 64 };

/* a <- Q^T a Q with Q orthogonal and a_ij = 0 for i > j + 1 (Hessenberg form; tridiagonal when a is
 * symmetric). Returns 0, or -1 when n is out of range. */
int hessenberg(int n, double *a);

/* One step of the QR algorithm on a Hessenberg matrix: factor a - shift I = QR with rotations and
 * put a <- RQ + shift I = Q^T a Q. Returns 0, or -1 when n is out of range. */
int qr_step(int n, double *a, double shift);

/* The eigenvalue of the last 2 x 2 block of the symmetric matrix a that is nearer to its last entry. */
double wilkinson_shift(int n, const double *a);

/* All eigenvalues re[k] + i im[k] of a, by reduction to Hessenberg form and implicit double steps
 * (Francis). a is left in real Schur form: triangular but for separate 2 x 2 blocks on the diagonal.
 * Returns the number of double steps, or -1 when an eigenvalue takes more than 60 or n is out of
 * range. */
int qr_eigenvalues(int n, double *a, double re[], double im[]);

#endif
