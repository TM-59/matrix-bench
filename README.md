# matrix-bench

Linear algebra and numerical analysis in C11: eigenvalues, SVD, conditioning and convergence rates, each theorem checked numerically.

Plain C11 with only `libm`. Every theorem the code relies on is stated in the theory handbook ([docs/theory](docs/theory/README.md)) with its assumptions, a proof outline or a reference, a figure, the function that implements it and the test that checks it numerically.

## Models

### Power iteration and the dominant eigenvalue

Repeating $x \leftarrow Ax/\lVert Ax \rVert$ turns any start towards the eigenvector of the eigenvalue of largest modulus, and the error shrinks by $r = \lvert\lambda_2/\lambda_1\rvert$ per step. The Rayleigh quotient converges at $r^2$ for a symmetric matrix but only at $r$ for a non-symmetric one, and for a symmetric matrix the residual bounds the error of the eigenvalue ([src/power.c](src/power.c), theory in [docs/theory/01-power-iteration.md](docs/theory/01-power-iteration.md)). The test matrices are built with a known spectrum: $H \operatorname{diag}(\lambda) H$ with an elementary reflector $H$, and $S \operatorname{diag}(\mu) S^{-1}$ with $S$ unit upper triangular.

![Error of the direction against the step](docs/theory/figures/convergence.svg)

![Observed rate against the eigenvalue ratio](docs/theory/figures/rate.svg)

What `make test` compares with theory (measured on the current code; symmetric $\lambda = (10, \lambda_2, 3, 1, -0.5)$, non-symmetric $\mu = (5, -4, 2, 1)$; observed rate $(\varepsilon_b/\varepsilon_a)^{1/(b-a)}$):

| Check | Measured | Theory | Difference | Tolerance |
|---|---|---|---|---|
| Rate of the direction error, symmetric, steps 10 to 40, $\lambda_2 = 5, 7, 9$ | 0.499984, 0.69999998, 0.9000000 | $r = 0.5, 0.7, 0.9$ | at most $3.1 \times 10^{-5}$ (relative) | 2 % |
| Rate of the direction error, non-symmetric, steps 10 to 40 | 0.801671 | $r = 0.8$ | 0.21 % | 2 % |
| Rate of the Rayleigh-quotient error, symmetric, steps 5 to 25 | 0.489450 | $r^2 = 0.49$ | 0.11 % | 2 % |
| Rate of the Rayleigh-quotient error, non-symmetric, steps 10 to 40 | 0.790956 | $r = 0.8$ | 1.1 % | 2 % |
| Eigenpairs of the test matrices | largest $\lVert Av - \lambda v \rVert = 8.9 \times 10^{-16}$ | 0 | — | $1 \times 10^{-13}$ |
| Stopping at residual $\le \tau\lvert\rho\rvert$, $\tau = 10^{-6}$ (31 steps) | $\lvert\rho - \lambda_1\rvert = 3.0 \times 10^{-11}$, residual $9.5 \times 10^{-6}$ | error $\le$ residual | — | $\le$ residual |

The eigenvalue converges twice as fast as the eigenvector only when the eigenvectors are orthogonal: for the non-symmetric matrix the first-order term of the Rayleigh quotient does not cancel. The non-symmetric rate is the furthest from theory because its second-order term, which falls at $0.64$ per step, is still $(0.64/0.8)^{10} \approx 0.11$ of the first at step 10, up to the ratio of their coefficients.

### The QR algorithm

Factor $A = QR$, multiply in the other order, repeat: the matrix keeps its eigenvalues and becomes triangular. Without shifts the entries below the diagonal fall at the ratios of neighbouring eigenvalues; with shifts from the last two rows one or two double steps per eigenvalue are enough ([src/qr.c](src/qr.c), theory in [docs/theory/02-qr-algorithm.md](docs/theory/02-qr-algorithm.md)).

![Last entry below the diagonal, with and without shifts](docs/theory/figures/qr-shift.svg)

| Matrix | Known eigenvalues | Largest error | Double steps |
|---|---|---|---|
| Second difference, $n = 50$ | $2 - 2\cos\frac{k\pi}{51}$ | $8.9 \times 10^{-15}$ | 62 |
| Full symmetric, $n = 64$ | $-20, -19, \dots, 43$ | $1.3 \times 10^{-13}$ | 81 |
| Rosser's $8 \times 8$ matrix | $\pm 10\sqrt{10405}$, $510 \pm 100\sqrt{26}$, 1000 twice, 1020, 0 | $2.2 \times 10^{-12}$ | 7 |
| Non-symmetric $QTQ^{\mathsf T}$, $n = 30$ | the diagonal of $T$ | $3.6 \times 10^{-14}$ | 43 |
| Random circulant, $n = 32$ | Fourier transform of the first row, 15 complex pairs | $8.1 \times 10^{-15}$ | 42 |

The tolerance is $1 \times 10^{-10}$ (absolute) for all of them.

### Singular values and low-rank approximation

$A = U\Sigma V^{\mathsf T}$, computed by rotating pairs of columns until all are perpendicular. The first $k$ terms are the best approximation of rank $k$, and its error is the next singular value ([src/svd.c](src/svd.c), theory in [docs/theory/03-svd.md](docs/theory/03-svd.md)).

![Error of the best approximation against the rank](docs/theory/figures/svd-error.svg)

| Check | Predicted | Measured |
|---|---|---|
| $\lVert A - A_k \rVert_2$, random $20 \times 12$ matrix, $k = 0, \dots, 11$ | $\sigma_{k+1}$ | within $5.3 \times 10^{-15}$ (tolerance $1 \times 10^{-10}$) |
| $\lVert A - A_k \rVert_F$ | $\sqrt{\sigma_{k+1}^2 + \dots + \sigma_n^2}$ | within $5.3 \times 10^{-15}$ (tolerance $1 \times 10^{-10}$) |
| 800 other matrices of rank 1 to 4 | none closer | none closer |

The 2-norm in this table is the root of the largest eigenvalue of $E^{\mathsf T}E$ by the QR algorithm, not a singular value.

### Condition number

A relative error in $b$ can grow by the factor $\kappa = \sigma_1/\sigma_n$ on its way to the solution of $Ax = b$, never by more, and it does so when $b$ and the error point along the largest and the smallest stretch ([src/condition.c](src/condition.c), theory in [docs/theory/04-condition.md](docs/theory/04-condition.md)).

![Amplification against the condition number](docs/theory/figures/condition-amplification.svg)

| $\kappa$ ($8 \times 8$ matrix) | Worst case, measured | Largest of 2000 random pairs |
|---|---|---|
| $10^2$ | 100.000000 | 10.7 |
| $10^4$ | 10000.0000 | 32.5 |
| $10^6$ | 1000000.00 | 36.7 |

The Hilbert matrix with 11 rows has $\kappa = 5.2 \times 10^{14}$: the solution by elimination keeps two of its sixteen digits.

### Conjugate gradients

For symmetric positive definite matrices: each step finds the best point of a space that grows by one product with $A$. The error in the $A$-norm stays below $2q^k$ with $q = \frac{\sqrt\kappa - 1}{\sqrt\kappa + 1}$ ([src/cg.c](src/cg.c), theory in [docs/theory/05-conjugate-gradients.md](docs/theory/05-conjugate-gradients.md)).

![Error and bound of conjugate gradients and steepest descent](docs/theory/figures/cg-bound.svg)

| Step, $\kappa = 100$, 64 even eigenvalues | Conjugate gradients | Bound $2q^k$ | Steepest descent | Its bound |
|---|---|---|---|---|
| 20 | $7.3 \times 10^{-4}$ | $3.6 \times 10^{-2}$ | $7.1 \times 10^{-3}$ | 0.67 |
| 40 | $5.1 \times 10^{-8}$ | $6.5 \times 10^{-4}$ | $1.6 \times 10^{-3}$ | 0.45 |
| 60 | $7.0 \times 10^{-16}$ | $1.2 \times 10^{-5}$ | $8.2 \times 10^{-4}$ | 0.30 |

### Jacobi and Gauss–Seidel iteration

Solve each equation for its own unknown and repeat. The error falls by the spectral radius of the iteration matrix per step ([src/stationary.c](src/stationary.c), theory in [docs/theory/06-stationary-iterations.md](docs/theory/06-stationary-iterations.md)).

![Error of both methods for the second difference matrix](docs/theory/figures/stationary-rate.svg)

| Second difference matrix, $n = 20$ | Spectral radius | Observed factor per step, steps 320 to 480 |
|---|---|---|
| Jacobi | $\cos\frac{\pi}{21} = 0.988830826$ | 0.988830826 |
| Gauss–Seidel | $\cos^2\frac{\pi}{21} = 0.977786403$ | 0.977786403 |

Neither method is better in general: for one $3 \times 3$ matrix of the tests Jacobi is exact after three steps while Gauss–Seidel in the long run doubles the error in every step.

## Running

```sh
make               # build the tests and the figure generator
make test          # the models against theory (under a second)
make check         # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Linear algebra and numerical analysis: Newton–Cotes and Gauss quadrature orders, Runge phenomenon and Chebyshev nodes, Gershgorin circle theorem.

## License

MIT, see [LICENSE](LICENSE).
