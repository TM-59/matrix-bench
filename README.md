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

Linear algebra and numerical analysis: QR algorithm for all eigenvalues, Singular value decomposition and low-rank approximation, Condition number and error amplification, Conjugate gradient convergence, Jacobi and Gauss–Seidel iteration, Newton–Cotes and Gauss quadrature orders, Runge phenomenon and Chebyshev nodes, Gershgorin circle theorem.

## License

MIT, see [LICENSE](LICENSE).
