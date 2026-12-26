# matrix-bench

Linear algebra and numerical analysis in C11: eigenvalues, SVD, conditioning and convergence rates, each theorem checked numerically.

Plain C11 with only `libm`. Every theorem the code relies on is stated in the theory handbook (`docs/theory`) with a figure, the function that implements it and the test that checks it numerically.

## Status

Work in progress. The first model and the theory handbook skeleton come in M1.

## Planned models

Linear algebra and numerical analysis: Power iteration and the dominant eigenvalue, QR algorithm for all eigenvalues, Singular value decomposition and low-rank approximation, Condition number and error amplification, Conjugate gradient convergence, Jacobi and Gauss–Seidel iteration, Newton–Cotes and Gauss quadrature orders, Runge phenomenon and Chebyshev nodes, Gershgorin circle theorem.

## License

MIT, see [LICENSE](LICENSE).
