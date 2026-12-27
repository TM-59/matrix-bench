# 6. Jacobi and Gauss–Seidel iteration

Solve every equation for its own unknown with the old values of the others, and repeat. Jacobi uses the values from before the step, Gauss–Seidel the newest ones. Whether and how fast this converges is decided by one number, the spectral radius of a matrix. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S16 — The rate is the spectral radius

**Statement.** Write $A = D + L + U$ with the diagonal, the lower and the upper part. A step of Jacobi multiplies the error by $G_J = -D^{-1}(L + U)$, a step of Gauss–Seidel by $G_{GS} = -(D + L)^{-1}U$. The iteration converges for every start if and only if $\rho(G) < 1$, and then the error falls by the factor $\rho(G)$ per step in the long run,

$$\lim_{k \to \infty} \lVert G^k \rVert^{1/k} = \rho(G) .$$

For the second difference matrix with $n$ rows $\rho(G_J) = \cos\frac{\pi}{n+1}$ and $\rho(G_{GS}) = \cos^2\frac{\pi}{n+1}$.

![Error against the step](figures/stationary-rate.svg)

*Figure: $\log_{10}$ of the relative error for the second difference matrix with 20 rows, with lines of the slopes $\log_{10}\rho$.*

**Assumptions and where they break.** The rate holds in the long run. Before that the error can grow, even by a large factor, if the eigenvectors of $G$ are nearly dependent. For the second difference matrix $1 - \rho \approx \frac{\pi^2}{2n^2}$, so the number of steps grows like $n^2$, while conjugate gradients ([S15](05-conjugate-gradients.md)) needs about $n$.

**Proof outline.** The solution is a fixed point of the step, so the error obeys $e_{k+1} = Ge_k$; the limit is Gelfand's formula. For the second difference matrix $G_J = I - \frac12A$, and the eigenvalues of $A$ are $2 - 2\cos\frac{k\pi}{n+1}$. See Saad, *Iterative Methods for Sparse Linear Systems*, sections 4.1 and 4.2.

**Code.** `jacobi_step` and `gauss_seidel_step` in `src/stationary.c`; `iteration_matrix` applies a step to the unit vectors, `spectral_radius` uses the QR algorithm ([S05](02-qr-algorithm.md)).

**Numerical check.** `test_observed_rate_is_the_spectral_radius`: for $n = 5, 10, 15, 20$ the radius from the QR algorithm is $\cos\frac{\pi}{n+1}$ or its square within a relative $1 \times 10^{-10}$, and the mean factor per step of the observed error (steps 20 to 30 for $n = 5$, 320 to 480 for $n = 20$) agrees within $1 \times 10^{-6}$. (The first run took half as many steps for Gauss–Seidel; for $n = 5$ the second eigenvalue was still visible at $3.5 \times 10^{-5}$. The tolerance was kept and the steps doubled.) `test_divergence_at_the_spectral_radius`: a matrix with $\rho(G_J) = 1.6$ diverges at this rate. `test_wrong_input`: a zero on the diagonal and wrong sizes.

## S17 — Which of the two is faster

**Statement.** For tridiagonal matrices (and all "consistently ordered" ones) $\rho(G_{GS}) = \rho(G_J)^2$: one step of Gauss–Seidel is worth two of Jacobi. For general matrices nothing of the kind is true; each method converges for some matrices for which the other does not.

![Spectral radii of the two methods](figures/stationary-square.svg)

*Figure: $\rho(G_{GS})$ against $\rho(G_J)$ for 60 random tridiagonal matrices, on the parabola, and for 60 random full symmetric matrices. Those of the full ones that lie close to the parabola have a positive dominant eigenvalue of $G_J$; the ones far below it have a negative one.*

**Assumptions and where they break.** The square law includes divergence: when $\rho(G_J) > 1$, Gauss–Seidel diverges twice as fast. On a parallel computer Jacobi can win all the same, because all its unknowns can be computed at once.

**Proof outline.** For tridiagonal $A$ scaling with $S = \mathrm{diag}(1, \mu, \mu^2, \dots)$ shows that the eigenvalues of $D^{-1}(\mu L + \mu^{-1}U)$ do not depend on $\mu$. From $\det(\lambda(D + L) + U) = 0$ with $\lambda = \mu^2$ follows that $\mu$ is an eigenvalue of $G_J$ exactly when $\mu^2$ is one of $G_{GS}$ (Young 1950). See Saad, section 4.2.5, and Golub and Van Loan, *Matrix Computations*, section 11.2.

**Code.** `iteration_matrix` and `spectral_radius` for both steps.

**Numerical check.** `test_gauss_seidel_is_twice_as_fast_on_tridiagonal_matrices`: for five random symmetric tridiagonal matrices the square law holds within a relative $1 \times 10^{-8}$. `test_neither_method_implies_the_other`: for $\begin{pmatrix}1&2&-2\\1&1&1\\2&2&1\end{pmatrix}$ the radii are 0 (Jacobi is exact after three steps) and 2; for $\begin{pmatrix}2&-1&1\\2&2&2\\-1&-1&2\end{pmatrix}$ they are $\frac{\sqrt5}{2}$ and $\frac12$.

## S18 — Two conditions that are easy to check

**Statement.** Let $q = \max_i \sum_{j \ne i} \lvert a_{ij} \rvert / \lvert a_{ii} \rvert$. If $q < 1$ (strict diagonal dominance), both methods converge, and every step multiplies the largest error by at most $q$. If $A$ is symmetric positive definite, Gauss–Seidel converges and lowers $e^{\mathsf T}Ae$ in every step; Jacobi may diverge.

![Radius against the dominance](figures/stationary-dominance.svg)

*Figure: the radii of both methods for random matrices with 15 rows against $q$; none is above the line $\rho = q$. Every other matrix has entries of one sign; for these $q$ itself is an eigenvalue of $G_J$, and the points of Jacobi lie on the line.*

**Assumptions and where they break.** Both conditions are sufficient, not necessary: the second difference matrix has $q = 1$, and both methods converge.

**Proof outline.** Each $x_i$ is computed from errors of at most $\lVert e \rVert_\infty$ with weights that add up to at most $q$; for Gauss–Seidel the newest errors are smaller still. For positive definite $A$, Gauss–Seidel moves along one coordinate at a time to the lowest point of $e^{\mathsf T}Ae$ (Ostrowski, Reich). See Golub and Van Loan, section 11.2.

**Code.** `dominance` computes $q$.

**Numerical check.** `test_diagonal_dominance_contracts`: for 30 random matrices with $q = 0.5$, $0.9$ and $0.99$ the largest error falls by the factor $q$ or more in each of up to 20 steps of both methods (rounding allowance $10^{-14}$). `test_positive_definite_matrices`: for 30 random positive definite matrices with $\kappa = 100$ the radius of Gauss–Seidel is below 1 and $e^{\mathsf T}Ae$ falls in each of 50 steps, while Jacobi diverges for all 30.

## References

- Y. Saad, *Iterative Methods for Sparse Linear Systems*, 2nd ed., SIAM 2003, chapter 4.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press 2013, section 11.2.
- D. M. Young, *Iterative Solution of Large Linear Systems*, Academic Press 1971, chapter 5.
