# 1. Power iteration and the dominant eigenvalue

Multiplying a vector again and again by a matrix brings out the eigenvector of the eigenvalue of largest modulus. Power iteration is the simplest eigenvalue method and the base of the Krylov methods; how fast it converges is set by one number, the ratio $r = \lvert\lambda_2/\lambda_1\rvert$ of the two largest eigenvalues in modulus. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S01 — The direction converges at the rate $\lvert\lambda_2/\lambda_1\rvert$

**Statement.** Let $A$ be diagonalisable with eigenpairs $(\lambda_i, v_i)$, $\lvert\lambda_1\rvert > \lvert\lambda_2\rvert \ge \dots \ge \lvert\lambda_n\rvert$, and let $x_0 = \sum_i c_i v_i$ with $c_1 \ne 0$. The iterates

$$x_{k+1} = \frac{A x_k}{\lVert A x_k \rVert}$$

converge in direction to $v_1$ (up to sign), and the angle $\theta_k$ between $x_k$ and $v_1$ satisfies

$$\tan\theta_k = O\big(r^k\big), \qquad \lim_{k \to \infty} \frac{\tan\theta_{k+1}}{\tan\theta_k} = r = \frac{\lvert\lambda_2\rvert}{\lvert\lambda_1\rvert}$$

when $c_2 \ne 0$. The program builds test matrices whose spectrum is known exactly: $H \operatorname{diag}(\lambda) H$ with an elementary reflector $H = I - 2uu^{\mathsf T}/u^{\mathsf T}u$ (symmetric, eigenvectors the columns of $H$) and $S \operatorname{diag}(\mu) S^{-1}$ with $S$ unit upper triangular (not symmetric, eigenvectors the columns of $S$, the first being $e_1$).

![Error of the direction against the step](figures/convergence.svg)

*Figure: $\log_{10}\tan\theta_k$ against the step $k$ for the symmetric test matrix with $\lambda_1 = 10$ and $\lambda_2 = 5, 7, 9$ (dots), and lines of slope $\log_{10} r$. The error falls geometrically; the closer $\lambda_2$ is to $\lambda_1$, the slower.*

![Observed rate against the eigenvalue ratio](figures/rate.svg)

*Figure: observed rates per step against $r$ for the direction (symmetric and non-symmetric matrices) and for the Rayleigh quotient (S02), with the lines $r$ and $r^2$.*

**Assumptions and where they break.** $A$ diagonalisable (otherwise a Jordan block adds a polynomial factor $k^m$ to the rate), a single eigenvalue of largest modulus (if $\lambda_2 = -\lambda_1$ or $\lambda_2 = \bar\lambda_1$ the iterates do not settle), and $c_1 \ne 0$ (rounding usually supplies a tiny $c_1$, after a delay). If $\lvert\lambda_2\rvert = \lvert\lambda_3\rvert$ the rate is still $r$ but the limit of the ratio may oscillate. When $\lambda_1 < 0$ the sign of $x_k$ alternates; the angle does not.

**Proof outline.** $A^k x_0 = \lambda_1^k \big(c_1 v_1 + \sum_{i \ge 2} c_i (\lambda_i/\lambda_1)^k v_i\big)$, and $x_k$ is this vector normalised. The part outside $v_1$ is $O(r^k)$ relative to $c_1 v_1$, and its leading term is $c_2 (\lambda_2/\lambda_1)^k v_2$, which shrinks by $r$ per step; the other terms shrink faster, by $\lvert\lambda_i/\lambda_1\rvert \le r$. See Golub and Van Loan, *Matrix Computations*, 4th ed., section 7.3.1. For the test matrices: $H^2 = I$ and $H$ is symmetric, so $H \operatorname{diag}(\lambda) H \, (H e_i) = H \operatorname{diag}(\lambda) e_i = \lambda_i H e_i$; likewise $S \operatorname{diag}(\mu) S^{-1} (S e_i) = \mu_i S e_i$.

**Code.** `mat_vec` in `src/power.c` forms $A x$; `power_step` replaces $x$ by $A x / \lVert A x \rVert$; `reflector_spectrum` and `similar_spectrum` build the two kinds of test matrices (the second solves with the triangular $S$ instead of inverting it).

**Numerical check.** `test_test_matrices_have_the_given_spectrum` ($\lVert A v_i - \lambda_i v_i \rVert \le 1 \times 10^{-13}$ for the columns of $H$ and $S$, computed in the test) and `test_direction_error_falls_by_the_eigenvalue_ratio` (the observed rate of $\tan\theta_k$ over steps 10 to 40 is within 2 % of $r$ for the symmetric matrix with $r = 0.5, 0.7, 0.9$ and for the non-symmetric one with $r = 0.8$).

## S02 — The Rayleigh quotient

**Statement.** The Rayleigh quotient $\rho(x) = \dfrac{x^{\mathsf T} A x}{x^{\mathsf T} x}$ of the iterates converges to $\lambda_1$. If $A$ is symmetric,

$$\rho(x_k) - \lambda_1 = O\big(r^{2k}\big), \qquad \frac{\lvert\rho(x_{k+1}) - \lambda_1\rvert}{\lvert\rho(x_k) - \lambda_1\rvert} \to r^2 ,$$

so the eigenvalue converges twice as fast (in digits) as the eigenvector. If $A$ is not symmetric and $v_1$ is not orthogonal to the other eigenvectors, the error is only $O(r^k)$ and the ratio tends to $r$.

![Error of the Rayleigh quotient against the step](figures/rayleigh.svg)

*Figure: $\log_{10}\lvert\rho(x_k) - \lambda_1\rvert$ against $k$ for the symmetric matrix ($r = 0.7$) and the non-symmetric matrix ($r = 0.8$), with lines of slope $2\log_{10} 0.7$ and $\log_{10} 0.8$. The symmetric error reaches rounding level after about 40 steps.*

**Assumptions and where they break.** As in S01. The squared rate needs orthogonal eigenvectors (symmetric or, more generally, normal $A$). Near rounding level, about $\lvert\lambda_1\rvert \times 10^{-15}$, the error stops falling.

**Proof outline.** Write $x = v_1 + e$ with $e$ the part along the other eigenvectors, $\lVert e \rVert = O(r^k)$. For symmetric $A$ with orthonormal $v_i$, $\rho(x) - \lambda_1 = \frac{\sum_{i \ge 2} c_i^2 \lambda_i^{2k} (\lambda_i - \lambda_1)}{\sum_i c_i^2 \lambda_i^{2k}}$: the first-order terms cancel because $v_1 \perp e$, leaving a quantity of order $\lVert e \rVert^2$ whose leading term shrinks by $(\lambda_2/\lambda_1)^2$ per step. Without orthogonality, $\rho(v_1 + e) - \lambda_1 = \frac{v_1^{\mathsf T}(A - \lambda_1 I) e}{\lVert v_1 \rVert^2} + O(\lVert e \rVert^2)$, and the first-order term does not vanish. See Parlett, *The Symmetric Eigenvalue Problem*, chapter 4.

**Code.** `rayleigh_quotient` in `src/power.c` evaluates $\rho(x)$; `power_step` advances the iterate.

**Numerical check.** `test_rayleigh_error_falls_by_the_ratio_squared` (symmetric matrix, observed rate over steps 5 to 25 within 2 % of $0.7^2 = 0.49$) and `test_rayleigh_error_falls_by_the_ratio_when_not_symmetric` (non-symmetric matrix, observed rate over steps 10 to 40 within 2 % of 0.8).

## S03 — The residual bounds the error of the eigenvalue

**Statement.** If $A$ is symmetric, $\lVert x \rVert = 1$ and $\rho = \rho(x)$, then

$$\min_i \lvert\lambda_i - \rho\rvert \le \lVert A x - \rho x \rVert .$$

So stopping the iteration when the residual $\lVert A x_k - \rho(x_k) x_k \rVert$ is below $\tau\lvert\rho\rvert$ guarantees that $\rho$ is within a relative $\tau$ of an eigenvalue, which after convergence is $\lambda_1$.

![Error of the eigenvalue and the residual against the step](figures/residual.svg)

*Figure: $\log_{10}\lvert\rho(x_k) - \lambda_1\rvert$ (the true error) and $\log_{10}\lVert A x_k - \rho x_k \rVert$ (the computable bound) against $k$ for the symmetric matrix. From the first step on the bound lies above the error; at step 0 the eigenvalue nearest to $\rho$ is not $\lambda_1$, and the theorem bounds the distance to the nearest one, which holds at every step ([figures/values.md](figures/values.md)). The error falls at $r^2$ and the residual at $r$.*

**Assumptions and where they break.** Symmetric (or normal) $A$. For a general matrix the residual only bounds the error after multiplying by the condition number of the eigenvector matrix (Bauer–Fike theorem), which can be large. The bound does not say which eigenvalue is close; that comes from S01.

**Proof outline.** Expand $x = \sum_i c_i v_i$ in an orthonormal eigenbasis, $\sum_i c_i^2 = 1$. Then $\lVert A x - \rho x \rVert^2 = \sum_i c_i^2 (\lambda_i - \rho)^2 \ge \min_i (\lambda_i - \rho)^2$. See Parlett, *The Symmetric Eigenvalue Problem*, theorem 4.5.1.

**Code.** `power_iteration` in `src/power.c` repeats `power_step` until the residual is below $\tau\lvert\rho\rvert$ or a step limit is reached, and returns $\rho$, the residual and the number of steps; `rayleigh_quotient` gives $\rho$.

**Numerical check.** `test_residual_bounds_the_eigenvalue_error`: for $\tau = 10^{-6}, 10^{-9}, 10^{-12}$ on the symmetric matrix, the returned residual is below $\tau\lvert\rho\rvert$ and $\lvert\rho - \lambda_1\rvert$ is below the residual.
