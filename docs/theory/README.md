# Theory handbook

Why the program is correct, from the repository alone: every theorem the code relies on, each stated in Markdown **with a figure**, its assumptions, a proof outline or a reference, the place in the code that implements it, and the test that checks it numerically within a stated tolerance.

- Conventions: matrices are real, stored row by row, and small (the limits are in the headers); $\lVert \cdot \rVert$ is the Euclidean norm; the eigenvalues are ordered $\lvert\lambda_1\rvert > \lvert\lambda_2\rvert \ge \dots \ge \lvert\lambda_n\rvert$ and $r = \lvert\lambda_2/\lambda_1\rvert$.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Power iteration and the dominant eigenvalue](01-power-iteration.md) — test matrices with a known spectrum, the convergence of the direction at the rate $r$, the Rayleigh quotient at the rate $r^2$ (symmetric) or $r$ (general), the residual bound
2. [The QR algorithm for all eigenvalues](02-qr-algorithm.md) — steps without a shift, the real Schur form, Wilkinson's shift
3. [Singular values and low-rank approximation](03-svd.md) — the decomposition, the error of the first k terms, why nothing of that rank is closer
4. [Condition number and error amplification](04-condition.md) — a wrong right side, a wrong matrix, the Hilbert matrix
5. [Conjugate gradients](05-conjugate-gradients.md) — steps and distinct eigenvalues, the best point of a growing space, the square root of the condition number
6. [Jacobi and Gauss–Seidel iteration](06-stationary-iterations.md) — the spectral radius as the rate, which method is faster, two sufficient conditions

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 power iteration: the direction converges at the rate |l2/l1|"] --> S02["S02 Rayleigh quotient: rate |l2/l1|^2 if symmetric, |l2/l1| if not"]
    S01 --> S03["S03 residual bound |rho - l| <= ||Ax - rho x|| for symmetric A"]
    S02 --> S03
    S01 --> S04["S04 plain QR steps: entries below the diagonal fall at the rate |l(i+1)/l(i)|"]
    S04 --> S05["S05 double shifts: real Schur form, all eigenvalues"]
    S04 --> S06["S06 Wilkinson's shift: cubic for symmetric matrices"]
    S05 --> S07["S07 singular values: roots of the eigenvalues of A^T A"]
    S07 --> S08["S08 rank k error: sigma(k+1)"]
    S08 --> S09["S09 Eckart-Young: no matrix of rank k is closer"]
    S07 --> S10["S10 a wrong right side: at most kappa = sigma(1) / sigma(n)"]
    S10 --> S11["S11 a wrong matrix: kappa e / (1 - kappa e)"]
    S10 --> S12["S12 Hilbert matrix: kappa grows like (1 + sqrt 2)^(4n)"]
    S14["S14 CG: the best point of the Krylov space"] --> S13["S13 m distinct eigenvalues: m steps"]
    S14 --> S15["S15 error at most 2 ((sqrt kappa - 1) / (sqrt kappa + 1))^k"]
    S10 --> S15
    S05 --> S16["S16 Jacobi, Gauss-Seidel: the rate is the spectral radius"]
    S16 --> S17["S17 tridiagonal: the radius of Gauss-Seidel is that of Jacobi squared"]
    S16 --> S18["S18 diagonal dominance or positive definite: convergence"]
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | For a diagonalisable $A$ with $\lvert\lambda_1\rvert > \lvert\lambda_2\rvert$ and a start with a component along $v_1$, the iterates $x_{k+1} = A x_k / \lVert A x_k \rVert$ converge in direction to $v_1$, and the tangent of the angle to $v_1$ falls by the factor $r = \lvert\lambda_2/\lambda_1\rvert$ per step | [1](01-power-iteration.md) | `figures/convergence.svg`, `figures/rate.svg` | `src/power.c#mat_vec`, `src/power.c#power_step`, `src/power.c#reflector_spectrum`, `src/power.c#similar_spectrum` | `tests/test_power.c#test_test_matrices_have_the_given_spectrum`, `tests/test_power.c#test_direction_error_falls_by_the_eigenvalue_ratio` |
| S02 | The Rayleigh quotient $\rho(x) = x^{\mathsf T} A x / x^{\mathsf T} x$ of the iterates converges to $\lambda_1$; its error falls by $r^2$ per step when $A$ is symmetric and by $r$ when $A$ is not | [1](01-power-iteration.md) | `figures/rayleigh.svg` | `src/power.c#rayleigh_quotient`, `src/power.c#power_step` | `tests/test_power.c#test_rayleigh_error_falls_by_the_ratio_squared`, `tests/test_power.c#test_rayleigh_error_falls_by_the_ratio_when_not_symmetric` |
| S03 | For symmetric $A$ and $\lVert x \rVert = 1$, some eigenvalue lies within $\lVert A x - \rho(x) x \rVert$ of $\rho(x)$; stopping when this residual is below $\tau \lvert\rho\rvert$ therefore bounds the error of the eigenvalue | [1](01-power-iteration.md) | `figures/residual.svg` | `src/power.c#power_iteration`, `src/power.c#rayleigh_quotient` | `tests/test_power.c#test_residual_bounds_the_eigenvalue_error` |
| S04 | $A_k = Q_kR_k$, $A_{k+1} = R_kQ_k$ becomes triangular with the eigenvalues in descending order of modulus; the entry below the diagonal in column $i$ falls by $\lvert\lambda_{i+1}/\lambda_i\rvert$ per step | [2](02-qr-algorithm.md) | `figures/qr-plain.svg` | `src/qr.c#hessenberg`, `src/qr.c#qr_step` | `tests/test_qr.c#test_plain_steps_converge_at_the_ratios` |
| S05 | Every real matrix is orthogonally similar to a triangular one with $2 \times 2$ blocks for complex pairs; the shifted QR algorithm finds it and all eigenvalues | [2](02-qr-algorithm.md) | `figures/qr-spectra.svg` | `src/qr.c#qr_eigenvalues` | `tests/test_qr.c#test_symmetric_spectra`, `tests/test_qr.c#test_rosser_matrix`, `tests/test_qr.c#test_triangular_matrix_in_disguise`, `tests/test_qr.c#test_complex_eigenvalues_of_a_circulant_matrix` |
| S06 | With Wilkinson's shift the last entry $e$ below the diagonal of a symmetric tridiagonal matrix converges at least quadratically, nearly always as $O(e^3)$ | [2](02-qr-algorithm.md) | `figures/qr-shift.svg` | `src/qr.c#wilkinson_shift`, `src/qr.c#qr_step` | `tests/test_qr.c#test_wilkinson_shift_converges_faster_than_squares` |
| S07 | $A = U\Sigma V^{\mathsf T}$ with orthonormal $U$, $V$; the $\sigma_i^2$ are the eigenvalues of $A^{\mathsf T}A$ | [3](03-svd.md) | `figures/svd-values.svg` | `src/svd.c#svd` | `tests/test_svd.c#test_factors_multiply_back`, `tests/test_svd.c#test_known_singular_values`, `tests/test_svd.c#test_squares_are_eigenvalues_of_the_gram_matrix`, `tests/test_svd.c#test_singular_and_wrong_input` |
| S08 | $\lVert A - A_k \rVert_2 = \sigma_{k+1}$ and $\lVert A - A_k \rVert_F^2 = \sum_{i>k} \sigma_i^2$ | [3](03-svd.md) | `figures/svd-error.svg` | `src/svd.c#low_rank` | `tests/test_svd.c#test_eckart_young_error` |
| S09 | No matrix of rank at most $k$ is closer to $A$ than $A_k$, in either norm | [3](03-svd.md) | `figures/svd-rivals.svg` | `src/svd.c#low_rank` | `tests/test_svd.c#test_no_other_matrix_of_that_rank_is_closer` |
| S10 | $\lVert\delta x\rVert/\lVert x\rVert \le \kappa\,\lVert\delta b\rVert/\lVert b\rVert$ with $\kappa = \sigma_1/\sigma_n$, and equality for $b = u_1$, $\delta b \parallel u_n$ | [4](04-condition.md) | `figures/condition-amplification.svg` | `src/condition.c#condition_number`, `src/condition.c#lu_factor`, `src/condition.c#lu_solve` | `tests/test_condition.c#test_amplification_of_the_right_side`, `tests/test_condition.c#test_singular_and_wrong_input` |
| S11 | A change of $A$ by the relative size $\varepsilon$ moves the solution by at most $\kappa\varepsilon/(1 - \kappa\varepsilon)$, and this is reached | [4](04-condition.md) | `figures/condition-matrix.svg` | `src/condition.c#lu_factor`, `src/condition.c#lu_solve` | `tests/test_condition.c#test_perturbation_of_the_matrix` |
| S12 | $\kappa(H_n) \sim C(1 + \sqrt2)^{4n}/\sqrt n$ for the Hilbert matrix | [4](04-condition.md) | `figures/condition-hilbert.svg` | `src/condition.c#hilbert`, `src/condition.c#hilbert_inverse` | `tests/test_condition.c#test_hilbert_condition_two_ways`, `tests/test_condition.c#test_hilbert_condition_grows_exponentially`, `tests/test_condition.c#test_digits_lost_by_elimination` |
| S13 | Conjugate gradients ends after as many steps as $A$ has distinct eigenvalues | [5](05-conjugate-gradients.md) | `figures/cg-distinct.svg` | `src/cg.c#cg_start`, `src/cg.c#cg_step` | `tests/test_cg.c#test_steps_equal_the_number_of_distinct_eigenvalues`, `tests/test_cg.c#test_wrong_input` |
| S14 | Residuals are perpendicular, directions conjugate, and $x_k$ is the best point of $\mathrm{span}\{b, \dots, A^{k-1}b\}$ | [5](05-conjugate-gradients.md) | `figures/cg-orthogonal.svg` | `src/cg.c#cg_step` | `tests/test_cg.c#test_residuals_and_directions`, `tests/test_cg.c#test_best_point_of_the_krylov_space` |
| S15 | $\lVert e_k\rVert_A \le \frac{2}{q^k + q^{-k}}\lVert e_0\rVert_A$ with $q = \frac{\sqrt\kappa - 1}{\sqrt\kappa + 1}$, reached for special problems; steepest descent has $\big(\frac{\kappa - 1}{\kappa + 1}\big)^k$ | [5](05-conjugate-gradients.md) | `figures/cg-bound.svg` | `src/cg.c#cg_bound`, `src/cg.c#steepest_bound`, `src/cg.c#steepest_step`, `src/cg.c#a_norm` | `tests/test_cg.c#test_error_stays_below_the_bound`, `tests/test_cg.c#test_chebyshev_spectrum_reaches_the_bound`, `tests/test_cg.c#test_steepest_descent_rate` |
| S16 | The error falls by $\rho(G)$ per step in the long run; for the second difference matrix $\rho(G_J) = \cos\frac{\pi}{n+1}$, $\rho(G_{GS}) = \cos^2\frac{\pi}{n+1}$ | [6](06-stationary-iterations.md) | `figures/stationary-rate.svg` | `src/stationary.c#jacobi_step`, `src/stationary.c#gauss_seidel_step`, `src/stationary.c#iteration_matrix`, `src/stationary.c#spectral_radius` | `tests/test_stationary.c#test_observed_rate_is_the_spectral_radius`, `tests/test_stationary.c#test_divergence_at_the_spectral_radius`, `tests/test_stationary.c#test_wrong_input` |
| S17 | $\rho(G_{GS}) = \rho(G_J)^2$ for tridiagonal matrices; in general neither method's convergence implies the other's | [6](06-stationary-iterations.md) | `figures/stationary-square.svg` | `src/stationary.c#iteration_matrix`, `src/stationary.c#spectral_radius` | `tests/test_stationary.c#test_gauss_seidel_is_twice_as_fast_on_tridiagonal_matrices`, `tests/test_stationary.c#test_neither_method_implies_the_other` |
| S18 | With row sums $q < 1$ both methods lower the largest error by the factor $q$ or more per step; Gauss–Seidel converges for every symmetric positive definite matrix | [6](06-stationary-iterations.md) | `figures/stationary-dominance.svg` | `src/stationary.c#dominance` | `tests/test_stationary.c#test_diagonal_dominance_contracts`, `tests/test_stationary.c#test_positive_definite_matrices` |

## Checks and tolerances

The symmetric test matrix is $A = H \operatorname{diag}(\lambda) H$ with the elementary reflector $H = I - 2uu^{\mathsf T}/u^{\mathsf T}u$, $u = (1, 2, 3, 4, 5)$ and $\lambda = (10, 7, 3, 1, -0.5)$, so $r = 0.7$ and $v_1 = H e_1$. The non-symmetric test matrix is $B = S \operatorname{diag}(\mu) S^{-1}$ with $\mu = (5, -4, 2, 1)$ ($r = 0.8$) and $S$ unit upper triangular with $S_{ij} = 1/(i + j)$ above the diagonal (1-based), so $v_1 = e_1$. Every run starts at $x_0 = (1, \dots, 1)/\sqrt{n}$. The observed rate over steps $a$ to $b$ of an error $\varepsilon_k$ is $(\varepsilon_b/\varepsilon_a)^{1/(b-a)}$.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_test_matrices_have_the_given_spectrum` | $\lVert A v_i - \lambda_i v_i \rVert$ for the columns $v_i$ of $H$ and of $S$, computed in the test; symmetry of $A$ | $1 \times 10^{-13}$; exactly symmetric |
| `test_direction_error_falls_by_the_eigenvalue_ratio` | observed rate of $\tan\angle(x_k, v_1)$ over steps 10 to 40, for $A$ and for $B$, and for $A$ with $\lambda_2 = 5$ and $\lambda_2 = 9$ | within 2 % of $r$ |
| `test_rayleigh_error_falls_by_the_ratio_squared` | observed rate of $\lvert\rho(x_k) - \lambda_1\rvert$ over steps 5 to 25 for $A$ | within 2 % of $r^2 = 0.49$ |
| `test_rayleigh_error_falls_by_the_ratio_when_not_symmetric` | observed rate of $\lvert\rho(x_k) - \mu_1\rvert$ over steps 10 to 40 for $B$ | within 2 % of $r = 0.8$ |
| `test_residual_bounds_the_eigenvalue_error` | `power_iteration` on $A$ with $\tau = 10^{-6}, 10^{-9}, 10^{-12}$: $\lvert\rho - \lambda_1\rvert$ against the returned residual; the residual against $\tau\lvert\rho\rvert$ | $\le$ residual; $\le \tau\lvert\rho\rvert$ |
| `test_plain_steps_converge_at_the_ratios` | the rates of four entries below the diagonal over steps 20 to 30 against the ratios of the eigenvalues 16, 8, 5, 2.5, 1; the diagonal after 60 steps | $1 \times 10^{-3}$; $1 \times 10^{-10}$ (relative) |
| `test_symmetric_spectra` | the second difference matrix ($n = 50$) against $2 - 2\cos\frac{k\pi}{51}$; a full symmetric matrix ($n = 64$) against $-20, \dots, 43$ | $1 \times 10^{-10}$ (absolute) |
| `test_rosser_matrix` | Rosser's matrix against its closed-form spectrum | $1 \times 10^{-10}$ (absolute) |
| `test_triangular_matrix_in_disguise` | $QTQ^{\mathsf T}$ ($n = 30$) against the diagonal of $T$ | $1 \times 10^{-10}$ (absolute) |
| `test_complex_eigenvalues_of_a_circulant_matrix` | a random circulant matrix ($n = 32$) against the Fourier transform of its first row | $1 \times 10^{-10}$ (absolute) |
| all four of these | entries below the $2 \times 2$ blocks; trace and Frobenius norm; double steps | exactly 0; $1 \times 10^{-13}$ (relative); $\le 3n$ |
| `test_wilkinson_shift_converges_faster_than_squares` | five matrices with the eigenvalues 1 to 12: $e_{k+1}$ against $e_k^2$ from $e_k \le 0.1$ on; steps to $e < 10^{-12}$; the last entry against an integer | $\le$; $\le 12$; $1 \times 10^{-10}$ |
| `test_factors_multiply_back` | $U$, $V$ orthonormal; $U\Sigma V^{\mathsf T}$ against $A$; sweeps; four shapes up to $64 \times 30$ | $1 \times 10^{-12}$; $1 \times 10^{-12}$ (relative); $\le 15$ |
| `test_known_singular_values` | the $41 \times 40$ difference matrix against $2\sin\frac{k\pi}{82}$; $1, \dots, 10^{-11}$ put into a $20 \times 12$ matrix | $1 \times 10^{-12}$; $1 \times 10^{-14}$ (absolute) |
| `test_squares_are_eigenvalues_of_the_gram_matrix` | $\sigma_i^2$ against the eigenvalues of $A^{\mathsf T}A$ by the QR algorithm | $10^{-12}\sigma_1^2$ |
| `test_eckart_young_error` | $\lVert A - A_k \rVert_2$, as the root of an eigenvalue by the QR algorithm, against $\sigma_{k+1}$; the Frobenius norm against the rest of the $\sigma_i$; all $k$ | $1 \times 10^{-10}$ (absolute) |
| `test_no_other_matrix_of_that_rank_is_closer` | 800 matrices of rank 1 to 4 against the error of $A_k$; the closest of them | none below $1 - 10^{-12}$; $< 1.01$ |
| `test_singular_and_wrong_input` | a matrix of rank 1 against $\sqrt{70}$ and 0; the zero matrix; wrong sizes | $1 \times 10^{-14}$; exact |
| `test_amplification_of_the_right_side` | $\kappa = 1, 10, \dots, 10^6$: computed $\kappa$; 2000 random pairs against $\kappa$; the pair $u_1, u_n$ against $\kappa$ | $1 \times 10^{-6}$ (relative) |
| `test_perturbation_of_the_matrix` | $\kappa\varepsilon = \frac12$: 500 random changes against the bound 1; the special change against 1 | $1 \times 10^{-6}$ |
| `test_hilbert_condition_two_ways` | $n = 2, \dots, 8$: singular values against the exact inverse; $H H^{-1}$ against $I$; the inverse for $n = 3$ | $1 \times 10^{-4}$ (relative); $10^{-14}\kappa$; exact |
| `test_hilbert_condition_grows_exponentially` | the growth of $\ln\kappa + \frac12\ln n$ from $n = 10$ to 11 against $4\ln(1 + \sqrt2)$ | 1 % |
| `test_digits_lost_by_elimination` | $n = 2, \dots, 11$: the relative error of the solution | $\le n\kappa 2^{-52}$ |
| `test_singular_and_wrong_input` | a singular matrix, an exchange of rows, wrong sizes | exact |
| `test_steps_equal_the_number_of_distinct_eigenvalues` | $m = 1, \dots, 6$ distinct eigenvalues, 40 rows: error after $m$ and after $m - 1$ steps | $\le 1 \times 10^{-10}$; $> 1 \times 10^{-6}$ |
| `test_residuals_and_directions` | cosines between the residuals and, in the $A$ inner product, between the directions of 12 steps, $\kappa = 100$ | $1 \times 10^{-10}$ |
| `test_best_point_of_the_krylov_space` | $x_k$ against the normal equations of $b, \dots, A^{k-1}b$, $k = 1, \dots, 5$ | $1 \times 10^{-8}$ (relative $A$-norm) |
| `test_error_stays_below_the_bound` | 13 problems with 64 rows: error against $2q^k$ in up to 128 steps while the bound is above $10^{-11}$; error against that of the step before | $\le$; $\le$ (rounding $10^{-12}$) |
| `test_chebyshev_spectrum_reaches_the_bound` | $\kappa = 100$, $k = 1, \dots, 10$: error against $2/(q^k + q^{-k})$ | $1 \times 10^{-8}$ (relative) |
| `test_steepest_descent_rate` | $\kappa = 50$: factor per step against $\frac{49}{51}$; 100 steps from the worst start against its power | $\le$ (rounding $10^{-10}$); $1 \times 10^{-10}$ (relative) |
| `test_wrong_input` | an indefinite matrix, a zero right side, wrong sizes | exact |
| `test_observed_rate_is_the_spectral_radius` | second difference matrix, $n = 5, \dots, 20$: $\rho$ by the QR algorithm against $\cos\frac{\pi}{n+1}$ and its square; the observed factor per step against the same | $1 \times 10^{-10}$; $1 \times 10^{-6}$ (relative) |
| `test_divergence_at_the_spectral_radius` | $\rho(G_J) = 1.6$: the radius and the observed growth per step | $1 \times 10^{-10}$; $1 \times 10^{-6}$ (relative) |
| `test_gauss_seidel_is_twice_as_fast_on_tridiagonal_matrices` | five random symmetric tridiagonal matrices, $n = 12$: $\rho(G_{GS})$ against $\rho(G_J)^2$ | $1 \times 10^{-8}$ (relative) |
| `test_neither_method_implies_the_other` | two $3 \times 3$ matrices: radii against 0 and 2, $\frac{\sqrt5}{2}$ and $\frac12$; Jacobi after three steps | $10^{-4}$ (triple 0), $10^{-10}$, $10^{-10}$, $10^{-7}$ (double $\frac12$); exact |
| `test_diagonal_dominance_contracts` | 30 random matrices, $q = 0.5, 0.9, 0.99$: the largest error against $q$ times that before, 20 steps of both methods; the radii against $q$ | $\le$ (rounding $10^{-14}$) |
| `test_positive_definite_matrices` | 30 random matrices, $\kappa = 100$: $\rho(G_{GS})$ against 1, $e^{\mathsf T}Ae$ against that before; Jacobi diverges for some | strict |
| `test_wrong_input` | a zero on the diagonal, wrong sizes | exact |
| `test_worse_keeps_nan` | the helper `worse` that folds the largest error: `worse(NaN, 1)` and `worse(1, NaN)` are NaN, so an error seeded with NaN for a refused call stays NaN; `worse(1, 2)` and `worse(2, 1)` are 2 | exact |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
