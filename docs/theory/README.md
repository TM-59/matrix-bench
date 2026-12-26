# Theory handbook

Why the program is correct, from the repository alone: every theorem the code relies on, each stated in Markdown **with a figure**, its assumptions, a proof outline or a reference, the place in the code that implements it, and the test that checks it numerically within a stated tolerance.

- Conventions: matrices are real, $n \times n$ with $n \le 16$, stored row by row; $\lVert \cdot \rVert$ is the Euclidean norm; the eigenvalues are ordered $\lvert\lambda_1\rvert > \lvert\lambda_2\rvert \ge \dots \ge \lvert\lambda_n\rvert$ and $r = \lvert\lambda_2/\lambda_1\rvert$.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Power iteration and the dominant eigenvalue](01-power-iteration.md) — test matrices with a known spectrum, the convergence of the direction at the rate $r$, the Rayleigh quotient at the rate $r^2$ (symmetric) or $r$ (general), the residual bound

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 power iteration: the direction converges at the rate |l2/l1|"] --> S02["S02 Rayleigh quotient: rate |l2/l1|^2 if symmetric, |l2/l1| if not"]
    S01 --> S03["S03 residual bound |rho - l| <= ||Ax - rho x|| for symmetric A"]
    S02 --> S03
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | For a diagonalisable $A$ with $\lvert\lambda_1\rvert > \lvert\lambda_2\rvert$ and a start with a component along $v_1$, the iterates $x_{k+1} = A x_k / \lVert A x_k \rVert$ converge in direction to $v_1$, and the tangent of the angle to $v_1$ falls by the factor $r = \lvert\lambda_2/\lambda_1\rvert$ per step | [1](01-power-iteration.md) | `figures/convergence.svg`, `figures/rate.svg` | `src/power.c#mat_vec`, `src/power.c#power_step`, `src/power.c#reflector_spectrum`, `src/power.c#similar_spectrum` | `tests/test_power.c#test_test_matrices_have_the_given_spectrum`, `tests/test_power.c#test_direction_error_falls_by_the_eigenvalue_ratio` |
| S02 | The Rayleigh quotient $\rho(x) = x^{\mathsf T} A x / x^{\mathsf T} x$ of the iterates converges to $\lambda_1$; its error falls by $r^2$ per step when $A$ is symmetric and by $r$ when $A$ is not | [1](01-power-iteration.md) | `figures/rayleigh.svg` | `src/power.c#rayleigh_quotient`, `src/power.c#power_step` | `tests/test_power.c#test_rayleigh_error_falls_by_the_ratio_squared`, `tests/test_power.c#test_rayleigh_error_falls_by_the_ratio_when_not_symmetric` |
| S03 | For symmetric $A$ and $\lVert x \rVert = 1$, some eigenvalue lies within $\lVert A x - \rho(x) x \rVert$ of $\rho(x)$; stopping when this residual is below $\tau \lvert\rho\rvert$ therefore bounds the error of the eigenvalue | [1](01-power-iteration.md) | `figures/residual.svg` | `src/power.c#power_iteration`, `src/power.c#rayleigh_quotient` | `tests/test_power.c#test_residual_bounds_the_eigenvalue_error` |

## Checks and tolerances

The symmetric test matrix is $A = H \operatorname{diag}(\lambda) H$ with the elementary reflector $H = I - 2uu^{\mathsf T}/u^{\mathsf T}u$, $u = (1, 2, 3, 4, 5)$ and $\lambda = (10, 7, 3, 1, -0.5)$, so $r = 0.7$ and $v_1 = H e_1$. The non-symmetric test matrix is $B = S \operatorname{diag}(\mu) S^{-1}$ with $\mu = (5, -4, 2, 1)$ ($r = 0.8$) and $S$ unit upper triangular with $S_{ij} = 1/(i + j)$ above the diagonal (1-based), so $v_1 = e_1$. Every run starts at $x_0 = (1, \dots, 1)/\sqrt{n}$. The observed rate over steps $a$ to $b$ of an error $\varepsilon_k$ is $(\varepsilon_b/\varepsilon_a)^{1/(b-a)}$.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_test_matrices_have_the_given_spectrum` | $\lVert A v_i - \lambda_i v_i \rVert$ for the columns $v_i$ of $H$ and of $S$, computed in the test; symmetry of $A$ | $1 \times 10^{-13}$; exactly symmetric |
| `test_direction_error_falls_by_the_eigenvalue_ratio` | observed rate of $\tan\angle(x_k, v_1)$ over steps 10 to 40, for $A$ and for $B$, and for $A$ with $\lambda_2 = 5$ and $\lambda_2 = 9$ | within 2 % of $r$ |
| `test_rayleigh_error_falls_by_the_ratio_squared` | observed rate of $\lvert\rho(x_k) - \lambda_1\rvert$ over steps 5 to 25 for $A$ | within 2 % of $r^2 = 0.49$ |
| `test_rayleigh_error_falls_by_the_ratio_when_not_symmetric` | observed rate of $\lvert\rho(x_k) - \mu_1\rvert$ over steps 10 to 40 for $B$ | within 2 % of $r = 0.8$ |
| `test_residual_bounds_the_eigenvalue_error` | `power_iteration` on $A$ with $\tau = 10^{-6}, 10^{-9}, 10^{-12}$: $\lvert\rho - \lambda_1\rvert$ against the returned residual; the residual against $\tau\lvert\rho\rvert$ | $\le$ residual; $\le \tau\lvert\rho\rvert$ |
| `test_worse_keeps_nan` | the helper `worse` that folds the largest error: `worse(NaN, 1)` and `worse(1, NaN)` are NaN, so an error seeded with NaN for a refused call stays NaN; `worse(1, 2)` and `worse(2, 1)` are 2 | exact |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
