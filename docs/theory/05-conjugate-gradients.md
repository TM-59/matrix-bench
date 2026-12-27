# 5. Conjugate gradients

For a symmetric positive definite matrix, solving $Ax = b$ means finding the lowest point of $\frac12 x^{\mathsf T}Ax - b^{\mathsf T}x$. Conjugate gradients goes there in steps that never undo each other. The error is measured in the norm $\lVert e \rVert_A = \sqrt{e^{\mathsf T}Ae}$. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S13 — As many steps as distinct eigenvalues

**Statement.** In exact arithmetic conjugate gradients reaches the solution after at most $m$ steps, where $m \le n$ is the number of distinct eigenvalues of $A$, and needs exactly $m$ when $b$ has a component in every eigenspace.

![Error against the step for few distinct eigenvalues](figures/cg-distinct.svg)

*Figure: $\log_{10}$ of the relative error for matrices with 40 rows and 2, 4 and 6 distinct eigenvalues: it falls to rounding error at step 2, 4 and 6.*

**Assumptions and where they break.** With rounding the residuals slowly lose their orthogonality. For badly conditioned matrices more than $n$ steps can be needed; then the bound of S15 says more than this statement.

**Proof outline.** After $k$ steps the error is $p(A)e_0$ with a polynomial of degree $k$, $p(0) = 1$, that makes the error smallest (S14). The polynomial $\prod_i (1 - \lambda/\lambda_i)$ over the distinct eigenvalues has degree $m$ and is 0 at all of them. See Golub and Van Loan, *Matrix Computations*, section 11.3.

**Code.** `cg_start` and `cg_step` in `src/cg.c`; a step needs one product with $A$.

**Numerical check.** `test_steps_equal_the_number_of_distinct_eigenvalues`: for $m = 1, \dots, 6$ distinct eigenvalues the relative error is at most $1 \times 10^{-10}$ after $m$ steps and more than $1 \times 10^{-6}$ one step earlier. `test_wrong_input`: a matrix that is not positive definite, a zero right side, wrong sizes.

## S14 — The best point of a growing space

**Statement.** The residuals $r_k = b - Ax_k$ are perpendicular to each other, the directions are conjugate, $p_i^{\mathsf T}Ap_j = 0$ for $i \ne j$, and $x_k$ is the point of the Krylov space $\mathrm{span}\{b, Ab, \dots, A^{k-1}b\}$ with the smallest $\lVert x - x_k \rVert_A$.

![Orthogonality of the residuals](figures/cg-orthogonal.svg)

*Figure: $\log_{10}$ of the largest cosine between the residual $r_k$ and an earlier one, for $\kappa = 100$ and $\kappa = 10^4$ and 60 rows: rounding lets it grow while the error falls.*

**Assumptions and where they break.** The orthogonality comes from a recurrence with two terms and holds only as long as rounding errors are small; it is lost along the eigenvectors that have already converged (Paige). The error keeps falling all the same.

**Proof outline.** By induction: the step length makes $r_{k+1} \perp r_k$, the choice of $\beta$ makes $p_{k+1}$ conjugate to $p_k$, and for the earlier ones $Ap_j$ is a combination of $r_j$ and $r_{j+1}$. Then $e_k$ is perpendicular in the inner product $u^{\mathsf T}Av$ to the whole Krylov space, which is the condition for the smallest distance. See Hestenes and Stiefel (1952).

**Code.** `cg_step` keeps `r`, `p` and $r^{\mathsf T}r$.

**Numerical check.** `test_residuals_and_directions`: over 12 steps with $\kappa = 100$ all cosines are below $1 \times 10^{-10}$. `test_best_point_of_the_krylov_space`: for $k = 1, \dots, 5$ the best combination of $b, \dots, A^{k-1}b$ by the normal equations and elimination ([S10](04-condition.md)) is $x_k$ within $1 \times 10^{-8}$ in the relative $A$-norm.

## S15 — The rate depends on the square root of the condition number

**Statement.** With $\kappa = \lambda_{\max}/\lambda_{\min}$

$$\frac{\lVert e_k \rVert_A}{\lVert e_0 \rVert_A} \le \frac{2}{q^{k} + q^{-k}} \le 2q^k, \qquad q = \frac{\sqrt\kappa - 1}{\sqrt\kappa + 1},$$

and for each $k$ there are a matrix and a start that reach the first bound. Steepest descent only has $\big(\frac{\kappa - 1}{\kappa + 1}\big)^k$, and also reaches it.

![Error and bound of both methods](figures/cg-bound.svg)

*Figure: $\log_{10}$ of the relative error of conjugate gradients and steepest descent for 64 eigenvalues spread evenly over $[1, 100]$, with their bounds.*

**Assumptions and where they break.** The bound knows only the two ends of the spectrum. Clusters and gaps make the method faster than the bound, as in S13. With rounding the error stops falling near $\kappa$ times the rounding error.

**Proof outline.** By S14, $\lVert e_k \rVert_A \le \max_i \lvert p(\lambda_i) \rvert\,\lVert e_0 \rVert_A$ for every polynomial of degree $k$ with $p(0) = 1$. The Chebyshev polynomial $T_k$ moved to $[\lambda_{\min}, \lambda_{\max}]$ and divided by its value at 0 has the smallest maximum, $1/T_k\big(\frac{\kappa + 1}{\kappa - 1}\big) = 2/(q^k + q^{-k})$. With eigenvalues at its $k + 1$ extrema and a start weighted by $1/\big(\lambda_i^2 \prod_{j \ne i} \lvert\lambda_i - \lambda_j\rvert\big)$ for the squares of the components, this polynomial is itself the best one. For steepest descent the factor per step is Kantorovich's inequality. See Greenbaum, *Iterative Methods for Solving Linear Systems*, chapter 3.

**Code.** `cg_bound` and `steepest_bound` give the bounds, `steepest_step` one step of steepest descent, `a_norm` the norm.

**Numerical check.** `test_error_stays_below_the_bound`: for even, geometric and end-heavy spectra with $\kappa = 10, \dots, 10^4$ and for the second difference matrix, each with 64 rows, the error is below $2q^k$ in each of up to 128 steps as long as the bound is above $1 \times 10^{-11}$, and never grows. `test_chebyshev_spectrum_reaches_the_bound`: for $\kappa = 100$ and $k = 1, \dots, 10$ the special problem gives $2/(q^k + q^{-k})$ within a relative $1 \times 10^{-8}$. `test_steepest_descent_rate`: for $\kappa = 50$ each of 200 steps gains at least the factor $\frac{49}{51}$, and from the worst start 100 steps give its 100th power within $1 \times 10^{-10}$.

## References

- M. R. Hestenes and E. Stiefel, Methods of conjugate gradients for solving linear systems, *Journal of Research of the National Bureau of Standards* 49 (1952) 409–436.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press 2013, section 11.3.
- A. Greenbaum, *Iterative Methods for Solving Linear Systems*, SIAM 1997, chapters 3 and 4.
