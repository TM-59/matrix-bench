# 3. Singular values and low-rank approximation

Every matrix, square or not, turns some set of perpendicular axes into perpendicular axes and stretches them by the singular values. Keeping only the largest of these stretches gives the best approximation by a matrix of low rank, and the error is known exactly. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S07 — The singular value decomposition

**Statement.** Every real $m \times n$ matrix with $m \ge n$ is $A = U\Sigma V^{\mathsf T}$ with orthonormal columns in $U$ ($m \times n$), $V$ orthogonal ($n \times n$) and $\Sigma = \mathrm{diag}(\sigma_1, \dots, \sigma_n)$, $\sigma_1 \ge \dots \ge \sigma_n \ge 0$. The $\sigma_i^2$ are the eigenvalues of $A^{\mathsf T}A$.

![Singular values of three matrices](figures/svd-values.svg)

*Figure: $\log_{10}$ of the singular values of a smooth kernel ($\frac{1}{1 + (x - y)^2}$ on a grid), the difference matrix and a random matrix, each with 30 columns.*

**Assumptions and where they break.** The $\sigma_i$ are unique; $U$ and $V$ are not when two of them are equal. Computed from $A^{\mathsf T}A$, singular values below $\sqrt{\epsilon}\,\sigma_1 \approx 10^{-8}\sigma_1$ would be lost in the rounding error, which is why the method here works on $A$ itself.

**Proof outline.** $A^{\mathsf T}A$ is symmetric with eigenvalues $\ge 0$; take its orthonormal eigenvectors as $V$. The columns of $AV$ are then perpendicular with the lengths $\sigma_i$, and dividing by the lengths gives $U$. The one-sided Jacobi method reaches this $V$ by rotating two columns of $A$ at a time until they are perpendicular; each rotation lowers the sum of the squares of the inner products. See Golub and Van Loan, *Matrix Computations*, sections 2.4 and 8.6.

**Code.** `svd` in `src/svd.c` sweeps over all pairs of columns until none has to be turned, takes the lengths and sorts.

**Numerical check.** `test_factors_multiply_back`: for random matrices from $1 \times 1$ to $64 \times 30$, $U$ and $V$ are orthonormal within $1 \times 10^{-12}$ and $U\Sigma V^{\mathsf T}$ gives $A$ back within a relative $1 \times 10^{-12}$, after at most 15 sweeps. `test_known_singular_values`: the $41 \times 40$ difference matrix has $\sigma = 2\sin\frac{k\pi}{82}$ within $1 \times 10^{-12}$; values $1, 10^{-1}, \dots, 10^{-11}$ put into a matrix come out within $1 \times 10^{-14}$. `test_squares_are_eigenvalues_of_the_gram_matrix`: each $\sigma_i^2$ is an eigenvalue of $A^{\mathsf T}A$ by the QR algorithm ([S05](02-qr-algorithm.md)) within $10^{-12}\sigma_1^2$. `test_singular_and_wrong_input`: a matrix of rank 1, the zero matrix and wrong arguments.

## S08 — The error of the first k terms

**Statement.** For $A_k = \sum_{i=1}^{k} \sigma_i u_i v_i^{\mathsf T}$

$$\lVert A - A_k \rVert_2 = \sigma_{k+1}, \qquad \lVert A - A_k \rVert_F = \sqrt{\sigma_{k+1}^2 + \dots + \sigma_n^2} .$$

![Error of the approximation against the rank](figures/svd-error.svg)

*Figure: the measured 2-norm of $A - A_k$ (dots) on the line $\sigma_{k+1}$, and the Frobenius norm on its line, for a random $20 \times 12$ matrix.*

**Assumptions and where they break.** The approximation is only as useful as the singular values fall: for a smooth kernel a few terms reach rounding error, for a random matrix nearly all are needed (figure of S07).

**Proof outline.** $A - A_k = \sum_{i>k} \sigma_i u_i v_i^{\mathsf T}$ is itself a singular value decomposition. Its largest stretch is $\sigma_{k+1}$, and the Frobenius norm does not change under $U$ and $V$. See Golub and Van Loan, section 2.4.

**Code.** `low_rank` adds the first $k$ terms.

**Numerical check.** `test_eckart_young_error`: for $k = 0, \dots, 11$ both norms agree within $1 \times 10^{-10}$. The 2-norm is measured without the decomposition, as the root of the largest eigenvalue of $E^{\mathsf T}E$ by the QR algorithm.

## S09 — No matrix of rank k is closer

**Statement.** (Eckart–Young, Mirsky) For every matrix $B$ of rank at most $k$, $\lVert A - B \rVert_2 \ge \sigma_{k+1}$ and $\lVert A - B \rVert_F \ge \sqrt{\sigma_{k+1}^2 + \dots + \sigma_n^2}$.

![Errors of other matrices of the same rank](figures/svd-rivals.svg)

*Figure: the errors of matrices of rank 3 whose column space is the best one plus a random change of size $h$, as the relative excess over the smallest possible error. All are above it, and the excess falls about like $h^2$, as it does beside a minimum.*

**Assumptions and where they break.** In the 2-norm the best $B$ is not unique. For other measures of error, for instance the largest entry, or with missing entries, the truncated decomposition is in general not the best.

**Proof outline.** The null space of $B$ has dimension at least $n - k$ and therefore shares a unit vector $x$ with the span of $v_1, \dots, v_{k+1}$. Then $\lVert (A - B)x \rVert = \lVert Ax \rVert \ge \sigma_{k+1}$. For the Frobenius norm apply Weyl's inequality $\sigma_{i+k}(A) \le \sigma_i(A - B)$ to all $i$. See Eckart and Young (1936), Mirsky (1960), and Trefethen and Bau, *Numerical Linear Algebra*, lecture 5.

**Code.** `low_rank`, compared with projections $XX^{\mathsf T}A$ onto other spaces of $k$ columns $X$, which are the best matrices with these columns.

**Numerical check.** `test_no_other_matrix_of_that_rank_is_closer`: none of 800 matrices of rank 1 to 4, a quarter of them random and the others near the best one, is closer in either norm (rounding allowance: a relative $10^{-12}$), and the closest comes within 1 %.

## References

- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press 2013, sections 2.4 and 8.6.
- L. N. Trefethen and D. Bau, *Numerical Linear Algebra*, SIAM 1997, lectures 4 and 5.
- C. Eckart and G. Young, The approximation of one matrix by another of lower rank, *Psychometrika* 1 (1936) 211–218.
- L. Mirsky, Symmetric gauge functions and unitarily invariant norms, *The Quarterly Journal of Mathematics* 11 (1960) 50–59.
