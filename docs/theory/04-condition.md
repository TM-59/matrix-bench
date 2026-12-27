# 4. Condition number and error amplification

How far does the solution of $Ax = b$ move when $b$ or $A$ is slightly wrong? The condition number $\kappa(A) = \sigma_1/\sigma_n$ is the answer for the worst case, for any method of solution. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S10 — A wrong right side

**Statement.** If $Ax = b$ and $A(x + \delta x) = b + \delta b$ with $A$ invertible and $b \ne 0$, then

$$\frac{\lVert \delta x \rVert}{\lVert x \rVert} \le \kappa(A) \, \frac{\lVert \delta b \rVert}{\lVert b \rVert}, \qquad \kappa(A) = \lVert A \rVert_2 \lVert A^{-1} \rVert_2 = \frac{\sigma_1}{\sigma_n},$$

with equality for $b = u_1$ and $\delta b$ a multiple of $u_n$, the left singular vectors of the largest and the smallest singular value.

![Amplification against the condition number](figures/condition-amplification.svg)

*Figure: $\log_{10}$ of the amplification of the relative error against $\log_{10}\kappa$: the worst case on the line $\kappa$, the largest and the median of 2000 random right sides below it.*

**Assumptions and where they break.** $\kappa$ is a bound for the worst case. A typical $b$ has a component along $u_n$, which makes $x$ itself large, so a typical amplification is far smaller. The norm matters as well: scaling the rows can change $\kappa$ much.

**Proof outline.** $\delta x = A^{-1}\delta b$ gives $\lVert\delta x\rVert \le \lVert\delta b\rVert/\sigma_n$, and $b = Ax$ gives $\lVert b\rVert \le \sigma_1\lVert x\rVert$; multiply. For $b = u_1$ and $\delta b = u_n$ both are equalities. See Trefethen and Bau, *Numerical Linear Algebra*, lecture 12.

**Code.** `condition_number` in `src/condition.c` takes the ratio of the singular values ([S07](03-svd.md)); `lu_factor` and `lu_solve` solve the systems by elimination.

**Numerical check.** `test_amplification_of_the_right_side`: for $8 \times 8$ matrices with $\kappa = 1, 10, \dots, 10^6$ none of 2000 random pairs exceeds $\kappa(1 + 10^{-6})$, and the pair $u_1, u_n$ reaches $\kappa$ within a relative $1 \times 10^{-6}$. `test_singular_and_wrong_input`: a singular matrix, a matrix that needs an exchange of rows, and wrong arguments.

## S11 — A wrong matrix

**Statement.** If $\lVert \delta A \rVert \le \varepsilon \lVert A \rVert$ with $\kappa\varepsilon < 1$, then $A + \delta A$ is invertible and the solution of $(A + \delta A)(x + \delta x) = b$ satisfies

$$\frac{\lVert \delta x \rVert}{\lVert x \rVert} \le \frac{\kappa\varepsilon}{1 - \kappa\varepsilon},$$

with equality for $\delta A = -\varepsilon\sigma_1 u_n v_n^{\mathsf T}$ and $b = u_n$.

![Change of the solution against the size of the perturbation](figures/condition-matrix.svg)

*Figure: the relative change of the solution against $\kappa\varepsilon$ for a matrix with $\kappa = 100$: the bound, the worst change (on the bound) and the largest of 200 random changes.*

**Assumptions and where they break.** At $\kappa\varepsilon = 1$ there is a singular matrix within the distance $\varepsilon\lVert A\rVert$, and nothing can be said about the solution: $1/\kappa$ is the relative distance to the nearest singular matrix.

**Proof outline.** $\delta x = -A^{-1}\delta A\,(x + \delta x)$, so $\lVert\delta x\rVert \le \kappa\varepsilon(\lVert x\rVert + \lVert\delta x\rVert)$. With the special $\delta A$ the smallest singular value becomes $\sigma_n - \varepsilon\sigma_1 = \sigma_n(1 - \kappa\varepsilon)$, so $x$ is stretched by $1/(1 - \kappa\varepsilon)$. See Higham, *Accuracy and Stability of Numerical Algorithms*, chapter 7.

**Code.** `lu_factor` and `lu_solve` for both systems.

**Numerical check.** `test_perturbation_of_the_matrix`: for $\kappa = 10, \dots, 10^4$ and $\kappa\varepsilon = \frac12$, where the bound is 1, none of 500 random changes exceeds $1 + 10^{-6}$ and the special one gives 1 within $1 \times 10^{-6}$.

## S12 — The Hilbert matrix

**Statement.** The condition number of $h_{ij} = \frac{1}{i + j - 1}$, $i, j = 1, \dots, n$, grows like

$$\kappa(H_n) \sim C\,\frac{(1 + \sqrt2)^{4n}}{\sqrt n} .$$

Each further row costs about one and a half digits, and with $n = 12$ almost nothing is left of the 16 digits of a double.

![Condition number and error for the Hilbert matrix](figures/condition-hilbert.svg)

*Figure: $\log_{10}$ of $\kappa(H_n)$ with the slope $4\log_{10}(1 + \sqrt2) = 1.531$ of the theory, and of the relative error of the solution by elimination.*

**Assumptions and where they break.** The formula is for large $n$. From $n = 12$ or so on, singular values computed in double precision no longer show $\kappa$, because the smallest one is below the rounding error of the largest; this is why the check uses the inverse, whose entries are known integers. The error of elimination is bounded by $\kappa$ times the rounding error and a modest factor only if the entries do not grow during elimination, which with exchanges of rows is nearly always so.

**Proof outline.** $x^{\mathsf T}H_nx = \int_0^1 p(t)^2\,\mathrm{d}t$ for the polynomial $p$ with the coefficients $x$. The smallest eigenvalue asks for the polynomial with the largest coefficients and a small integral, which is asymptotically a Legendre polynomial moved to $[0, 1]$, whose coefficients grow like $(1 + \sqrt2)^{2n}$. See Todd (1954) and Higham, section 28.1.

**Code.** `hilbert` and `hilbert_inverse`; the inverse has the entries $(-1)^{i+j}(i+j-1)\binom{n+i-1}{n-j}\binom{n+j-1}{n-i}\binom{i+j-2}{i-1}^2$.

**Numerical check.** `test_hilbert_condition_two_ways`: for $n = 2, \dots, 8$ the ratio of the singular values agrees with $\lVert H_n\rVert\,\lVert H_n^{-1}\rVert$ from the exact inverse within a relative $1 \times 10^{-4}$. `test_hilbert_condition_grows_exponentially`: from $n = 10$ to $11$, $\ln\kappa + \frac12\ln n$ grows by $4\ln(1 + \sqrt2) = 3.5255$ within 1 %. `test_digits_lost_by_elimination`: for $n = 2, \dots, 11$ the relative error is at most $n\,\kappa\,2^{-52}$.

## References

- L. N. Trefethen and D. Bau, *Numerical Linear Algebra*, SIAM 1997, lecture 12.
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002, chapters 7, 9 and 28 (the Hilbert matrix).
- J. Todd, The condition of the finite segments of the Hilbert matrix, *National Bureau of Standards Applied Mathematics Series* 39 (1954) 109–116.
