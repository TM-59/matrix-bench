# 2. The QR algorithm for all eigenvalues

Power iteration finds one eigenvalue. The QR algorithm finds all of them at once: factor $A = QR$, multiply in the other order, and repeat. The matrix keeps its eigenvalues and becomes triangular. With the right shifts, two or three steps per eigenvalue are enough. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S04 — Steps without a shift are a power iteration on all directions at once

**Statement.** Let $A_{k+1} = R_k Q_k$ with $A_k = Q_k R_k$, $Q_k$ orthogonal and $R_k$ upper triangular. All $A_k$ have the same eigenvalues. If $\lvert\lambda_1\rvert > \lvert\lambda_2\rvert > \dots > \lvert\lambda_n\rvert > 0$, then for almost every $A_0$ with these eigenvalues $A_k$ becomes upper triangular with $\lambda_1, \dots, \lambda_n$ in this order on the diagonal, and for a tridiagonal symmetric $A_0$ the entry below the diagonal in column $i$ falls by the factor $\lvert\lambda_{i+1}/\lambda_i\rvert$ per step.

![Entries below the diagonal against the step](figures/qr-plain.svg)

*Figure: $\log_{10}$ of the four entries below the diagonal for the eigenvalues 16, 8, 5, 2.5, 1. The slopes are the logarithms of the ratios 0.5, 0.625, 0.5 and 0.4.*

**Assumptions and where they break.** Eigenvalues of equal modulus, such as a complex pair, are not separated: a $2 \times 2$ block stays. Two moduli that are close make the convergence slow, for a ratio of 0.99 about 2300 steps for ten digits.

**Proof outline.** $A_{k+1} = Q_k^{\mathsf T} A_k Q_k$ is similar to $A_k$. The product $Q_0 \cdots Q_{k-1}$ is the orthogonal factor of $A_0^k$, so its first $i$ columns span what $k$ steps of power iteration ([S01](01-power-iteration.md)) make of the first $i$ unit vectors, and that space turns towards the first $i$ eigenvectors at the rate $\lvert\lambda_{i+1}/\lambda_i\rvert$. See Golub and Van Loan, *Matrix Computations*, section 7.3.

**Code.** `hessenberg` in `src/qr.c` first makes all entries below the first subdiagonal zero by reflections, which the steps then preserve; `qr_step` factors by rotations and multiplies back.

**Numerical check.** `test_plain_steps_converge_at_the_ratios`: between steps 20 and 30 the four entries fall at the ratios of the eigenvalues within a relative $1 \times 10^{-3}$, and after 60 steps the diagonal holds the eigenvalues in descending order within a relative $1 \times 10^{-10}$.

## S05 — All eigenvalues of a real matrix

**Statement.** Every real square matrix is $A = QTQ^{\mathsf T}$ with $Q$ orthogonal and $T$ upper triangular but for separate $2 \times 2$ blocks on the diagonal (real Schur form); the eigenvalues of $A$ are those of the diagonal entries and blocks. The shifted QR algorithm finds this form, and the computed eigenvalues are the exact ones of a matrix $A + E$ with $\lVert E \rVert$ a small multiple of the rounding error times $\lVert A \rVert$.

![Computed eigenvalues of two matrices](figures/qr-spectra.svg)

*Figure: the eigenvalues of a random circulant matrix with 32 rows in the complex plane, by the QR algorithm (dots) and as the Fourier transform of its first row (corners of the grey line, which joins them in the order of the frequency).*

**Assumptions and where they break.** The bound is on $E$, not on the eigenvalues. For symmetric and other normal matrices no eigenvalue moves by more than $\lVert E \rVert$, but for matrices with nearly dependent eigenvectors small $E$ can move them far; the matrices of the test are chosen so that this does not happen. No proof of convergence is known for the shifts used here for all matrices; they fail for some special ones, which is why every tenth step uses other shifts.

**Proof outline.** Existence: take a real eigenvector, or the plane of a complex pair, as the first columns of $Q$ and go on with the rest (Schur). The two shifts are the eigenvalues of the last $2 \times 2$ block; both steps together are real even if the shifts are not, and by the implicit Q theorem they are determined by their first column, so they can be carried out by chasing a bulge of size 3 down the subdiagonal (Francis 1961). Each reflection is orthogonal, which gives the bound on $E$. See Golub and Van Loan, section 7.5.

**Code.** `qr_eigenvalues` reduces to Hessenberg form, sets negligible entries below the diagonal to 0, and works on the last block that is left until it has one or two rows.

**Numerical check.** All eigenvalues within $1 \times 10^{-10}$ (absolute) of the known ones, the entries below the blocks exactly 0, trace and Frobenius norm kept within a relative $1 \times 10^{-13}$, and at most three double steps per eigenvalue: `test_symmetric_spectra` (the second difference matrix with 50 rows, $2 - 2\cos\frac{k\pi}{51}$; a full symmetric matrix with the eigenvalues $-20, \dots, 43$), `test_rosser_matrix` (eigenvalues $\pm 10\sqrt{10405}$, $510 \pm 100\sqrt{26}$, 1000 twice, 1020 and 0), `test_triangular_matrix_in_disguise` (a non-symmetric matrix with the eigenvalues $-10, \dots, 19$) and `test_complex_eigenvalues_of_a_circulant_matrix` (15 complex pairs and 2 real ones).

## S06 — Wilkinson's shift

**Statement.** For a symmetric tridiagonal matrix let $\mu$ be the eigenvalue of the last $2 \times 2$ block that is nearer to the last diagonal entry, and take the step $A - \mu I = QR$, $A \leftarrow RQ + \mu I$. The last entry $e$ below the diagonal converges to 0 for every start, at least quadratically and nearly always cubically: $e_{k+1} = O(e_k^3)$.

![Last entry below the diagonal, with and without shifts](figures/qr-shift.svg)

*Figure: $\log_{10}$ of the last entry below the diagonal for a matrix with the eigenvalues 1 to 12, with Wilkinson's shift and without shifts.*

**Assumptions and where they break.** The constant in $O(e^3)$ grows when the wanted eigenvalue is close to others. The entry before the last falls slowly at the same time; after $e$ is negligible the last row is split off and the work goes on with a smaller matrix.

**Proof outline.** The step is one step of inverse iteration with the shift $\mu$ on the last unit vector. Its error is multiplied by $\lvert\lambda - \mu\rvert$ over the distance to the other eigenvalues, and $\lvert\lambda - \mu\rvert = O(e^2)$ because the eigenvalue of a symmetric matrix has an error of second order. The global statement is Wilkinson's (1968); see Parlett, *The Symmetric Eigenvalue Problem*, chapter 8.

**Code.** `wilkinson_shift` computes $\mu$ without cancellation; `qr_step` takes the shift.

**Numerical check.** `test_wilkinson_shift_converges_faster_than_squares`: for five random symmetric matrices with the eigenvalues 1 to 12, every step from $e \le 0.1$ on gives $e_{k+1} \le e_k^2$, $e < 10^{-12}$ after at most 12 steps, and the last diagonal entry is then an eigenvalue within $1 \times 10^{-10}$.

## References

- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press 2013, chapters 7 and 8.
- B. N. Parlett, *The Symmetric Eigenvalue Problem*, SIAM 1998, chapter 8.
- J. G. F. Francis, The QR transformation, *The Computer Journal* 4 (1961) 265–271 and (1962) 332–345.
- J. B. Rosser, C. Lanczos, M. R. Hestenes and W. Karush, *Journal of Research of the National Bureau of Standards* 47 (1951) 291–297 (the $8 \times 8$ matrix).
