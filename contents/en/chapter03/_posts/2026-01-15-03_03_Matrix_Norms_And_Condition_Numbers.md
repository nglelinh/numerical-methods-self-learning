---
layout: post
title: "Vector Norms, Matrix Norms, and Condition Numbers"
chapter: '03'
order: 3
lang: en
categories:
- chapter03
lesson_type: required
excerpt: "Why a tiny residual r = b - A x_hat does not guarantee an accurate solution, perturbation bounds via kappa(A), and the Hilbert matrix."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- compute vector norms $$\lVert x \rVert_1, \lVert x \rVert_2, \lVert x \rVert_\infty$$ and induced operator norms $$\lVert A \rVert_1, \lVert A \rVert_\infty, \lVert A \rVert_2$$;
- state and prove the sensitivity bound $$\frac{\lVert \Delta x \rVert}{\lVert x \rVert} \le \kappa(A) \frac{\lVert \Delta b \rVert}{\lVert b \rVert}$$ in terms of the condition number $$\kappa(A) = \lVert A \rVert \lVert A^{-1} \rVert$$;
- explain why a **tiny residual** ($$\lVert b - A\hat{x} \rVert \approx 0$$) does not guarantee a **small solution error** when $$\kappa(A)$$ is large;
- estimate the number of lost decimal digits ($$\approx \log_{10} \kappa(A)$$) on ill-conditioned systems such as Hilbert matrices.

</div>

## 1. Opening Problem

Compare two $$2 \times 2$$ systems that differ by just $$0.0001$$ ($$0.005\%$$) in a single right-hand-side entry:

$$\begin{pmatrix} 1 & 1 \\ 1 & 1.0001 \end{pmatrix} \begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} 2 \\ 2.0001 \end{pmatrix} \quad \text{and} \quad \begin{pmatrix} 1 & 1 \\ 1 & 1.0001 \end{pmatrix} \begin{pmatrix} \tilde{x}_1 \\ \tilde{x}_2 \end{pmatrix} = \begin{pmatrix} 2 \\ 2.0002 \end{pmatrix}.$$

The first system has exact solution $$x = (1, 1)^T$$; the second has $$\tilde{x} = (0, 2)^T$$! A relative perturbation of $$5 \times 10^{-5}$$ in $$b$$ exploded into a **100%** relative error in $$x$$—an amplification factor of $$20\,000$$.

Worse still: plug the completely wrong vector $$\tilde{x} = (0, 2)^T$$ into the first system and inspect its **residual** $$r = b - A\tilde{x} = (0, -0.0001)^T$$. The residual looks tiny, yet $$\tilde{x}$$ has zero correct digits! What single number measures this intrinsic sensitivity of $$A$$ before we even solve the system?

## 2. Intuition and Exploration

Geometrically, each equation of a $$2 \times 2$$ system defines a line. The lines $$x_1 + x_2 = 2$$ and $$x_1 + 1.0001 x_2 = 2.0001$$ are nearly **parallel**. Nudging one line by $$0.0001$$ slides their intersection point by a huge distance along their shared direction.

To quantify "near-singularity" cleanly for any dimension $$n$$, **do not use $$\det(A)$$**! The matrix $$10^{-5} I_{100}$$ has determinant $$10^{-500}$$ yet is perfectly conditioned (solving simply scales $$b$$ by $$10^5$$). Conversely, an upper-triangular matrix with all $$1$$s on the diagonal has determinant $$1$$ yet can be catastrophically ill-conditioned. The right quantity is the ratio of maximum stretching to minimum stretching of $$A$$—its **condition number** $$\kappa(A)$$.

## 3. Formal Definitions and Main Results

### Definition 3.2 (Vector Norms and Induced Matrix Norms)
For $$x \in \mathbb{R}^n$$ and $$A \in \mathbb{R}^{n \times n}$$, the three standard vector norms are

$$\lVert x \rVert_1 = \sum_{i=1}^n \lvert x_i \rvert, \qquad \lVert x \rVert_2 = \left(\sum_{i=1}^n x_i^2\right)^{1/2}, \qquad \lVert x \rVert_\infty = \max_{1 \le i \le n} \lvert x_i \rvert.$$

The **induced operator norm** is $$\lVert A \rVert_p = \max_{x \ne 0} \frac{\lVert Ax \rVert_p}{\lVert x \rVert_p}$$, which evaluates explicitly to:

- $$\lVert A \rVert_1 = \max_{1 \le j \le n} \sum_{i=1}^n \lvert a_{ij} \rvert$$ (maximum absolute **column** sum);
- $$\lVert A \rVert_\infty = \max_{1 \le i \le n} \sum_{j=1}^n \lvert a_{ij} \rvert$$ (maximum absolute **row** sum);
- $$\lVert A \rVert_2 = \sigma_{\max}(A) = \sqrt{\rho(A^T A)}$$ (largest singular value).

Every induced norm is submultiplicative: $$\lVert Ax \rVert \le \lVert A \rVert \lVert x \rVert$$ and $$\lVert AB \rVert \le \lVert A \rVert \lVert B \rVert$$.

### Definition 3.3 (Condition Number)
For a nonsingular matrix $$A \in \mathbb{R}^{n \times n}$$, the **condition number** in norm $$\lVert \cdot \rVert$$ is

$$\kappa(A) = \lVert A \rVert \lVert A^{-1} \rVert.$$

Since $$1 = \lVert I \rVert = \lVert A A^{-1} \rVert \le \lVert A \rVert \lVert A^{-1} \rVert$$, we always have $$\kappa(A) \ge 1$$. In the 2-norm, $$\kappa_2(A) = \sigma_{\max}(A) / \sigma_{\min}(A)$$, and every orthogonal matrix $$Q$$ achieves the ideal value $$\kappa_2(Q) = 1$$.

### Theorem 3.4 (Perturbation Bound via $$\kappa(A)$$)
Suppose $$Ax = b$$ ($$b \ne 0$$) and $$A(x + \Delta x) = b + \Delta b$$. Then

$$\frac{1}{\kappa(A)} \frac{\lVert \Delta b \rVert}{\lVert b \rVert} \le \frac{\lVert \Delta x \rVert}{\lVert x \rVert} \le \kappa(A) \frac{\lVert \Delta b \rVert}{\lVert b \rVert}.$$

Equivalently, for any approximate solution $$\hat{x}$$ with residual $$r = b - A\hat{x}$$,

$$\frac{\lVert x - \hat{x} \rVert}{\lVert x \rVert} \le \kappa(A) \frac{\lVert r \rVert}{\lVert b \rVert}.$$

**Proof.** From $$A \Delta x = \Delta b$$ we get $$\Delta x = A^{-1} \Delta b$$, so $$\lVert \Delta x \rVert \le \lVert A^{-1} \rVert \lVert \Delta b \rVert$$. On the other hand, $$\lVert b \rVert = \lVert Ax \rVert \le \lVert A \rVert \lVert x \rVert \implies \frac{1}{\lVert x \rVert} \le \frac{\lVert A \rVert}{\lVert b \rVert}$$. Multiplying these two inequalities yields the upper bound; swapping the roles of $$A$$ and $$A^{-1}$$ gives the lower bound. $$\square$$

**Rule of thumb for digit loss:** In `float64` ($$u \approx 1.1 \times 10^{-16}$$, roughly 16 decimal digits), backward-stable Gaussian elimination behaves like a relative input perturbation of size $$O(u)$$, producing a solution error of size $$O(\kappa(A) u)$$. Thus if $$\kappa(A) \approx 10^k$$, expect to **lose up to $$k$$ decimal digits** of accuracy; once $$\kappa(A) \ge 10^{16}$$, a `float64` solution may have zero reliable digits.

## 4. Worked Examples and Computation

### Example 3.5: Computing $$\kappa_\infty(A)$$ for the Opening System
For $$A = \begin{pmatrix} 1 & 1 \\ 1 & 1.0001 \end{pmatrix}$$, $$\det(A) = 10^{-4}$$ and

$$A^{-1} = 10^4 \begin{pmatrix} 1.0001 & -1 \\ -1 & 1 \end{pmatrix}.$$

Hence $$\lVert A \rVert_\infty = 2.0001$$ and $$\lVert A^{-1} \rVert_\infty = 20001$$, giving

$$\kappa_\infty(A) = 2.0001 \times 20001 \approx 40\,004.$$

With $$\frac{\lVert \Delta b \rVert_\infty}{\lVert b \rVert_\infty} = \frac{10^{-4}}{2.0001} \approx 5 \times 10^{-5}$$, Theorem 3.4 allows a relative error up to $$40\,004 \times 5 \times 10^{-5} \approx 2.0$$, neatly explaining the 100% jump from $$(1, 1)^T$$ to $$(0, 2)^T$$.

### Example 3.6: The Hilbert Matrix — Extreme Ill-Conditioning
The $$n \times n$$ **Hilbert matrix** $$(H_n)_{ij} = \frac{1}{i + j - 1}$$ arises naturally in least-squares polynomial fitting with the monomial basis $$1, x, \dots, x^{n-1}$$ on $$[0, 1]$$. Its condition number grows exponentially with $$n$$:

| Size $$n$$ | $$\kappa_2(H_n)$$ | $$\kappa_\infty(H_n)$$ | Reliable `float64` digits |
|---:|---:|---:|---:|
| 2 | $$1.93 \times 10^{1}$$ | $$2.70 \times 10^{1}$$ | $$\approx 15$$ |
| 4 | $$1.55 \times 10^{4}$$ | $$2.84 \times 10^{4}$$ | $$\approx 12$$ |
| 6 | $$1.50 \times 10^{7}$$ | $$2.91 \times 10^{7}$$ | $$\approx 9$$ |
| 8 | $$1.53 \times 10^{10}$$ | $$3.39 \times 10^{10}$$ | $$\approx 6$$ |
| 10 | $$1.60 \times 10^{13}$$ | $$3.54 \times 10^{13}$$ | $$\approx 3$$ |
| 12 | $$1.64 \times 10^{16}$$ | $$3.99 \times 10^{16}$$ | $$0$$ (total breakdown!) |

By $$n = 12$$, all 16 digits of `float64` are wiped out—even with complete pivoting! Fixing an ill-conditioned problem requires reformulating the basis (for example, switching from monomials to orthogonal Legendre or Chebyshev polynomials in Chapter 6), not merely changing the linear solver.

## 5. Applications

1. **Multicollinearity in Linear Regression.** When features in a design matrix $$X$$ are nearly collinear, forming the normal equations $$X^T X$$ **squares** the condition number: $$\kappa_2(X^T X) = \kappa_2(X)^2$$. Chapter 4 therefore solves least-squares problems via QR factorization or SVD directly on $$X$$ instead of forming $$X^T X$$.
2. **$$O(n^2)$$ Condition Estimation (Hager–Higham).** Rather than inverting $$A$$ at $$O(n^3)$$ cost, LAPACK (`dgecon`) estimates $$\lVert A^{-1} \rVert_1$$ in just a few $$O(n^2)$$ triangular solves using the existing $$PA = LU$$ factors to warn callers about near-singular matrices.
3. **Iterative Refinement.** When $$\kappa(A) \approx 10^8$$ in `float64`, computing the residual $$r = b - A\hat{x}$$ in higher precision, solving $$A \delta = r$$ with the existing LU factors, and updating $$\hat{x} \leftarrow \hat{x} + \delta$$ can recover full machine precision.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. For $$A = \begin{pmatrix} 1 & -2 & 3 \\ 0 & 4 & -1 \\ -5 & 2 & 1 \end{pmatrix}$$, compute $$\lVert A \rVert_1$$ and $$\lVert A \rVert_\infty$$.
2. Compute $$\kappa_1(D)$$ and $$\kappa_\infty(D)$$ for the diagonal matrix $$D = \operatorname{diag}(100, 0.5, 0.01)$$.
3. A system has $$\kappa_2(A) = 10^9$$ and a computed solution $$\hat{x}$$ with relative residual $$\lVert r \rVert_2 / \lVert b \rVert_2 = 10^{-14}$$. Give an upper bound on $$\lVert x - \hat{x} \rVert_2 / \lVert x \rVert_2$$.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. Column sums: $$(6, 8, 5) \implies \lVert A \rVert_1 = 8$$. Row sums: $$(6, 5, 8) \implies \lVert A \rVert_\infty = 8$$.
2. $$\lVert D \rVert_1 = \lVert D \rVert_\infty = 100$$ and $$\lVert D^{-1} \rVert_1 = \lVert D^{-1} \rVert_\infty = 100 \implies \kappa_1(D) = \kappa_\infty(D) = 10^4$$.
3. $$\lVert x - \hat{x} \rVert_2 / \lVert x \rVert_2 \le 10^9 \times 10^{-14} = 10^{-5}$$ (at least ~5 correct digits).

</details>

### Tier 2: Conceptual Understanding
4. Give an example of a matrix $$A$$ with $$\det(A) = 1$$ yet $$\kappa_\infty(A) \ge 10^8$$.
5. Show that scaling $$A$$ by any nonzero scalar $$\alpha$$ leaves its condition number unchanged: $$\kappa(\alpha A) = \kappa(A)$$.

<details markdown="1">
<summary>Answers (Tier 2)</summary>

4. $$A = \operatorname{diag}(10^4, 10^{-4})$$ has $$\det(A) = 1$$ but $$\kappa_\infty(A) = 10^8$$.
5. $$\kappa(\alpha A) = \lVert \alpha A \rVert \lVert (\alpha A)^{-1} \rVert = \lvert \alpha \rvert \lVert A \rVert \cdot \lvert \alpha \rvert^{-1} \lVert A^{-1} \rVert = \kappa(A)$$.

</details>

### Tier 3: Analysis and Proofs
6. Prove that $$\lVert A \rVert_\infty = \max_{1 \le i \le n} \sum_{j=1}^n \lvert a_{ij} \rvert$$ by showing the $$\le$$ bound and exhibiting a unit vector $$x$$ ($$\lVert x \rVert_\infty = 1$$) that attains equality.
7. Suppose $$A$$ is perturbed to $$A + \Delta A$$ while $$b$$ is fixed. Prove that
   $$\frac{\lVert \Delta x \rVert}{\lVert x + \Delta x \rVert} \le \kappa(A) \frac{\lVert \Delta A \rVert}{\lVert A \rVert}.$$

<details markdown="1">
<summary>Answers (Tier 3)</summary>

6. For any $$\lVert x \rVert_\infty = 1$$, $$\lvert (Ax)_i \rvert \le \sum_j \lvert a_{ij} \rvert$$ gives $$\le$$. Choosing the maximizing row $$i^*$$ and setting $$x_j = \operatorname{sign}(a_{i^* j})$$ (or $$1$$ if $$0$$) achieves equality.
7. From $$(A + \Delta A)(x + \Delta x) = Ax$$ we get $$\Delta x = -A^{-1} \Delta A (x + \Delta x)$$. Taking norms yields $$\lVert \Delta x \rVert \le \lVert A^{-1} \rVert \lVert \Delta A \rVert \lVert x + \Delta x \rVert = \kappa(A) \frac{\lVert \Delta A \rVert}{\lVert A \rVert} \lVert x + \Delta x \rVert$$.

</details>

### Tier 4: Comparison and Critical Thinking
8. An engineer solves $$Ax = b$$ with `numpy.linalg.solve` and reports: *"The residual is $$\lVert b - A\hat{x} \rVert_\infty = 2 \times 10^{-15}$$, so $$\hat{x}$$ is accurate to 14 digits."* Refute this claim precisely and state what else must be checked.

<details markdown="1">
<summary>Answers (Tier 4)</summary>

8. A tiny residual only certifies **backward stability** ($$\hat{x}$$ solves a nearby system), not a small **forward error**. If $$\kappa_\infty(A) = 10^{12}$$ and $$\lVert b \rVert_\infty = 1$$, the relative error in $$\hat{x}$$ can still be as large as $$2 \times 10^{-3}$$ (only 2–3 correct digits). One must also check $$\kappa(A)$$ (`np.linalg.cond(A)`).

</details>

### Tier 5: Open Exploration
9. In Python, solve $$H_n x = b$$ where $$b = H_n \mathbf{1}$$ (so exact $$x = \mathbf{1}$$) for $$n = 2, 4, \dots, 14$$ using `np.linalg.solve`. Print a table of $$n$$, $$\kappa_2(H_n)$$, relative residual $$\lVert b - H_n \hat{x} \rVert_2 / \lVert b \rVert_2$$, and true relative error $$\lVert \hat{x} - \mathbf{1} \rVert_2 / \lVert \mathbf{1} \rVert_2$$.

## Summary
- Induced matrix norms measure worst-case stretching: $$\lVert A \rVert_1$$ is the max column sum, $$\lVert A \rVert_\infty$$ is the max row sum, and $$\lVert A \rVert_2 = \sigma_{\max}(A)$$.
- The condition number $$\kappa(A) = \lVert A \rVert \lVert A^{-1} \rVert \ge 1$$ bounds how much input perturbations or residuals amplify into solution errors; $$\kappa(A) \approx 10^k$$ implies up to $$k$$ lost decimal digits.
- A tiny residual does not guarantee an accurate solution, and $$\det(A)$$ is never a valid indicator of conditioning.
