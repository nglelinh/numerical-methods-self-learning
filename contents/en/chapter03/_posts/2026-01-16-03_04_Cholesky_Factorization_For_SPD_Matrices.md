---
layout: post
title: "Cholesky Factorization for Symmetric Positive Definite Matrices"
chapter: '03'
order: 4
lang: en
categories:
- chapter03
lesson_type: required
excerpt: "Factoring SPD matrices as A = L L^T at half the flops and half the memory of LU, with automatic numerical stability and zero pivoting."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- recognize symmetric positive definite (SPD) matrices and state their core properties (positive diagonal, positive eigenvalues, positive leading principal minors);
- derive and execute the Cholesky factorization $$A = L L^T$$ by hand on a $$3 \times 3$$ matrix;
- prove that Cholesky requires $$\frac{1}{3}n^3 + O(n^2)$$ flops (exactly half of LU) and explain why it is backward stable **without pivoting**;
- use Cholesky factorization as the fastest practical test for positive definiteness and for overflow-safe $$\log\det(A)$$.

</div>

## 1. Opening Problem

In structural mechanics, stiffness matrices $$K$$ are symmetric and strain energy $$\frac{1}{2} u^T K u > 0$$ for every nonzero displacement $$u$$. In statistics and machine learning, covariance matrices $$\Sigma$$ and Gaussian Process kernel matrices share the exact same structure: they are **symmetric positive definite (SPD)**.

Feeding a $$5000 \times 5000$$ SPD matrix into general $$PA = LU$$ throws away half your CPU time and half your RAM—because LU ignores symmetry and checks for row swaps at every column. Can we exploit SPD structure to cut the cost in half to $$\frac{1}{3}n^3$$ flops and eliminate pivoting altogether without sacrificing stability? Yes—via **Cholesky factorization** $$A = L L^T$$.

## 2. Intuition and Exploration

Every positive real number $$a > 0$$ has a unique positive square root $$l = \sqrt{a}$$ with $$a = l^2$$. Cholesky factorization is the triangular matrix analogue: finding a lower-triangular matrix $$L$$ with strictly positive diagonal entries such that

$$A = L L^T.$$

Matching the lower triangle of $$L L^T$$ entry by entry against $$A$$, column by column for $$j = 1, \dots, n$$, gives:

- Diagonal entry: $$a_{jj} = \sum_{k=1}^{j} l_{jk}^2 \implies l_{jj} = \sqrt{a_{jj} - \sum_{k=1}^{j-1} l_{jk}^2}.$$
- Subdiagonal entries ($$i > j$$): $$a_{ij} = \sum_{k=1}^{j} l_{ik} l_{jk} \implies l_{ij} = \frac{1}{l_{jj}} \left( a_{ij} - \sum_{k=1}^{j-1} l_{ik} l_{jk} \right).$$

Look at the diagonal equation: because $$\sum_{k=1}^j l_{jk}^2 = a_{jj}$$, **every entry of $$L$$ is automatically bounded**:

$$\lvert l_{jk} \rvert \le \sqrt{a_{jj}} \le \max_i \sqrt{a_{ii}}!$$

No entry of $$L$$ can ever explode as in unpivoted Gaussian elimination. That single inequality guarantees that Cholesky is **unconditionally backward stable without pivoting**!

## 3. Formal Definitions and Main Results

### Definition 3.4 (Symmetric Positive Definite Matrix)
A matrix $$A \in \mathbb{R}^{n \times n}$$ is **symmetric positive definite (SPD)** if:

1. $$A^T = A$$ (symmetric);
2. $$x^T A x > 0$$ for every nonzero vector $$x \in \mathbb{R}^n$$.

Immediate consequences for any SPD matrix:
- All eigenvalues of $$A$$ are real and strictly positive ($$\lambda_i > 0$$).
- Every diagonal entry is positive ($$a_{ii} = e_i^T A e_i > 0$$), and the largest entry in magnitude must lie on the diagonal.
- Every leading principal submatrix $$A_{1:k, 1:k}$$ is SPD (and therefore nonsingular).

### Theorem 3.5 (Cholesky Factorization Theorem)
A symmetric matrix $$A \in \mathbb{R}^{n \times n}$$ is positive definite **if and only if** there exists a unique lower-triangular matrix $$L \in \mathbb{R}^{n \times n}$$ with strictly positive diagonal entries ($$l_{ii} > 0$$) such that

$$A = L L^T.$$

**Proof (sketch by induction on $$n$$).**
- ($$\Leftarrow$$) If $$A = L L^T$$ with $$l_{ii} > 0$$, then $$L$$ is nonsingular, so $$L^T x \ne 0$$ for all $$x \ne 0$$ and $$x^T A x = \lVert L^T x \rVert_2^2 > 0$$.
- ($$\Rightarrow$$) Partition $$A = \begin{pmatrix} a_{11} & v^T \\ v & B \end{pmatrix}$$. Since $$A$$ is SPD, $$a_{11} > 0$$; set $$l_{11} = \sqrt{a_{11}}$$ and $$w = v / l_{11}$$. Then
  $$A = \begin{pmatrix} l_{11} & 0 \\ w & I \end{pmatrix} \begin{pmatrix} 1 & 0 \\ 0 & S \end{pmatrix} \begin{pmatrix} l_{11} & w^T \\ 0 & I \end{pmatrix},$$
  where $$S = B - w w^T = B - \frac{1}{a_{11}} v v^T$$ is the **Schur complement**. For any $$y \ne 0$$, choosing $$x = (-v^T y / a_{11}, y^T)^T \ne 0$$ yields $$y^T S y = x^T A x > 0$$, so $$S$$ is $$(n - 1) \times (n - 1)$$ SPD. Applying the induction hypothesis $$S = L_2 L_2^T$$ finishes the proof. $$\square$$

### Complexity and Positive-Definiteness Test
- **Flop count:** $$\frac{1}{3} n^3 + O(n^2)$$ flops (plus $$n$$ square roots)—**twice as fast** as $$PA = LU$$.
- **Memory:** Only the lower triangle of $$A$$ needs to be stored (50% RAM savings).
- **Fastest SPD test:** Never compute all eigenvalues just to check if a symmetric matrix is positive definite (that is ~10× slower). Run Cholesky: if every radicand stays positive, $$A$$ is SPD; if a radicand hits $$\le 0$$, $$A$$ is not SPD!

## 4. Worked Examples and Computation

### Example 3.7: Hand Cholesky Factorization of a $$3 \times 3$$ Matrix
Let

$$A = \begin{pmatrix} 4 & 2 & -2 \\ 2 & 10 & 2 \\ -2 & 2 & 6 \end{pmatrix}, \qquad b = \begin{pmatrix} 4 \\ 14 \\ 6 \end{pmatrix}.$$

Compute $$L$$ column by column:
- **Column 1:**
  $$l_{11} = \sqrt{4} = 2, \qquad l_{21} = \frac{2}{2} = 1, \qquad l_{31} = \frac{-2}{2} = -1.$$
- **Column 2:**
  $$l_{22} = \sqrt{10 - 1^2} = \sqrt{9} = 3, \qquad l_{32} = \frac{2 - (-1)(1)}{3} = \frac{3}{3} = 1.$$
- **Column 3:**
  $$l_{33} = \sqrt{6 - (-1)^2 - 1^2} = \sqrt{4} = 2.$$

Hence

$$L = \begin{pmatrix} 2 & 0 & 0 \\ 1 & 3 & 0 \\ -1 & 1 & 2 \end{pmatrix}.$$

Solve $$Ax = b$$ in two triangular sweeps:
1. Forward substitution $$Ly = b$$: $$y_1 = 4/2 = 2$$; $$y_2 = (14 - 2)/3 = 4$$; $$y_3 = (6 - (-2) - 4)/2 = 2$$.
2. Back substitution $$L^T x = y$$: $$x_3 = 2/2 = 1$$; $$x_2 = (4 - 1)/3 = 1$$; $$x_1 = (2 - 1 + 1)/2 = 1$$.

So $$x = (1, 1, 1)^T$$.

### Example 3.8: Cholesky in Python (`scipy.linalg`)

```python
import numpy as np
from scipy.linalg import cho_factor, cho_solve

A = np.array([[4.0, 2.0, -2.0],
              [2.0, 10.0, 2.0],
              [-2.0, 2.0, 6.0]])
b = np.array([4.0, 14.0, 6.0])

c, lower = cho_factor(A, lower=True)
x = cho_solve((c, lower), b)
print("L =\n", np.tril(c))
print("x =", x)  # [1. 1. 1.]
```

## 5. Applications

1. **Multivariate Normal Sampling (Monte Carlo & Finance).** If $$z \sim \mathcal{N}(0, I)$$ and $$\Sigma = L L^T$$, then $$x = \mu + L z$$ has distribution $$\mathcal{N}(\mu, \Sigma)$$ because $$\operatorname{Cov}(Lz) = L I L^T = \Sigma$$. This is the core step in simulating correlated asset returns.
2. **Gaussian Processes and Kalman Filtering.** Evaluating the Gaussian Process log marginal likelihood requires both $$\Sigma^{-1} y$$ and $$\log\det(\Sigma)$$; Cholesky delivers the overflow-safe formula $$\log\det(\Sigma) = 2 \sum_{i=1}^n \log l_{ii}$$ for free.
3. **Finite Element Methods (FEM) for Elliptic PDEs.** Assembled stiffness matrices for Poisson or linear elasticity problems are sparse SPD; sparse Cholesky (combined with fill-reducing orderings) is the workhorse direct solver.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Find the Cholesky factor $$L$$ of $$A = \begin{pmatrix} 9 & 3 & -6 \\ 3 & 5 & 4 \\ -6 & 4 & 21 \end{pmatrix}$$.
2. Use Cholesky to test whether $$B = \begin{pmatrix} 4 & 6 \\ 6 & 8 \end{pmatrix}$$ is positive definite.
3. If the Cholesky factor of $$A$$ has diagonal entries $$l_{11} = 2, \; l_{22} = 3, \; l_{33} = 5$$, find $$\det(A)$$.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$L = \begin{pmatrix} 3 & 0 & 0 \\ 1 & 2 & 0 \\ -2 & 3 & 2\sqrt{2} \end{pmatrix}$$ (since $$l_{33}^2 = 21 - 4 - 9 = 8$$).
2. $$l_{11} = 2, \; l_{21} = 3 \implies l_{22}^2 = 8 - 9 = -1 < 0$$, so $$B$$ is **not** positive definite.
3. $$\det(A) = (\det L)^2 = (2 \cdot 3 \cdot 5)^2 = 900$$.

</details>

### Tier 2: Conceptual Understanding
4. Why does the $$A = L D L^T$$ factorization (with unit lower triangular $$L$$ and diagonal $$D$$) avoid square roots completely, and when is it preferred over Cholesky?
5. For an SPD matrix $$A = L L^T$$, show that $$\lVert L \rVert_2 = \sqrt{\lVert A \rVert_2}$$ and $$\kappa_2(L) = \sqrt{\kappa_2(A)}$$.

<details markdown="1">
<summary>Answers (Tier 2)</summary>

4. $$L D L^T$$ avoids $$\sqrt{\cdot}$$ and extends to symmetric **indefinite** matrices (which have negative eigenvalues, using Bunch–Kaufman block pivoting), whereas Cholesky requires positive definiteness.
5. $$\lVert L \rVert_2^2 = \lVert L L^T \rVert_2 = \lVert A \rVert_2$$ and $$\lVert L^{-1} \rVert_2^2 = \lVert A^{-1} \rVert_2$$, so $$\kappa_2(L) = \sqrt{\kappa_2(A)}$$.

</details>

### Tier 3: Analysis and Proofs
6. Prove that the entry of largest magnitude in any SPD matrix $$A$$ must lie on the main diagonal.
7. Prove that $$\lVert L \rVert_F^2 = \operatorname{tr}(A)$$, where $$\lVert L \rVert_F = (\sum_{i,j} l_{ij}^2)^{1/2}$$ is the Frobenius norm, and explain how this bounds element growth in Cholesky.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

6. For $$i \ne j$$, setting $$x = e_i \pm e_j$$ gives $$x^T A x = a_{ii} + a_{jj} \pm 2 a_{ij} > 0 \implies \lvert a_{ij} \rvert < \frac{1}{2}(a_{ii} + a_{jj}) \le \max(a_{ii}, a_{jj})$$.
7. $$\lVert L \rVert_F^2 = \operatorname{tr}(L L^T) = \operatorname{tr}(A) = \sum_{i=1}^n a_{ii}$$, bounding every entry of $$L$$ by $$\sqrt{\max_i a_{ii}}$$ with zero pivot growth.

</details>

### Tier 4: Comparison and Critical Thinking
8. An empirical $$500 \times 500$$ covariance matrix $$\hat{\Sigma}$$ is theoretically positive semidefinite, but rounding leaves a tiny eigenvalue of $$-10^{-15}$$. What happens when you call `cho_factor`, and what is the standard fix in Gaussian Process libraries?

<details markdown="1">
<summary>Answers (Tier 4)</summary>

8. `cho_factor` raises `LinAlgError` upon encountering a non-positive radicand. Standard practice adds a small diagonal **jitter / nugget** $$\hat{\Sigma} + \epsilon I$$ (e.g. $$\epsilon = 10^{-8}$$ or $$10^{-6}$$) to shift all eigenvalues strictly positive and stabilize the condition number.

</details>

### Tier 5: Open Exploration
9. Implement `cholesky(A)` from scratch in Python using the column formulas from Section 2, verify $$\lVert A - L L^T \rVert_\infty$$ on random SPD matrices $$A = B^T B + I$$ of size $$n = 200$$, and time `cho_factor` vs. `lu_factor` at $$n = 2000$$.

## Summary
- A symmetric matrix $$A$$ is SPD if and only if it has a unique Cholesky factorization $$A = L L^T$$ with positive diagonal entries.
- Cholesky costs $$\frac{1}{3}n^3$$ flops and half the memory of $$PA = LU$$, while remaining unconditionally backward stable without pivoting because $$\lvert l_{ij} \rvert \le \sqrt{a_{ii}}$$.
- In practice, Cholesky is the fastest way to solve SPD systems, compute $$\log\det(A) = 2\sum \log l_{ii}$$, and test positive definiteness.
