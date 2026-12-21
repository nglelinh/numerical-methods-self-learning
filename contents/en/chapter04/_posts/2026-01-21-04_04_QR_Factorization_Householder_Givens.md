---
layout: post
title: "QR Factorization: Modified Gram–Schmidt, Householder, and Givens"
chapter: '04'
order: 4
lang: en
categories:
- chapter04
lesson_type: required
excerpt: "Solving least squares without squaring kappa(A) via orthogonal transforms: CGS orthogonality loss, MGS, Householder reflectors, and Givens rotations."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- explain how $$A = Q R$$ (with $$Q^T Q = I$$) reduces least squares to the triangular system $$R x = Q^T b$$ without forming $$A^T A$$;
- contrast **Classical Gram–Schmidt (CGS)** with **Modified Gram–Schmidt (MGS)** and explain why CGS suffers catastrophic loss of orthogonality in `float64`;
- construct **Householder reflectors** $$H = I - 2 v v^T / (v^T v)$$ with the cancellation-avoiding sign choice for unconditionally backward-stable QR;
- apply **Givens rotations** to zero out individual entries in banded or sparse matrices.

</div>

## 1. Opening Problem

In Lesson 4.3, forming $$A^T A$$ on the Läuchli matrix ($$\varepsilon = 10^{-8}$$) collapsed the system in `float64`. If instead we factor $$A = Q R$$ with orthonormal columns in $$Q$$, orthogonal invariance of the 2-norm gives

$$\lVert Ax - b \rVert_2 = \lVert Q^T (Q R x - b) \rVert_2 = \lVert R x - Q^T b \rVert_2,$$

keeping $$\kappa_2(R) = \kappa_2(A)$$ unsquared! Yet if you compute $$Q$$ using textbook **Classical Gram–Schmidt (CGS)** on a matrix with $$\kappa_2(A) = 10^8$$, the orthogonality error $$\lVert Q^T Q - I \rVert_2$$ explodes to **1.0**! How do we compute $$Q R$$ so that $$\lVert Q^T Q - I \rVert_2 \approx 10^{-16}$$ regardless of $$\kappa_2(A)$$?

## 2. Intuition and Exploration

Two distinct philosophies produce $$A = Q R$$:

1. **Column orthogonalization (Gram–Schmidt):** Subtract projections of column $$a_j$$ onto prior orthonormal vectors $$q_1, \dots, q_{j-1}$$.
   - **CGS:** Computes all inner products $$r_{ij} = q_i^T a_j$$ at once against the original $$a_j$$; rounding errors leave large non-orthogonal components ($$O(\kappa^2 u)$$).
   - **MGS:** Updates $$v \leftarrow v - (q_i^T v) q_i$$ immediately after each projection, cutting orthogonality loss down to $$O(\kappa u)$$.
2. **Orthogonal triangularization (Householder & Givens):** Multiply $$A$$ on the left by a sequence of orthogonal matrices $$Q_k$$ (each having $$\kappa_2(Q_k) = 1$$) to zero out subdiagonal entries—just like Gaussian elimination, but using **mirror reflections** instead of row subtractions! Orthogonality holds to machine precision $$\lVert Q^T Q - I \rVert_2 = O(u)$$ independent of $$\kappa_2(A)$$!

## 3. Formal Definitions and Main Results

### Definition 4.2 (Full and Reduced QR Factorizations)
For $$A \in \mathbb{R}^{m \times n}$$ ($$m \ge n$$):
- **Full QR:** $$A = Q R$$ with $$Q \in \mathbb{R}^{m \times m}$$ orthogonal and $$R = \begin{pmatrix} \hat{R} \\ 0 \end{pmatrix}$$.
- **Reduced (thin) QR:** $$A = \hat{Q} \hat{R}$$ with $$\hat{Q} \in \mathbb{R}^{m \times n}$$ ($$\hat{Q}^T \hat{Q} = I_n$$) and $$\hat{R} \in \mathbb{R}^{n \times n}$$ upper triangular.

The least-squares solution satisfies the $$n \times n$$ triangular system $$\hat{R} x = \hat{Q}^T b$$.

### Theorem 4.6 (Householder Reflector)
For any nonzero $$x \in \mathbb{R}^k$$, define

$$v = x + \operatorname{sign}(x_1) \lVert x \rVert_2 \, e_1, \qquad H = I - 2 \frac{v v^T}{v^T v}$$

(with $$\operatorname{sign}(0) = 1$$). Then:
1. $$H$$ is symmetric and orthogonal ($$H^T = H, \; H^2 = I$$);
2. $$H x = -\operatorname{sign}(x_1) \lVert x \rVert_2 \, e_1$$ (zeroing all $$k - 1$$ entries below the first);
3. Matching the sign of $$x_1$$ avoids catastrophic cancellation when $$x$$ is nearly aligned with $$e_1$$.

**Cost of Householder QR:** $$2 m n^2 - \frac{2}{3} n^3$$ flops ($$\frac{4}{3}n^3$$ when $$m = n$$, twice LU, with zero pivoting needed and $$\lVert Q^T Q - I \rVert_2 = O(u)$$).

### Givens Rotations
A plane rotation $$G(i, j, \theta)$$ differs from $$I$$ only in the $$2 \times 2$$ block $$\begin{pmatrix} c & s \\ -s & c \end{pmatrix}$$ ($$c^2 + s^2 = 1$$) at indices $$(i, j)$$. Setting $$c = a/\sqrt{a^2 + b^2}, \; s = b/\sqrt{a^2 + b^2}$$ maps $$\begin{pmatrix} a \\ b \end{pmatrix} \mapsto \begin{pmatrix} r \\ 0 \end{pmatrix}$$, zeroing **one single entry** without disturbing existing zeros—ideal for banded and Hessenberg matrices (Chapter 5).

## 4. Worked Examples and Computation

### Example 4.6: Householder Reflector for $$x = (3, 4)^T$$
With $$\lVert x \rVert_2 = 5$$ and $$\operatorname{sign}(x_1) = +1$$:

$$v = \begin{pmatrix} 3 \\ 4 \end{pmatrix} + 5 \begin{pmatrix} 1 \\ 0 \end{pmatrix} = \begin{pmatrix} 8 \\ 4 \end{pmatrix}, \qquad v^T v = 80.$$

Apply $$H$$ implicitly without forming the matrix: $$H y = y - \frac{2(v^T y)}{v^T v} v$$. For $$y = x$$, $$v^T x = 40$$, giving

$$H x = \begin{pmatrix} 3 \\ 4 \end{pmatrix} - \frac{80}{80} \begin{pmatrix} 8 \\ 4 \end{pmatrix} = \begin{pmatrix} -5 \\ 0 \end{pmatrix}!$$

### Example 4.7: Least Squares via Householder QR in Python

```python
import numpy as np

eps = 1e-8
A = np.array([[1.0, 1.0], [eps, 0.0], [0.0, eps]])
b = np.array([2.0, eps, eps])  # exact x = [1, 1]

Q, R = np.linalg.qr(A, mode="reduced")
x_qr = np.linalg.solve(R, Q.T @ b)
print("Q^T Q - I norm:", np.linalg.norm(Q.T @ Q - np.eye(2)))  # ~1e-16
print("x_qr =", x_qr)                                           # [1. 1.]
```

## 5. Applications

1. **Production Regression Solvers (R `lm()`, MATLAB `\`).** Both MATLAB and R use column-pivoted Householder QR as their default linear least-squares engine.
2. **Online QR Updating (Streaming & Square-Root Kalman Filters).** Appending a new data row to $$A$$ requires only $$n$$ Givens rotations ($$O(n^2)$$) to update $$R$$ without refactoring from scratch.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Find the Householder vector $$v$$ that maps $$x = (1, 2, 2)^T$$ to $$\pm 3 e_1$$.
2. Find the Givens rotation $$(c, s)$$ that zeros out the second entry of $$(3, -4)^T$$.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$\lVert x \rVert_2 = 3$$, $$v = (4, 2, 2)^T$$ (or $$(2, 1, 1)^T$$), giving $$H x = (-3, 0, 0)^T$$.
2. $$r = 5, \; c = 0.6, \; s = -0.8$$; check $$c(3) + s(-4) = 5$$ and $$-s(3) + c(-4) = 0$$.

</details>

### Tier 2: Conceptual Understanding
3. Why do practical Householder QR implementations **never** form the explicit $$m \times m$$ matrix $$H_k = I - \beta v v^T$$ before multiplying $$H_k A$$?
4. Compare the orthogonality loss $$\lVert Q^T Q - I \rVert_2$$ of CGS, MGS, and Householder QR as a function of $$\kappa_2(A)$$ and $$u$$.

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. Explicit matrix–matrix multiplication costs $$O(m^2 n)$$ per step ($$O(m^2 n^2)$$ total), whereas applying $$A - \beta v (v^T A)$$ as a rank-1 update costs only $$O(mn)$$ per step!
4. CGS: $$O(\kappa^2 u)$$; MGS: $$O(\kappa u)$$; Householder QR: $$O(u)$$ (independent of $$\kappa$$).

</details>

### Tier 3: Analysis and Proofs
5. Prove that $$\det(H) = -1$$ for every Householder reflector $$H = I - 2 \frac{v v^T}{v^T v}$$ ($$v \ne 0$$).
6. Show that if $$A = \hat{Q} \hat{R}$$ is the reduced QR factorization of full-rank $$A$$, then $$\hat{R}^T$$ (up to row signs) is the Cholesky factor of $$A^T A$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. $$H v = -v$$ (eigenvalue $$-1$$, multiplicity 1) and $$H w = w$$ for all $$w \perp v$$ (eigenvalue $$+1$$, multiplicity $$n - 1$$), so $$\det(H) = -1$$.
6. $$A^T A = \hat{R}^T \hat{Q}^T \hat{Q} \hat{R} = \hat{R}^T \hat{R}$$; uniqueness of Cholesky (Theorem 3.5) gives $$L = \hat{R}^T$$ after forcing positive diagonal entries.

</details>

### Tier 4: Comparison and Critical Thinking
7. When should you choose Givens rotations over Householder reflectors for computing QR?

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. Householder is 1.5× faster on dense matrices ($$2mn^2 - \frac{2}{3}n^3$$ vs. $$3mn^2 - n^3$$). Givens wins on nearly triangular matrices (upper Hessenberg, tridiagonal, or streaming row updates) where only $$O(n)$$ entries need to be zeroed.

</details>

### Tier 5: Open Exploration
8. Implement CGS, MGS, and Householder QR in Python and run all three on the Hilbert matrix $$H_{10}$$, printing $$\lVert Q^T Q - I \rVert_2$$ for each.

## Summary
- Reduced QR ($$A = \hat{Q}\hat{R}$$) solves linear least squares via $$\hat{R} x = \hat{Q}^T b$$ while preserving $$\kappa_2(A)$$.
- Modified Gram–Schmidt improves sharply on CGS, but **Householder QR** guarantees machine-precision orthogonality $$O(u)$$ regardless of $$\kappa_2(A)$$.
- Givens rotations selectively zero individual entries in banded, Hessenberg, and streaming problems.
