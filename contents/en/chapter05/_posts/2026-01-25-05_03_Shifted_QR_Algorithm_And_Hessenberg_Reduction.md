---
layout: post
title: "Shifted QR Algorithm and Hessenberg Reduction"
chapter: '05'
order: 3
lang: en
categories:
- chapter05
lesson_type: required
excerpt: "How LAPACK computes all eigenvalues: Phase 1 Hessenberg/tridiagonal reduction O(n^3), Phase 2 Wilkinson-shifted QR iteration O(n^2) or O(n) per step."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- state the **unshifted QR algorithm** ($$A_k = Q_k R_k, \; A_{k+1} = R_k Q_k$$) and prove it preserves all eigenvalues via orthogonal similarity;
- explain the two breakthroughs that make QR the gold-standard dense eigensolver: **Hessenberg / symmetric tridiagonal reduction** before iterating, and **spectral shifts (Rayleigh / Wilkinson)**;
- analyze why each QR step drops from $$O(n^3)$$ to $$O(n^2)$$ (Hessenberg) or $$O(n)$$ (symmetric tridiagonal);
- explain deflation and Francis's implicit double shift for finding complex conjugate eigenvalue pairs in purely real arithmetic.

</div>

## 1. Opening Problem

Power iteration finds only one eigenvalue at a time. When you call `np.linalg.eig(A)` or `np.linalg.eigvalsh(A)` to compute **all $$n$$ eigenvalues** of a dense matrix, what runs inside LAPACK?

The **QR algorithm** of Francis and Kublanovskaya (1961)—named one of the **top 10 algorithms of the 20th century**. Its core loop is astonishingly short:

$$A_k = Q_k R_k \qquad \longrightarrow \qquad A_{k+1} = R_k Q_k.$$

Factor into $$QR$$, multiply back in reverse order $$RQ$$, and repeat—and $$A_k$$ converges to upper-triangular Schur form revealing every eigenvalue on its diagonal! Yet running raw QR on a dense matrix costs $$O(n^3)$$ *per step*, totaling $$O(n^4)$$. What two structural ideas brought the total cost down to $$O(n^3)$$?

## 2. Intuition and Exploration

Because $$Q_k$$ is orthogonal,

$$A_{k+1} = R_k Q_k = Q_k^T (Q_k R_k) Q_k = Q_k^T A_k Q_k.$$

Every step is an **orthogonal similarity transform**: it preserves all eigenvalues, preserves symmetry, and never amplifies rounding error ($$\kappa_2(Q_k) = 1$$)!

To reach $$O(n^3)$$ total cost, LAPACK splits the work into **two phases**:

1. **Phase 1 (Finite, $$O(n^3)$$, done once):** Apply $$n - 2$$ Householder similarity transforms $$Q^T A Q = H$$ to reduce $$A$$ to **upper Hessenberg form** (zeros strictly below the first subdiagonal; if $$A$$ is symmetric, $$H$$ automatically becomes **symmetric tridiagonal**!).
2. **Phase 2 (Shifted QR Iteration):**
   - Hessenberg (and symmetric tridiagonal) structure is **preserved** by every QR step!
   - QR of a Hessenberg matrix needs only $$n - 1$$ Givens rotations, cutting each step from $$O(n^3)$$ to **$$O(n^2)$$** (and just **$$O(n)$$** for symmetric tridiagonal!).
   - Subtracting a shift $$\mu_k$$ near the bottom-right entry ($$H_k - \mu_k I = Q_k R_k, \; H_{k+1} = R_k Q_k + \mu_k I$$) drives the last subdiagonal entry $$h_{n, n-1}$$ to zero **quadratically** (or **cubically** when symmetric!). Averaging just **1.5–2 QR steps per eigenvalue**, we deflate the last row/column and continue on the $$(n - 1) \times (n - 1)$$ block.

## 3. Formal Definitions and Main Results

### Definition 5.1 (Upper Hessenberg Matrix and Real Schur Form)
- $$H \in \mathbb{R}^{n \times n}$$ is **upper Hessenberg** if $$h_{ij} = 0$$ for all $$i > j + 1$$. A symmetric upper Hessenberg matrix is **symmetric tridiagonal**.
- **Real Schur Decomposition:** Every real matrix $$A$$ is orthogonally similar ($$Q^T A Q = T$$) to a **quasi-upper-triangular** matrix $$T$$ with $$1 \times 1$$ blocks (real eigenvalues) and $$2 \times 2$$ blocks (complex conjugate pairs) on its diagonal.

### Algorithm 5.2 (Two-Phase Shifted QR Algorithm)
1. **Hessenberg reduction:** Compute $$H_0 = Q_0^T A Q_0$$ via $$n - 2$$ Householder reflectors ($$\frac{10}{3}n^3$$ flops general, $$\frac{4}{3}n^3$$ symmetric).
2. **Shifted QR loop:** For $$k = 0, 1, 2, \dots$$:
   - Choose shift $$\mu_k$$ (**Rayleigh shift** $$\mu_k = h_{nn}$$, or **Wilkinson shift** = eigenvalue of the trailing $$2 \times 2$$ block closest to $$h_{nn}$$).
   - Factor $$H_k - \mu_k I = Q_k R_k$$ with Givens rotations and set $$H_{k+1} = R_k Q_k + \mu_k I$$.
   - When $$\lvert h_{n, n-1} \rvert \le u (\lvert h_{n-1,n-1} \rvert + \lvert h_{nn} \rvert)$$, deflate $$h_{nn}$$ and decrement $$n \leftarrow n - 1$$.

### Theorem 5.5 (Hessenberg Preservation and Global Convergence)
1. If $$H$$ is upper Hessenberg (or symmetric tridiagonal) and $$H - \mu I = Q R$$, then $$H_+ = R Q + \mu I$$ retains the exact same structure.
2. On every unreduced symmetric tridiagonal matrix, QR with the **Wilkinson shift** is **globally convergent** with asymptotic **cubic** convergence!

## 4. Worked Examples and Computation

### Example 5.3: Plain QR vs. Shifted QR in Python

```python
import numpy as np

T = np.diag([4.0, 3.0, 2.0, 1.0]) + np.diag([1.0, 1.0, 1.0], 1) + np.diag([1.0, 1.0, 1.0], -1)

A_plain = T.copy()
for _ in range(15):
    Q, R = np.linalg.qr(A_plain)
    A_plain = R @ Q

A_shift = T.copy()
for _ in range(4):
    mu = A_shift[-1, -1]
    Q, R = np.linalg.qr(A_shift - mu * np.eye(4))
    A_shift = R @ Q + mu * np.eye(4)

print("Exact eigvals:", np.sort(np.linalg.eigvalsh(T)))
print("15 plain QR:  ", np.round(np.abs(A_plain[-1, -2]), 6))
print("4 shifted QR: ", f"{abs(A_shift[-1, -2]):.2e}")
```

Four shifted steps drive the subdiagonal entry to machine zero, whereas 15 unshifted steps barely creep along!

## 5. Applications

1. **Dense `eig`, `eigvalsh`, and `svd` in NumPy, SciPy, MATLAB, and Julia.** All use Phase 1 Householder reduction (to Hessenberg, tridiagonal, or bidiagonal for SVD) followed by Phase 2 implicit shifted QR.
2. **Polynomial Roots (`numpy.roots`, Lesson 2.5).** A Frobenius companion matrix is **already upper Hessenberg**, letting LAPACK skip Phase 1 and jump directly into shifted QR!

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. In Hessenberg reduction of a $$4 \times 4$$ matrix, why must the first Householder reflector $$H_1$$ leave row 1 untouched and only zero out entries in rows 3 and 4 of column 1?
2. On $$A = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$$, what happens under the Rayleigh shift $$\mu = a_{22} = 0$$, and how does the Wilkinson shift fix it?

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. Because we apply a **two-sided similarity** $$H_1 A H_1$$: if $$H_1$$ touched row 1, right-multiplication by $$H_1$$ would immediately fill column 1 back in! Keeping row 1 fixed leaves column 1 intact under right-multiplication.
2. With $$\mu = 0$$, $$A = Q R$$ with $$Q = A, R = I$$ gives $$R Q = A$$ (infinite cycle!). Wilkinson shift picks an eigenvalue $$\mu = \pm 1$$ of the $$2 \times 2$$ block and converges in **1 step**.

</details>

### Tier 2: Conceptual Understanding
3. How does the QR algorithm find complex conjugate eigenvalue pairs $$\alpha \pm i \beta$$ of a real matrix $$A$$ without switching to complex arithmetic?
4. Compare the total cost of Phase 2 on a symmetric tridiagonal matrix ($$O(n)$$ per step, ~2 steps per eigenvalue) with Phase 1 tridiagonal reduction ($$\frac{4}{3}n^3$$).

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. **Francis's Implicit Double Shift:** Combines two conjugate shifts into the real quadratic $$(H - \mu_1 I)(H - \mu_2 I) = H^2 - (\mu_1 + \mu_2)H + \mu_1 \mu_2 I$$, staying purely in real arithmetic and isolating $$2 \times 2$$ real Schur blocks.
4. Phase 2 totals only $$O(n^2)$$ flops—negligible compared to Phase 1's $$\frac{4}{3}n^3$$! Most of `eigvalsh`'s runtime is spent in Phase 1!

</details>

### Tier 3: Analysis and Proofs
5. Prove Theorem 5.5 part 1: if $$H$$ is upper Hessenberg and $$H = Q R$$, then $$Q$$ and $$R Q$$ are both upper Hessenberg.
6. Prove that Hessenberg reduction $$H = Q^T A Q$$ of a real symmetric matrix automatically yields a **symmetric tridiagonal** matrix.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. $$Q = H R^{-1}$$ multiplies an upper Hessenberg matrix on the right by upper triangular $$R^{-1}$$, preserving zeros below the first subdiagonal; multiplying on the left by upper triangular $$R$$ preserves the same zero pattern in $$R Q$$.
6. $$H^T = (Q^T A Q)^T = Q^T A^T Q = H$$. Being both upper Hessenberg ($$h_{ij} = 0$$ for $$i > j + 1$$) and symmetric forces $$h_{ij} = 0$$ whenever $$\lvert i - j \rvert > 1$$.

</details>

### Tier 4: Comparison and Critical Thinking
7. Why is computing all eigenvalues of a symmetric matrix 3–5× faster than for a nonsymmetric matrix of the same size?

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. Symmetric tridiagonal reduction costs $$\frac{4}{3}n^3$$ (vs. $$\frac{10}{3}n^3$$ for general Hessenberg), and Phase 2 costs $$O(n)$$ per step with cubic convergence (vs. $$O(n^2)$$ per step with quadratic convergence).

</details>

### Tier 5: Open Exploration
8. Implement Wilkinson-shifted QR with deflation for symmetric tridiagonal matrices in Python, run it on the $$20 \times 20$$ 1D Poisson matrix, and count total QR steps (verify it takes $$\approx 1.5n \approx 30$$ steps).

## Summary
- The QR algorithm $$A_k = Q_k R_k \to A_{k+1} = R_k Q_k$$ uses orthogonal similarity transforms and is unconditionally backward stable.
- One-time Householder reduction to upper Hessenberg (or symmetric tridiagonal) form cuts each QR step from $$O(n^3)$$ to $$O(n^2)$$ (or $$O(n)$$).
- Wilkinson shifts guarantee global cubic convergence on symmetric tridiagonal matrices, averaging ~1.5–2 steps per eigenvalue.
