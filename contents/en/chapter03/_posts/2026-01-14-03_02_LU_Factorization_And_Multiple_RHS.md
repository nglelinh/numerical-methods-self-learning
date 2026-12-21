---
layout: post
title: "LU Factorization, PA = LU, and Solving Multiple Right-Hand Sides"
chapter: '03'
order: 2
lang: en
categories:
- chapter03
lesson_type: required
excerpt: "Recording Gaussian elimination into triangular factors L and U to cut the cost of solving k linear systems from O(kn^3) down to O(n^3 + kn^2)."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- interpret Gaussian elimination as the matrix factorization $$A = LU$$ (no swaps) or $$PA = LU$$ (with partial pivoting);
- store both $$L$$ and $$U$$ in place inside $$A$$ and solve $$Ax = b$$ via forward/back substitution $$Ly = Pb$$ and $$Ux = y$$ in $$O(n^2)$$ flops;
- quantify the speedup gained when solving $$k$$ linear systems sharing the same matrix $$A$$ with different right-hand sides $$b^{(1)}, \dots, b^{(k)}$$;
- use `scipy.linalg.lu_factor` and `scipy.linalg.lu_solve` effectively in Python.

</div>

## 1. Opening Problem

In structural dynamics or implicit time-stepping for heat conduction, you often need to solve a thousand linear systems sharing the **exact same matrix** $$A$$ (size $$n = 2000$$) while the right-hand side $$b^{(1)}, b^{(2)}, \dots, b^{(1000)}$$ changes at every time step.

Running fresh Gaussian elimination on $$[A, b^{(t)}]$$ every step costs $$1000 \times \frac{2}{3}(2000)^3 \approx 5.3 \times 10^{12}$$ flops. Yet the entire $$\frac{2}{3}n^3$$ elimination work **depends only on $$A$$**, never on $$b$$! How do we package the elimination of $$A$$ once and for all so that each new right-hand side $$b^{(t)}$$ costs only $$2n^2$$ flops—a speedup of more than $$300\times$$?

## 2. Intuition and Exploration

Each column-$$k$$ elimination step in Gaussian elimination multiplies $$A$$ on the left by an **elementary Gauss transform** $$M_k = I - m_k e_k^T$$, where $$m_k = (0, \dots, 0, m_{k+1,k}, \dots, m_{n,k})^T$$ holds the column-$$k$$ multipliers. After $$n - 1$$ steps (without row swaps):

$$M_{n-1} \cdots M_2 M_1 A = U.$$

Two algebraic miracles make $$L = M_1^{-1} M_2^{-1} \cdots M_{n-1}^{-1}$$ effortless to form:

1. Inverting each $$M_k$$ simply flips the signs of its multipliers: $$M_k^{-1} = I + m_k e_k^T$$.
2. Multiplying $$M_1^{-1} M_2^{-1} \cdots M_{n-1}^{-1}$$ in increasing order causes **zero cross-terms**—each multiplier vector $$m_k$$ drops straight into column $$k$$ below the unit diagonal of $$L$$!

Thus $$A = LU$$ is not a new algorithm: it is literally Gaussian elimination where we **keep** the multipliers $$m_{ik}$$ inside $$L$$ instead of throwing them away.

## 3. Formal Definitions and Main Results

### Definition 3.1 ($$LU$$ and $$PA = LU$$ Factorizations)
- An **$$LU$$ factorization** writes $$A = LU$$ where $$L$$ is unit lower triangular ($$l_{ii} = 1$$) and $$U$$ is upper triangular.
- A **$$PA = LU$$ factorization** includes a permutation matrix $$P$$ recording the partial-pivoting row swaps, such that $$PA = LU$$ and $$\lvert l_{ij} \rvert \le 1$$ for all $$i > j$$.

### Theorem 3.3 (Uniqueness of $$A = LU$$ and Universal Existence of $$PA = LU$$)
1. If all leading principal submatrices $$A_{1:k, 1:k}$$ ($$k = 1, \dots, n - 1$$) are nonsingular, then $$A$$ admits a unique unit-lower $$A = LU$$ factorization.
2. **Every** square matrix $$A \in \mathbb{R}^{n \times n}$$ (even one with zero leading pivots such as $$\begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$$) admits a factorization $$PA = LU$$ with a permutation matrix $$P$$, unit lower triangular $$L$$ satisfying $$\lvert l_{ij} \rvert \le 1$$, and upper triangular $$U$$.

### Algorithm 3.2 (Solving $$Ax = b$$ Given $$PA = LU$$)
Since $$PA = LU$$, $$Ax = b \iff PAx = Pb \iff LUx = Pb$$, solved in two triangular passes:

1. **Forward substitution** ($$n^2 - n$$ flops): solve $$Ly = Pb$$ from $$y_1$$ to $$y_n$:
   $$y_i = (Pb)_i - \sum_{j=1}^{i-1} l_{ij} y_j.$$
2. **Back substitution** ($$n^2$$ flops): solve $$Ux = y$$ from $$x_n$$ to $$x_1$:
   $$x_i = \frac{1}{u_{ii}} \left( y_i - \sum_{j=i+1}^{n} u_{ij} x_j \right).$$

**Cost for $$k$$ right-hand sides:** One $$\frac{2}{3}n^3$$ factorization plus $$k$$ triangular solves ($$2kn^2$$), totaling $$\frac{2}{3}n^3 + 2kn^2$$ instead of $$\frac{2}{3}kn^3$$.

**In-place storage:** Because $$L$$ has an implicit unit diagonal, LAPACK overwrites the upper triangle (including diagonal) of $$A$$ with $$U$$, overwrites the strict lower triangle of $$A$$ with the multipliers of $$L$$, and stores $$P$$ compactly as an $$O(n)$$ integer pivot array rather than an $$n \times n$$ matrix.

## 4. Worked Examples and Computation

### Example 3.3: $$PA = LU$$ for the $$3 \times 3$$ Matrix from Example 3.1
Take $$A = \begin{pmatrix} 2 & 1 & 1 \\ 4 & -6 & 0 \\ -2 & 7 & 2 \end{pmatrix}$$ and $$b = (5, -2, 9)^T$$.

- **Without pivoting ($$A = LU$$):**
  - Step 1: $$m_{21} = 2, \; m_{31} = -1 \implies R_2 = (0, -8, -2), \; R_3 = (0, 8, 3)$.
  - Step 2: $$m_{32} = -1 \implies R_3 = (0, 0, 1)$.
  $$L_0 = \begin{pmatrix} 1 & 0 & 0 \\ 2 & 1 & 0 \\ -1 & -1 & 1 \end{pmatrix}, \qquad U_0 = \begin{pmatrix} 2 & 1 & 1 \\ 0 & -8 & -2 \\ 0 & 0 & 1 \end{pmatrix}.$$
  Notice $$l_{21} = 2 > 1$$ because no pivoting occurred.

- **With partial pivoting ($$PA = LU$$):** From Example 3.1, swapping rows 1 and 2 at step 1 gives $$m_{21} = 0.5, \; m_{31} = -0.5$$, and step 2 needs no swap ($$m_{32} = 1$$):
  $$P = \begin{pmatrix} 0 & 1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & 1 \end{pmatrix}, \qquad L = \begin{pmatrix} 1 & 0 & 0 \\ 0.5 & 1 & 0 \\ -0.5 & 1 & 1 \end{pmatrix}, \qquad U = \begin{pmatrix} 4 & -6 & 0 \\ 0 & 4 & 1 \\ 0 & 0 & 1 \end{pmatrix}.$$
  Solving with $$Pb = (-2, 5, 9)^T$$:
  - Forward substitution $$Ly = Pb$$: $$y_1 = -2$$, $$y_2 = 5 - 0.5(-2) = 6$$, $$y_3 = 9 - (-0.5)(-2) - 1(6) = 2$$.
  - Back substitution $$Ux = y$$: $$x_3 = 2$$, $$x_2 = (6 - 2)/4 = 1$$, $$x_1 = (-2 + 6)/4 = 1$$.

### Example 3.4: Reusing an LU Factorization in Python (`scipy.linalg`)

```python
import numpy as np
from scipy.linalg import lu_factor, lu_solve

A = np.array([[2.0, 1.0, 1.0],
              [4.0, -6.0, 0.0],
              [-2.0, 7.0, 2.0]])

# Factor once: O(2n^3/3)
lu_piv = lu_factor(A)

# Solve multiple right-hand sides: O(2n^2) each
for b in ([5.0, -2.0, 9.0], [1.0, 0.0, 1.0]):
    x = lu_solve(lu_piv, b)
    print(f"b={b} -> x={x}")
```

## 5. Applications

1. **Implicit Time-Stepping in PDEs and Stiff ODEs.** For the backward-Euler heat equation $$(I - \Delta t \, D) u^{m+1} = u^m$$, the system matrix stays constant across thousands of time steps. One upfront $$PA = LU$$ factorization reduces every time step to two cheap triangular sweeps.
2. **Controlled Matrix Inversion.** When explicit columns of $$A^{-1}$$ are genuinely needed (for example, covariance matrices in statistics), factor $$PA = LU$$ once and solve $$Ax^{(j)} = e_j$$ for $$j = 1, \dots, n$$ (costing $$2n^3$$ flops when exploiting leading zeros in $$e_j$$).
3. **Shift-and-Invert Eigenvalue Iteration.** Finding the eigenvector closest to a shift $$\mu$$ (Chapter 5) repeatedly solves $$(A - \mu I) v^{(k+1)} = v^{(k)}$$; factoring $$A - \mu I$$ once outside the loop makes every iteration $$O(n^2)$$.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Compute the unpivoted $$A = LU$$ factorization of $$A = \begin{pmatrix} 3 & 1 & 2 \\ 6 & 3 & 4 \\ 3 & 1 & 5 \end{pmatrix}$$.
2. Given $$L = \begin{pmatrix} 1 & 0 & 0 \\ 2 & 1 & 0 \\ -1 & 3 & 1 \end{pmatrix}$$, $$U = \begin{pmatrix} 2 & -1 & 1 \\ 0 & 3 & 2 \\ 0 & 0 & 4 \end{pmatrix}$$, and $$b = (4, 11, 13)^T$$, solve $$LUx = b$$ via forward and back substitution.
3. Compute $$\det(A)$$ directly from the $$PA = LU$$ factorization in Example 3.3.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$L = \begin{pmatrix} 1 & 0 & 0 \\ 2 & 1 & 0 \\ 1 & 0 & 1 \end{pmatrix}$$, $$U = \begin{pmatrix} 3 & 1 & 2 \\ 0 & 1 & 0 \\ 0 & 0 & 3 \end{pmatrix}$$.
2. $$y = (4, 3, 8)^T \implies x_3 = 2, \; x_2 = -1/3, \; x_1 = 5/6$$.
3. One row swap gives $$\det(P) = -1$$, so $$\det(A) = (-1)(4 \cdot 4 \cdot 1) = -16$$.

</details>

### Tier 2: Conceptual Understanding
4. Prove that $$A = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$$ has **no** $$A = LU$$ factorization even though $$\det(A) = -1 \ne 0$$.
5. During $$PA = LU$$, why must a row swap at step $$k$$ also swap the already-computed multipliers of $$L$$ in columns $$1, \dots, k - 1$$?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

4. Writing $$A = \begin{pmatrix} 1 & 0 \\ l & 1 \end{pmatrix} \begin{pmatrix} u_{11} & u_{12} \\ 0 & u_{22} \end{pmatrix}$$ forces $$u_{11} = a_{11} = 0$$, which forces $$a_{21} = l u_{11} = 0 \ne 1$$, a contradiction.
5. Earlier multipliers belong to the linear combinations that formed those specific rows; failing to permute them breaks the identity $$PA = LU$$.

</details>

### Tier 3: Analysis and Proofs
6. Prove that if $$A$$ is nonsingular and $$A = L_1 U_1 = L_2 U_2$$ with unit lower triangular $$L_1, L_2$$ and upper triangular $$U_1, U_2$$, then $$L_1 = L_2$$ and $$U_1 = U_2$$.
7. For $$M_k = I - m_k e_k^T$$ (where entries $$1, \dots, k$$ of $$m_k$$ are zero), prove directly that $$M_k^{-1} = I + m_k e_k^T$$ and $$M_1^{-1} M_2^{-1} = I + m_1 e_1^T + m_2 e_2^T$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

6. $$L_2^{-1} L_1 = U_2 U_1^{-1}$$. The left-hand side is unit lower triangular while the right-hand side is upper triangular; hence both equal $$I$$, giving $$L_1 = L_2$$ and $$U_1 = U_2$$.
7. Since $$e_k^T m_k = 0$$, $$(I - m_k e_k^T)(I + m_k e_k^T) = I - m_k(e_k^T m_k) e_k^T = I$$. Similarly $$e_1^T m_2 = 0$$ implies $$(I + m_1 e_1^T)(I + m_2 e_2^T) = I + m_1 e_1^T + m_2 e_2^T$$.

</details>

### Tier 4: Comparison and Critical Thinking
8. You must solve $$k = 500$$ linear systems of size $$n = 1000$$ sharing the same matrix $$A$$. Compute the flop ratio between calling Gaussian elimination 500 times vs. factoring $$PA = LU$$ once and running 500 triangular solves.

<details markdown="1">
<summary>Answers (Tier 4)</summary>

8. 500 full solves: $$500 \times \frac{2}{3} \cdot 10^9 \approx 3.33 \times 10^{11}$$ flops. One LU + 500 triangular solves: $$\frac{2}{3} \cdot 10^9 + 500 \times 2 \cdot 10^6 \approx 1.67 \times 10^9$$ flops—a **200× speedup**.

</details>

### Tier 5: Open Exploration
9. Benchmark `np.linalg.solve(A, b)` repeated 200 times against `lu_factor` + `lu_solve` in Python on a random $$800 \times 800$$ matrix using `time.perf_counter()`, and verify that the maximum difference $$\max_j \lVert x_j^{\text{LU}} - x_j^{\text{solve}} \rVert_\infty$$ is at machine precision.

## Summary
- The factorization $$PA = LU$$ packages pivoted Gaussian elimination into a permutation $$P$$, unit lower triangular $$L$$ ($$\lvert l_{ij} \rvert \le 1$$), and upper triangular $$U$$.
- Factoring costs $$\frac{2}{3}n^3$$ flops once; each subsequent solve $$Ly = Pb$$, $$Ux = y$$ costs only $$2n^2$$ flops.
- Every square matrix has a $$PA = LU$$ factorization, and reusing it via `lu_factor` + `lu_solve` is essential whenever multiple right-hand sides share the same matrix.
