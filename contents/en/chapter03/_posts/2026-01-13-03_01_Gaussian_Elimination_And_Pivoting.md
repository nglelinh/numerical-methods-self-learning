---
layout: post
title: "Gaussian Elimination, Flop Counts, and Pivoting Strategies"
chapter: '03'
order: 1
lang: en
categories:
- chapter03
lesson_type: required
excerpt: "Why unpivoted Gaussian elimination suffers 100% error on a well-conditioned 2x2 system, the 2n^3/3 flop count, and partial vs. scaled partial pivoting."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- execute forward elimination and back substitution for $$Ax = b$$ and derive the exact $$\frac{2}{3}n^3 + O(n^2)$$ floating-point operation count;
- explain with a concrete `float64` example why a tiny nonzero pivot destroys all significant digits even when the linear system is well-conditioned;
- apply **partial pivoting** and **scaled partial pivoting** to keep all multipliers bounded by $$\lvert m_{ik} \rvert \le 1$$;
- compare partial pivoting against complete pivoting and explain why LAPACK uses partial pivoting as its default.

</div>

## 1. Opening Problem

Solve this elementary $$2 \times 2$$ linear system in IEEE 754 `float64` arithmetic:

$$\begin{pmatrix} 10^{-17} & 1 \\ 1 & 1 \end{pmatrix} \begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} 1 \\ 2 \end{pmatrix}.$$

The exact solution is $$x_1 = \frac{1}{1 - 10^{-17}} \approx 1$$ and $$x_2 = \frac{1 - 2 \cdot 10^{-17}}{1 - 10^{-17}} \approx 1$$. The matrix is completely **well-conditioned** (condition number $$\kappa_\infty \approx 4$$): small input perturbations barely budge the solution.

Yet run textbook Gaussian elimination without swapping rows. The multiplier is $$m_{21} = 1 / 10^{-17} = 10^{17}$$, turning the second equation into

$$(1 - 10^{17}) x_2 = 2 - 10^{17}.$$

Because $$10^{17} > 2^{53} \approx 9 \times 10^{15}$$, both $$1 - 10^{17}$$ and $$2 - 10^{17}$$ round to exactly $$-10^{17}$$ in `float64`! Back substitution gives $$x_2 = 1.0$$, and then the first equation yields

$$x_1 = \frac{1 - 1.0}{10^{-17}} = 0.0.$$

That is a **100% relative error** on a harmless $$2 \times 2$$ system! Simply swapping the two rows first drops the multiplier to $$m_{21} = 10^{-17}$$, and Gaussian elimination returns $$x_1 = 1.0, \; x_2 = 1.0$$ accurate to all 16 digits. What went wrong inside the arithmetic?

## 2. Intuition and Exploration

Gaussian elimination reduces $$Ax = b$$ to an upper-triangular system $$Ux = c$$ via elementary row operations, then recovers $$x$$ from $$x_n$$ up to $$x_1$$.

When the pivot $$a_{kk}^{(k)}$$ is tiny compared to entries below it in column $$k$$, the multiplier $$m_{ik} = a_{ik}^{(k)} / a_{kk}^{(k)}$$ blows up. Forming $$a_{ij}^{(k+1)} = a_{ij}^{(k)} - m_{ik} a_{kj}^{(k)}$$ then adds a huge term to a moderate entry, **swamping** the bits of $$a_{ij}^{(k)}$$ beyond the 53-bit significand—the exact finite-precision absorption hazard from Chapter 1.

The remedy is simple: before eliminating column $$k$$, scan rows $$k, \dots, n$$ for the entry of largest magnitude $$\lvert a_{pk}^{(k)} \rvert = \max_{k \le i \le n} \lvert a_{ik}^{(k)} \rvert$$ and swap row $$k$$ with row $$p$$. Every multiplier then satisfies

$$\lvert m_{ik} \rvert \le 1,$$

preventing catastrophic amplification at each step.

## 3. Formal Definitions and Main Results

### Algorithm 3.1 (Gaussian Elimination with Partial Pivoting)
Given a nonsingular matrix $$A \in \mathbb{R}^{n \times n}$$ and $$b \in \mathbb{R}^n$$:

1. **Forward elimination** (for $$k = 1, 2, \dots, n - 1$$):
   - Find pivot index $$p \in \{k, \dots, n\}$$ maximizing $$\lvert a_{pk} \rvert$$.
   - If $$p \ne k$$, swap row $$k$$ and row $$p$$ in both $$A$$ and $$b$$.
   - For each row $$i = k + 1, \dots, n$$: set $$m_{ik} = a_{ik} / a_{kk}$$ and update
     $$a_{ij} \leftarrow a_{ij} - m_{ik} a_{kj} \quad (j = k + 1, \dots, n), \qquad b_i \leftarrow b_i - m_{ik} b_k.$$
2. **Back substitution** (for $$i = n, n - 1, \dots, 1$$):
   $$x_i = \frac{1}{a_{ii}} \left( b_i - \sum_{j=i+1}^{n} a_{ij} x_j \right).$$

### Theorem 3.1 (Flop Count of Dense Gaussian Elimination)
Solving a dense $$n \times n$$ system by Gaussian elimination requires:

- **Forward elimination:** $$\sum_{k=1}^{n-1} 2(n - k)^2 + O(n^2) = \frac{2}{3} n^3 + O(n^2)$$ floating-point operations (roughly $$\frac{1}{3} n^3$$ multiplications/divisions and $$\frac{1}{3} n^3$$ additions/subtractions).
- **Back substitution:** $$n^2$$ floating-point operations.

Scaling $$n$$ up by a factor of $$10$$ therefore increases runtime by roughly a factor of $$1000$$.

### Remark 3.1 (Partial, Scaled Partial, and Complete Pivoting)
1. **Partial pivoting:** Searches only column $$k$$, adding just $$O(n^2)$$ comparisons—negligible next to $$\frac{2}{3}n^3$$.
2. **Scaled partial pivoting:** If we multiply row 1 of our opening example by $$10^{17}$$ (giving $$x_1 + 10^{17} x_2 = 10^{17}$$), plain partial pivoting sees $$1 = 1$$, does not swap, and loses every digit again! Scaled partial pivoting precomputes row scales $$s_i = \max_{1 \le j \le n} \lvert a_{ij} \rvert$$ and maximizes $$\lvert a_{ik} \rvert / s_i$$.
3. **Complete pivoting:** Searches the entire trailing submatrix $$A_{k:n, k:n}$$ (swapping both rows and columns). It adds $$O(n^3)$$ comparisons, whereas partial pivoting is already backward stable in practice on virtually all real-world matrices.

### Theorem 3.2 (Wilkinson's Growth Factor and Backward Stability)
In floating-point arithmetic with unit roundoff $$u$$, the computed solution $$\hat{x}$$ from Gaussian elimination is the exact solution of a perturbed system $$(A + \Delta A)\hat{x} = b$$ with

$$\frac{\lVert \Delta A \rVert_\infty}{\lVert A \rVert_\infty} \le c_n \, \rho_n \, u,$$

where $$\rho_n = \frac{\max_{i,j,k} \lvert a_{ij}^{(k)} \rvert}{\max_{i,j} \lvert a_{ij} \rvert}$$ is the **growth factor**. Under partial pivoting, the worst-case theoretical bound is $$\rho_n = 2^{n-1}$$ (attained on a specially crafted Wilkinson matrix), yet in practice $$\rho_n$$ stays tiny (typically $$O(\sqrt{n})$$ to $$O(n)$$).

## 4. Worked Examples and Computation

### Example 3.1: Partial Pivoting on a $$3 \times 3$$ System
Solve

$$\begin{pmatrix} 2 & 1 & 1 \\ 4 & -6 & 0 \\ -2 & 7 & 2 \end{pmatrix} \begin{pmatrix} x_1 \\ x_2 \\ x_3 \end{pmatrix} = \begin{pmatrix} 5 \\ -2 \\ 9 \end{pmatrix}.$$

- **Step $$k = 1$$:** Column 1 is $$(2, 4, -2)^T$$. Largest magnitude is $$4$$ in row 2 $$\implies$$ swap rows 1 and 2:
  $$A^{(1)} = \begin{pmatrix} 4 & -6 & 0 \\ 2 & 1 & 1 \\ -2 & 7 & 2 \end{pmatrix}, \qquad b^{(1)} = \begin{pmatrix} -2 \\ 5 \\ 9 \end{pmatrix}.$$
  Multipliers: $$m_{21} = 2/4 = 0.5$$, $$m_{31} = -2/4 = -0.5$$ (both $$\lvert m \rvert \le 1$$). Eliminating column 1 gives:
  $$A^{(2)} = \begin{pmatrix} 4 & -6 & 0 \\ 0 & 4 & 1 \\ 0 & 4 & 2 \end{pmatrix}, \qquad b^{(2)} = \begin{pmatrix} -2 \\ 6 \\ 8 \end{pmatrix}.$$
- **Step $$k = 2$$:** Entries in column 2 from row 2 down are $$(4, 4)^T$$, so row 2 remains the pivot. Multiplier $$m_{32} = 4/4 = 1$$ gives:
  $$U = \begin{pmatrix} 4 & -6 & 0 \\ 0 & 4 & 1 \\ 0 & 0 & 1 \end{pmatrix}, \qquad c = \begin{pmatrix} -2 \\ 6 \\ 2 \end{pmatrix}.$$
- **Back substitution:**
  $$x_3 = \frac{2}{1} = 2, \qquad x_2 = \frac{6 - 1(2)}{4} = 1, \qquad x_1 = \frac{-2 - (-6)(1) - 0(2)}{4} = 1.$$

Thus $$x = (1, 1, 2)^T$$.

### Example 3.2: Clean Python Implementation

```python
import numpy as np

def gauss_partial_pivot(A, b):
    A = A.astype(float).copy()
    b = b.astype(float).copy()
    n = len(b)
    for k in range(n - 1):
        p = k + np.argmax(np.abs(A[k:, k]))
        if A[p, k] == 0.0:
            raise ValueError("Matrix is singular.")
        if p != k:
            A[[k, p]] = A[[p, k]]
            b[[k, p]] = b[[p, k]]
        m = A[k+1:, k] / A[k, k]
        A[k+1:, k:] -= np.outer(m, A[k, k:])
        b[k+1:] -= m * b[k]

    x = np.zeros(n)
    for i in range(n - 1, -1, -1):
        x[i] = (b[i] - np.dot(A[i, i+1:], x[i+1:])) / A[i, i]
    return x

A_bad = np.array([[1e-17, 1.0], [1.0, 1.0]])
b_bad = np.array([1.0, 2.0])
print(gauss_partial_pivot(A_bad, b_bad))  # [1. 1.]
```

## 5. Applications

1. **Nodal Analysis of Electrical Circuits.** Kirchhoff's current law at $$n$$ circuit nodes produces $$G v = i$$, where conductances often span six or more orders of magnitude (milliohms to megaohms). Pivoting prevents tiny conductances from corrupting node voltages.
2. **Structural Mechanics.** Equilibrium of a small truss or frame gives $$K u = f$$ relating the stiffness matrix $$K$$ to nodal displacements $$u$$.
3. **Computing Determinants in $$O(n^3)$$.** Never compute $$\det(A)$$ by cofactor expansion ($$O(n!)$$). Pivoted Gaussian elimination yields $$\det(A) = (-1)^s \prod_{i=1}^n u_{ii}$$ (where $$s$$ is the number of row swaps) in $$\frac{2}{3}n^3$$ flops.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Solve the following system using Gaussian elimination with partial pivoting:
   $$\begin{pmatrix} 1 & 2 & -1 \\ 2 & 1 & -2 \\ -3 & 1 & 1 \end{pmatrix} \begin{pmatrix} x_1 \\ x_2 \\ x_3 \end{pmatrix} = \begin{pmatrix} 3 \\ 3 \\ -6 \end{pmatrix}.$$
2. A workstation sustains $$10^{10}$$ flops/s (10 GFLOP/s). Estimate the time required for dense Gaussian elimination at $$n = 3000$$.
3. Prove that back substitution takes exactly $$n^2$$ floating-point operations.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. Step 1 swaps rows 1 and 3 (pivot $$-3$$); the solution is $$x = (3, 1, 2)^T$$.
2. Flops $$\approx \frac{2}{3}(3000)^3 = 1.8 \times 10^{10} \implies t \approx 1.8$$ seconds.
3. Row $$i$$ performs $$n - i$$ multiplications, $$n - i$$ subtractions, and $$1$$ division: $$2(n - i) + 1$$ flops. Summing $$\sum_{i=1}^n (2(n - i) + 1) = n^2$$.

</details>

### Tier 2: Conceptual Understanding
4. Why does multiplying row 1 of the opening system by $$10^{17}$$ (giving $$x_1 + 10^{17} x_2 = 10^{17}$$) fool plain partial pivoting, whereas scaled partial pivoting still swaps the rows?
5. Why should you **never** solve $$Ax = b$$ by computing `np.linalg.inv(A) @ b`?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

4. Plain partial pivoting compares $$\lvert 1 \rvert$$ against $$\lvert 1 \rvert$$ in column 1 and does not swap, so row 2 still computes $$1 - 10^{17}$$ and loses the $$1$$. Scaled partial pivoting divides by row maxima $$s_1 = 10^{17}, s_2 = 1$$, compares $$10^{-17}$$ against $$1$$, and immediately swaps.
5. Computing $$A^{-1}$$ costs roughly $$2n^3$$ flops—**3 times** the cost of solving $$Ax = b$$ directly ($$\frac{2}{3}n^3$$)—and has a worse rounding error constant.

</details>

### Tier 3: Analysis and Proofs
6. Prove the identity $$\sum_{k=1}^{n-1} 2(n - k)^2 = \frac{2}{3}n^3 - n^2 + \frac{1}{3}n$$ for the inner elimination loop.
7. Consider the $$n \times n$$ Wilkinson matrix with $$a_{ii} = 1$$, $$a_{in} = 1$$, $$a_{ij} = -1$$ for $$i > j$$, and $$0$$ elsewhere. Show that partial pivoting performs zero row swaps yet the bottom-right entry grows to $$u_{nn} = 2^{n-1}$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

6. Setting $$m = n - k$$ gives $$2 \sum_{m=1}^{n-1} m^2 = 2 \cdot \frac{(n-1)n(2n-1)}{6} = \frac{2}{3}n^3 - n^2 + \frac{1}{3}n$$.
7. At each step $$k$$, column $$k$$ has $$1$$ on the diagonal and $$-1$$ below, so all multipliers equal $$-1$$ (no swap). Updating the last column doubles the trailing entries at every step: $$1 \to 2 \to 4 \to \dots \to 2^{n-1}$$.

</details>

### Tier 4: Comparison and Critical Thinking
8. Compare dense Gaussian elimination against **Cramer's rule** (evaluating $$n + 1$$ determinants by cofactor expansion) at $$n = 25$$ on a machine running at $$10^{12}$$ flops/s.

<details markdown="1">
<summary>Answers (Tier 4)</summary>

8. Gaussian elimination uses $$\approx 10^4$$ flops ($$10^{-8}$$ seconds). Cramer's rule requires $$(n + 1) \cdot n! \approx 4 \times 10^{26}$$ flops—about **12.7 million years**!

</details>

### Tier 5: Open Exploration
9. Write a Python script that generates 1000 random standard Gaussian matrices $$A \sim \mathcal{N}(0, 1)^{n \times n}$$ for $$n = 50, 100, 200$$ and measures the empirical growth factor $$\rho_n$$ under partial pivoting. Check whether the observed growth scales closer to $$\sqrt{n}$$ or $$2^{n-1}$$.

## Summary
- Dense Gaussian elimination solves $$Ax = b$$ in $$\frac{2}{3}n^3 + O(n^2)$$ flops (forward elimination) plus $$n^2$$ flops (back substitution).
- Without pivoting, a tiny nonzero pivot produces huge multipliers that swamp significant digits in `float64` even on well-conditioned systems.
- Partial pivoting keeps $$\lvert m_{ik} \rvert \le 1$$ at negligible $$O(n^2)$$ comparison cost; scaled partial pivoting adds protection against poorly scaled equations.
