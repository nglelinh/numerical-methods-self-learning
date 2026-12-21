---
layout: post
title: "Linear Least Squares and the Normal Equations"
chapter: '04'
order: 3
lang: en
categories:
- chapter04
lesson_type: required
excerpt: "Solving overdetermined systems Ax ≈ b by orthogonal projection, the normal equations A^T A x = A^T b, and why forming A^T A squares the condition number."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- formulate the linear least-squares problem $$\min_{x \in \mathbb{R}^n} \lVert Ax - b \rVert_2$$ for overdetermined systems ($$m > n$$) and interpret it geometrically as orthogonal projection;
- derive the **normal equations** $$A^T A x = A^T b$$ both algebraically (calculus) and geometrically (residual orthogonality);
- prove $$\kappa_2(A^T A) = \kappa_2(A)^2$$ and demonstrate normal-equation breakdown on the **Läuchli matrix**;
- decide when normal equations are acceptable (well-conditioned $$A$$ with $$m \gg n$$) vs. when QR or SVD is mandatory.

</div>

## 1. Opening Problem

In an experiment, you collect $$m = 500$$ noisy data points $$(t_i, y_i)$$ to fit a 3-parameter quadratic $$y \approx c_0 + c_1 t + c_2 t^2$$. The system $$Ax = b$$ has 500 equations and 3 unknowns—almost certainly **inconsistent**.

Minimizing $$\lVert Ax - b \rVert_2^2$$ leads directly to the **normal equations** $$A^T A x = A^T b$$. Now try forming $$A^T A$$ on the **Läuchli matrix**:

$$A = \begin{pmatrix} 1 & 1 \\ 10^{-8} & 0 \\ 0 & 10^{-8} \end{pmatrix}.$$

Matrix $$A$$ has full column rank 2 and condition number $$\kappa_2(A) \approx 1.41 \times 10^8$$. Yet in `float64`:

$$A^T A = \begin{pmatrix} 1 + 10^{-16} & 1 \\ 1 & 1 + 10^{-16} \end{pmatrix} \xrightarrow{\text{float64}} \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}!$$

Because $$10^{-16} < \varepsilon_{\text{mach}}/2$$, `float64` rounds $$1 + 10^{-16}$$ to $$1.0$$, collapsing $$A^T A$$ into a **singular rank-1 matrix**! Why does multiplying by $$A^T$$ destroy a perfectly solvable problem?

## 2. Intuition and Exploration

All vectors of the form $$Ax$$ span an $$n$$-dimensional subspace $$\operatorname{col}(A) \subset \mathbb{R}^m$$, while $$b \in \mathbb{R}^m$$ typically lies outside it.

The closest point $$Ax^* \in \operatorname{col}(A)$$ to $$b$$ in Euclidean distance is the **orthogonal projection** of $$b$$ onto $$\operatorname{col}(A)$$, meaning the residual $$r = b - A x^*$$ is **orthogonal to every column of $$A$$**:

$$A^T (b - A x^*) = 0 \iff A^T A x^* = A^T b.$$

When $$A$$ has full column rank $$n$$, $$A^T A$$ is $$n \times n$$ **SPD**, so $$x^*$$ is unique. The numerical hazard is that forming $$A^T A$$ **squares the condition number**—turning a moderate $$\kappa_2(A) = 10^8$$ into $$\kappa_2(A^T A) = 10^{16}$$ and wiping out all 16 digits of `float64` before the linear solver even begins!

## 3. Formal Definitions and Main Results

### Theorem 4.4 (Normal Equations for Linear Least Squares)
Let $$A \in \mathbb{R}^{m \times n}$$ ($$m \ge n$$) and $$b \in \mathbb{R}^m$$. A vector $$x^* \in \mathbb{R}^n$$ minimizes $$\lVert Ax - b \rVert_2$$ **if and only if**

$$A^T A x^* = A^T b.$$

If $$\operatorname{rank}(A) = n$$, then $$A^T A$$ is SPD and the unique minimizer is $$x^* = (A^T A)^{-1} A^T b$$.

**Proof.** Let $$r^* = b - A x^*$$. For any $$x \in \mathbb{R}^n$$, write $$b - Ax = r^* + A(x^* - x)$$. If $$A^T r^* = 0$$, then $$r^* \perp A(x^* - x)$$, so by the Pythagorean theorem,

$$\lVert b - Ax \rVert_2^2 = \lVert r^* \rVert_2^2 + \lVert A(x^* - x) \rVert_2^2 \ge \lVert r^* \rVert_2^2,$$

with equality iff $$A(x^* - x) = 0$$. The converse follows from setting $$\nabla_x \lVert Ax - b \rVert_2^2 = 2 A^T(Ax - b) = 0$$. $$\square$$

### Theorem 4.5 (Squaring the Condition Number)
For any full-column-rank matrix $$A \in \mathbb{R}^{m \times n}$$, the singular values of $$A^T A$$ are $$\sigma_i(A)^2$$, so

$$\kappa_2(A^T A) = \frac{\sigma_1(A)^2}{\sigma_n(A)^2} = \kappa_2(A)^2.$$

- **Cost of Normal Equations + Cholesky:** Roughly $$m n^2 + \frac{1}{3} n^3$$ flops (about 2× faster than QR when $$m \gg n$$).
- **Trade-off:** Safe when you know $$\kappa_2(A) \lesssim 10^4$$; otherwise always use **QR (Lesson 4.4)** or **SVD (Lesson 4.5)**.

## 4. Worked Examples and Computation

### Example 4.4: Fitting a Line $$y = c_0 + c_1 t$$ to 4 Points
Given $$(0, 1), (1, 2), (2, 2), (3, 4)$$:

$$A = \begin{pmatrix} 1 & 0 \\ 1 & 1 \\ 1 & 2 \\ 1 & 3 \end{pmatrix}, \qquad b = \begin{pmatrix} 1 \\ 2 \\ 2 \\ 4 \end{pmatrix}, \qquad A^T A = \begin{pmatrix} 4 & 6 \\ 6 & 14 \end{pmatrix}, \qquad A^T b = \begin{pmatrix} 9 \\ 18 \end{pmatrix}.$$

Solving gives $$\det(A^T A) = 20$$ and $$c_0 = 0.9, \; c_1 = 0.9$$, so $$y = 0.9 + 0.9 t$$ with residual $$r = (0.1, 0.2, -0.7, 0.4)^T$$ satisfying $$A^T r = 0$$.

### Example 4.5: Verifying the Läuchli Breakdown in Python

```python
import numpy as np

eps = 1e-8
A = np.array([[1.0, 1.0], [eps, 0.0], [0.0, eps]])
print(f"cond(A)     = {np.linalg.cond(A):.2e}")        # 1.41e+08
print(f"cond(A^T A) = {np.linalg.cond(A.T @ A):.2e}")  # 5.96e+16 (singular!)
```

## 5. Applications

1. **Statistical Linear Regression.** `numpy.linalg.lstsq` solves $$\min \lVert X \beta - y \rVert_2$$ via SVD/QR rather than $$X^T X$$ to protect against multicollinearity.
2. **GPS Positioning and Sensor Calibration.** Combining more satellite range measurements than unknown coordinates averages out measurement noise and produces the minimum-variance unbiased estimate (Gauss–Markov theorem).

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Find the least-squares line $$y = c_0 + c_1 t$$ for $$(-1, 0), (0, 1), (1, 3)$$.
2. Compute $$\lVert r \rVert_2$$ for Exercise 1 and verify $$A^T r = 0$$.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$A^T A = \operatorname{diag}(3, 2)$$, $$A^T b = (4, 3)^T \implies c_0 = 4/3, \; c_1 = 3/2$$.
2. $$r = (1/6, -1/3, 1/6)^T$$, $$\lVert r \rVert_2 = 1/\sqrt{6}$$, and $$A^T r = (0, 0)^T$$.

</details>

### Tier 2: Conceptual Understanding
3. If a degree-10 polynomial fit on $$[0, 1]$$ has $$\kappa_2(A) \approx 10^8$$, compare the surviving `float64` precision of normal equations vs. QR.
4. Write the normal equations for **weighted least squares** $$\min \sum_{i=1}^m w_i (a_i^T x - b_i)^2$$ with $$w_i > 0$$.

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. Normal equations square $$\kappa$$ to $$10^{16}$$, losing all 16 digits. QR keeps $$\kappa = 10^8$$, retaining roughly 8 accurate digits.
4. With $$W = \operatorname{diag}(w_1, \dots, w_m)$$, the weighted normal equations are $$A^T W A x = A^T W b$$.

</details>

### Tier 3: Analysis and Proofs
5. Prove that the orthogonal projector $$P = A(A^T A)^{-1} A^T$$ satisfies $$P^2 = P$$, $$P^T = P$$, and $$\lVert P \rVert_2 = 1$$ (for $$A \ne 0$$).
6. For the Läuchli matrix $$A$$, compute the exact eigenvalues of $$A^T A$$ and deduce $$\kappa_2(A) = \sqrt{1 + 2/\varepsilon^2}$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. $$P^2 = P$$ and $$P^T = P$$ follow directly from algebra; eigenvalues of a nonzero symmetric idempotent matrix are $$0$$ and $$1$$, so $$\lVert P \rVert_2 = 1$$.
6. $$A^T A = \begin{pmatrix} 1+\varepsilon^2 & 1 \\ 1 & 1+\varepsilon^2 \end{pmatrix}$$ has eigenvalues $$2 + \varepsilon^2$$ and $$\varepsilon^2$$, giving $$\kappa_2(A) = \sqrt{(2 + \varepsilon^2)/\varepsilon^2} = \sqrt{1 + 2/\varepsilon^2}$$.

</details>

### Tier 4: Comparison and Critical Thinking
7. Adding **Ridge (Tikhonov) regularization** $$\min_x \lVert Ax - b \rVert_2^2 + \lambda \lVert x \rVert_2^2$$ ($$\lambda > 0$$) yields $$(A^T A + \lambda I) x = A^T b$$. Explain how $$\lambda I$$ affects invertibility and conditioning.

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. Adding $$\lambda I$$ shifts all eigenvalues of $$A^T A$$ upward by $$\lambda > 0$$, guaranteeing an SPD system even when $$A$$ is rank-deficient and lowering the condition number to $$(\sigma_1^2 + \lambda)/(\sigma_n^2 + \lambda)$$.

</details>

### Tier 5: Open Exploration
8. Fit polynomials of degree $$d = 1, \dots, 12$$ to $$y = \cos(4t)$$ at 50 points on $$[0, 1]$$ in Python using both `np.linalg.solve(A.T @ A, A.T @ b)` and `np.linalg.lstsq(A, b, rcond=None)`, and compare accuracy at $$d = 10, 12$$.

## Summary
- The linear least-squares minimizer of $$\lVert Ax - b \rVert_2$$ is characterized by residual orthogonality $$A^T A x = A^T b$$.
- Explicitly forming $$A^T A$$ squares the condition number ($$\kappa_2(A^T A) = \kappa_2(A)^2$$), which can wipe out all `float64` precision on otherwise solvable problems.
- Use normal equations only when $$A$$ is well-conditioned and $$m \gg n$$; otherwise use QR or SVD.
