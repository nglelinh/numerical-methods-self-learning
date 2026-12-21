---
layout: post
title: "Jacobi, Gauss–Seidel, SOR, and Spectral Radius"
chapter: '04'
order: 1
lang: en
categories:
- chapter04
lesson_type: required
excerpt: "Matrix splittings A = M - N, the necessary and sufficient condition rho(T) < 1, Gauss–Seidel's 2x speedup, and optimal SOR relaxation."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- derive Jacobi, Gauss–Seidel, and Successive Over-Relaxation (SOR) iterations from the splitting $$A = D + L + U$$;
- state and apply the convergence theorem $$\rho(T) < 1$$ along with sufficient conditions (strict diagonal dominance and SPD);
- compare iteration counts of Jacobi, Gauss–Seidel, and SOR via their spectral radii $$\rho(T)$$;
- identify when stationary iterative solvers outperform direct LU factorization on large sparse systems.

</div>

## 1. Opening Problem

Discretizing the 3D Laplace equation on a $$100 \times 100 \times 100$$ grid produces a sparse linear system $$Ax = b$$ of size $$n = 10^6$$ with at most 7 nonzeros per row. Even with fill-reducing orderings, 3D sparse LU generates hundreds of millions of fill-in entries and exhausts memory.

By contrast, multiplying $$A$$ by a vector $$x$$ costs just $$7n$$ flops and preserves 100% of the sparsity. If we start from a rough guess $$x^{(0)}$$ and refine it via cheap matrix–vector updates $$x^{(k+1)} = T x^{(k)} + c$$, when does this sequence converge to $$x^* = A^{-1} b$$, and how can we accelerate it by an order of magnitude?

## 2. Intuition and Exploration

Split $$A = D + L + U$$ into its main diagonal $$D$$, strict lower triangle $$L$$, and strict upper triangle $$U$$.

- **Jacobi:** Solve equation $$i$$ for $$x_i$$ using only old values from step $$k$$:
  $$x_i^{(k+1)} = \frac{1}{a_{ii}} \left( b_i - \sum_{j \ne i} a_{ij} x_j^{(k)} \right).$$
  Because all $$n$$ components update independently, Jacobi parallelizes effortlessly on GPUs.
- **Gauss–Seidel:** Immediately plug each newly computed $$x_1^{(k+1)}, \dots, x_{i-1}^{(k+1)}$$ into equation $$i$$:
  $$x_i^{(k+1)} = \frac{1}{a_{ii}} \left( b_i - \sum_{j < i} a_{ij} x_j^{(k+1)} - \sum_{j > i} a_{ij} x_j^{(k)} \right).$$
  On standard finite-difference grids, Gauss–Seidel converges twice as fast as Jacobi ($$\rho(T_{\text{GS}}) = \rho(T_J)^2$$).
- **SOR (Successive Over-Relaxation):** Take a weighted combination of $$x_i^{(k)}$$ and the Gauss–Seidel update with relaxation parameter $$\omega \in (0, 2)$$:
  $$x_i^{(k+1)} = (1 - \omega) x_i^{(k)} + \omega \, x_i^{\text{GS}}.$$
  Choosing $$\omega > 1$$ overshoots along the current update direction and can slash iteration counts dramatically.

## 3. Formal Definitions and Main Results

### Definition 4.1 (Matrix Splitting and Iteration Matrix)
Write $$A = M - N$$ with $$M$$ nonsingular and easy to invert. A stationary iteration takes the form

$$M x^{(k+1)} = N x^{(k)} + b \iff x^{(k+1)} = T x^{(k)} + c, \qquad T = M^{-1} N, \quad c = M^{-1} b.$$

The three classical splittings are:
- **Jacobi:** $$M = D$$, $$T_J = -D^{-1}(L + U)$$.
- **Gauss–Seidel:** $$M = D + L$$, $$T_{\text{GS}} = -(D + L)^{-1} U$$.
- **SOR:** $$M = \frac{1}{\omega} D + L$$, $$T_\omega = (D + \omega L)^{-1} \bigl((1 - \omega) D - \omega U\bigr)$$.

### Theorem 4.1 (Necessary and Sufficient Convergence Condition)
The iteration $$x^{(k+1)} = T x^{(k)} + c$$ converges to $$x^* = A^{-1} b$$ for **every** initial guess $$x^{(0)} \in \mathbb{R}^n$$ **if and only if** the spectral radius satisfies

$$\rho(T) = \max_{1 \le i \le n} \lvert \lambda_i(T) \rvert < 1.$$

Because $$e^{(k)} = T^k e^{(0)}$$, reducing the error by $$10^{-m}$$ asymptotically requires $$k \approx \frac{m}{-\log_{10} \rho(T)}$$ iterations.

### Theorem 4.2 (Practical Sufficient Conditions)
1. **Strict diagonal dominance:** If $$A$$ is strictly diagonally dominant by rows, both Jacobi and Gauss–Seidel converge for every $$x^{(0)}$$.
2. **Ostrowski–Reich Theorem (SPD matrices):** If $$A$$ is SPD, Gauss–Seidel converges for all $$x^{(0)}$$, and SOR converges for all $$x^{(0)}$$ **if and only if** $$0 < \omega < 2$$.
3. **Optimal SOR parameter (consistent tridiagonal / Property-A SPD matrices):**
   $$\omega_{\text{opt}} = \frac{2}{1 + \sqrt{1 - \rho(T_J)^2}}, \qquad \rho(T_{\omega_{\text{opt}}}) = \omega_{\text{opt}} - 1.$$

## 4. Worked Examples and Computation

### Example 4.1: Comparing Jacobi, Gauss–Seidel, and SOR on a $$3 \times 3$$ System
Consider the strictly diagonally dominant SPD system

$$A = \begin{pmatrix} 4 & -1 & 0 \\ -1 & 4 & -1 \\ 0 & -1 & 4 \end{pmatrix}, \qquad b = \begin{pmatrix} 2 \\ 6 \\ 2 \end{pmatrix}, \qquad x^* = \begin{pmatrix} 1 \\ 2 \\ 1 \end{pmatrix}.$$

Exact spectral radii:
- $$\rho(T_J) = \frac{\sqrt{2}}{4} \approx 0.353553$$,
- $$\rho(T_{\text{GS}}) = \rho(T_J)^2 = 0.125000$$ (twice as fast as Jacobi),
- $$\omega_{\text{opt}} = \frac{2}{1 + \sqrt{1 - 1/8}} \approx 1.033370 \implies \rho(T_{\text{SOR}}) \approx 0.033370$$ (over 3× faster than Gauss–Seidel).

Starting from $$x^{(0)} = (0, 0, 0)^T$$, the first three iterations yield errors $$\lVert x^{(k)} - x^* \rVert_\infty$$:

| Step $$k$$ | Jacobi $$x^{(k)}$$ | Jacobi error | Gauss–Seidel $$x^{(k)}$$ | GS error |
|---:|---|---:|---|---:|
| 1 | $$(0.5000, 1.5000, 0.5000)$$ | 0.500000 | $$(0.5000, 1.6250, 0.90625)$$ | 0.500000 |
| 2 | $$(0.8750, 1.7500, 0.8750)$$ | 0.250000 | $$(0.90625, 1.9531, 0.98828)$$ | 0.093750 |
| 3 | $$(0.9375, 1.9375, 0.9375)$$ | 0.062500 | $$(0.98828, 1.9941, 0.99854)$$ | 0.011719 |

After just 3 iterations, Gauss–Seidel is already more than 5× more accurate than Jacobi.

## 5. Applications

1. **Smoothers in Multigrid Methods.** While weighted Jacobi and Gauss–Seidel damp low-frequency error modes slowly on large PDE grids, they annihilate high-frequency oscillatory error in just 2–3 sweeps—serving as the essential smoother inside $$O(n)$$ Multigrid solvers.
2. **Real-Time Physics and Game Engines.** Rigid-body contact constraints and cloth/fluid solvers routinely run 5–20 iterations of Projected Gauss–Seidel per frame because of its tiny memory footprint and predictable per-frame budget.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Perform 2 iterations of Jacobi and 2 of Gauss–Seidel from $$x^{(0)} = (0, 0)^T$$ for $$3x_1 - x_2 = 5, \; -x_1 + 3x_2 = 5$$.
2. Compute $$\rho(T_J)$$ and $$\rho(T_{\text{GS}})$$ for the system in Exercise 1.
3. Compute $$\omega_{\text{opt}}$$ when $$\rho(T_J) = 0.8$$ and compare iterations needed for a $$10^{-6}$$ error reduction across Jacobi, Gauss–Seidel, and SOR.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. Exact $$(2.5, 2.5)$$. Jacobi: $$(5/3, 5/3) \to (20/9, 20/9)$$. GS: $$(5/3, 20/9) \to (65/27, 200/81)$$.
2. $$T_J = \begin{pmatrix} 0 & 1/3 \\ 1/3 & 0 \end{pmatrix} \implies \rho(T_J) = 1/3$$; $$\rho(T_{\text{GS}}) = 1/9$$.
3. $$\omega_{\text{opt}} = 1.25$$, $$\rho_{\text{SOR}} = 0.25$$. Iterations for $$10^{-6}$$: Jacobi $$\approx 62$$, GS ($$\rho = 0.64$$) $$\approx 31$$, SOR $$\approx 10$$.

</details>

### Tier 2: Conceptual Understanding
4. Why is Jacobi easier to parallelize on a GPU than Gauss–Seidel, and how does **red–black checkerboard ordering** restore parallelism for Gauss–Seidel on a 2D grid?
5. Is $$\lVert T \rVert < 1$$ a *necessary* condition for convergence? Give a counterexample.

<details markdown="1">
<summary>Answers (Tier 2)</summary>

4. Jacobi reads only $$x^{(k)}$$, whereas Gauss–Seidel has a sequential dependency on $$x_{i-1}^{(k+1)}$$. With red–black ordering on a 2D grid, every red node connects only to black nodes, so all red nodes update in parallel, followed by all black nodes.
5. No (only sufficient, since $$\rho(T) \le \lVert T \rVert$$). For $$T = \begin{pmatrix} 0 & 10 \\ 0 & 0 \end{pmatrix}$$, $$\lVert T \rVert_\infty = 10 > 1$$ yet $$\rho(T) = 0$$ and $$T^2 = 0$$.

</details>

### Tier 3: Analysis and Proofs
6. Prove that $$\det(T_\omega) = (1 - \omega)^n$$ for SOR, and deduce Kahan's necessary condition $$0 < \omega < 2$$.
7. Prove that if $$A$$ is strictly diagonally dominant by rows, then $$\lVert T_J \rVert_\infty < 1$$, guaranteeing Jacobi convergence.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

6. $$\det(D + \omega L) = \det(D)$$ and $$\det((1 - \omega)D - \omega U) = (1 - \omega)^n \det(D)$$, so $$\prod \lambda_i(T_\omega) = (1 - \omega)^n$$. Thus $$\rho(T_\omega) < 1 \implies \lvert 1 - \omega \rvert < 1 \iff 0 < \omega < 2$$.
7. Row $$i$$ of $$T_J$$ has absolute sum $$\sum_{j \ne i} \lvert a_{ij} \rvert / \lvert a_{ii} \rvert < 1$$, so $$\lVert T_J \rVert_\infty < 1 \implies \rho(T_J) < 1$$.

</details>

### Tier 4: Comparison and Critical Thinking
8. For the 2D Poisson problem on an $$m \times m$$ grid ($$n = m^2$$ unknowns), $$\rho(T_J) = \cos(\pi/(m + 1)) \approx 1 - \frac{\pi^2}{2m^2}$$. Compare the asymptotic iteration counts of Jacobi and optimal SOR as a function of $$m$$.

<details markdown="1">
<summary>Answers (Tier 4)</summary>

8. Jacobi has $$1 - \rho_J = O(1/m^2)$$, requiring $$O(m^2) = O(n)$$ iterations ($$O(n^2)$$ total work). Optimal SOR has $$\rho_{\text{SOR}} \approx 1 - 2\pi/m$$, requiring only $$O(m) = O(\sqrt{n})$$ iterations ($$O(n^{1.5})$$ total work).

</details>

### Tier 5: Open Exploration
9. Write a Python script to solve the 2D Poisson equation on a $$30 \times 30$$ grid using Jacobi, Gauss–Seidel, and SOR for $$\omega \in [1.0, 1.95]$$, and plot iteration count vs. $$\omega$$ to see the sharp minimum at $$\omega_{\text{opt}}$$.

## Summary
- A stationary iteration $$x^{(k+1)} = T x^{(k)} + c$$ converges for every initial guess if and only if $$\rho(T) < 1$$.
- Strict diagonal dominance guarantees Jacobi and Gauss–Seidel convergence; SPD guarantees Gauss–Seidel and SOR ($$0 < \omega < 2$$) convergence.
- Optimal SOR reduces 2D grid iteration counts from $$O(m^2)$$ down to $$O(m)$$.
