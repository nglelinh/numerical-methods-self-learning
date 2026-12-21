---
layout: post
title: "Two-Point Boundary-Value Problems: Shooting and Finite Differences"
chapter: '09'
order: 2
lang: en
categories:
- chapter09
lesson_type: required
excerpt: "Contrasting BVPs with IVPs, the shooting method reducing BVPs to 1D root-finding, and finite-difference discretization into O(N) tridiagonal systems with O(h^2) convergence."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Explain the structural difference between initial-value problems (IVPs) and two-point boundary-value problems (BVPs).
- Implement the **shooting method** by combining an IVP solver (RK4) with a 1D root finder (secant/Newton) to hit the right-hand boundary condition.
- Discretize second-order linear and nonlinear BVPs via **finite differences (FDM)** into tridiagonal systems solved in $$O(N)$$ via the Thomas algorithm.
- Recognize when shooting loses stability due to exponentially growing modes and why FDM handles both boundaries symmetrically.

</div>

## 1. Opening Problem

A 1-meter metal rod has fixed temperatures at both ends, $$u(0) = \alpha$$ and $$u(1) = \beta$$, with an internal heat source $$f(x)$$. Steady-state temperature satisfies a **two-point boundary-value problem (BVP)**:

$$-u''(x) + q(x) u(x) = f(x), \qquad x \in (0, 1), \qquad u(0) = \alpha, \quad u(1) = \beta.$$

We cannot immediately march RK4 from $$x = 0$$ to $$x = 1$$ because launching a second-order ODE requires both $$u(0)$$ and $$u'(0)$$, yet $$u'(0)$$ is unknown—replaced by $$u(1) = \beta$$ at the opposite end. Two classic paradigms solve this: **shooting** and **finite differences**.

## 2. Intuition and Exploration

**Shooting** works like aiming a cannon: guess an initial slope $$s = u'(0)$$, integrate the IVP across $$[0, 1]$$ to observe where $$u(1; s)$$ lands, and solve the 1D root equation $$\phi(s) = u(1; s) - \beta = 0$$ (Chapter 2). For a linear BVP, $$\phi(s)$$ is affine in $$s$$, so **two shots** and linear interpolation hit $$\beta$$ exactly.

Shooting breaks down when the ODE admits fast exponential modes (e.g., $$u'' - 100 u = 0$$ has mode $$e^{10x}$$): a $$10^{-10}$$ error in the initial slope blows up by $$e^{10} \approx 2.2 \times 10^4$$ (or $$e^{20} \approx 4.85 \times 10^8$$ for $$u'' - 400 u = 0$$).

**Finite differences (FDM)** avoid one-directional marching altogether: replace $$u''(x_i)$$ at every interior grid point $$x_i = i h$$ by central differences $$\frac{u_{i-1} - 2u_i + u_{i+1}}{h^2}$$, yielding a symmetric **tridiagonal system** that couples both boundaries simultaneously and stably.

## 3. Formal Definitions and Main Results

**Definition 3.1 (Shooting Method).** For $$u'' = f(x, u, u')$$ with $$u(a) = \alpha, \; u(b) = \beta$$, let $$u(x; s)$$ solve the IVP with $$u(a; s) = \alpha, \; u'(a; s) = s$$. Solve $$\phi(s) = u(b; s) - \beta = 0$$ via the secant method:

$$s_{k+1} = s_k - \phi(s_k) \frac{s_k - s_{k-1}}{\phi(s_k) - \phi(s_{k-1})}.$$

For linear BVPs $$u'' = p(x)u' + q(x)u + r(x)$$, solve two IVPs: $$u_1$$ with $$u_1(a)=\alpha, u_1'(a)=0$$ and homogeneous $$u_2$$ ($$r \equiv 0$$) with $$u_2(a)=0, u_2'(a)=1$$; then $$u(x) = u_1(x) + \frac{\beta - u_1(b)}{u_2(b)} u_2(x)$$.

**Definition 3.2 (Finite-Difference Discretization).** On $$x_i = a + i h$$ ($$i = 0, \dots, N$$, $$h = (b-a)/N$$) with $$u_0 = \alpha, \; u_N = \beta$$, applying second-order central differences to $$-u'' + p(x)u' + q(x)u = f(x)$$ at interior nodes $$i = 1, \dots, N-1$$ gives the $$(N-1) \times (N-1)$$ tridiagonal system $$A u = b$$:

$$\left(-\frac{1}{h^2} - \frac{p_i}{2h}\right) u_{i-1} + \left(\frac{2}{h^2} + q_i\right) u_i + \left(-\frac{1}{h^2} + \frac{p_i}{2h}\right) u_{i+1} = f_i,$$

moving the known boundary terms $$u_0 = \alpha$$ and $$u_N = \beta$$ to $$b_1$$ and $$b_{N-1}$$.

**Theorem 3.3 (Solvability and $$O(h^2)$$ Convergence of FDM).** If $$q(x) \ge 0$$ on $$[a, b]$$ and $$\frac{h}{2}\max \lvert p(x) \rvert < 1$$, then $$A$$ is **strictly diagonally dominant** (and SPD when $$p \equiv 0$$). The Thomas algorithm solves $$A u = b$$ uniquely in $$O(N)$$ operations without pivoting, and for $$u \in C^4[a, b]$$,

$$\max_{1 \le i \le N-1} \lvert u(x_i) - u_i \rvert = O(h^2).$$

## 4. Worked Examples and Computation

**Example 4.1 (FDM for $$-u'' = \pi^2 \sin(\pi x), \; u(0) = u(1) = 0$$ with $$N = 4$$).** With $$h = 1/4$$ and interior nodes $$1/4, 1/2, 3/4$$:

$$16 \begin{pmatrix} 2 & -1 & 0 \\ -1 & 2 & -1 \\ 0 & -1 & 2 \end{pmatrix} \begin{pmatrix} u_1 \\ u_2 \\ u_3 \end{pmatrix} = \pi^2 \begin{pmatrix} \sqrt{2}/2 \\ 1 \\ \sqrt{2}/2 \end{pmatrix}.$$

By symmetry ($$u_1 = u_3$$), $$u_2 = \frac{\pi^2}{16}(1 + \frac{\sqrt{2}}{2}) \approx 1.05302$$ (exact $$1.00000$$, error $$5.30 \times 10^{-2}$$). At $$N = 8$$, error drops by a factor of 4 to $$1.29 \times 10^{-2}$$, confirming $$O(h^2)$$.

**Example 4.2 (Neumann boundary condition $$u'(0) = \gamma$$ via a ghost node).** Using first-order $$(u_1 - u_0)/h = \gamma$$ degrades global accuracy to $$O(h)$$. Introducing a **ghost node** $$u_{-1}$$ satisfying $$\frac{u_1 - u_{-1}}{2h} = \gamma \implies u_{-1} = u_1 - 2h\gamma$$ and substituting into the equation at $$i = 0$$ preserves $$O(h^2)$$ accuracy.

## 5. Applications

- **Structural beam bending (Euler–Bernoulli):** Bridge and aircraft wing deflections under distributed loads are classic BVPs solved by FDM or FEM.
- **1D Quantum mechanics (Schrödinger eigenvalue problem):** Discretizing $$-u'' + V(x)u = Eu$$ turns quantum energy levels $$E_n$$ into eigenvalues of a symmetric tridiagonal matrix (Chapter 5).
- **Optimal control (Pontryagin's Maximum Principle):** State $$x(0)$$ is given at the start while costate $$\lambda(T)$$ is fixed at the end—solved via **multiple shooting**.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Linear shooting).** Solve $$u'' = 2, \; u(0) = 1, \; u(1) = 4$$ via linear shooting.

<details markdown="1">
<summary>Suggested Solution</summary>

$$u_1(x) = x^2 + 1$$ ($$u_1(1) = 2$$) and homogeneous $$u_2(x) = x$$ ($$u_2(1) = 1$$), giving $$u(x) = (x^2 + 1) + \frac{4-2}{1} x = x^2 + 2x + 1$$.

</details>

**Exercise 2 (Tier 2 — FDM system with nonzero boundaries).** Form $$A u = b$$ for $$-u'' + u = 0, \; u(0) = 1, \; u(1) = 2$$ with $$N = 3$$ ($$h = 1/3$$).

<details markdown="1">
<summary>Suggested Solution</summary>

$$\begin{pmatrix} 19 & -9 \\ -9 & 19 \end{pmatrix} \begin{pmatrix} u_1 \\ u_2 \end{pmatrix} = \begin{pmatrix} 9 \\ 18 \end{pmatrix}$$.

</details>

**Exercise 3 (Tier 3 — Grid Péclet condition).** For $$-\epsilon u'' + u' = 0$$ ($$\epsilon > 0$$), apply Theorem 3.3 to find the step condition $$h < 2\epsilon$$ for diagonal dominance and explain what happens if $$h > 2\epsilon$$.

<details markdown="1">
<summary>Suggested Solution</summary>

With $$p = 1/\epsilon$$, $$\frac{h}{2}\lvert p \rvert < 1 \iff h < 2\epsilon$$. For $$h > 2\epsilon$$, off-diagonal signs flip and central differences produce nonphysical oscillations (requiring mesh refinement or upwind differencing).

</details>

**Exercise 4 (Tier 4 — Ghost node for Neumann boundary).** Write the second-order FDM equation at $$i = 0$$ for $$-u'' + u = x$$ on $$[0, 1]$$ with $$u'(0) = 1$$ and $$u(1) = 0$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Substituting $$u_{-1} = u_1 - 2h$$ into $$\frac{-u_{-1} + 2u_0 - u_1}{h^2} + u_0 = 0$$ yields $$\left(\frac{2}{h^2} + 1\right) u_0 - \frac{2}{h^2} u_1 = -\frac{2}{h}$$.

</details>

**Exercise 5 (Tier 5 — Shooting vs. FDM on a stiff BVP).** Solve $$u'' - 400 u = -400, \; u(0) = u(1) = 0$$ in Python by (a) single shooting with `solve_ivp` and (b) tridiagonal FDM (`scipy.linalg.solve_banded`) with $$N = 100$$. Compare accuracy and explain why shooting struggles with $$e^{20} \approx 4.85 \times 10^8$$.

## Summary

- BVPs specify conditions at both endpoints, preventing direct IVP marching.
- Shooting converts BVPs into 1D root-finding for $$u'(a)$$, but amplifies errors exponentially when growing homogeneous modes exist.
- Finite differences solve all interior nodes simultaneously via an $$O(N)$$ tridiagonal system with $$O(h^2)$$ accuracy and symmetric stability.
- Ghost nodes preserve $$O(h^2)$$ accuracy for Neumann derivative boundary conditions.
