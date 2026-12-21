---
layout: post
title: "Wave Equation, the CFL Condition, and the 2D Laplace Equation"
chapter: '09'
order: 4
lang: en
categories:
- chapter09
lesson_type: required
excerpt: "Explicit second-order scheme for the 1D wave equation, geometric meaning of the Courant–Friedrichs–Lewy (CFL) condition, the 5-point stencil for 2D Poisson/Laplace, and sparse iterative solves."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Formulate the explicit second-order central scheme for the 1D wave equation (hyperbolic PDE) with a second-order startup step $$u_j^1$$.
- State and explain the physical-geometric meaning of the **CFL condition** ($$c \frac{\Delta t}{\Delta x} \le 1$$): the numerical domain of dependence must contain the physical domain of dependence.
- Discretize the **2D Laplace / Poisson equation** (elliptic PDE) with the **5-point stencil** into a sparse block-tridiagonal SPD linear system.
- Explain why large 2D grids ($$N \times N$$ yielding $$N^2$$ unknowns) require sparse iterative solvers such as Conjugate Gradient (CG) or Multigrid instead of dense LU.

</div>

## 1. Opening Problem

A vibrating guitar string and the electrostatic potential across a rectangular circuit board represent two opposite PDE families:

1. **1D Wave equation (hyperbolic):** $$u_{tt} = c^2 u_{xx}$$, where waves propagate at finite speed $$c$$ without dissipation.
2. **2D Laplace / Poisson equation (elliptic):** $$-(u_{xx} + u_{yy}) = f(x, y)$$, where interior equilibrium depends simultaneously on the entire boundary.

The wave equation introduces the most famous stability criterion in scientific computing—the **CFL condition** (Courant–Friedrichs–Lewy, 1928)—while a $$1000 \times 1000$$ 2D Poisson grid generates $$10^6$$ coupled unknowns where sparse Conjugate Gradient (Chapter 4) becomes indispensable.

## 2. Intuition and Exploration

By d'Alembert's formula, the true wave solution at $$(x, t)$$ depends on initial data across $$[x - ct, x + ct]$$ (the **physical domain of dependence**). On a grid, an explicit stencil moves information by one cell $$\Delta x$$ per time step $$\Delta t$$, at numerical speed $$\Delta x / \Delta t$$. If $$c > \Delta x / \Delta t$$ (i.e., $$c \frac{\Delta t}{\Delta x} > 1$$), physical waves outrun the grid and the scheme is blind to data that determines the true solution—guaranteeing instability!

For the 2D Laplace equation $$u_{xx} + u_{yy} = 0$$, central differences produce the **5-point stencil**: every interior node equals the **average** of its four cardinal neighbors, the discrete counterpart of the mean-value property of harmonic functions.

## 3. Formal Definitions and Main Results

**Definition 3.1 (Explicit Central Scheme for the 1D Wave Equation).** For $$u_{tt} = c^2 u_{xx}$$ with $$u(x, 0) = f(x)$$, $$u_t(x, 0) = g(x)$$, and zero boundaries, set the Courant number $$\nu = c \frac{\Delta t}{\Delta x}$$:

$$u_j^{n+1} = 2(1 - \nu^2) u_j^n + \nu^2\left(u_{j-1}^n + u_{j+1}^n\right) - u_j^{n-1}.$$

To start at $$n = 1$$ with $$O(\Delta t^2)$$ accuracy using $$u_{tt}(x, 0) = c^2 f''(x)$$:

$$u_j^1 = u_j^0 + \Delta t \, g(x_j) + \frac{\nu^2}{2}\left(u_{j-1}^0 - 2u_j^0 + u_{j+1}^0\right).$$

**Theorem 3.2 (CFL Stability Condition).** The explicit central wave scheme has truncation error $$O(\Delta t^2 + \Delta x^2)$$ and is Von Neumann stable if and only if

$$\nu = c \frac{\Delta t}{\Delta x} \le 1.$$

Unlike the heat equation's $$\Delta t \propto (\Delta x)^2$$, here $$\Delta t \le \Delta x / c$$ scales **linearly** with $$\Delta x$$, making explicit time-stepping highly efficient. At $$\nu = 1$$, the scheme reproduces d'Alembert's solution **exactly**.

**Definition 3.3 (5-Point Stencil for 2D Poisson / Laplace).** On $$(0, 1)^2$$ with spacing $$h = 1/(N+1)$$ and interior unknowns $$u_{i,j} \approx u(ih, jh)$$ ($$1 \le i, j \le N$$):

$$\frac{4 u_{i,j} - u_{i-1,j} - u_{i+1,j} - u_{i,j-1} - u_{i,j+1}}{h^2} = f_{i,j}.$$

Ordering unknowns row-by-row gives an $$N^2 \times N^2$$ block-tridiagonal system $$A u = b$$:

$$A = \frac{1}{h^2}\left(I_N \otimes T_N + T_N \otimes I_N\right), \qquad T_N = \operatorname{tridiag}(-1, 2, -1).$$

**Theorem 3.4 (Properties and Complexity of 2D Poisson).** $$A$$ is **sparse** (at most 5 nonzeros per row), **symmetric positive definite (SPD)**, converges at $$O(h^2)$$, and has condition number

$$\kappa_2(A) = \frac{1 + \cos(\pi h)}{1 - \cos(\pi h)} \approx \frac{4}{\pi^2 h^2} = O(N^2).$$

Consequently: dense Cholesky costs $$O(N^6)$$ flops and $$O(N^4)$$ memory; Jacobi/Gauss–Seidel takes $$O(N^2)$$ iterations ($$O(N^4)$$ flops); **Conjugate Gradient (CG)** takes $$O(\sqrt{\kappa_2}) = O(N)$$ iterations ($$O(N^3)$$ flops); and **Multigrid** reaches the optimal $$O(N^2)$$ (linear in the number of unknowns).

## 4. Worked Examples and Computation

**Example 4.1 (5-point stencil on a $$2 \times 2$$ interior grid, $$h = 1/3$$).** For Laplace's equation with top edge $$u(x, 1) = 100$$ and three zero edges, ordering $$u = (u_{1,1}, u_{2,1}, u_{1,2}, u_{2,2})^T$$ gives

$$\begin{pmatrix} 4 & -1 & -1 & 0 \\ -1 & 4 & 0 & -1 \\ -1 & 0 & 4 & -1 \\ 0 & -1 & -1 & 4 \end{pmatrix} \begin{pmatrix} u_1 \\ u_2 \\ u_3 \\ u_4 \end{pmatrix} = \begin{pmatrix} 0 \\ 0 \\ 100 \\ 100 \end{pmatrix}.$$

By symmetry ($$u_1 = u_2$$, $$u_3 = u_4$$), $$3u_1 - u_3 = 0$$ and $$-u_1 + 3u_3 = 100$$, yielding $$u_1 = u_2 = 12.5$$ and $$u_3 = u_4 = 37.5$$.

**Example 4.2 (CFL limit for seismic waves).** For wave speed $$c = 3000\text{ m/s}$$ on $$\Delta x = 15\text{ m}$$, CFL requires $$\Delta t \le 15/3000 = 0.005\text{ s}$$.

## 5. Applications

- **Seismic imaging and electromagnetics (Yee FDTD):** 3D Maxwell solvers use explicit leapfrog grids governed by the 3D CFL limit $$\Delta t \le \frac{1}{c\sqrt{\Delta x^{-2} + \Delta y^{-2} + \Delta z^{-2}}}$$.
- **Poisson image editing:** Seamless cloning in photo editors solves the 2D discrete Poisson equation on pixel grids via CG or FFT.
- **Incompressible CFD:** Pressure projection steps in Navier–Stokes solvers solve massive 2D/3D Poisson systems with preconditioned CG or Multigrid.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — CFL limit).** A string with wave speed $$c = 250\text{ m/s}$$ and length $$L = 1\text{ m}$$ is split into $$N = 100$$ segments. Find $$\Delta t_{\max}$$.

<details markdown="1">
<summary>Suggested Solution</summary>

$$\Delta x = 0.01\text{ m} \implies \Delta t_{\max} = \Delta x / c = 4 \times 10^{-5}\text{ s}$$.

</details>

**Exercise 2 (Tier 2 — Discrete maximum principle).** From $$4u_{i,j} = u_{i-1,j} + u_{i+1,j} + u_{i,j-1} + u_{i,j+1}$$, prove that a nonconstant discrete harmonic function attains its maximum and minimum only on the boundary.

<details markdown="1">
<summary>Suggested Solution</summary>

Since each interior value averages its four neighbors, reaching a global extremum at an interior node forces all four neighbors to share that value; propagating across the connected grid forces $$u$$ to be constant.

</details>

**Exercise 3 (Tier 3 — Von Neumann proof of CFL).** Substitute $$u_j^n = G^n e^{ij\theta}$$ into the wave scheme and prove $$\lvert G \rvert = 1$$ for all $$\theta$$ iff $$\nu \le 1$$.

<details markdown="1">
<summary>Suggested Solution</summary>

The quadratic $$G^2 - 2(1 - 2\nu^2 \sin^2(\theta/2))G + 1 = 0$$ has roots with product $$1$$. Both roots have modulus $$1$$ iff $$\lvert 1 - 2\nu^2 \sin^2(\theta/2) \rvert \le 1 \iff \nu^2 \sin^2(\theta/2) \le 1$$ for all $$\theta$$, i.e., $$\nu \le 1$$.

</details>

**Exercise 4 (Tier 4 — Sparse vs. dense memory at $$N = 500$$).** Compare storage of a dense $$250{,}000 \times 250{,}000$$ matrix against the 5-point sparse matrix, and estimate CG iteration count from $$\kappa_2 \approx 4N^2/\pi^2$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Dense storage needs $$6.25 \times 10^{10}$$ floats (~500 GB RAM), whereas 5-point sparse storage needs only ~$$1.25 \times 10^6$$ nonzeros (~15 MB). With $$\sqrt{\kappa_2} \approx \frac{2}{\pi}(500) \approx 318$$, unpreconditioned CG converges in a few hundred to ~1,000 matrix-vector products.

</details>

**Exercise 5 (Tier 5 — 2D Poisson with `scipy.sparse.linalg.cg`).** Build the sparse 2D Poisson matrix via `scipy.sparse.kronsum` for $$N = 50, 100, 200$$ to solve $$-(u_{xx} + u_{yy}) = 2\pi^2 \sin(\pi x)\sin(\pi y)$$ with zero boundaries. Verify $$O(h^2)$$ error decay and $$O(N)$$ CG iteration scaling.

## Summary

- The explicit central scheme for the 1D wave equation is $$O(\Delta t^2 + \Delta x^2)$$ and stable iff the **CFL condition** $$c \frac{\Delta t}{\Delta x} \le 1$$ holds.
- CFL ensures the numerical domain of dependence encloses the physical domain of dependence.
- The 5-point stencil discretizes 2D Laplace/Poisson into a sparse SPD matrix of size $$N^2 \times N^2$$ with $$O(h^2)$$ accuracy and $$\kappa_2 = O(N^2)$$.
- Large 2D/3D elliptic systems require sparse storage paired with Conjugate Gradient or Multigrid.
