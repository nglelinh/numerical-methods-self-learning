---
layout: post
title: "1D Heat Equation: FTCS, Crank–Nicolson, and Von Neumann Stability"
chapter: '09'
order: 3
lang: en
categories:
- chapter09
lesson_type: required
excerpt: "Classifying PDEs (parabolic, hyperbolic, elliptic), the explicit FTCS scheme and its strict r <= 1/2 limit, Von Neumann stability analysis, Lax equivalence, and unconditionally stable Crank–Nicolson."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Classify linear second-order PDEs into **parabolic** (heat), **hyperbolic** (wave), and **elliptic** (Laplace/Poisson) types.
- Formulate explicit **FTCS** (Forward-Time Central-Space) and prove its stability restriction $$r = \frac{\alpha \Delta t}{(\Delta x)^2} \le \frac{1}{2}$$ via **Von Neumann stability analysis**.
- Implement unconditionally stable, second-order **Crank–Nicolson** ($$O(\Delta t^2 + \Delta x^2)$$) by solving an $$O(N)$$ tridiagonal system at each time step.
- State the **Lax Equivalence Theorem** connecting consistency, stability, and convergence for linear evolution PDEs.

</div>

## 1. Opening Problem

A unit-length metal rod with thermal diffusivity $$\alpha > 0$$, initial temperature $$u(x, 0) = u_0(x)$$, and ends fixed at $$0^\circ\text{C}$$ evolves under the **1D heat equation** (a parabolic PDE):

$$\frac{\partial u}{\partial t} = \alpha \frac{\partial^2 u}{\partial x^2}, \qquad x \in (0, 1), \; t > 0, \qquad u(0, t) = u(1, t) = 0.$$

Discretizing with forward differences in time and central differences in space (**FTCS**) gives:

$$u_j^{n+1} = u_j^n + r\left(u_{j-1}^n - 2u_j^n + u_{j+1}^n\right), \qquad r = \frac{\alpha \Delta t}{(\Delta x)^2}.$$

At $$r = 0.49$$, the numerical temperature decays smoothly. At $$r = 0.51$$, sawtooth oscillations explode to $$10^{12}$$ within 30 steps! Worse still, $$r \le 1/2$$ forces $$\Delta t \le (\Delta x)^2 / (2\alpha)$$: refining $$\Delta x$$ by 10 cuts $$\Delta t$$ by **100** (1,000x total work). How do we break this quadratic time-step bottleneck?

## 2. Intuition and Exploration

Rewrite FTCS as a weighted average:

$$u_j^{n+1} = r u_{j-1}^n + (1 - 2r) u_j^n + r u_{j+1}^n.$$

For $$0 < r \le 1/2$$, all three weights are nonnegative and sum to $$1$$, enforcing a discrete maximum principle. For $$r > 1/2$$, the center weight $$1 - 2r$$ turns negative, multiplying the highest-frequency sawtooth $$(-1)^j$$ by $$1 - 4r < -1$$ every step!

Via the Method of Lines (Chapter 8), spatial discretization yields a **stiff linear ODE system** $$U'(t) = \frac{\alpha}{(\Delta x)^2} L U(t)$$ whose most negative eigenvalue is $$-4\alpha/(\Delta x)^2$$. Replacing explicit Euler (FTCS) with **implicit Euler (BTCS)** or the **trapezoidal rule (Crank–Nicolson)** restores unconditional stability for any $$\Delta t > 0$$.

## 3. Formal Definitions and Main Results

**Theorem 3.1 (Von Neumann Stability Analysis).** Substitute a single Fourier mode $$u_j^n = G^n e^{i k j \Delta x}$$ (with $$\theta = k \Delta x \in [-\pi, \pi]$$) into a linear difference scheme. The scheme is Von Neumann stable if and only if the **amplification factor** satisfies

$$\lvert G(\theta) \rvert \le 1 \qquad \forall \theta \in [-\pi, \pi].$$

For the 1D heat equation with $$r = \frac{\alpha \Delta t}{(\Delta x)^2}$$:

1. **FTCS (explicit, $$O(\Delta t + \Delta x^2)$$):**
   $$G(\theta) = 1 - 4r \sin^2\left(\frac{\theta}{2}\right) \implies \text{stable iff } r \le \frac{1}{2}.$$
2. **BTCS (implicit Euler, $$O(\Delta t + \Delta x^2)$$):**
   $$G(\theta) = \frac{1}{1 + 4r \sin^2(\theta/2)} \in (0, 1] \implies \text{unconditionally stable.}$$
3. **Crank–Nicolson (implicit, $$O(\Delta t^2 + \Delta x^2)$$):**
   $$u_j^{n+1} - \frac{r}{2}\left(u_{j-1}^{n+1} - 2u_j^{n+1} + u_{j+1}^{n+1}\right) = u_j^n + \frac{r}{2}\left(u_{j-1}^n - 2u_j^n + u_{j+1}^n\right),$$
   with amplification factor
   $$G(\theta) = \frac{1 - 2r \sin^2(\theta/2)}{1 + 2r \sin^2(\theta/2)}, \qquad \lvert G(\theta) \rvert \le 1 \quad \forall r > 0.$$

**Theorem 3.2 (Lax Equivalence Theorem).** For a well-posed linear evolution PDE, a consistent finite-difference scheme is **convergent** as $$\Delta t, \Delta x \to 0$$ if and only if it is **stable**.

*Cost of Crank–Nicolson:* Because the SPD tridiagonal matrix $$I - \frac{r}{2} L$$ is constant in time, factoring it once lets every time step run in $$O(N)$$ operations—the same per-step cost as FTCS, while allowing $$\Delta t \sim \Delta x$$!

## 4. Worked Examples and Computation

**Example 4.1 (Sawtooth mode $$\theta = \pi$$).** At $$\theta = \pi$$:
- FTCS at $$r = 0.51$$ gives $$G(\pi) = -1.04$$, growing to $$(-1.04)^{100} \approx 50.5$$ in 100 steps.
- Crank–Nicolson at $$r = 10$$ gives $$G(\pi) = -19/21 \approx -0.905$$: stable, though discontinuous initial data can trigger slowly damped oscillations (just like the ODE trapezoidal rule in Lesson 08_05). Taking two small BTCS startup steps (**Rannacher smoothing**) eliminates this artifact cleanly.

**Example 4.2 (Crank–Nicolson matrix for $$N = 4, \; r = 1$$).**

$$\begin{pmatrix} 2 & -0.5 & 0 \\ -0.5 & 2 & -0.5 \\ 0 & -0.5 & 2 \end{pmatrix} \begin{pmatrix} u_1^{n+1} \\ u_2^{n+1} \\ u_3^{n+1} \end{pmatrix} = \begin{pmatrix} 0 & 0.5 & 0 \\ 0.5 & 0 & 0.5 \\ 0 & 0.5 & 0 \end{pmatrix} \begin{pmatrix} u_1^n \\ u_2^n \\ u_3^n \end{pmatrix}.$$

## 5. Applications

- **Black–Scholes option pricing:** Under log-price coordinates, the Black–Scholes PDE reduces directly to the backward 1D heat equation, solved in quantitative finance via Crank–Nicolson with Rannacher smoothing at the payoff kink $$\max(S - K, 0)$$.
- **Thermal and semiconductor engineering:** Modeling battery thermal runaway, microchip cooling, and dopant diffusion.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Maximum FTCS step).** For $$u_t = 0.02 u_{xx}$$ on $$[0, 1]$$ with $$N = 50$$ ($$\Delta x = 0.02$$), find $$\Delta t_{\max}$$ for FTCS stability. How does it change at $$N = 100$$?

<details markdown="1">
<summary>Suggested Solution</summary>

$$\Delta t_{\max} = \frac{(0.02)^2}{2(0.02)} = 0.01$$. At $$N = 100$$, $$\Delta t_{\max}$$ drops fourfold to $$0.0025$$.

</details>

**Exercise 2 (Tier 2 — Discrete maximum principle for BTCS).** Prove that BTCS $$(1 + 2r) u_j^{n+1} - r(u_{j-1}^{n+1} + u_{j+1}^{n+1}) = u_j^n$$ satisfies $$\max_j \lvert u_j^{n+1} \rvert \le \max_j \lvert u_j^n \rvert$$ for all $$r > 0$$.

<details markdown="1">
<summary>Suggested Solution</summary>

At the index $$m$$ maximizing $$\lvert u_j^{n+1} \rvert$$, $$(1 + 2r)\lvert u_m^{n+1} \rvert \le \lvert u_m^n \rvert + 2r\lvert u_m^{n+1} \rvert \implies \lvert u_m^{n+1} \rvert \le \lvert u_m^n \rvert$$.

</details>

**Exercise 3 (Tier 3 — Stability of the $$\sigma$$-method).** Show via Von Neumann analysis that $$\frac{u_j^{n+1} - u_j^n}{\Delta t} = \alpha[\sigma D_0^2 u_j^{n+1} + (1-\sigma) D_0^2 u_j^n]$$ is unconditionally stable iff $$\sigma \ge 1/2$$, and requires $$r \le \frac{1}{2(1-2\sigma)}$$ for $$0 \le \sigma < 1/2$$.

<details markdown="1">
<summary>Suggested Solution</summary>

With $$s = 4r \sin^2(\theta/2) \ge 0$$, $$G = \frac{1 - (1-\sigma)s}{1 + \sigma s} \ge -1 \iff (1 - 2\sigma)s \le 2$$. This holds for all $$s \ge 0$$ iff $$\sigma \ge 1/2$$; otherwise $$s = 4r$$ gives $$r \le \frac{1}{2(1-2\sigma)}$$.

</details>

**Exercise 4 (Tier 4 — Second-order accuracy of Crank–Nicolson).** Explain why expanding Crank–Nicolson in Taylor series around the midpoint $$(x_j, t_{n+1/2})$$ proves truncation error $$O(\Delta t^2 + \Delta x^2)$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Around $$t_{n+1/2}$$, both the time difference $$\frac{u^{n+1}-u^n}{\Delta t}$$ and the averaged spatial difference $$\frac{1}{2}(D_0^2 u^{n+1} + D_0^2 u^n)$$ are symmetric central approximations, cancelling odd-order errors to leave $$O(\Delta t^2 + \Delta x^2)$$.

</details>

**Exercise 5 (Tier 5 — FTCS vs. Crank–Nicolson experiment).** Solve $$u_t = u_{xx}$$ on $$[0, 1]$$ with $$u(x, 0) = \sin(\pi x)$$ and zero boundaries to $$T = 0.5$$ in Python. Observe FTCS stability at $$r = 0.49$$ vs. blowup at $$r = 0.51$$, and verify $$O(\Delta x^2)$$ convergence of Crank–Nicolson at $$r = 5$$.

## Summary

- Spatial discretization of the 1D heat equation creates a stiff ODE system with eigenvalues down to $$-4\alpha/(\Delta x)^2$$.
- Von Neumann analysis tests Fourier modes $$G^n e^{ikj\Delta x}$$ and requires $$\lvert G(\theta) \rvert \le 1$$.
- FTCS requires $$r = \frac{\alpha \Delta t}{(\Delta x)^2} \le \frac{1}{2}$$; BTCS and Crank–Nicolson are unconditionally stable.
- Crank–Nicolson achieves $$O(\Delta t^2 + \Delta x^2)$$ accuracy at $$O(N)$$ cost per step via a constant SPD tridiagonal solve.
