---
layout: post
title: "Stiff ODEs, Implicit Euler, BDF, and Symplectic Integrators"
chapter: '08'
order: 5
lang: en
categories:
- chapter08
lesson_type: required
excerpt: "Regions of absolute stability, why stiff ODEs trap explicit methods at tiny steps, A- and L-stability of implicit Euler, trapezoidal rule, BDF schemes, and Störmer–Verlet symplectic integrators."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Define and sketch **regions of absolute stability** from Dahlquist's test equation $$y' = \lambda y$$.
- Diagnose **stiff ODEs** from Jacobian eigenvalues and explain why stability—not accuracy—restricts explicit methods.
- Apply **implicit Euler** (A- and L-stable), the **trapezoidal rule** (A-stable), and **BDF** (Backward Differentiation Formulas) paired with Newton's method for stiff nonlinear systems.
- Contrast dissipative stiff systems with conservative Hamiltonian dynamics, and use **Velocity Verlet** (symplectic) to keep energy bounded over millions of periods.

</div>

## 1. Opening Problem

Consider the deceptively tame linear ODE

$$y'(t) = -1000\left(y(t) - \cos t\right) - \sin t, \qquad y(0) = 1, \qquad t \in [0, 1].$$

Its exact solution is simply $$y(t) = \cos t$$—completely smooth! Yet running fourth-order RK4 with $$h = 0.005$$ (200 steps on $$[0, 1]$$) **explodes to $$10^{40}$$**. To stay stable, RK4 is forced below $$h \approx 0.00278$$ (over 360 steps) just to trace $$\cos t$$.

Meanwhile, first-order **implicit Euler** with a step 20 times larger ($$h = 0.05$$) remains rock-solid and tracks $$\cos t$$ smoothly. This is the hallmark of a **stiff ODE**: explicit step sizes are dictated by **stability**, not by accuracy.

## 2. Intuition and Exploration

Stiffness arises whenever a system mixes vastly separated time scales—such as a chemical reaction where fast radicals decay in $$10^{-6}$$ s while bulk concentrations evolve over $$10$$ s. Even after the fast transient $$e^{-1000 t}$$ has vanished, its eigenvalue $$\lambda = -1000$$ remains in the Jacobian. Any roundoff noise excites that fast mode; if $$h\lambda$$ lies outside an explicit method's stability region, noise amplifies exponentially instead of decaying.

**Implicit methods** (implicit Euler, trapezoidal, BDF, Radau) cover the entire left half-plane $$\operatorname{Re}(z) \le 0$$ (**A-stability**), damping fast modes for **any** $$h > 0$$ so step sizes follow only the slow solution.

Conversely, frictionless Hamiltonian systems (planetary orbits, molecular vibrations) have purely imaginary eigenvalues $$\lambda = \pm i\omega$$ and must conserve energy forever. Implicit Euler artificially damps energy (planets spiral into the Sun) while explicit Euler pumps energy (planets escape). Here, **symplectic integrators** like Störmer–Verlet are the right tool.

## 3. Formal Definitions and Main Results

**Definition 3.1 (Dahlquist Test Equation and Stability Region).** Applying a one-step method with step $$h$$ to $$y' = \lambda y$$ ($$z = h\lambda \in \mathbb{C}$$) yields $$y_{n+1} = R(z) y_n$$. The **region of absolute stability** is

$$\mathcal{S} = \{ z \in \mathbb{C} : \lvert R(z) \rvert \le 1 \}.$$

- **Explicit Euler:** $$R(z) = 1 + z$$ (disk centered at $$-1$$, radius $$1$$; real interval $$[-2, 0]$$).
- **RK4:** $$R(z) = 1 + z + \frac{z^2}{2} + \frac{z^3}{6} + \frac{z^4}{24}$$ (real interval $$[-2.785, 0]$$).
- **Implicit Euler ($$y_{n+1} = y_n + h f(t_{n+1}, y_{n+1})$$):** $$R(z) = \frac{1}{1 - z}$$ (exterior of the disk centered at $$+1$$ of radius $$1$$—contains all of $$\operatorname{Re}(z) \le 0$$).
- **Trapezoidal rule ($$y_{n+1} = y_n + \frac{h}{2}(f_n + f_{n+1})$$):** $$R(z) = \frac{1 + z/2}{1 - z/2}$$ (exact left half-plane $$\operatorname{Re}(z) \le 0$$).

**Definition 3.2 (A-Stability and L-Stability).**
- A method is **A-stable** if $$\{z \in \mathbb{C} : \operatorname{Re}(z) \le 0\} \subseteq \mathcal{S}$$.
- An A-stable method is **L-stable** if $$\lim_{\operatorname{Re}(z) \to -\infty} R(z) = 0$$.

Implicit Euler is **L-stable** (strongly damping ultra-stiff modes), whereas the trapezoidal rule is only A-stable because $$\lim_{z \to -\infty} R(z) = -1$$, which can produce slowly decaying sign-flipping oscillations.

**Theorem 3.3 (Second Dahlquist Barrier and BDF Family).** No A-stable linear multistep method can exceed order $$p = 2$$ (and the trapezoidal rule has the smallest error constant among order-2 A-stable LMMs).

For high-order stiff integration, Gear's **Backward Differentiation Formulas (BDF)** are $$A(\alpha)$$-stable (covering the entire negative real axis plus a wide wedge):
- **BDF1 (Implicit Euler):** $$y_{n+1} - y_n = h f_{n+1}$$.
- **BDF2 (order 2, A- and L-stable):** $$3 y_{n+1} - 4 y_n + y_{n-1} = 2h f_{n+1}$$.
- **BDF3 (order 3):** $$11 y_{n+1} - 18 y_n + 9 y_{n-1} - 2 y_{n-2} = 6h f_{n+1}$$.
(BDF7 and higher are zero-unstable, so production codes use BDF1–BDF6.)

**Proposition 3.4 (Velocity Verlet Symplectic Integrator).** For Hamiltonian systems $$q' = p, \; p' = -\nabla V(q)$$:

$$p_{n+1/2} = p_n - \frac{h}{2}\nabla V(q_n), \qquad q_{n+1} = q_n + h p_{n+1/2}, \qquad p_{n+1} = p_{n+1/2} - \frac{h}{2}\nabla V(q_{n+1}).$$

Velocity Verlet is second-order, time-reversible, and **symplectic** (preserves phase-space volume). Energy $$H(q, p)$$ oscillates within $$O(h^2)$$ of its initial value with **zero secular drift** over millions of periods.

## 4. Worked Examples and Computation

**Example 4.1 (Implicit Euler on the stiff opening problem).** With $$h = 0.05$$ ($$h\lambda = -50$$), solving $$y_{n+1} = y_n + h[-1000(y_{n+1} - \cos t_{n+1}) - \sin t_{n+1}]$$ yields

$$y_{n+1} = \frac{y_n + 1000 h \cos t_{n+1} - h \sin t_{n+1}}{1 + 1000 h}.$$

At $$t_1 = 0.05$$, $$y_1 \approx 0.99870$$, closely tracking $$\cos(0.05) \approx 0.99875$$ with zero instability.

**Example 4.2 (Modified Newton for nonlinear stiff steps).** Each implicit Euler step solves $$G(u) = u - y_n - h f(t_{n+1}, u) = 0$$ using Newton's method with Jacobian $$I - h J_f$$. Reusing the LU factorization of $$I - h J_f$$ across several steps (Modified Newton) makes implicit steps fast while converging in 1–2 iterations from $$u^{(0)} = y_n$$.

## 5. Applications

- **Circuit simulation (SPICE) and chemical kinetics (Robertson problem):** Time-scale ratios of $$10^8$$ make BDF (`solve_ivp(..., method='BDF')`, MATLAB `ode15s`) and Radau IIA (`method='Radau'`) indispensable.
- **Molecular dynamics (GROMACS, LAMMPS) and long-term astronomy:** Velocity Verlet preserves energy and angular momentum over billions of steps at one force evaluation per step.
- **Practical solver guide:** Non-stiff $$\to$$ `RK45`; stiff $$\to$$ `BDF` or `Radau`; long-term conservative Hamiltonian $$\to$$ `Velocity Verlet`.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Stability step limit).** A linear system $$y' = Ay$$ has eigenvalues $$\lambda_1 = -1$$ and $$\lambda_2 = -500$$. Find the largest stable step $$h$$ for (a) explicit Euler and (b) RK4, and state the stiffness ratio.

<details markdown="1">
<summary>Suggested Solution</summary>

Stiffness ratio: $$\lvert \lambda_2 / \lambda_1 \rvert = 500$$. Explicit Euler requires $$h \le 2/500 = 0.004$$; RK4 requires $$h \le 2.785/500 \approx 0.00557$$.

</details>

**Exercise 2 (Tier 2 — A-stable vs. L-stable behavior).** For $$y' = -1000 y, \; y(0) = 1$$ with $$h = 0.1$$ ($$z = -100$$), compute $$y_1, y_2, y_3$$ using (a) implicit Euler and (b) the trapezoidal rule.

<details markdown="1">
<summary>Suggested Solution</summary>

- Implicit Euler: $$R(-100) = 1/101 \approx 0.0099 \implies y_1 = 0.0099, y_2 = 9.8 \times 10^{-5}, y_3 = 9.7 \times 10^{-7}$$.
- Trapezoidal: $$R(-100) = -49/51 \approx -0.9608 \implies y_1 = -0.961, y_2 = 0.923, y_3 = -0.887$$ (bounded but oscillating due to lack of L-stability).

</details>

**Exercise 3 (Tier 3 — Order and L-stability of BDF2).** Use Taylor expansions around $$t_{n+1}$$ to show $$3y_{n+1} - 4y_n + y_{n-1} = 2h f_{n+1}$$ has truncation error $$O(h^2)$$ and verify that its characteristic roots tend to $$0$$ as $$z \to -\infty$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Expanding $$y_n$$ and $$y_{n-1}$$ cancels the $$y, y''$$ terms and matches $$2h y'$$ with leading residual $$-\frac{2}{3} h^3 y'''$$, giving $$\tau_n = O(h^2)$$. Dividing $$(3 - 2z) r^2 - 4r + 1 = 0$$ by $$z \to -\infty$$ leaves $$-2r^2 = 0 \implies r \to 0$$ (L-stable).

</details>

**Exercise 4 (Tier 4 — Symplectic property of Velocity Verlet).** For the harmonic oscillator $$q' = p, \; p' = -q$$ with $$0 < h < 2$$, show that the Velocity Verlet update matrix $$M(h)$$ satisfies $$\det M(h) = 1$$ and has unit-modulus eigenvalues.

<details markdown="1">
<summary>Suggested Solution</summary>

$$M(h) = \begin{pmatrix} 1 - h^2/2 & h \\ -h(1 - h^2/4) & 1 - h^2/2 \end{pmatrix}$$ satisfies $$\det M(h) = (1 - h^2/2)^2 + h^2(1 - h^2/4) = 1$$. For $$0 < h < 2$$, $$\lvert \operatorname{tr} M(h) \rvert = \lvert 2 - h^2 \rvert < 2$$, so eigenvalues are complex conjugates on the unit circle.

</details>

**Exercise 5 (Tier 5 — Robertson stiff chemical kinetics).** Solve the Robertson system $$y_1' = -0.04 y_1 + 10^4 y_2 y_3$$, $$y_2' = 0.04 y_1 - 10^4 y_2 y_3 - 3\times 10^7 y_2^2$$, $$y_3' = 3\times 10^7 y_2^2$$ from $$(1, 0, 0)^T$$ on $$[0, 10^5]$$ using `solve_ivp` with `'RK45'` vs. `'BDF'` and compare function evaluations and runtime.

## Summary

- Stiff ODEs mix widely separated time scales, locking explicit methods to tiny steps set by absolute stability rather than accuracy.
- Implicit methods (implicit Euler, trapezoidal, BDF1–BDF6, Radau) achieve A- or L-stability, allowing large steps governed solely by smooth solution accuracy.
- Nonlinear implicit steps are solved cheaply via Modified Newton with reused LU factorizations.
- For long-term conservative Hamiltonian dynamics, symplectic integrators (Velocity Verlet) preserve phase-space area and prevent secular energy drift.
