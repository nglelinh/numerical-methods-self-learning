---
layout: post
title: "Runge–Kutta Methods: RK2, RK4, and Butcher Tableaux"
chapter: '08'
order: 2
lang: en
categories:
- chapter08
lesson_type: required
excerpt: "Achieving high-order accuracy without analytic derivatives of f: Heun, midpoint, classical fourth-order RK4, Butcher tableaux, and Butcher barriers."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Derive the one-parameter family of second-order Runge–Kutta methods (Heun, midpoint, Ralston) by matching Taylor expansions to $$O(h^2)$$.
- Implement classical fourth-order Runge–Kutta (RK4) for scalar and vector ODE systems.
- Read and construct **Butcher tableaux** for explicit Runge–Kutta schemes and verify low-order conditions.
- Compare accuracy per function evaluation between explicit Euler and RK4.

</div>

## 1. Opening Problem

Solving $$y' = y, \; y(0) = 1$$ at $$t = 1$$ with explicit Euler at $$h = 0.1$$ (10 evaluations of $$f$$) left a large error of $$1.25 \times 10^{-1}$$. Taylor-series methods can raise the order, but they require differentiating $$f(t, y)$$ analytically ($$y'' = f_t + f_y f$$, etc.)—untenable for complex nonlinear systems.

Carl Runge (1895) and Wilhelm Kutta (1901) found how to match high-order Taylor expansions **using only evaluations of $$f(t, y)$$ itself at intermediate stages within $$[t_n, t_{n+1}]$$**.

On $$y' = y, \; y(0) = 1$$ at $$t = 1$$:
- At $$h = 0.5$$ (2 steps, 8 evaluations of $$f$$), classical RK4 produces $$2.7173461914$$, error $$9.36 \times 10^{-4}$$—over 130 times more accurate than 10-step Euler!
- At $$h = 0.1$$ (10 steps, 40 evaluations), RK4 reaches $$2.7182797441$$, error $$2.08 \times 10^{-6}$$.

## 2. Intuition and Exploration

Explicit Euler approximates the exact integral

$$y(t_{n+1}) - y(t_n) = \int_{t_n}^{t_{n+1}} f(t, y(t))\, dt$$

by a left-endpoint rectangle rule. Replacing that rectangle rule with the quadrature rules of Chapter 7 immediately suggests higher-order schemes:
- **Trapezoidal rule** (averaging left slope and an Euler-predicted right slope) gives **Heun's method (RK2)**: $$k_1 = f(t_n, y_n)$$, $$k_2 = f(t_n + h, y_n + h k_1)$$, $$y_{n+1} = y_n + \frac{h}{2}(k_1 + k_2)$$.
- **Midpoint rule** (stepping halfway with Euler and sampling the midpoint slope) gives the **explicit midpoint method (RK2)**: $$k_2 = f(t_n + \frac{h}{2}, y_n + \frac{h}{2} k_1)$$, $$y_{n+1} = y_n + h k_2$$.
- **Simpson's 1/3 rule** with two independent midpoint slope estimates yields **classical RK4** with weights $$(1/6, 2/6, 2/6, 1/6)$$.

## 3. Formal Definitions and Main Results

**Definition 3.1 (Explicit $$s$$-Stage Runge–Kutta Method and Butcher Tableau).** An explicit $$s$$-stage RK method computes

$$k_i = f\left(t_n + c_i h, \; y_n + h \sum_{j=1}^{i-1} a_{ij} k_j\right), \qquad i = 1, \dots, s,$$

$$y_{n+1} = y_n + h \sum_{i=1}^{s} b_i k_i.$$

Its coefficients are summarized in a **Butcher tableau** consisting of the strictly lower-triangular matrix $$A = (a_{ij})$$, nodes $$c_i = \sum_{j=1}^{i-1} a_{ij}$$, and weights $$b = (b_1, \dots, b_s)^T$$.

**Theorem 3.2 (Order Conditions for RK2).** A 2-stage explicit RK method achieves global order 2 ($$O(h^2)$$) if and only if

$$b_1 + b_2 = 1, \qquad b_2 c_2 = \frac{1}{2}, \qquad b_2 a_{21} = \frac{1}{2}.$$

*Proof.* Matching the 2D Taylor expansion of $$k_2 = f + c_2 h f_t + a_{21} h f_y f + O(h^2)$$ inside $$y_n + h(b_1 k_1 + b_2 k_2)$$ against $$y(t_n + h) = y(t_n) + h f + \frac{h^2}{2}(f_t + f_y f) + O(h^3)$$ gives the three equations directly. Famous members:
- **Heun ($$c_2 = 1$$):** $$b_1 = b_2 = 1/2, \; a_{21} = 1$$.
- **Midpoint ($$c_2 = 1/2$$):** $$b_1 = 0, \; b_2 = 1, \; a_{21} = 1/2$$.
- **Ralston ($$c_2 = 2/3$$):** $$b_1 = 1/4, \; b_2 = 3/4, \; a_{21} = 2/3$$ (minimizes the third-order error bound).

**Definition 3.3 (Classical Fourth-Order Runge–Kutta — RK4).**

$$k_1 = f(t_n, y_n),$$

$$k_2 = f\left(t_n + \frac{h}{2}, \; y_n + \frac{h}{2} k_1\right),$$

$$k_3 = f\left(t_n + \frac{h}{2}, \; y_n + \frac{h}{2} k_2\right),$$

$$k_4 = f\left(t_n + h, \; y_n + h k_3\right),$$

$$y_{n+1} = y_n + \frac{h}{6}\left(k_1 + 2k_2 + 2k_3 + k_4\right).$$

RK4 has local truncation error $$O(h^4)$$ and global error $$O(h^4)$$. When $$f$$ depends only on $$t$$, $$k_2 = k_3$$ and RK4 reduces identically to Simpson's 1/3 rule.

**Proposition 3.4 (Butcher Barriers).** For every order $$p \le 4$$, an explicit RK method exists with $$s = p$$ stages. Beyond $$p = 4$$, extra stages are unavoidable: order 5 requires $$s \ge 6$$, order 6 requires $$s \ge 7$$, and order 8 requires $$s \ge 11$$. That is why RK4 remains the classic sweet spot of simplicity and power.

## 4. Worked Examples and Computation

**Example 4.1 (Explicit Euler vs. RK4 on $$y' = y, \; y(0) = 1$$ at $$t = 1$$).** Exact value: $$e \approx 2.7182818285$$.

| Step $$h$$ | Euler error | RK4 error | RK4 error reduction |
| :--- | :--- | :--- | :--- |
| $$0.5$$ | $$4.68 \times 10^{-1}$$ | $$9.36 \times 10^{-4}$$ | — |
| $$0.25$$ | $$2.77 \times 10^{-1}$$ | $$7.19 \times 10^{-5}$$ | $$13.0$$ (approaching $$2^4 = 16$$) |
| $$0.1$$ | $$1.25 \times 10^{-1}$$ | $$2.08 \times 10^{-6}$$ | $$34.5$$ (near $$(2.5)^4 = 39.1$$) |

For the same 40 evaluations of $$f$$, Euler ($$h = 0.025$$) gives error $$\approx 3.3 \times 10^{-2}$$, whereas RK4 ($$h = 0.1$$) gives $$2.08 \times 10^{-6}$$—over **15,000 times** more accurate.

**Example 4.2 (One step of RK4 on $$y' = y$$).** Starting from $$y_0 = 1$$: $$k_1 = 1$$, $$k_2 = 1 + \frac{h}{2}$$, $$k_3 = 1 + \frac{h}{2} + \frac{h^2}{4}$$, $$k_4 = 1 + h + \frac{h^2}{2} + \frac{h^3}{4}$$, yielding

$$y_1 = 1 + h + \frac{h^2}{2} + \frac{h^3}{6} + \frac{h^4}{24},$$

matching the Taylor polynomial of $$e^h$$ through degree 4.

## 5. Applications

- **Aerospace trajectories and classical mechanics:** For non-stiff systems of Newton's equations, RK4 (and adaptive RK45/DOPRI5 in Lesson 08_03) is the standard workhorse.
- **Epidemiology (SIR/SEIR) and systems biology:** Smooth nonlinear compartment models reach 6–10 digits of accuracy rapidly with RK4.
- **Method of Lines for PDEs:** Discretizing spatial derivatives first produces a large ODE system $$u'(t) = Lu(t)$$ that is routinely marched in time with RK4.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Hand Heun step).** Approximate $$y(0.2)$$ for $$y' = t + y, \; y(0) = 1$$ in one step ($$h = 0.2$$) using Heun's method and compare with $$y(t) = 2e^t - t - 1$$.

<details markdown="1">
<summary>Suggested Solution</summary>

$$k_1 = 1$$, Euler prediction $$1.2$$, $$k_2 = 0.2 + 1.2 = 1.4$$, so $$y_1 = 1 + 0.1(1 + 1.4) = 1.24$$. Exact $$y(0.2) \approx 1.242806$$; error $$2.81 \times 10^{-3}$$.

</details>

**Exercise 2 (Tier 2 — Ralston's method).** Verify that Ralston's parameters ($$c_2 = 2/3, \; a_{21} = 2/3, \; b_1 = 1/4, \; b_2 = 3/4$$) satisfy all three RK2 order conditions.

<details markdown="1">
<summary>Suggested Solution</summary>

$$b_1 + b_2 = 1$$, $$b_2 c_2 = (3/4)(2/3) = 1/2$$, and $$b_2 a_{21} = (3/4)(2/3) = 1/2$$.

</details>

**Exercise 3 (Tier 3 — Stability polynomial of RK4).** Show that on $$y' = \lambda y$$, one step of RK4 gives $$y_{n+1} = R(h\lambda) y_n$$ with $$R(z) = 1 + z + \frac{z^2}{2} + \frac{z^3}{6} + \frac{z^4}{24}$$, and check stability at $$z = -2.5$$ and $$z = -3.0$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Evaluating $$k_1, \dots, k_4$$ sequentially with $$z = h\lambda$$ yields $$R(z)$$. At $$z = -2.5$$, $$R(-2.5) \approx 0.6484$$ (stable, $$\lvert R \rvert < 1$$); at $$z = -3.0$$, $$R(-3.0) = 1.375 > 1$$ (unstable; real stability boundary is $$z \approx -2.785$$).

</details>

**Exercise 4 (Tier 4 — Time-reversibility test).** Check on $$y' = y$$ whether RK4 is time-reversible (i.e., taking step $$+h$$ followed by step $$-h$$ returns exactly to $$y_0$$).

<details markdown="1">
<summary>Suggested Solution</summary>

$$R(h) R(-h) = 1 - \frac{h^6}{72} + \frac{h^8}{576} \neq 1$$, so RK4 is not time-symmetric (though the discrepancy is tiny, $$O(h^6)$$).

</details>

**Exercise 5 (Tier 5 — Lotka–Volterra predator–prey system).** Implement Euler, Heun, and RK4 in Python for $$x' = 1.1x - 0.4xy, \; y' = 0.1xy - 0.4y$$ with $$x(0) = y(0) = 10$$ on $$[0, 50]$$ using $$h = 0.1$$. Plot phase portraits $$(x(t), y(t))$$ and compare how well each method preserves the closed periodic orbit.

## Summary

- Runge–Kutta methods reach high order without analytic derivatives of $$f$$ by combining multiple stage slopes inside each step.
- RK2 (Heun, midpoint, Ralston) uses 2 stages for $$O(h^2)$$ accuracy; classical RK4 uses 4 stages for $$O(h^4)$$ accuracy.
- Butcher tableaux encode all RK methods compactly via $$(A, b, c)$$.
- By the Butcher barriers, $$p = 4$$ is the highest order achievable with $$s = p$$ explicit stages.
