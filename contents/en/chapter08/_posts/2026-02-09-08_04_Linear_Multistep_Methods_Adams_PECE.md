---
layout: post
title: "Linear Multistep Methods: Adams–Bashforth, Adams–Moulton, and Predictor–Corrector"
chapter: '08'
order: 4
lang: en
categories:
- chapter08
lesson_type: required
excerpt: "Constructing multistep methods by integrating interpolating polynomials through past slopes, PECE predictor–corrector pairs, and the Dahlquist equivalence theorem (zero-stability + consistency = convergence)."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Derive explicit Adams–Bashforth and implicit Adams–Moulton formulas (orders 2–4) by integrating polynomial interpolants of past derivatives.
- Implement AB4–AM4 **Predictor–Corrector (PECE)** to achieve fourth-order accuracy with only 2 function evaluations per step.
- Test **zero-stability** (the Dahlquist root condition) and consistency for general linear multistep methods.
- Weigh the trade-offs between one-step (Runge–Kutta) and multistep (Adams) integrators.

</div>

## 1. Opening Problem

Every step of RK4 evaluates $$f(t, y)$$ **4 times**—and then discards all previous values of $$f$$ once the step finishes. When each evaluation of $$f$$ is expensive (as in N-body astrophysics or molecular simulations), throwing away computed history is costly.

**Linear multistep methods (LMMs)** reuse stored past slopes $$f_n, f_{n-1}, \dots, f_{n-k+1}$$ to reach order 4 or higher with only **1 or 2 evaluations of $$f$$ per step**. Yet reusing history introduces a subtle hazard: unless a method satisfies **zero-stability**, parasitic modes grow exponentially and destroy the solution even as $$h \to 0$$.

## 2. Intuition and Exploration

Start from the exact integral form

$$y(t_{n+1}) = y(t_n) + \int_{t_n}^{t_{n+1}} f(t, y(t))\, dt.$$

Interpolate $$f$$ with a polynomial $$P(t)$$ through past grid values:
- Using only past points $$(t_n, f_n), \dots, (t_{n-k+1}, f_{n-k+1})$$ **extrapolates** $$P(t)$$ onto $$[t_n, t_{n+1}]$$, producing explicit **Adams–Bashforth (AB$$k$$)**.
- Including the unknown future point $$(t_{n+1}, f_{n+1})$$ **interpolates** directly on $$[t_n, t_{n+1}]$$, producing implicit **Adams–Moulton (AM$$k$$)**. Because interpolation beats extrapolation, AM4 has an error constant over **13 times smaller** than AB4 and a much wider stability region.

In **PECE (Predict–Evaluate–Correct–Evaluate)** mode, AB predicts $$y_{n+1}^{(p)}$$, we evaluate $$f_{n+1}^{(p)}$$, AM corrects to $$y_{n+1}$$, and we evaluate $$f_{n+1}$$ once more—getting AM's accuracy without solving a nonlinear system.

## 3. Formal Definitions and Main Results

**Definition 3.1 ($$k$$-Step Linear Multistep Method).** On a uniform grid with step $$h$$:

$$\sum_{j=0}^{k} \alpha_j y_{n+j} = h \sum_{j=0}^{k} \beta_j f(t_{n+j}, y_{n+j}), \qquad \alpha_k = 1.$$

The method is **explicit** if $$\beta_k = 0$$ and **implicit** if $$\beta_k \neq 0$$.

**Classic Adams Formulas:**
- **AB2 (order 2, explicit):** $$y_{n+1} = y_n + \frac{h}{2}(3 f_n - f_{n-1})$$.
- **AB4 (order 4, explicit):**
  $$y_{n+1} = y_n + \frac{h}{24}\left(55 f_n - 59 f_{n-1} + 37 f_{n-2} - 9 f_{n-3}\right), \qquad \tau_n = \frac{251}{720} h^4 y^{(5)}(\xi).$$
- **AM2 (Trapezoidal, order 2, implicit):** $$y_{n+1} = y_n + \frac{h}{2}(f_{n+1} + f_n)$$.
- **AM4 (3-step, order 4, implicit):**
  $$y_{n+1} = y_n + \frac{h}{24}\left(9 f_{n+1} + 19 f_n - 5 f_{n-1} + f_{n-2}\right), \qquad \tau_n = -\frac{19}{720} h^4 y^{(5)}(\xi).$$

**Definition 3.2 (Characteristic Polynomials and Root Condition).** Define

$$\rho(z) = \sum_{j=0}^{k} \alpha_j z^j, \qquad \sigma(z) = \sum_{j=0}^{k} \beta_j z^j.$$

An LMM is **zero-stable** if every root $$z_i$$ of $$\rho(z) = 0$$ satisfies $$\lvert z_i \rvert \le 1$$, and every root with $$\lvert z_i \rvert = 1$$ is **simple**. It is **consistent** if $$\rho(1) = 0$$ and $$\rho'(1) = \sigma(1)$$.

**Theorem 3.3 (Dahlquist Equivalence Theorem).** A consistent linear multistep method is **convergent** as $$h \to 0$$ if and only if it is **zero-stable**.

For every Adams method, $$\rho(z) = z^k - z^{k-1} = z^{k-1}(z - 1)$$ has only $$z = 1$$ (simple) and $$z = 0$$, so **all Adams methods are automatically zero-stable**.

## 4. Worked Examples and Computation

**Example 4.1 (Deriving AB2).** Interpolating linearly through $$(t_{n-1}, f_{n-1})$$ and $$(t_n, f_n)$$ with $$s = (t - t_n)/h$$:

$$\int_{t_n}^{t_{n+1}} P_1(t)\, dt = h \int_0^1 \left[f_n + (f_n - f_{n-1}) s\right] ds = \frac{h}{2}(3 f_n - f_{n-1}).$$

**Example 4.2 (High-order but zero-unstable failure).** The 2-step scheme

$$y_{n+2} + 4 y_{n+1} - 5 y_n = h\left(4 f_{n+1} + 2 f_n\right)$$

has local truncation error $$O(h^3)$$, yet $$\rho(z) = z^2 + 4z - 5 = (z - 1)(z + 5)$$ has a root $$z_2 = -5$$ outside the unit circle! Even on $$y' = 0, \; y(0) = 1$$, a tiny $$10^{-16}$$ rounding perturbation in $$y_1$$ grows as $$10^{-16} (-5)^n$$, blowing up past $$10^{10}$$ in 37 steps regardless of $$h$$.

**Example 4.3 (Starting a multistep method).** AB4 requires $$y_0, y_1, y_2, y_3$$ before its first step. In practice, one takes the first 3 steps with RK4, then hands off to AB4–AM4 PECE.

## 5. Applications

- **Long-term planetary ephemerides:** Variable-order Adams–Bashforth–Moulton solvers (MATLAB `ode113`, SUNDIALS CVODE) outperform RK45 when $$f(t, y)$$ is expensive and tight tolerances ($$10^{-10}$$–$$10^{-13}$$) are needed.
- **Automatic stiff/non-stiff switching (`LSODA`):** SciPy's `LSODA` dynamically switches between Adams methods (non-stiff intervals) and BDF methods (stiff intervals, Lesson 08_05).

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Hand AB2 and PECE step).** For $$y' = y, \; y(0) = 1$$ with $$h = 0.1$$ and $$y_1 = e^{0.1} \approx 1.105171$$, compute $$y_2$$ by (a) AB2 and (b) AB2–AM2 PECE, and compare with $$e^{0.2} \approx 1.221403$$.

<details markdown="1">
<summary>Suggested Solution</summary>

- (a) AB2: $$y_2^{(p)} = 1.105171 + 0.05(3(1.105171) - 1) = 1.220947$$ (error $$4.56 \times 10^{-4}$$).
- (b) PECE: $$y_2 = 1.105171 + 0.05(1.105171 + 1.220947) = 1.221477$$ (error $$7.4 \times 10^{-5}$$).

</details>

**Exercise 2 (Tier 2 — Zero-stability of the leapfrog method).** Check zero-stability and consistency for $$y_{n+2} - y_n = 2h f_{n+1}$$.

<details markdown="1">
<summary>Suggested Solution</summary>

$$\rho(z) = z^2 - 1$$ has simple roots $$z = \pm 1$$ on the unit circle, so it is **zero-stable**; $$\rho(1) = 0$$ and $$\rho'(1) = 2 = \sigma(1)$$, so it is consistent (and second-order convergent, though weakly unstable for $$\lambda < 0$$).

</details>

**Exercise 3 (Tier 3 — Deriving AM3).** Integrate the quadratic interpolant through $$(t_{n-1}, f_{n-1}), (t_n, f_n), (t_{n+1}, f_{n+1})$$ over $$[t_n, t_{n+1}]$$ to prove $$y_{n+1} = y_n + \frac{h}{12}(5 f_{n+1} + 8 f_n - f_{n-1})$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Integrating the Lagrange basis polynomials at $$s \in \{-1, 0, 1\}$$ over $$[0, 1]$$ yields weights $$\int_0^1 \frac{s(s+1)}{2}\, ds = \frac{5}{12}$$, $$\int_0^1 (1-s^2)\, ds = \frac{8}{12}$$, and $$\int_0^1 \frac{s(s-1)}{2}\, ds = -\frac{1}{12}$$.

</details>

**Exercise 4 (Tier 4 — Milne's error estimate for PECE).** Using the truncation errors of AB4 ($$\frac{251}{720} h^5 y^{(5)}$$) and AM4 ($$-\frac{19}{720} h^5 y^{(5)}$$), derive the local error estimate $$\lvert y(t_{n+1}) - y_{n+1} \rvert \approx \frac{19}{270}\lvert y_{n+1} - y_{n+1}^{(p)} \rvert$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Subtracting the two error relations gives $$y_{n+1} - y_{n+1}^{(p)} \approx \frac{251 + 19}{720} h^5 y^{(5)} = \frac{270}{720} h^5 y^{(5)}$$, whence $$\lvert y(t_{n+1}) - y_{n+1} \rvert \approx \frac{19}{270}\lvert y_{n+1} - y_{n+1}^{(p)} \rvert$$.

</details>

**Exercise 5 (Tier 5 — AB4–AM4 PECE vs. RK4).** Implement AB4–AM4 PECE (started by 3 steps of RK4) in Python for $$y' = -2ty^2, \; y(0) = 1$$ on $$[0, 5]$$ (exact $$y(t) = (1+t^2)^{-1}$$). Plot final error against **total evaluations of $$f$$** for RK4 and PECE.

## Summary

- Multistep methods recycle past slopes $$f_j$$ to attain high accuracy at 1–2 evaluations of $$f$$ per step.
- Explicit Adams–Bashforth extrapolates; implicit Adams–Moulton interpolates and cuts error constants dramatically.
- PECE combines AB prediction with AM correction without nonlinear solves.
- By Dahlquist's theorem, a consistent LMM converges if and only if it is zero-stable.
