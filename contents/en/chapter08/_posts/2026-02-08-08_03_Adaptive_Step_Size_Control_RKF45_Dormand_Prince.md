---
layout: post
title: "Adaptive Step-Size Control: RKF45 and Dormand–Prince"
chapter: '08'
order: 3
lang: en
categories:
- chapter08
lesson_type: required
excerpt: "Embedded Runge–Kutta pairs for nearly free local error estimation, automatic step-size controllers, local extrapolation, the FSAL property, and configuring ode45 / solve_ivp."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Explain how **embedded Runge–Kutta pairs** (RKF45, Dormand–Prince DOPRI5) estimate local error with zero extra function evaluations.
- Apply the adaptive step-size controller $$h_{\text{new}}$$ using mixed tolerance scaling `atol + rtol * |y|`.
- Understand **local extrapolation** and the **FSAL** (First Same As Last) property that saves one function evaluation per accepted step.
- Configure `rtol`, `atol`, and `max_step` appropriately in `scipy.integrate.solve_ivp` or MATLAB `ode45`.

</div>

## 1. Opening Problem

Picture a comet on a highly eccentric elliptical orbit around the Sun. Far from the Sun (aphelion), it glides slowly along a nearly straight path—a step size of $$h = 10$$ days is plenty accurate. Plunging past the Sun (perihelion), gravity surges a thousandfold and the trajectory whips around—$$h$$ must shrink to minutes or the comet flies off into space.

A fixed-step RK4 solver would have to crawl at minute-sized steps across the entire 75-year orbit, wasting millions of evaluations. How can an ODE solver automatically **expand** $$h$$ on smooth stretches and **shrink** $$h$$ around sharp bends?

## 2. Intuition and Exploration

Comparing a step of size $$h$$ against two half-steps of size $$h/2$$ (step doubling) estimates error but costs 11 function evaluations per step. **Embedded Runge–Kutta pairs**—pioneered by Fehlberg (1969) and refined by Dormand and Prince (1980)—share **one common set of stage slopes $$k_1, \dots, k_s$$** and combine them with **two different weight vectors** $$b$$ (order $$p$$) and $$\hat{b}$$ (order $$p+1$$):

$$y_{n+1} = y_n + h \sum_{i=1}^s b_i k_i, \qquad \hat{y}_{n+1} = y_n + h \sum_{i=1}^s \hat{b}_i k_i.$$

Their difference $$E = \lVert \hat{y}_{n+1} - y_{n+1} \rVert$$ estimates the one-step local error $$O(h^{p+1})$$ at **zero extra calls to $$f$$**.

## 3. Formal Definitions and Main Results

**Definition 3.1 (Embedded RK Pairs and FSAL).**
- **RKF45 (Fehlberg 4(5)):** Uses 6 stages to produce a 4th-order and 5th-order pair, tuned to minimize the 4th-order error.
- **DOPRI5 (Dormand–Prince 5(4)):** Uses 7 stages with the **FSAL (First Same As Last)** property: the final stage $$k_7 = f(t_n + h, \hat{y}_{n+1})$$ is identically the first stage $$k_1$$ of the next step! Every accepted step therefore costs only **6 function evaluations**, and the coefficients optimize the 5th-order solution $$\hat{y}_{n+1}$$, which is used to advance the solution (**local extrapolation**).

**Theorem 3.2 (Adaptive Step-Size Controller).** For a vector state $$y \in \mathbb{R}^d$$, define the mixed tolerance scale and normalized RMS error:

$$\text{sc}_i = \text{atol} + \text{rtol} \cdot \max\left(\lvert y_{n,i} \rvert, \lvert \hat{y}_{n+1,i} \rvert\right), \qquad \text{err}_{\text{scaled}} = \sqrt{\frac{1}{d} \sum_{i=1}^d \left(\frac{\hat{y}_{n+1,i} - y_{n+1,i}}{\text{sc}_i}\right)^2}.$$

Accept the step if $$\text{err}_{\text{scaled}} \le 1$$; reject and retry if $$\text{err}_{\text{scaled}} > 1$$. In both cases, update the step size via

$$h_{\text{new}} = h \cdot \min\left(s_{\max}, \; \max\left(s_{\min}, \; \rho \left(\frac{1}{\text{err}_{\text{scaled}}}\right)^{\frac{1}{p+1}}\right)\right),$$

where $$\rho \in [0.8, 0.9]$$ is a safety factor and $$s_{\min} \approx 0.1, \; s_{\max} \approx 5.0$$ prevent abrupt jumps. Because $$\text{err}(h) \approx C h^{p+1}$$, scaling by $$(\text{err}_{\text{scaled}})^{-1/(p+1)}$$ targets $$\text{err}(h_{\text{new}}) \approx \rho^{p+1} < 1$$. For DOPRI5 ($$p = 4$$), the exponent is $$1/5 = 0.2$$.

**Role of `rtol` and `atol`:** `rtol` controls relative significant digits when $$\lvert y_i \rvert$$ is large, while `atol` provides an absolute floor when $$y_i$$ crosses zero so the step size does not collapse to $$0$$.

## 4. Worked Examples and Computation

**Example 4.1 (Bogacki–Shampine RK23 with FSAL).** The 3(2) pair powering `ode23` and `solve_ivp(..., method='RK23')`:
- $$k_1 = f(t_n, y_n)$$ (reused from previous $$k_4$$)
- $$k_2 = f(t_n + \frac{1}{2} h, y_n + \frac{1}{2} h k_1)$$
- $$k_3 = f(t_n + \frac{3}{4} h, y_n + \frac{3}{4} h k_2)$$
- Order-3 step: $$\hat{y}_{n+1} = y_n + h\left(\frac{2}{9} k_1 + \frac{1}{3} k_2 + \frac{4}{9} k_3\right)$$
- $$k_4 = f(t_n + h, \hat{y}_{n+1})$$
- Embedded order-2 step: $$y_{n+1} = y_n + h\left(\frac{7}{24} k_1 + \frac{1}{4} k_2 + \frac{1}{3} k_3 + \frac{1}{8} k_4\right)$$

Each accepted step costs only **3 evaluations of $$f$$**.

**Example 4.2 (Step-size update in DOPRI5).** With $$p = 4$$, $$\rho = 0.9$$, and $$h = 0.1$$:
- If $$\text{err}_{\text{scaled}} = 32 > 1$$, reject and shrink to $$h_{\text{new}} = 0.1 \times 0.9 \times (1/32)^{1/5} = 0.045$$.
- If $$\text{err}_{\text{scaled}} = 0.01 \le 1$$, accept and expand to $$h_{\text{new}} = 0.1 \times 0.9 \times 100^{1/5} \approx 0.226$$.

## 5. Applications

- **Industry-standard defaults (`ode45`, `solve_ivp` `'RK45'`):** Both implement Dormand–Prince 5(4) paired with a 4th-order dense-output interpolant so users can sample the solution at arbitrary times without forcing tiny solver steps.
- **Event detection:** Combining dense output with Brent's root finder (Chapter 2) locates exact impact or crossing times $$g(t, y(t)) = 0$$ to machine precision.
- **Setting `max_step` for narrow forcing pulses:** If an external pulse lasts $$10^{-3}$$ s on a $$[0, 10]$$ s window, an adaptive solver may step completely over it unless `max_step` is bounded below the pulse width.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Step controller calculation).** An RK32 pair ($$p = 2$$, exponent $$1/3$$, $$\rho = 0.9$$) takes $$h = 0.2$$ and measures $$\text{err}_{\text{scaled}} = 8$$. Is the step accepted, and what is $$h_{\text{new}}$$?

<details markdown="1">
<summary>Suggested Solution</summary>

Since $$8 > 1$$, the step is **rejected** and $$h_{\text{new}} = 0.2 \times 0.9 \times (1/8)^{1/3} = 0.09$$.

</details>

**Exercise 2 (Tier 2 — Consistency of RK23 error weights).** Verify that the error-weight coefficients $$-\frac{5}{72} + \frac{1}{12} + \frac{1}{9} - \frac{1}{8}$$ in Example 4.1 sum to $$0$$, and explain why this is mandatory.

<details markdown="1">
<summary>Suggested Solution</summary>

$$\frac{-5 + 6 + 8 - 9}{72} = 0$$. Both embedded methods must be consistent ($$\sum b_i = \sum \hat{b}_i = 1$$), so $$\sum (\hat{b}_i - b_i) = 0$$ and any constant slope $$f \equiv c$$ yields zero error estimate.

</details>

**Exercise 3 (Tier 3 — Local vs. global tolerance).** Explain why bounding local error below $$\text{tol}$$ at each step does not automatically guarantee global error $$\le \text{tol}$$ at $$t = T$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Local errors accumulate over steps and can be amplified exponentially by $$e^{L(T-t_0)}$$ on diverging or chaotic flows. Global error is commonly 10–100 times larger than `rtol`; re-running with `rtol/10` checks global convergence in practice.

</details>

**Exercise 4 (Tier 4 — Embedded Euler–Heun 2(1) pair).** Pair explicit Euler and Heun into a 2(1) embedded method. Write the local error estimate and determine whether the pair is FSAL.

<details markdown="1">
<summary>Suggested Solution</summary>

$$E = \frac{h}{2}\lvert k_2 - k_1 \rvert$$. It is **not** FSAL because $$k_2$$ is evaluated at the Euler predictor $$y_n + h k_1$$ rather than at the accepted Heun state $$\hat{y}_{n+1}$$.

</details>

**Exercise 5 (Tier 5 — Eccentric Kepler orbit).** Use `scipy.integrate.solve_ivp(..., method='RK45')` to integrate the two-body Kepler problem with eccentricity $$e = 0.9$$: $$x'' = -x/r^3, \; y'' = -y/r^3$$ from $$(1-e, 0)$$ with velocity $$(0, \sqrt{(1+e)/(1-e)})$$. Plot step size $$h_n$$ versus $$t$$ to watch the solver shrink steps at perihelion and expand them at aphelion.

## Summary

- Embedded RK pairs share stage evaluations $$k_i$$ across two orders, giving local error estimates for free.
- The controller $$h_{\text{new}} = \rho h (\text{err}_{\text{scaled}})^{-1/(p+1)}$$ adapts steps automatically against `atol + rtol * |y|`.
- FSAL (First Same As Last) in DOPRI5 and RK23 reuses the last slope as the next step's first slope.
- Always pair `rtol` with an appropriate `atol` and cap `max_step` when narrow external pulses are present.
