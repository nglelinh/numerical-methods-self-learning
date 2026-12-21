---
layout: post
title: "Finite Differences and the Truncation–Roundoff Trade-Off"
chapter: '07'
order: 1
lang: en
categories:
- chapter07
lesson_type: required
excerpt: "Deriving forward, backward, and central finite-difference formulas from Taylor series, balancing truncation and roundoff errors, computing optimal step sizes, and using complex-step differentiation."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Derive forward, backward, and central difference formulas for first and second derivatives via Taylor expansions.
- Explain why shrinking the step size $$h$$ too far causes floating-point derivative errors to rebound in IEEE 754 arithmetic.
- Compute the optimal step size $$h_{\text{opt}}$$ for first-order ($$h \sim \varepsilon_{\text{mach}}^{1/2}$$) and second-order central ($$h \sim \varepsilon_{\text{mach}}^{1/3}$$) differences.
- Apply complex-step differentiation to eliminate subtractive cancellation for analytic functions.

</div>

## 1. Opening Problem

Suppose you want to approximate the derivative of $$f(x) = \sin x$$ at $$x = 1$$ (exact value $$\cos(1) \approx 0.5403023058681398$$) directly from the calculus definition:

$$D_+ f(x; h) = \frac{f(x+h) - f(x)}{h}.$$

Pure calculus suggests that smaller $$h$$ always yields a better approximation. Yet in double-precision (`float64`, $$\varepsilon_{\text{mach}} \approx 2.22 \times 10^{-16}$$), the absolute errors of both forward and central differences trace a sharp V-shaped curve:

- At $$h = 10^{-1}$$, forward difference error is $$4.29 \times 10^{-2}$$; central difference error is $$9.00 \times 10^{-4}$$.
- At $$h = 10^{-5}$$, central difference bottoms out near $$1.11 \times 10^{-11}$$.
- At $$h = 10^{-8}$$, forward difference reaches its minimum of $$2.97 \times 10^{-9}$$, while central difference has already degraded to $$2.58 \times 10^{-9}$$.
- At $$h = 10^{-12}$$, both collapse: forward error rises to $$4.32 \times 10^{-5}$$ and central error to $$1.23 \times 10^{-5}$$.

Why does a formula that converges analytically blow up at $$h = 10^{-12}$$? The answer lies in the tug-of-war between two opposing error sources: **truncation error** and **roundoff error**.

## 2. Intuition and Exploration

Numerical differentiation is mildly ill-posed: as $$h \to 0$$, the numerator $$f(x+h) - f(x)$$ subtracts two nearly equal numbers. In floating-point arithmetic, subtracting nearly equal numbers triggers **catastrophic cancellation**, wiping out leading significant digits. Dividing the remaining rounding error of size $$\varepsilon_{\text{mach}} \lvert f(x) \rvert$$ by a tiny $$h$$ then amplifies noise at the rate $$O(\varepsilon_{\text{mach}}/h)$$.

Conversely, choosing $$h$$ too large leaves unmodeled higher-order terms in the Taylor series—the truncation error $$O(h^p)$$. On a log-log plot of total error versus $$h$$, these two regimes form two intersecting straight lines: a right branch of slope $$+p$$ (truncation) and a left branch of slope $$-1$$ (roundoff). The bottom of the V marks the accuracy ceiling achievable by finite differences on floating-point hardware.

## 3. Formal Definitions and Main Results

**Definition 3.1 (Standard Finite-Difference Stencils).** For a sufficiently smooth function $$f$$ and step size $$h > 0$$:

1. **Forward difference:**
   $$D_+ f(x; h) = \frac{f(x+h) - f(x)}{h}.$$
2. **Backward difference:**
   $$D_- f(x; h) = \frac{f(x) - f(x-h)}{h}.$$
3. **First-order central difference:**
   $$D_0 f(x; h) = \frac{f(x+h) - f(x-h)}{2h}.$$
4. **Second-derivative central difference:**
   $$D_0^2 f(x; h) = \frac{f(x+h) - 2f(x) + f(x-h)}{h^2}.$$

**Theorem 3.2 (Truncation Error Formulas).** If $$f \in C^4$$ on an interval containing $$x - h$$ and $$x + h$$, there exist points $$\xi_1, \xi_2, \xi_3 \in (x-h, x+h)$$ such that:

$$D_+ f(x; h) - f'(x) = \frac{h}{2} f''(\xi_1) = O(h),$$

$$D_0 f(x; h) - f'(x) = \frac{h^2}{6} f'''(\xi_2) = O(h^2),$$

$$D_0^2 f(x; h) - f''(x) = \frac{h^2}{12} f^{(4)}(\xi_3) = O(h^2).$$

*Proof.* Expand $$f(x+h)$$ and $$f(x-h)$$ in Taylor series around $$x$$:

$$f(x+h) = f(x) + h f'(x) + \frac{h^2}{2} f''(x) + \frac{h^3}{6} f'''(x) + \frac{h^4}{24} f^{(4)}(\eta_+),$$

$$f(x-h) = f(x) - h f'(x) + \frac{h^2}{2} f''(x) - \frac{h^3}{6} f'''(x) + \frac{h^4}{24} f^{(4)}(\eta_-).$$

Subtracting the two cancels all even-order terms; dividing by $$2h$$ yields the $$O(h^2)$$ error for $$D_0 f$$. Adding the two and subtracting $$2f(x)$$ cancels all odd-order terms; dividing by $$h^2$$ yields the $$O(h^2)$$ error for $$D_0^2 f$$.

**Theorem 3.3 (Optimal Step Sizes).** Suppose each function evaluation $$\tilde{f}(x)$$ incurs rounding error bounded by $$\delta \approx \varepsilon_{\text{mach}} \lvert f(x) \rvert$$.

- For **forward differences**, the total error bound is
  $$E_+(h) = \frac{M_2}{2} h + \frac{2\delta}{h}, \qquad M_2 = \sup \lvert f'' \rvert.$$
  Setting $$E_+'(h) = 0$$ yields
  $$h_{\text{opt}, +} = 2\sqrt{\frac{\delta}{M_2}} \sim \varepsilon_{\text{mach}}^{1/2}, \qquad E_+(h_{\text{opt}, +}) = 2\sqrt{M_2 \delta} \sim \varepsilon_{\text{mach}}^{1/2}.$$
- For **central differences**, the total error bound is
  $$E_0(h) = \frac{M_3}{6} h^2 + \frac{\delta}{h}, \qquad M_3 = \sup \lvert f''' \rvert.$$
  Setting $$E_0'(h) = 0$$ yields
  $$h_{\text{opt}, 0} = \left(\frac{3\delta}{M_3}\right)^{1/3} \sim \varepsilon_{\text{mach}}^{1/3}, \qquad E_0(h_{\text{opt}, 0}) \sim \varepsilon_{\text{mach}}^{2/3}.$$

In `float64` ($$\varepsilon_{\text{mach}} \approx 2.22 \times 10^{-16}$$), forward differences top out around 8 correct digits (at $$h \approx 1.5 \times 10^{-8}$$), whereas central differences reach 10–11 digits (at $$h \approx 6 \times 10^{-6}$$).

**Proposition 3.4 (Complex-Step Differentiation).** If $$f$$ is real-analytic on an open neighborhood of $$x$$ and extends holomorphically to the complex plane, then for tiny $$h > 0$$:

$$f'(x) = \frac{\operatorname{Im} f(x + i h)}{h} + O(h^2).$$

Because no subtraction of nearly equal values occurs, complex-step differentiation suffers **zero catastrophic cancellation**. Choosing $$h = 10^{-20}$$ or $$10^{-50}$$ achieves full machine precision (15–16 digits).

## 4. Worked Examples and Computation

**Example 4.1 (Error table for $$f(x) = \sin x$$ at $$x = 1$$).** Exact value: $$\cos(1) \approx 0.5403023058681398$$. Measured in IEEE 754 `float64`:

| Step $$h$$ | Forward error $$\lvert D_+ f - \cos 1 \rvert$$ | Central error $$\lvert D_0 f - \cos 1 \rvert$$ | Dominant regime |
| :--- | :--- | :--- | :--- |
| $$10^{-1}$$ | $$4.29 \times 10^{-2}$$ | $$9.00 \times 10^{-4}$$ | Truncation |
| $$10^{-3}$$ | $$4.21 \times 10^{-4}$$ | $$9.01 \times 10^{-8}$$ | Truncation |
| $$10^{-5}$$ | $$4.21 \times 10^{-6}$$ | $$1.11 \times 10^{-11}$$ | Optimal floor for $$D_0$$ |
| $$10^{-8}$$ | $$2.97 \times 10^{-9}$$ | $$2.58 \times 10^{-9}$$ | Optimal floor for $$D_+$$; $$D_0$$ noisy |
| $$10^{-12}$$ | $$4.32 \times 10^{-5}$$ | $$1.23 \times 10^{-5}$$ | Roundoff dominates |

When $$h$$ shrinks by a factor of 100 from $$10^{-1}$$ to $$10^{-3}$$, forward error drops by 100 ($$O(h)$$) while central error drops by $$100^2 = 10^4$$ ($$O(h^2)$$). Past $$\varepsilon_{\text{mach}}^{1/3} \approx 6 \times 10^{-6}$$, roundoff pushes the central error back up.

**Example 4.2 (Second-order one-sided stencil at a boundary).** When only $$x, x+h, x+2h$$ are available (no $$x-h$$), we match Taylor coefficients for $$a f(x) + b f(x+h) + c f(x+2h)$$:

$$a + b + c = 0, \qquad b + 2c = \frac{1}{h}, \qquad b + 4c = 0.$$

Solving gives $$a = -3/(2h)$$, $$b = 2/h$$, $$c = -1/(2h)$$, yielding the three-point forward formula:

$$f'(x) = \frac{-3f(x) + 4f(x+h) - f(x+2h)}{2h} + \frac{h^2}{3} f'''(\xi).$$

## 5. Applications

- **Gradient checking in optimization and deep learning:** Before running large-scale nonlinear optimizers, engineers verify analytic gradients or backpropagation code against central differences with $$h \approx 10^{-6}$$, checking agreement to roughly $$10^{-7}$$.
- **Quantitative finance (Computing Greeks):** Option sensitivities such as Delta ($$\partial V/\partial S$$) and Gamma ($$\partial^2 V/\partial S^2$$) in Monte Carlo or PDE pricers are routinely estimated via central differences using common random numbers to control variance.
- **Finite-difference Jacobians in ODE/PDE solvers:** When a user omits an analytic Jacobian, scientific libraries (`scipy.optimize`, `scipy.integrate`) approximate columns via finite differences with scaled steps $$h_j = \sqrt{\varepsilon_{\text{mach}}} \max(1, \lvert x_j \rvert)$$.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Direct calculation).** For $$f(x) = e^x$$ at $$x = 0$$ with $$h = 0.1$$, compute $$D_+ f(0; 0.1)$$, $$D_- f(0; 0.1)$$, and $$D_0 f(0; 0.1)$$, and compare their absolute errors against $$f'(0) = 1$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Using $$e^{0.1} \approx 1.105170918$$ and $$e^{-0.1} \approx 0.904837418$$:
- $$D_+ = 1.051709$$, error $$5.17 \times 10^{-2}$$.
- $$D_- = 0.951626$$, error $$4.84 \times 10^{-2}$$.
- $$D_0 = 1.001668$$, error $$1.67 \times 10^{-3}$$ (about 30 times smaller).

</details>

**Exercise 2 (Tier 2 — Fourth-order central stencil).** Use Taylor expansions to derive the fourth-order central difference formula for $$f'(x)$$:

$$f'(x) = \frac{-f(x+2h) + 8f(x+h) - 8f(x-h) + f(x-2h)}{12h} + \frac{h^4}{30} f^{(5)}(\xi).$$

<details markdown="1">
<summary>Suggested Solution</summary>

Form the combination $$\frac{4 D_0(h) - D_0(2h)}{3}$$ to eliminate the $$h^2$$ term from $$D_0(h) = f'(x) + \frac{h^2}{6} f'''(x) + \frac{h^4}{120} f^{(5)}(x) + \dots$$. Expanding gives $$\frac{-f(x+2h) + 8f(x+h) - 8f(x-h) + f(x-2h)}{12h}$$, with leading remainder $$\frac{4 - 16}{3 \cdot 120} h^4 f^{(5)}(x) = -\frac{1}{30} h^4 f^{(5)}(x)$$.

</details>

**Exercise 3 (Tier 3 — Optimal step for second derivatives).** For $$D_0^2 f(x; h) = \frac{f(x+h) - 2f(x) + f(x-h)}{h^2}$$, show that the total error bound is $$\frac{M_4}{12} h^2 + \frac{4\delta}{h^2}$$, and deduce that $$h_{\text{opt}} \sim \varepsilon_{\text{mach}}^{1/4}$$ with minimum achievable error only $$O(\varepsilon_{\text{mach}}^{1/2})$$.

<details markdown="1">
<summary>Suggested Solution</summary>

The sum of absolute stencil weights in the numerator is $$1 + 2 + 1 = 4$$, giving roundoff bound $$4\delta / h^2$$. Differentiating $$E(h) = \frac{M_4}{12} h^2 + \frac{4\delta}{h^2}$$ and setting $$E'(h) = 0$$ gives $$h_{\text{opt}} = (48 \delta / M_4)^{1/4} \sim \varepsilon_{\text{mach}}^{1/4}$$, and substituting back yields $$E(h_{\text{opt}}) \propto \sqrt{M_4 \delta} \sim \varepsilon_{\text{mach}}^{1/2}$$ (only ~8 accurate digits in `float64`).

</details>

**Exercise 4 (Tier 4 — Complex-step remainder).** Expand $$f(x + ih)$$ to third order to prove Proposition 3.4 and identify the exact coefficient of the $$O(h^2)$$ truncation error.

<details markdown="1">
<summary>Suggested Solution</summary>

For real-analytic $$f$$:

$$f(x+ih) = f(x) + ih f'(x) - \frac{h^2}{2} f''(x) - i \frac{h^3}{6} f'''(x) + O(h^4).$$

Taking the imaginary part and dividing by $$h$$ gives $$\frac{\operatorname{Im} f(x+ih)}{h} = f'(x) - \frac{h^2}{6} f'''(x) + O(h^4)$$.

</details>

**Exercise 5 (Tier 5 — Numerical experiment).** Write a Python script that plots absolute error versus $$h \in [10^{-16}, 10^{-1}]$$ on a log-log scale for $$f(x) = \frac{e^x}{\sqrt{\sin^3 x + \cos^3 x}}$$ at $$x = 1.5$$ using forward difference, central difference, fourth-order central difference, and complex-step differentiation. Compare empirical minima with $$\varepsilon_{\text{mach}}^{1/2}$$, $$\varepsilon_{\text{mach}}^{1/3}$$, and $$\varepsilon_{\text{mach}}^{1/5}$$.

## Summary

- Forward and backward differences have $$O(h)$$ truncation error, while symmetric central differences achieve $$O(h^2)$$ for both $$f'$$ and $$f''$$.
- In floating-point arithmetic, shrinking $$h$$ past the optimal threshold amplifies rounding error at rate $$O(\varepsilon_{\text{mach}}/h)$$ (or $$O(\varepsilon_{\text{mach}}/h^2)$$ for $$f''$$).
- The optimal step balances truncation and roundoff at $$h_{\text{opt}} \sim \varepsilon_{\text{mach}}^{1/(p+k)}$$, where $$p$$ is truncation order and $$k$$ is derivative order.
- Complex-step differentiation $$\operatorname{Im} f(x+ih)/h$$ avoids subtraction altogether and reaches machine precision for analytic functions.
