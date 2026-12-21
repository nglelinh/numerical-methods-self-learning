---
layout: post
title: "Secant Method, Brent's Method, and Multiple Roots"
chapter: '02'
order: 4
lang: en
categories:
- chapter02
lesson_type: required
excerpt: "Derivative-free superlinear convergence with the golden ratio p = 1.618, why Brent's method is the gold-standard 1D solver, and restoring quadratic convergence for multiple roots."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- derive the secant method by replacing $$f'(x_k)$$ with a finite difference and state its superlinear convergence order $$p = (1 + \sqrt{5})/2 \approx 1.618$$;
- compare efficiency per function evaluation between Newton's method and the secant method ($$2^{1/2} \approx 1.414$$ vs. $$1.618$$);
- explain how Brent's method combines bisection, secant, and inverse quadratic interpolation (IQI) to achieve guaranteed superlinear convergence;
- restore quadratic convergence at multiple roots using either known-multiplicity Newton or the modified function $$u(x) = f(x)/f'(x)$$.

</div>

## 1. Opening Problem

In many engineering problems, $$f(x)$$ is not a closed-form formula—it is the output of an ODE solver, a finite-element simulation, or a black-box library call. Computing $$f'(x)$$ analytically is impossible, and approximating $$f'(x_k) \approx (f(x_k + h) - f(x_k))/h$$ doubles the cost of every Newton step while introducing cancellation error.

What if we reuse the previous function evaluation $$f(x_{k-1})$$ to form a secant slope instead? On $$x^3 - x - 2 = 0$$ starting from $$x_0 = 1, x_1 = 2$$, the secant method hits machine precision (`3.1e-15`) in just **7 new function evaluations**—versus 8 total evaluations (4 of $$f$$ and 4 of $$f'$$) for Newton! Yet, like Newton, raw secant iteration can still wander off a bracket. How did Richard Brent combine secant, inverse quadratic interpolation, and bisection into the standard 1D solver (`scipy.optimize.brentq`, MATLAB `fzero`) used across scientific computing today?

## 2. Intuition and Exploration

Replacing the tangent slope $$f'(x_k)$$ in Newton's formula by the secant slope through $$(x_{k-1}, f(x_{k-1}))$$ and $$(x_k, f(x_k))$$ gives the **secant method**:

$$x_{k+1} = x_k - f(x_k) \frac{x_k - x_{k-1}}{f(x_k) - f(x_{k-1})}.$$

Wait: do not rewrite this algebraically as $$\frac{x_{k-1} f(x_k) - x_k f(x_{k-1})}{f(x_k) - f(x_{k-1})}$$! Near a root, $$x_{k-1} f(x_k)$$ and $$x_k f(x_{k-1})$$ are nearly equal, causing catastrophic cancellation in the numerator, whereas the incremental form $$x_k - \Delta x_k$$ keeps the correction small and accurate.

Because the secant slope lags slightly behind the true derivative at $$x_k$$, its error satisfies

$$e_{k+1} \approx C \, e_k \, e_{k-1}$$

instead of $$e_{k+1} \approx C e_k^2$$. Assuming $$e_{k+1} \sim A e_k^p$$ leads to $$e_k^p \sim e_k \cdot e_k^{1/p}$$, so $$p = 1 + 1/p$$, whose positive root is the **golden ratio** $$\varphi = \frac{1 + \sqrt{5}}{2} \approx 1.61803$$!

Why is that remarkable? Measure **efficiency per function evaluation** (Ostrowski's efficiency index $$E = p^{1/w}$$, where $$w$$ is the number of function/derivative evaluations per step):

- **Newton** ($$p = 2, w = 2$$ when $$f'$$ costs as much as $$f$$): $$E_{\text{Newton}} = 2^{1/2} \approx 1.414$$.
- **Secant** ($$p = \varphi, w = 1$$): $$E_{\text{Secant}} = 1.618^1 \approx 1.618 > 1.414$$.

Per function evaluation, the secant method actually beats Newton whenever $$f'$$ is at least as expensive as $$f$$!

## 3. Formal Definitions and Main Results

### Theorem 2.6 (Superlinear Convergence of the Secant Method)
Let $$f \in C^2$$ in a neighborhood of a simple root $$x^*$$. If $$x_0, x_1$$ are sufficiently close to $$x^*$$, then the secant iterates converge to $$x^*$$ with superlinear order $$p = \varphi = (1 + \sqrt{5})/2 \approx 1.61803$$:

$$\lim_{k \to \infty} \frac{\lvert x_{k+1} - x^* \rvert}{\lvert x_k - x^* \rvert^\varphi} = \left\lvert \frac{f''(x^*)}{2 f'(x^*)} \right\rvert^{\varphi - 1}.$$

### Inverse Quadratic Interpolation (IQI) and Brent's Method
Just as the secant method fits a line through two points and finds its $$x$$-intercept, **inverse quadratic interpolation** fits a sideways parabola $$x = Q(y)$$ through three distinct points $$(x_{k-2}, f_{k-2}), (x_{k-1}, f_{k-1}), (x_k, f_k)$$ and evaluates $$x_{k+1} = Q(0)$$. Fitting $$x$$ as a function of $$y$$ avoids ever having to take square roots or pick between two roots of a parabola. Near a simple root, IQI converges with order $$p \approx 1.839$$ (the real root of $$p^3 - p^2 - p - 1 = 0$$).

**Brent's method (1973)** maintains a valid sign-change bracket $$[a, b]$$ at every step and tries the fastest available interpolation:
1. If three distinct points are available with distinct function values, try **IQI**; otherwise try a **secant** step.
2. Accept the interpolated candidate $$s$$ only if it lands strictly inside a safe interior subinterval of $$[a, b]$$ **and** the step size is shrinking fast enough (at least halving every two steps).
3. Otherwise, reject $$s$$ and fall back to a **bisection** step.

The result is a solver that **never diverges** (guaranteed by the bracket and bisection fallback) yet achieves **superlinear convergence** (order $$\approx 1.62\text{–}1.84$$) on smooth functions with zero derivative evaluations.

### Restoring Quadratic Convergence for Multiple Roots
Recall from Lesson 2.3 that if $$x^*$$ is a root of multiplicity $$m \ge 2$$, standard Newton converges only linearly with rate $$(m - 1)/m$$. Two classical remedies restore quadratic convergence:

1. **Known multiplicity $$m$$ (Modified Newton):**
   $$x_{k+1} = x_k - m \frac{f(x_k)}{f'(x_k)}.$$
   This multiplies the step by $$m$$ so that $$g'(x^*) = 1 - m \cdot \frac{1}{m} = 0$$.

2. **Unknown multiplicity (Newton on $$u(x) = f(x)/f'(x)$$):**
   Whenever $$f(x) = (x - x^*)^m q(x)$$ with $$q(x^*) \ne 0$$, the ratio $$u(x) = f(x)/f'(x) = \frac{x - x^*}{m} + O((x - x^*)^2)$$ turns **every** multiple root of $$f$$ into a **simple root** of $$u$$! Applying Newton's method to $$u(x) = 0$$ yields

   $$x_{k+1} = x_k - \frac{u(x_k)}{u'(x_k)} = x_k - \frac{f(x_k) f'(x_k)}{f'(x_k)^2 - f(x_k) f''(x_k)}.$$

   The trade-off is that this formula requires $$f''(x_k)$$ and can suffer from cancellation in $$f'(x_k)^2 - f(x_k) f''(x_k)$$ very close to the root.

## 4. Worked Examples and Computation

### Example 2.9: Secant Method on $$x^3 - x - 2 = 0$$
Starting from $$x_0 = 1, x_1 = 2$$ (root $$x^* \approx 1.5213797068045676$$):

| $$k$$ | $$x_k$$ | $$e_k = \lvert x_k - x^* \rvert$$ | $$\log(e_k / e_{k-1}) / \log(e_{k-1} / e_{k-2})$$ |
|---:|---:|---:|---:|
| 2 | 1.333333333333 | $$1.880 \times 10^{-1}$$ | — |
| 3 | 1.462686567164 | $$5.869 \times 10^{-2}$$ | — |
| 4 | 1.531169432141 | $$9.790 \times 10^{-3}$$ | 1.54 |
| 5 | 1.520926420515 | $$4.533 \times 10^{-4}$$ | 1.72 |
| 6 | 1.521376316670 | $$3.390 \times 10^{-6}$$ | 1.59 |
| 7 | 1.521379707985 | $$1.180 \times 10^{-9}$$ | 1.63 |
| 8 | 1.521379706805 | $$3.109 \times 10^{-15}$$ | 1.62 |

The empirical convergence order converges cleanly to $$\varphi \approx 1.618$$, reaching machine precision in just 7 new evaluations of $$f$$.

### Example 2.10: Calling `brentq` in Python (`scipy.optimize`)

```python
from scipy.optimize import brentq

f = lambda x: x**3 - x - 2.0
root, info = brentq(f, 1.0, 2.0, xtol=1e-14, full_output=True)
print(f"root = {root:.15f}, evals = {info.function_calls}")
# root = 1.521379706804568, evals = 9
```

Nine function evaluations, zero derivatives, and a mathematical guarantee of staying inside $$[1, 2]$$.

### Example 2.11: Fixing Double-Root Slowdown on $$(x - 1)^2 e^x = 0$$
In Example 2.7, standard Newton from $$x_0 = 1.5$$ took 6 iterations just to reach error $$0.012$$. Applying modified Newton with $$m = 2$$:

$$x_{k+1} = x_k - 2 \frac{(x_k - 1)^2 e^{x_k}}{(x_k - 1)(x_k + 1) e^{x_k}} = x_k - \frac{2(x_k - 1)}{x_k + 1}.$$

Starting from $$x_0 = 1.5$$: $$x_1 = 1.100000$$, $$x_2 = 1.004762$$, $$x_3 = 1.000011$$, $$x_4 = 1.00000000006$$—quadratic convergence is completely restored!

## 5. Applications

1. **Standard Scientific Libraries.** `scipy.optimize.brentq`, R's `uniroot`, and MATLAB's `fzero` all implement Brent's algorithm (or the closely related Dekker–Brent–Chandrupatla variants) as their default 1D root-finder.
2. **Shooting Methods for Boundary Value Problems.** When solving a two-point boundary value problem $$y'' = f(t, y, y'), \; y(a) = \alpha, \; y(b) = \beta$$ by guessing the initial slope $$s = y'(a)$$, evaluating the residual $$F(s) = y(b; s) - \beta$$ requires integrating an entire ODE from $$a$$ to $$b$$. Because $$F'(s)$$ is not available in closed form, the secant method or Brent's method is the natural outer solver (Chapter 9).
3. **Thermodynamic Phase Equilibria.** Computing bubble points or dew points from equations of state (Peng–Robinson, Soave–Redlich–Kwong) requires locating roots near critical points where roots coalesce into multiple roots; safeguarding and multiplicity-aware scaling prevent solvers from stalling.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Perform two iterations of the secant method on $$f(x) = x^2 - 2 = 0$$ starting from $$x_0 = 1, x_1 = 2$$ to obtain $$x_2$$ and $$x_3$$.
2. Why does the **method of false position (regula falsi)**—which keeps a bracket $$[a, b]$$ and always uses the secant intercept—often converge much *more slowly* than the unbracketed secant method?
3. Apply the $$u(x) = f(x)/f'(x)$$ Newton method to $$f(x) = (x - 2)^3$$ starting from $$x_0 = 3$$ and compute $$x_1$$.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$x_2 = 2 - (2)\frac{2 - 1}{2 - (-1)} = \frac{4}{3} \approx 1.333333$$; $$f(4/3) = -2/9$$, so $$x_3 = \frac{4}{3} - (-\frac{2}{9})\frac{4/3 - 2}{-2/9 - 2} = \frac{4}{3} + \frac{2}{30} = 1.400000$$.
2. When $$f$$ is convex (or concave) near the root, one endpoint stays permanently stuck while the other creeps monotonically toward $$x^*$$, reducing regula falsi from superlinear to **linear** convergence.
3. $$u(x) = \frac{(x - 2)^3}{3(x - 2)^2} = \frac{x - 2}{3}$$, which is linear, so $$x_1 = 3 - u(3)/u'(3) = 2$$—exact in 1 step!

</details>

### Tier 2: Conceptual Understanding
4. Explain why the cancellation-prone secant formula $$\frac{x_{k-1} f(x_k) - x_k f(x_{k-1})}{f(x_k) - f(x_{k-1})}$$ loses accuracy near $$x^*$$ even though it is algebraically identical to $$x_k - f(x_k)\frac{x_k - x_{k-1}}{f(x_k) - f(x_{k-1})}$$.
5. Even with modified Newton $$x_{k+1} = x_k - 2 f(x_k)/f'(x_k)$$ on a double root $$f(x) = (x - 1)^2$$, why can we still only obtain roughly 8 digits of accuracy in `float64` if $$f(x)$$ is evaluated in expanded form $$x^2 - 2x + 1$$?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

4. In the combined fraction, both numerator terms are $$O(x^* f_k)$$ and nearly cancel, leaving rounding noise of size $$\varepsilon_{\text{mach}} \lvert x^* f_k \rvert$$ that gets divided by the tiny denominator $$f_k - f_{k-1}$$. In the incremental form, the subtraction $$x_k - x_{k-1}$$ is multiplied by the tiny value $$f_k$$, so rounding error in the correction is proportional to the small step $$\lvert x_k - x_{k-1} \rvert$$ rather than $$\lvert x^* \rvert$$.
5. Evaluating $$x^2 - 2x + 1$$ in `float64` has rounding noise of size $$\sim \varepsilon_{\text{mach}} \approx 10^{-16}$$, so $$(x - 1)^2 \approx 10^{-16}$$ gives an entire "fuzzy" band of width $$\lvert x - 1 \rvert \approx \sqrt{10^{-16}} = 10^{-8}$$ where the computed value of $$f(x)$$ fluctuates randomly around zero.

</details>

### Tier 3: Analysis and Proofs
6. Assume the secant errors satisfy $$e_{k+1} = C e_k e_{k-1}$$ for $$k \ge 1$$ and $$e_k \sim A e_{k-1}^p$$ as $$k \to \infty$$. Show algebraically that $$p$$ must satisfy $$p^2 - p - 1 = 0$$ and deduce $$p = (1 + \sqrt{5})/2$$.
7. Prove that if $$f(x) = (x - x^*)^m q(x)$$ with $$q \in C^2$$ and $$q(x^*) \ne 0$$, then $$u(x) = f(x)/f'(x)$$ extends smoothly to $$x^*$$ with $$u(x^*) = 0$$ and $$u'(x^*) = 1/m \ne 0$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

6. Substituting $$e_k \approx A e_{k-1}^p$$ into $$e_{k+1} = C e_k e_{k-1}$$ gives $$A (A e_{k-1}^p)^p \approx C (A e_{k-1}^p) e_{k-1} = C A e_{k-1}^{p+1}$$. Matching exponents of $$e_{k-1}$$ yields $$p^2 = p + 1$$, whose positive root is $$\varphi = (1 + \sqrt{5})/2$$.
7. $$u(x) = \frac{(x - x^*) q(x)}{m q(x) + (x - x^*) q'(x)}$$. As $$x \to x^*$$, the denominator approaches $$m q(x^*) \ne 0$$, so $$u(x^*) = 0$$ and $$u'(x^*) = \lim_{x \to x^*} \frac{u(x)}{x - x^*} = \frac{q(x^*)}{m q(x^*)} = \frac{1}{m} \ne 0$$.

</details>

### Tier 4: Comparison and Critical Thinking
8. Suppose you have a smooth function $$f$$ whose derivative $$f'$$ is **free** (available from the same intermediate quantities as $$f$$ at negligible extra cost, e.g., via reverse-mode automatic differentiation). Compare the Ostrowski efficiency index of Newton's method vs. the secant method in that scenario.

<details markdown="1">
<summary>Answers (Tier 4)</summary>

8. If $$f$$ and $$f'$$ together cost $$w \approx 1$$ unit, then $$E_{\text{Newton}} = 2^{1/1} = 2.0$$, decisively beating $$E_{\text{Secant}} \approx 1.618$$. Conversely, when $$f'$$ costs more than $$0.44$$ times the cost of $$f$$ (since $$2^{1/1.44} \approx 1.618$$), the secant method is more efficient per unit of work.

</details>

### Tier 5: Open Exploration
9. Implement **regula falsi**, **Illinois-modified regula falsi** (which halves the retained endpoint's function value when an endpoint repeats), and **secant** in Python on $$f(x) = x^{10} - 1$$ over $$[0, 1.3]$$. Compare iteration counts to reach $$10^{-12}$$ accuracy.

## Summary
- The secant method replaces $$f'(x_k)$$ with a finite difference using the previous iterate, achieving superlinear convergence of order $$\varphi = (1 + \sqrt{5})/2 \approx 1.618$$ with only 1 function evaluation per step.
- Brent's method safeguards secant and inverse quadratic interpolation inside a bisection bracket, delivering guaranteed superlinear convergence without derivatives.
- At a root of multiplicity $$m \ge 2$$, quadratic convergence is restored by scaling the Newton step by $$m$$ or applying Newton's method to $$u(x) = f(x)/f'(x)$$, though floating-point conditioning still limits accuracy to $$\varepsilon_{\text{mach}}^{1/m}$$.
