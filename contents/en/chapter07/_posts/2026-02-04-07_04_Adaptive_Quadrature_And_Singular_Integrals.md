---
layout: post
title: "Adaptive Quadrature and Singular Integrals"
chapter: '07'
order: 4
lang: en
categories:
- chapter07
lesson_type: required
excerpt: "Recursive adaptive Simpson quadrature with a posteriori error estimation, local tolerance budgets, pitfalls with narrow peaks, and variable transformations for improper and singular integrals."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Derive the a posteriori error estimator for nested Simpson panels to decide when to subdivide an interval.
- Implement recursive adaptive Simpson quadrature with local tolerance splitting and recursion-depth guards.
- Recognize failure modes of adaptive quadrature (narrow spikes or high-frequency oscillations slipping between sample points).
- Transform improper integrals over infinite domains and endpoint singularities into smooth finite-interval integrals.

</div>

## 1. Opening Problem

Consider the integral

$$I = \int_0^1 \left( e^{-1000(x - 0.3)^2} + 0.1 \cos x \right) dx.$$

Across almost all of $$[0, 1]$$, the integrand is flat and gentle like $$0.1 \cos x$$, except for a razor-sharp Gaussian spike around $$x = 0.3$$ of width roughly $$0.05$$. Resolving that spike with uniform composite Simpson at $$h = 0.002$$ forces 500 evaluations across $$[0, 1]$$, wasting over 90% of the work where the curve barely bends.

**Adaptive quadrature** flips the strategy: estimate the error locally on each subinterval. Where the integrand is smooth and the error is already below budget, accept immediately; where curvature spikes, subdivide recursively. The grid concentrates automatically around $$x = 0.3$$.

## 2. Intuition and Exploration

How can an algorithm estimate the error on $$[a, b]$$ without knowing the exact integral $$I$$? Compare two nested levels: the single-panel Simpson value $$S_1 = S(a, b)$$ and the two-panel value $$S_2 = S(a, c) + S(c, b)$$ with $$c = (a+b)/2$$.

Because Simpson's error scales as $$O(h^4)$$, halving $$h$$ cuts the error of $$S_2$$ by roughly $$2^4 = 16$$ relative to $$S_1$$. Consequently, the discrepancy $$\lvert S_2 - S_1 \rvert$$ reveals the remaining error in $$S_2$$: specifically, $$\lvert I - S_2 \rvert \approx \frac{1}{15} \lvert S_2 - S_1 \rvert$$. If this estimate fits inside the local tolerance $$\tau$$, we accept $$S_2$$ (and even add the Richardson correction $$\frac{S_2 - S_1}{15}$$ to reach $$O(h^6)$$); otherwise, we split the tolerance in half ($$\tau/2$$ each) and recurse on $$[a, c]$$ and $$[c, b]$$.

## 3. Formal Definitions and Main Results

**Theorem 3.1 (A Posteriori Error Estimator for Adaptive Simpson).** Assume $$f \in C^4[a, b]$$ with $$f^{(4)}(x) \approx C$$ nearly constant on $$[a, b]$$. Let $$h = (b-a)/2$$, $$c = (a+b)/2$$, $$S_1 = S(a, b)$$, and $$S_2 = S(a, c) + S(c, b)$$. Then:

$$I - S_1 \approx -\frac{h^5}{90} C, \qquad I - S_2 \approx 2\left(-\frac{(h/2)^5}{90} C\right) = -\frac{1}{16} \frac{h^5}{90} C.$$

Subtracting yields:

$$S_2 - S_1 \approx 15 (I - S_2) \implies \lvert I - S_2 \rvert \approx \frac{1}{15} \lvert S_2 - S_1 \rvert,$$

and one extrapolation step gives the improved estimate $$I \approx S_2 + \frac{S_2 - S_1}{15}$$.

**Algorithm 3.2 (Recursive Adaptive Simpson).** To approximate $$\int_a^b f(x)\, dx$$ within global tolerance $$\text{tol}$$ and maximum depth $$d_{\max}$$:
1. On $$[a, b]$$ with local tolerance $$\tau$$ and cached endpoint/midpoint values $$f(a), f(c), f(b)$$, evaluate only the two new midpoints $$(a+c)/2$$ and $$(c+b)/2$$ to form $$S_2 = S(a, c) + S(c, b)$$.
2. If $$\lvert S_2 - S_1 \rvert \le 15 \tau$$ (often tightened to $$10 \tau$$ for safety) or depth reaches $$d_{\max}$$, return $$S_2 + (S_2 - S_1)/15$$.
3. Otherwise, return the sum of recursive calls on $$[a, c]$$ and $$[c, b]$$, each with tolerance $$\tau/2$$.

Because local tolerances across all leaf intervals sum to $$\text{tol}$$, the global error stays within $$\text{tol}$$ whenever the local estimator holds on every leaf.

**Proposition 3.3 (Handling Singular and Improper Integrals).** Before invoking numerical quadrature, remove analytic singularities via one of three strategies:

1. **Power substitution for algebraic endpoint singularities:** For $$\int_0^b x^{-\alpha} g(x)\, dx$$ ($$0 < \alpha < 1$$), set $$x = t^p$$ with $$p > \frac{1}{1-\alpha}$$ (e.g., for $$\alpha = 1/2$$, $$x = t^2$$ gives $$x^{-1/2} dx = 2\, dt$$).
2. **Singularity subtraction:** Write $$f(x) = [f(x) - s(x)] + s(x)$$, where $$s(x)$$ matches the singularity and integrates analytically while $$f(x) - s(x)$$ is smooth.
3. **Domain mapping for infinite limits:** For $$\int_a^\infty f(x)\, dx$$ ($$a > 0$$), set $$t = 1/x$$ ($$dx = -dt/t^2$$) to map onto $$[0, 1/a]$$. For $$(-\infty, \infty)$$, use $$x = \tan \theta$$ on $$(-\pi/2, \pi/2)$$ or $$x = \frac{t}{1-t^2}$$ on $$(-1, 1)$$.

## 4. Worked Examples and Computation

**Example 4.1 (Removing an endpoint singularity in $$\int_0^1 \frac{e^x}{\sqrt{x}} \, dx$$).** The integrand blows up at $$x = 0$$, blocking closed rules.
- *Method 1 (Substitution $$x = t^2$$):* With $$dx = 2t\, dt$$, the integral becomes
  $$2 \int_0^1 e^{t^2} \, dt.$$
  The new integrand $$2 e^{t^2}$$ is infinitely smooth on $$[0, 1]$$; composite Simpson with $$m = 8$$ reaches $$10^{-5}$$ accuracy, and Romberg/Gauss quickly reaches $$2.925303491814$$.
- *Method 2 (Subtraction):* Writing $$\frac{e^x}{\sqrt{x}} = \frac{e^x - 1}{\sqrt{x}} + \frac{1}{\sqrt{x}}$$ integrates the second term to $$2$$ and makes the first vanish at $$0$$ (though its derivative still has an $$x^{-1/2}$$ singularity, so substitution $$x = t^2$$ is far smoother).

**Example 4.2 (Improper integral $$\int_1^\infty \frac{dx}{x^2 + \sin^2 x}$$).** Substituting $$t = 1/x$$ yields

$$\int_0^1 \frac{dt}{1 + t^2 \sin^2(1/t)}.$$

Near $$t = 0^+$$, the integrand stays bounded in $$[0, 1]$$ yet oscillates infinitely often due to $$\sin(1/t)$$. For rapidly oscillating tails, truncate at a finite $$M$$ and estimate the tail asymptotically or use specialized oscillatory quadrature.

## 5. Applications

- **QUADPACK and `scipy.integrate.quad`:** Production libraries replace adaptive Simpson with **adaptive Gauss–Kronrod** (7-point Gauss nested inside 15-point Kronrod, G7–K15) managed by a priority queue that always subdivides the panel with the largest global error estimate, combined with Wynn's $$\varepsilon$$-algorithm for endpoint singularities.
- **Physically based rendering:** Adaptive sampling in ray tracing concentrates light-transport integrals around bright specular lobes and light sources rather than uniform hemisphere grids.
- **Bayesian statistics and finance:** Evaluating expectations under normal or heavy-tailed densities on $$(-\infty, \infty)$$ after domain transformations.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Stopping criterion check).** On $$[0, 1]$$, you compute $$S(0, 1) = 1.718861$$ and $$S(0, 0.5) + S(0.5, 1) = 1.718319$$. What is the estimated error of $$S_2$$? If $$\tau = 10^{-4}$$, does adaptive Simpson stop, and what corrected value does it return?

<details markdown="1">
<summary>Suggested Solution</summary>

$$\lvert S_2 - S_1 \rvert = 5.42 \times 10^{-4}$$, so the error estimate is $$\frac{1}{15}(5.42 \times 10^{-4}) \approx 3.61 \times 10^{-5} < 10^{-4}$$. The algorithm **stops** and returns

$$S_2 + \frac{S_2 - S_1}{15} = 1.718319 - 0.000036 = 1.718283.$$

</details>

**Exercise 2 (Tier 2 — Blind-spot counterexample).** Construct a smooth nonnegative function $$f(x)$$ on $$[0, 1]$$ with $$\int_0^1 f(x)\, dx > 0$$ for which top-level adaptive Simpson immediately returns $$0$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Top-level adaptive Simpson samples only $$0, 0.25, 0.5, 0.75, 1$$. Choosing $$f(x) = \sin^2(4\pi x)$$ makes $$f = 0$$ at all five points, so $$S_1 = S_2 = 0$$, satisfying $$\lvert S_2 - S_1 \rvert \le 15 \tau$$ and terminating immediately with $$0$$ (whereas the true integral is $$0.5$$).

</details>

**Exercise 3 (Tier 3 — Eliminating a logarithmic singularity).** Transform $$\int_0^1 \frac{\ln x}{\sqrt{x}}\, dx = -4$$ into a smooth integral free of endpoint singularities.

<details markdown="1">
<summary>Suggested Solution</summary>

Set $$x = e^{-u}$$ ($$u \in [0, \infty)$$, $$dx = -e^{-u}\, du$$):

$$\int_0^1 \frac{\ln x}{\sqrt{x}}\, dx = -\int_0^\infty u e^{-u/2}\, du = -4.$$

The transformed integrand $$u e^{-u/2}$$ is infinitely smooth on $$[0, \infty)$$ and decays exponentially.

</details>

**Exercise 4 (Tier 4 — Splitting an improper integral).** Rewrite $$\int_0^\infty \frac{dx}{1 + x^3}$$ as a single smooth integral on $$[0, 1]$$ by splitting at $$x = 1$$ and setting $$t = 1/x$$ on $$[1, \infty)$$.

<details markdown="1">
<summary>Suggested Solution</summary>

On $$[1, \infty)$$, $$t = 1/x$$ gives $$\int_0^1 \frac{t}{t^3 + 1}\, dt$$. Combining with $$\int_0^1 \frac{dx}{1+x^3}$$ yields

$$\int_0^1 \frac{1 + x}{1 + x^3}\, dx = \int_0^1 \frac{dx}{1 - x + x^2},$$

which is completely smooth on $$[0, 1]$$.

</details>

**Exercise 5 (Tier 5 — Implementing adaptive Simpson).** Write a Python function `adaptive_simpson(f, a, b, tol=1e-8)` that returns both the integral and the list of evaluated nodes. Run it on $$f(x) = e^{-1000(x-0.3)^2} + 0.1\cos x$$ over $$[0, 1]$$, plot the node distribution, and compare total function calls against uniform composite Simpson for $$10^{-8}$$ accuracy.

## Summary

- Adaptive quadrature concentrates nodes where $$f$$ varies rapidly, drastically reducing function evaluations for localized features.
- Adaptive Simpson estimates local error via $$\frac{1}{15}\lvert S_2 - S_1 \rvert$$ while reusing previously computed points across recursion levels.
- Always enforce a maximum recursion depth and guard against narrow spikes or oscillations that can slip between coarse initial nodes.
- Handle improper and singular integrals analytically (substitutions or singularity subtraction) before handing them to a numerical integrator.
