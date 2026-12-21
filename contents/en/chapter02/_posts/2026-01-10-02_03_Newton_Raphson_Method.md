---
layout: post
title: "Newton–Raphson Method and Quadratic Convergence"
chapter: '02'
order: 3
lang: en
categories:
- chapter02
lesson_type: required
excerpt: "Tangent-line linearization, quadratic convergence proof for simple roots, classic failure modes (cycles, flat tangents, basins), and division-free reciprocals."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- derive the Newton–Raphson update from both tangent-line geometry and first-order Taylor expansion;
- prove quadratic convergence for simple roots ($$f'(x^*) \ne 0$$) and compute the asymptotic error constant $$C = \lvert f''(x^*)/(2 f'(x^*)) \rvert$$;
- recognize and diagnose Newton's failure modes: horizontal tangents, 2-cycles, overshooting, and degradation to linear convergence at multiple roots;
- apply Newton's method to division-free reciprocals and square roots, and explain why hybrid safeguarding is essential in practice.

</div>

## 1. Opening Problem

In Lesson 2.1, finding the root $$x^* \approx 1.5213797068045676$$ of $$f(x) = x^3 - x - 2 = 0$$ to full 64-bit precision (`1e-15`) took **50 bisection iterations**. Now start at $$x_0 = 1.5$$ and replace the curve $$y = f(x)$$ by its tangent line at $$x_k$$, setting $$x_{k+1}$$ to where that tangent crosses the $$x$$-axis:

- $$x_1 = 1.521739130434783$$ (error $$3.59 \times 10^{-4}$$ — 3 correct digits),
- $$x_2 = 1.521379805964786$$ (error $$9.92 \times 10^{-8}$$ — 7 correct digits),
- $$x_3 = 1.521379706804575$$ (error $$7.55 \times 10^{-15}$$ — 14 correct digits),
- $$x_4 = 1.521379706804568$$ (machine precision!).

Four iterations instead of fifty. Every step roughly **doubles** the number of accurate digits. Yet try the exact same formula on $$f(x) = x^3 - 2x + 2$$ from $$x_0 = 0$$: you get $$0 \to 1 \to 0 \to 1 \to \cdots$$, trapped forever in a 2-cycle. What mathematical condition delivers that explosive quadratic speed, and when does Newton's method break down?

## 2. Intuition and Exploration

Given an approximation $$x_k$$ close to a root $$x^*$$, expand $$f$$ in a first-order Taylor polynomial around $$x_k$$:

$$f(x) \approx f(x_k) + f'(x_k)(x - x_k).$$

Setting this linear model to zero and solving for $$x = x_{k+1}$$ yields the **Newton–Raphson iteration**:

$$x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)}.$$

Viewed through the lens of Lesson 2.2, Newton's method is simply fixed-point iteration with

$$g(x) = x - \frac{f(x)}{f'(x)}.$$

Differentiating $$g$$ by the quotient rule reveals the secret behind quadratic convergence:

$$g'(x) = 1 - \frac{f'(x)^2 - f(x) f''(x)}{f'(x)^2} = \frac{f(x) f''(x)}{f'(x)^2}.$$

Whenever $$x^*$$ is a **simple root**—meaning $$f(x^*) = 0$$ and $$f'(x^*) \ne 0$$—the numerator vanishes while the denominator stays nonzero, so $$g'(x^*) = 0$$ automatically! By Theorem 2.3, zero derivative at the fixed point forces the linear error term to disappear, leaving a quadratic error relation $$e_{k+1} \approx C e_k^2$$.

## 3. Formal Definitions and Main Results

### Definition 2.4 (Simple Root and Multiplicity)
A root $$x^*$$ of $$f \in C^m$$ has **multiplicity** $$m \ge 1$$ if

$$f(x^*) = f'(x^*) = \dots = f^{(m-1)}(x^*) = 0 \qquad \text{and} \qquad f^{(m)}(x^*) \ne 0.$$

When $$m = 1$$ (i.e., $$f(x^*) = 0$$ and $$f'(x^*) \ne 0$$), $$x^*$$ is called a **simple root**.

### Theorem 2.4 (Local Quadratic Convergence of Newton–Raphson)
Let $$f \in C^2(I)$$ on an open interval $$I$$ containing a simple root $$x^*$$. Then there exists $$\delta > 0$$ such that for every $$x_0 \in [x^* - \delta, x^* + \delta]$$, the Newton sequence $$x_{k+1} = x_k - f(x_k)/f'(x_k)$$ stays in $$[x^* - \delta, x^* + \delta]$$, converges to $$x^*$$, and satisfies

$$\lim_{k \to \infty} \frac{\lvert x_{k+1} - x^* \rvert}{\lvert x_k - x^* \rvert^2} = \left\lvert \frac{f''(x^*)}{2 f'(x^*)} \right\rvert.$$

**Proof.** Expand $$f(x^*)$$ around $$x_k$$ using Taylor's theorem with remainder:

$$0 = f(x^*) = f(x_k) + f'(x_k)(x^* - x_k) + \frac{1}{2} f''(\xi_k)(x^* - x_k)^2$$

for some $$\xi_k$$ between $$x_k$$ and $$x^*$$. Dividing by $$f'(x_k)$$ (nonzero on a sufficiently small neighborhood $$[x^* - \delta, x^* + \delta]$$ by continuity) and rearranging gives

$$x_{k+1} - x^* = \left( x_k - \frac{f(x_k)}{f'(x_k)} \right) - x^* = \frac{f''(\xi_k)}{2 f'(x_k)} (x_k - x^*)^2.$$

Let $$M = \max_{x \in [x^*-\delta, x^*+\delta]} \lvert f''(x) \rvert / (2 \min_{x \in [x^*-\delta, x^*+\delta]} \lvert f'(x) \rvert)$$. Shrinking $$\delta$$ so that $$M \delta < 1$$ ensures $$\lvert x_{k+1} - x^* \rvert \le (M \delta) \lvert x_k - x^* \rvert < \lvert x_k - x^* \rvert$$, so $$x_k \to x^*$$ and $$\xi_k \to x^*$$. Taking limits in the identity above gives the stated constant. $$\square$$

### Theorem 2.5 (Global Convergence for Monotone Convex Functions)
If $$f \in C^2([a, b])$$ satisfies $$f(a)f(b) < 0$$, $$f'(x) \ne 0$$, and $$f''(x)$$ does not change sign on $$[a, b]$$, then starting from the endpoint $$x_0 \in \{a, b\}$$ where $$f(x_0) f''(x_0) > 0$$ guarantees monotone convergence of Newton's method to the unique root $$x^* \in (a, b)$$.

### Classic Failure Modes of Newton–Raphson
1. **Zero or tiny derivative ($$f'(x_k) \approx 0$$):** The tangent line is nearly horizontal, flinging $$x_{k+1}$$ far away from the root.
2. **Cycling and divergence:** On $$f(x) = x^3 - 2x + 2$$ with $$x_0 = 0$$, Newton oscillates $$0 \leftrightarrow 1$$ indefinitely. On $$f(x) = \arctan(x)$$, starting with $$\lvert x_0 \rvert > 1.3917$$ causes the iterates to diverge to $$\pm \infty$$.
3. **Multiple roots ($$m \ge 2$$):** When $$f'(x^*) = 0$$, $$g'(x^*)$$ is no longer zero—in fact, by L'Hôpital's rule, $$g'(x^*) = 1 - 1/m$$. Convergence collapses from quadratic to **linear** with factor $$(m - 1)/m$$ (Lesson 2.4).

## 4. Worked Examples and Computation

### Example 2.6: Quadratic Convergence on $$x^3 - x - 2 = 0$$
Here $$f'(x) = 3x^2 - 1$$ and $$f''(x) = 6x$$. At $$x^* \approx 1.5213797068045676$$, Theorem 2.4 predicts the asymptotic error constant

$$C = \left\lvert \frac{6 x^*}{2(3 (x^*)^2 - 1)} \right\rvert \approx 0.7679.$$

Starting from $$x_0 = 1.5$$ (error $$e_0 \approx 2.138 \times 10^{-2}$$):

| $$k$$ | $$x_k$$ | $$e_k = \lvert x_k - x^* \rvert$$ | $$e_k / e_{k-1}^2$$ |
|---:|---:|---:|---:|
| 0 | 1.500000000000000 | $$2.138 \times 10^{-2}$$ | — |
| 1 | 1.521739130434783 | $$3.594 \times 10^{-4}$$ | 0.786 |
| 2 | 1.521379805964786 | $$9.916 \times 10^{-8}$$ | 0.768 |
| 3 | 1.521379706804575 | $$7.550 \times 10^{-15}$$ | 0.768 |
| 4 | 1.521379706804568 | $$0.0$$ | — |

The empirical ratio $$e_k / e_{k-1}^2$$ matches $$C = 0.7679$$ to three significant figures by the second step.

### Example 2.7: Linear Slowdown at a Double Root
Consider $$f(x) = (x - 1)^2 e^x$$, which has a double root ($$m = 2$$) at $$x^* = 1$$. Starting from $$x_0 = 1.5$$, the Newton errors are:

$$e_1 = 0.300 \to e_2 = 0.170 \to e_3 = 0.091 \to e_4 = 0.048 \to e_5 = 0.024 \to e_6 = 0.012.$$

Each step merely halves the error ($$\lambda = 1 - 1/2 = 0.5$$), no faster than bisection—and worse, near $$x^* = 1$$, floating-point rounding in $$(x - 1)^2$$ limits the achievable accuracy to $$\sqrt{\varepsilon_{\text{mach}}} \approx 10^{-8}$$.

### Example 2.8: Division-Free Reciprocal (Newton–Schulz Scalar Iteration)
How do hardware dividers compute $$1/a$$ using only multiplication and subtraction? Apply Newton's method to $$f(x) = 1/x - a = 0$$ (where $$f'(x) = -1/x^2$$):

$$x_{k+1} = x_k - \frac{1/x_k - a}{-1/x_k^2} = x_k(2 - a x_k).$$

Notice that **no division** appears on the right-hand side! The relative error $$r_k = 1 - a x_k$$ satisfies the exact identity $$r_{k+1} = r_k^2$$, so the method converges for every initial guess $$0 < x_0 < 2/a$$ and squares the relative error at every step.

## 5. Applications

1. **Hardware Square Roots and Reciprocals.** Modern CPUs and GPUs use a small lookup table to produce an 8-bit initial estimate of $$1/\sqrt{a}$$ or $$1/a$$, followed by 2–3 Newton iterations (such as $$x_{k+1} = \frac{1}{2}x_k(3 - a x_k^2)$$ for $$1/\sqrt{a}$$) to reach full 53-bit IEEE 754 `float64` precision.
2. **Kepler's Equation in Orbital Mechanics.** Computing a satellite's eccentric anomaly $$E$$ from its mean anomaly $$M$$ and orbital eccentricity $$e \in [0, 1)$$ requires solving $$E - e \sin E - M = 0$$. Because $$f'(E) = 1 - e \cos E > 0$$ everywhere, Newton's method converges in 3–5 iterations for nearly all orbits.
3. **Safeguarded Newton–Bisection.** Whenever a bracket $$[a, b]$$ is known and $$f'$$ is cheap, practical solvers take a Newton step if it lands safely inside $$(a, b)$$ and shrinks the bracket sufficiently, falling back to a bisection step otherwise—combining Newton's quadratic speed with bisection's global guarantee.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Derive the Newton iteration for computing $$a^{1/3}$$ (cube root of $$a > 0$$) by setting $$f(x) = x^3 - a$$, and compute $$x_1, x_2$$ for $$a = 10$$ starting from $$x_0 = 2$$.
2. For $$f(x) = e^x - 3x = 0$$, perform two Newton iterations starting from $$x_0 = 0.5$$.
3. Verify directly that Newton's iteration on $$f(x) = x^3 - 2x + 2$$ starting from $$x_0 = 0$$ produces the 2-cycle $$0 \to 1 \to 0 \to 1 \to \cdots$$.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$x_{k+1} = \frac{1}{3}(2x_k + a/x_k^2)$$. For $$a = 10, x_0 = 2$$: $$x_1 = \frac{1}{3}(4 + 2.5) = 2.166667$$, $$x_2 \approx 2.154504$$ (exact $$10^{1/3} \approx 2.154435$$).
2. $$f(0.5) \approx 0.148721$$, $$f'(0.5) \approx -1.351279 \implies x_1 \approx 0.610060$$; then $$f(x_1) \approx 0.010324$$, $$f'(x_1) \approx -1.159495 \implies x_2 \approx 0.618964$$ (root $$\approx 0.619061$$).
3. $$f(0) = 2, f'(0) = -2 \implies x_1 = 0 - 2/(-2) = 1$$. Then $$f(1) = 1, f'(1) = 1 \implies x_2 = 1 - 1/1 = 0$$.

</details>

### Tier 2: Conceptual Understanding
4. Explain why the relative error of $$x_{k+1} = x_k(2 - a x_k)$$ satisfies $$1 - a x_{k+1} = (1 - a x_k)^2$$ exactly, and determine the exact set of starting values $$x_0 \in \mathbb{R}$$ for which this iteration converges to $$1/a$$ (for $$a > 0$$).
5. Why can Newton's method fail to converge on $$f(x) = \lvert x \rvert^{1/3} \operatorname{sign}(x)$$ for *every* nonzero starting point $$x_0 \ne 0$$?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

4. $$1 - a x_{k+1} = 1 - 2 a x_k + (a x_k)^2 = (1 - a x_k)^2$$. Convergence requires $$\lvert 1 - a x_0 \rvert < 1 \iff 0 < x_0 < 2/a$$.
5. For $$x \ne 0$$, $$f(x)/f'(x) = 3x$$, so $$x_{k+1} = x_k - 3x_k = -2x_k$$. Every iteration doubles the distance from the root $$x^* = 0$$ and flips sign!

</details>

### Tier 3: Analysis and Proofs
6. Prove that if $$x^*$$ is a root of multiplicity $$m \ge 2$$ of $$f \in C^{m+1}$$, then the Newton map $$g(x) = x - f(x)/f'(x)$$ satisfies $$\lim_{x \to x^*} g'(x) = (m - 1)/m$$.
7. Derive **Halley's method**, which uses $$f, f', f''$$ to achieve **cubic** convergence ($$p = 3$$) at simple roots, by applying Newton's method to $$h(x) = f(x) / \sqrt{\lvert f'(x) \rvert}$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

6. Write $$f(x) = (x - x^*)^m q(x)$$ with $$q(x^*) \ne 0$$. Then $$f'(x) = (x - x^*)^{m-1}[m q(x) + (x - x^*) q'(x)]$$, so $$f(x)/f'(x) = \frac{x - x^*}{m} + O((x - x^*)^2)$$. Hence $$g(x) - x^* = \frac{m - 1}{m}(x - x^*) + O((x - x^*)^2)$$, giving $$g'(x^*) = (m - 1)/m$$.
7. Differentiating $$h(x)$$ gives $$h'(x)/h(x) = f'(x)/f(x) - \frac{1}{2} f''(x)/f'(x)$$, so Newton on $$h$$ yields $$x_{k+1} = x_k - \frac{2 f(x_k) f'(x_k)}{2 f'(x_k)^2 - f(x_k) f''(x_k)}$$.

</details>

### Tier 4: Comparison and Critical Thinking
8. In practice, one iteration of Newton's method costs 1 evaluation of $$f$$ plus 1 evaluation of $$f'$$. Suppose evaluating $$f'$$ is 3 times as expensive as evaluating $$f$$ (so 1 Newton step costs 4 units). Compare the total cost to go from $$e_0 = 10^{-2}$$ to $$10^{-14}$$ against bisection (cost 1 unit/step).

<details markdown="1">
<summary>Answers (Tier 4)</summary>

8. With $$C \approx 1$$, Newton needs 3 steps ($$10^{-2} \to 10^{-4} \to 10^{-8} \to 10^{-16}$$), costing $$3 \times 4 = 12$$ units. Bisection needs $$\lceil \log_2(10^{12}) \rceil = 40$$ steps, costing 40 units. Even when $$f'$$ is expensive, Newton wins decisively once inside its basin of attraction—though the secant method (Lesson 2.4) avoids $$f'$$ altogether.

</details>

### Tier 5: Open Exploration
9. Write a Python script to plot the **Newton fractal** for $$z^3 - 1 = 0$$ on the complex square $$[-2, 2] \times [-2, 2]$$, coloring each pixel by which of the three cube roots of unity Newton's method converges to. Notice how the boundary between any two basins contains points of the third basin!

## Summary
- Newton–Raphson updates $$x_{k+1} = x_k - f(x_k)/f'(x_k)$$ by finding the root of the local tangent line.
- At a simple root ($$f'(x^*) \ne 0$$), the iteration map satisfies $$g'(x^*) = 0$$, yielding **quadratic convergence** ($$e_{k+1} \approx \lvert f''(x^*)/(2f'(x^*)) \rvert e_k^2$$) that roughly doubles correct digits per step.
- Newton is only locally convergent and degrades to linear rate $$(m - 1)/m$$ at multiple roots; production solvers always combine it with bracketing safeguards.
