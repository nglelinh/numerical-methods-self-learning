---
layout: post
title: "Analytical vs. Computational Mathematics: When Closed Forms Fail"
chapter: '00'
order: 1
lang: en
categories:
- chapter00
lesson_type: required
excerpt: "Why closed-form formulas rarely survive finite-precision arithmetic, and the two error sources that govern every numerical method."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- identify analytical problems that lack elementary closed-form solutions or fail numerically when evaluated naively;
- distinguish absolute error, relative error, truncation error, and roundoff error;
- explain discretization and convergence order through a concrete quadrature experiment.

</div>

## 1. Opening Problem

Open Python and solve the quadratic equation

$$
x^2 - 10^8 x + 1 = 0
$$

using the standard high-school formula for the smaller root:

$$
x_2 = \frac{b - \sqrt{b^2 - 4}}{2}, \qquad b = 10^8.
$$

In IEEE 754 `float64`, the computer returns $$x_2 \approx 7.4505806 \times 10^{-9}$$. Yet Vieta's formula $$x_1 x_2 = 1$$ with $$x_1 \approx 10^8$$ tells us the true root is $$1.0000000 \times 10^{-8}$$. An algebraically exact formula just produced a $$25.5\%$$ relative error.

Even more commonly, no closed-form formula exists at all. The Gaussian integral $$\int_0^1 e^{-x^2}\,dx$$ has no elementary antiderivative (by Liouville's theorem), so the Fundamental Theorem of Calculus cannot evaluate it directly.

**Question:** When closed-form expressions either do not exist or break down in finite-precision arithmetic, how do we compute trustworthy numbers and guarantee how far they can lie from the exact answer?

## 2. Intuition and Exploration

Analytical mathematics operates on the continuum $$\mathbb{R}$$ with infinite precision and exact limits ($$h \to 0$$, $$n \to \infty$$). A digital computer stores only a finite subset of numbers (about 15–17 decimal digits in `float64`) and executes only finitely many arithmetic operations.

Moving from continuous mathematics to a finite machine introduces two competing effects:

1. **Discretization:** We replace an infinite process by a finite step $$h > 0$$ or a finite sum of $$n$$ terms. The discarded remainder is the *truncation error*, which shrinks as $$h \to 0$$.
2. **Finite precision:** Every intermediate operation is rounded to the nearest floating-point number. This *roundoff error* becomes catastrophic when subtracting two nearly equal numbers such as $$10^8 - \sqrt{10^{16} - 4}$$, because the leading significant digits cancel and only rounding noise survives.

Look back at the quadratic equation: rationalizing the numerator eliminates the subtraction of nearly equal numbers,

$$
x_2 = \frac{b - \sqrt{b^2 - 4}}{2} \cdot \frac{b + \sqrt{b^2 - 4}}{b + \sqrt{b^2 - 4}} = \frac{2}{b + \sqrt{b^2 - 4}}.
$$

Evaluating this algebraically identical expression yields $$1.000000000000000 \times 10^{-8}$$, accurate to all 16 significant digits. Numerical analysis begins with this observation: formulas that are identical on paper are not equivalent on a computer.

## 3. Formal Definitions and Main Results

<div class="textbook-definition" markdown="1">
**Definition 1 (Absolute and Relative Error).** Let $$x \in \mathbb{R}$$ be the exact value and $$\tilde{x} \in \mathbb{R}$$ an approximation. The *absolute error* is

$$
E_{\text{abs}}(\tilde{x}) = \lvert x - \tilde{x} \rvert.
$$

If $$x \neq 0$$, the *relative error* is

$$
E_{\text{rel}}(\tilde{x}) = \frac{\lvert x - \tilde{x} \rvert}{\lvert x \rvert}.
$$

We say $$\tilde{x}$$ approximates $$x$$ to $$t$$ significant decimal digits if $$E_{\text{rel}}(\tilde{x}) \leq 5 \times 10^{-t}$$.
</div>

Absolute error depends on units (an error of $$0.01\,\text{m}$$ is tiny on a $$1000\,\text{m}$$ bridge and huge on a $$0.02\,\text{m}$$ bolt), so relative error is the default yardstick whenever $$x \neq 0$$.

<div class="textbook-definition" markdown="1">
**Definition 2 (Order of Convergence).** Let $$A(h)$$ be a family of approximations converging to $$A$$ as $$h \to 0^+$$. We write

$$
A(h) - A = O(h^p) \quad (h \to 0^+)
$$

if there exist positive constants $$C$$ and $$h_0$$ such that $$\lvert A(h) - A \rvert \leq C h^p$$ for all $$0 < h \leq h_0$$. The exponent $$p > 0$$ is the *order of accuracy* (or *order of convergence*).
</div>

<div class="textbook-theorem" markdown="1">
**Theorem 1 (Truncation–Roundoff Trade-Off).** Suppose the total error of a step-size approximation satisfies

$$
E(h) \leq C_1 h^p + \frac{C_2 \varepsilon}{h^q},
$$

where $$C_1, C_2, p, q > 0$$ are problem constants and $$\varepsilon > 0$$ is the roundoff scale. The upper bound attains its unique minimum on $$(0, +\infty)$$ at

$$
h_{\text{opt}} = \left(\frac{q C_2 \varepsilon}{p C_1}\right)^{\frac{1}{p+q}},
$$

yielding an optimal error of order $$O\!\left(\varepsilon^{\frac{p}{p+q}}\right)$$.
</div>

<div class="textbook-proof" markdown="1">
**Proof.** Set $$\phi(h) = C_1 h^p + C_2 \varepsilon h^{-q}$$ for $$h > 0$$. Differentiating gives

$$
\phi'(h) = p C_1 h^{p-1} - q C_2 \varepsilon h^{-q-1}.
$$

Setting $$\phi'(h) = 0$$ produces the unique positive root $$h_{\text{opt}} = \left(\frac{q C_2 \varepsilon}{p C_1}\right)^{1/(p+q)}$$. Since $$\phi'(h) < 0$$ for $$h < h_{\text{opt}}$$ and $$\phi'(h) > 0$$ for $$h > h_{\text{opt}}$$, this is the global minimum, and substituting $$h_{\text{opt}}$$ into $$\phi$$ gives $$\phi(h_{\text{opt}}) = O(\varepsilon^{p/(p+q)})$$.
</div>

A direct consequence is that shrinking $$h$$ indefinitely backfires. For forward finite differences ($$p = q = 1$$) in `float64` ($$\varepsilon \approx 10^{-16}$$), the best step size sits near $$h_{\text{opt}} \approx \sqrt{\varepsilon} \approx 10^{-8}$$, capping accuracy around $$10^{-8}$$.

## 4. Worked Examples and Computation

<div class="textbook-example" markdown="1">
**Example 1 (Composite Trapezoidal Rule on $$\int_0^1 e^{-x^2}\,dx$$).** Let $$I = \int_0^1 e^{-x^2}\,dx \approx 0.746824132812$$ and compute

$$
T_n = h\left(\frac{1}{2}f(0) + \sum_{k=1}^{n-1} f(kh) + \frac{1}{2}f(1)\right), \qquad h = \frac{1}{n}, \; f(x) = e^{-x^2}.
$$

| $$n$$ | $$h$$ | $$T_n$$ | $$\lvert T_n - I \rvert$$ | Error ratio |
| --- | --- | --- | --- | --- |
| 4 | $$0.25$$ | $$0.742984097800$$ | $$3.840 \times 10^{-3}$$ | — |
| 16 | $$0.0625$$ | $$0.746584596788$$ | $$2.395 \times 10^{-4}$$ | $$16.03$$ |
| 64 | $$0.015625$$ | $$0.746809163638$$ | $$1.497 \times 10^{-5}$$ | $$16.00$$ |
| 256 | $$0.00390625$$ | $$0.746823197246$$ | $$9.356 \times 10^{-7}$$ | $$16.00$$ |

Each fourfold reduction in $$h$$ cuts the error by $$16 = 4^2$$, confirming second-order convergence $$O(h^2)$$.
</div>

<div class="textbook-example" markdown="1">
**Example 2 (Roundoff Takeover in Numerical Differentiation).** Approximating $$\cos(1) \approx 0.540302305868140$$ by $$D(h) = \frac{\sin(1 + h) - \sin(1)}{h}$$ in `float64` gives:

| $$h$$ | $$D(h)$$ | $$\lvert D(h) - \cos(1) \rvert$$ | Dominant error |
| --- | --- | --- | --- |
| $$10^{-1}$$ | $$0.497363752535389$$ | $$4.294 \times 10^{-2}$$ | Truncation $$O(h)$$ |
| $$10^{-4}$$ | $$0.540260231418621$$ | $$4.207 \times 10^{-5}$$ | Truncation $$O(h)$$ |
| $$10^{-8}$$ | $$0.540302302898255$$ | $$2.970 \times 10^{-9}$$ | Sweet spot $$h \approx \sqrt{\varepsilon}$$ |
| $$10^{-12}$$ | $$0.540345546085064$$ | $$4.324 \times 10^{-5}$$ | Roundoff $$O(\varepsilon/h)$$ |
| $$10^{-15}$$ | $$0.555111512312578$$ | $$1.481 \times 10^{-2}$$ | Cancellation dominates |

Past $$h \approx 10^{-8}$$, shrinking $$h$$ destroys accuracy rather than improving it.
</div>

## 5. Applications

- **Computational fluid dynamics and weather forecasting:** The Navier–Stokes equations have no general closed-form solution; solvers discretize space and time on grids with millions of unknowns and solve sparse linear systems at every step.
- **Neural network training:** Backpropagation uses the exact chain rule rather than finite differences because finite differences cost $$O(d)$$ forward passes for $$d$$ parameters and stall at $$\sqrt{\varepsilon}$$ accuracy, as seen in Example 2.
- **Quantitative finance:** Option pricing under Black–Scholes or stochastic volatility models relies on quadrature, Monte Carlo simulation, and finite-difference PDE solvers.

## 6. Exercises and Extensions

### Tier 1: Computational

**Exercise 1.1.** Compute the absolute and relative errors when approximating $$\pi \approx 3.1415926535$$ by (a) $$\frac{22}{7}$$ and (b) $$\frac{355}{113}$$. How many significant digits does each achieve?

<details markdown="1">
<summary>Solution to Exercise 1.1</summary>

(a) $$\frac{22}{7} \approx 3.14285714$$: $$E_{\text{abs}} \approx 1.264 \times 10^{-3}$$, $$E_{\text{rel}} \approx 4.025 \times 10^{-4} \leq 5 \times 10^{-4}$$ (3 significant digits).

(b) $$\frac{355}{113} \approx 3.14159292$$: $$E_{\text{abs}} \approx 2.668 \times 10^{-7}$$, $$E_{\text{rel}} \approx 8.49 \times 10^{-8} \leq 5 \times 10^{-7}$$ (7 significant digits).

</details>

**Exercise 1.2.** Rewrite $$f(x) = \sqrt{x + 1} - \sqrt{x}$$ to avoid cancellation for large $$x$$, and estimate $$f(10^{10})$$ to 6 significant digits.

<details markdown="1">
<summary>Solution to Exercise 1.2</summary>

Rationalizing gives $$f(x) = \frac{1}{\sqrt{x + 1} + \sqrt{x}}$$. At $$x = 10^{10}$$, $$f(10^{10}) \approx \frac{1}{2 \times 10^5} = 5.00000 \times 10^{-6}$$.

</details>

### Tier 2: Conceptual

**Exercise 2.1.** Explain why evaluating $$1 - \cos x$$ loses significant digits near $$x = 0$$, and give a trig identity that avoids the loss.

<details markdown="1">
<summary>Solution to Exercise 2.1</summary>

As $$x \to 0$$, $$\cos x \to 1$$, causing cancellation in $$1 - \cos x$$. Rewriting it as $$2\sin^2(x/2)$$ involves no subtraction and preserves full relative precision.

</details>

### Tier 3: Analytical & Proofs

**Exercise 3.1.** Show that the central difference $$D_c(h) = \frac{f(x_0 + h) - f(x_0 - h)}{2h}$$ has $$O(h^2)$$ truncation error for $$f \in C^3$$. Apply Theorem 1 to find the scaling of $$h_{\text{opt}}$$ and the minimal error in terms of $$\varepsilon$$.

<details markdown="1">
<summary>Solution to Exercise 3.1</summary>

Expanding $$f(x_0 \pm h) = f(x_0) \pm h f'(x_0) + \frac{h^2}{2} f''(x_0) \pm \frac{h^3}{6} f'''(\xi_{\pm})$$ and subtracting cancels the $$h^2$$ term, leaving truncation error $$O(h^2)$$ ($$p = 2$$) while roundoff scales as $$O(\varepsilon/h)$$ ($$q = 1$$). By Theorem 1, $$h_{\text{opt}} \propto \varepsilon^{1/3}$$ (about $$10^{-5}$$ in `float64`) and the optimal error is $$O(\varepsilon^{2/3}) \approx 10^{-11}$$.

</details>

### Tier 4: Comparative & Critical Thinking

**Exercise 4.1.** A student claims: *"Switching to `float128` fixes every roundoff bug without rewriting any formulas."* Refute this claim on both mathematical and performance grounds.

<details markdown="1">
<summary>Solution to Exercise 4.1</summary>

Mathematically, higher precision merely shifts the failure threshold: naive evaluation of $$x^2 - 2bx + 1 = 0$$ still breaks completely around $$b \approx 10^{17}$$ in `float128`, whereas the rationalized formula works up to overflow. Computationally, `float128` is typically emulated in software, running 10–50 times slower than hardware `float64` and doubling memory bandwidth.

</details>

### Tier 5: Exploratory

**Exercise 5.1.** Compute the harmonic sum $$S_N = \sum_{k=1}^N \frac{1}{k}$$ for $$N = 10^7$$ in `float32` both forward ($$k = 1 \to N$$) and backward ($$k = N \to 1$$), and compare against `float64`. Why does the forward sum stall long before $$k = 10^7$$?

## Summary

<div class="content-box summary-box textbook-block" markdown="1">

- Closed-form solutions often do not exist or lose accuracy in finite precision; algebraically equivalent formulas can differ by 16 orders of magnitude in accuracy.
- Every numerical method balances **truncation error** ($$O(h^p)$$) against **roundoff error** ($$O(\varepsilon/h^q)$$).
- Shrinking $$h$$ past $$h_{\text{opt}} \propto \varepsilon^{1/(p+q)}$$ degrades the result because roundoff takes over.

</div>
