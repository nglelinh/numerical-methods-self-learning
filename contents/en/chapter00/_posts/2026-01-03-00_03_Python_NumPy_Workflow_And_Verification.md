---
layout: post
title: "Python/NumPy Workflow and Verifying Numerical Algorithms"
chapter: '00'
order: 3
lang: en
categories:
- chapter00
lesson_type: required
excerpt: "How to catch subtle numerical bugs in seconds using manufactured solutions, empirical order of convergence (EOC), and safe stopping criteria."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- verify a numerical implementation using manufactured solutions, log-log error plots, and the empirical order of convergence (EOC);
- distinguish forward error from residual and recognize when a small residual is misleading;
- write safe Python/NumPy numerical code with combined tolerances (`atol`/`rtol`), vectorization, and iteration caps.

</div>

## 1. Opening Problem

Suppose you implement the fourth-order Runge–Kutta (RK4) solver in 25 lines of Python. It runs without exceptions and plots a smooth, plausible curve. Yet you accidentally typed `6.1` instead of `6.0` in the final weighted average, or dropped a factor of `0.5` in an intermediate stage. By eye, the plot still looks right.

**Question:** How do you detect a subtle mathematical bug like this in seconds instead of eyeballing plots?

## 2. Intuition and Exploration

In ordinary software engineering, unit tests check exact equality (`assert f(2) == 4`). In floating-point code, exact equality fails immediately (`0.1 + 0.2 == 0.3` is `False` in IEEE 754). Numerical analysts verify code with three quantitative tools:

1. **Method of Manufactured Solutions:** Pick a simple exact solution (such as $$u(x) = \sin(\pi x)$$ or $$x^* = (1, \dots, 1)^T$$), plug it into the equation to generate the right-hand side, and run the solver on that synthetic problem so the exact error is known.
2. **Empirical Order of Convergence (EOC):** If theory predicts $$E(h) = O(h^p)$$, run the solver on $$h, h/2, h/4, h/8$$. If $$\log_2(E(h)/E(h/2))$$ drops from $$4.0$$ to $$1.0$$ or $$2.0$$, the implementation has a bug.
3. **Residual vs. Forward Error:** When $$x^*$$ is unknown, we can only measure the *residual* $$r = b - A\tilde{x}$$ or $$\lvert f(\tilde{x}) \rvert$$. A small residual is necessary for a good solution, but on an ill-conditioned problem a $$10^{-12}$$ residual can still hide a $$10^{-2}$$ solution error.

## 3. Formal Definitions and Main Results

<div class="textbook-definition" markdown="1">
**Definition 1 (Empirical Order of Convergence — EOC).** Given errors $$E_1, E_2 > 0$$ at step sizes $$h_1 > h_2 > 0$$, the *empirical order of convergence* is

$$
p_{\text{emp}} = \frac{\ln(E_1 / E_2)}{\ln(h_1 / h_2)}.
$$

When halving the step ($$h_2 = h_1 / 2$$), this reduces to $$p_{\text{emp}} = \log_2(E_1 / E_2)$$.
</div>

On a log-log plot of $$E(h)$$ versus $$h$$, the relation $$E(h) \approx C h^p$$ appears as a straight line of slope $$p$$.

<div class="textbook-definition" markdown="1">
**Definition 2 (Combined Tolerance Criterion).** Two floating-point values $$a, b$$ are declared close under the combined criterion

$$
\lvert a - b \rvert \leq \text{atol} + \text{rtol} \cdot \lvert b \rvert,
$$

where $$\text{atol} > 0$$ handles values near zero and $$\text{rtol} > 0$$ controls relative precision for large values. In NumPy this is `np.isclose(a, b, rtol=..., atol=...)`.
</div>

<div class="textbook-theorem" markdown="1">
**Theorem 1 (Residual and Forward Error for Scalar Equations).** If $$f(x) = 0$$ has a simple root $$x^*$$ ($$f'(x^*) \neq 0$$) and $$\tilde{x}$$ is close to $$x^*$$, then the forward error satisfies

$$
\lvert \tilde{x} - x^* \rvert \approx \frac{\lvert f(\tilde{x}) \rvert}{\lvert f'(x^*) \rvert}.
$$

Consequently, when $$\lvert f'(x^*) \rvert$$ is very small, a small residual does not guarantee an accurate root.
</div>

<div class="textbook-proof" markdown="1">
**Proof.** By the Mean Value Theorem, $$f(\tilde{x}) = f(\tilde{x}) - f(x^*) = f'(\xi)(\tilde{x} - x^*)$$ for some $$\xi$$ between $$\tilde{x}$$ and $$x^*$$. Continuity of $$f'$$ at $$x^*$$ gives $$f'(\xi) \to f'(x^*)$$ as $$\tilde{x} \to x^*$$, yielding the approximation.
</div>

## 4. Worked Examples and Computation

<div class="textbook-example" markdown="1">
**Example 1 (Verifying Trapezoidal Rule EOC in NumPy).** Using the quadrature data from Lesson 0.1 with $$n = 4, 16, 64, 256$$:

```python
import numpy as np

def trapz_uniform(f, a, b, n):
    x = np.linspace(a, b, n + 1)
    y = f(x)
    h = (b - a) / n
    return h * (0.5 * y[0] + np.sum(y[1:-1]) + 0.5 * y[-1])

ref = 0.7468241328124270
ns = [4, 16, 64, 256]
errs = [abs(trapz_uniform(lambda t: np.exp(-t**2), 0.0, 1.0, n) - ref) for n in ns]
for i in range(1, len(ns)):
    p = np.log(errs[i-1] / errs[i]) / np.log(ns[i] / ns[i-1])
    print(f"n={ns[i]:3d}, err={errs[i]:.3e}, EOC={p:.3f}")
```

The output prints `EOC = 2.001, 2.000, 2.000`. Dropping the endpoint weight `0.5` immediately drops `EOC` to `1.000`, exposing the bug at once.
</div>

<div class="textbook-example" markdown="1">
**Example 2 (Small Residual, Large Error).** For $$f(x) = (x - 1)^4 = 0$$ with root $$x^* = 1$$, the poor guess $$\tilde{x} = 1.01$$ has a $$1\%$$ forward error yet produces a residual $$\lvert f(1.01) \rvert = 10^{-8}$$. Stopping solely on `abs(f(x)) < 1e-8` terminates prematurely.
</div>

## 5. Applications

- **Scientific software CI (SciPy, PETSc, FEniCS):** Production ODE/PDE libraries run automated mesh-refinement EOC tests on every pull request to verify that code changes preserve theoretical convergence orders.
- **Gradient checking in machine learning:** Hand-derived gradients are verified against central finite differences at $$h \approx 10^{-5}$$ (the $$\varepsilon^{1/3}$$ optimum from Lesson 0.1) using `np.allclose`.

## 6. Exercises and Extensions

### Tier 1: Computational

**Exercise 1.1.** An algorithm gives errors $$E(0.1) = 4.8 \times 10^{-3}$$ and $$E(0.05) = 6.0 \times 10^{-4}$$. Compute the empirical order of convergence $$p_{\text{emp}}$$.

<details markdown="1">
<summary>Solution to Exercise 1.1</summary>

$$p_{\text{emp}} = \log_2(4.8 \times 10^{-3} / 6.0 \times 10^{-4}) = \log_2(8) = 3$$.

</details>

### Tier 2: Conceptual

**Exercise 2.1.** Why should every iterative numerical solver require a `max_iter` bound in addition to `tol`?

<details markdown="1">
<summary>Solution to Exercise 2.1</summary>

Divergent iterates, limit cycles, or tolerances below the floating-point noise floor (e.g. `1e-18` in `float64`) prevent the stopping test from ever triggering. `max_iter` guarantees termination and lets the routine signal non-convergence explicitly.

</details>

### Tier 3: Analytical & Proofs

**Exercise 3.1.** If $$E(h) = C h^p + D h^{p+1}$$ with $$C \neq 0$$, prove that $$\lim_{h \to 0^+} \log_2(E(h)/E(h/2)) = p$$.

<details markdown="1">
<summary>Solution to Exercise 3.1</summary>

$$\frac{E(h)}{E(h/2)} = 2^p \frac{1 + (D/C)h}{1 + (D/2C)h} \to 2^p$$ as $$h \to 0^+$$; taking $$\log_2$$ gives $$p$$.

</details>

### Tier 4: Comparative & Critical Thinking

**Exercise 4.1.** Compare computing the dot product of two length-$$10^6$$ arrays via a Python `for` loop versus `np.dot`. Beyond speed, must both produce bit-for-bit identical floating-point results?

<details markdown="1">
<summary>Solution to Exercise 4.1</summary>

`np.dot` runs orders of magnitude faster via compiled SIMD/BLAS loops. Because floating-point addition is not associative, the pairwise/blocked summation in BLAS need not match a sequential Python loop bit-for-bit—and is typically more accurate.

</details>

### Tier 5: Exploratory

**Exercise 5.1.** Deliberately omit the `0.5` endpoint weight in `trapz_uniform` and plot $$\log E(h)$$ against $$\log h$$ for $$n = 2^2, \dots, 2^{14}$$. Observe the slope change and find the $$n$$ where roundoff flattens the curve.

## Summary

<div class="content-box summary-box textbook-block" markdown="1">

- Never test floating-point equality with `==`; use combined tolerances (`atol + rtol * abs(b)`) and an explicit `max_iter` cap.
- Manufactured solutions and empirical order of convergence (EOC) tests catch subtle numerical bugs immediately.
- A small residual guarantees a small forward error only when the problem is well-conditioned.

</div>
