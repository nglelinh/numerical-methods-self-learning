---
layout: post
title: "Roundoff Error, Catastrophic Cancellation, and Backward Stability"
chapter: '01'
order: 2
lang: en
categories:
- chapter01
lesson_type: required
excerpt: "Why a 100-term Taylor series for e^(-20) is off by 198%, why the textbook one-pass variance returns 0, and Wilkinson's backward error framework."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- spot and eliminate catastrophic cancellation in alternating series, sample variance, and algebraic formulas;
- implement Kahan compensated summation and explain how it prevents $$O(nu)$$ error accumulation;
- state Wilkinson's definition of *backward stability* and relate forward error to condition number and backward error.

</div>

## 1. Opening Problem

Evaluate $$e^{-20} \approx 2.061153622438558 \times 10^{-9}$$ by summing the first 100 terms of the everywhere-convergent Taylor series

$$
e^x = \sum_{k=0}^{\infty} \frac{x^k}{k!}
$$

at $$x = -20$$ in `float64`. Because the 100th term is below $$10^{-28}$$, truncation error is negligible. Yet the computed sum is

$$
S_{100}(-20) \approx 6.147561828914626 \times 10^{-9}
$$

— a **$$198.3\%$$ relative error**, nearly three times the true answer.

In the same spirit, take the four data points $$\{10^9 + 1,\; 10^9 + 2,\; 10^9 + 3,\; 10^9 + 4\}$$. Their true variance is $$1.25$$. Evaluate the one-pass textbook formula $$\sigma^2 = \frac{1}{n}\sum x_i^2 - \bar{x}^2$$ in `float64`, and Python returns **`0.0`**.

**Question:** Every single arithmetic operation had relative error at most $$1.11 \times 10^{-16}$$. Why did the final answers explode to $$100\%$$–$$200\%$$ error, and how do we formally certify whether an algorithm handles roundoff safely?

## 2. Intuition and Exploration

In the Taylor series for $$e^{-20}$$, terms near $$k = 20$$ swell to

$$
\frac{20^{20}}{20!} \approx 4.31 \times 10^7.
$$

In `float64`, each such term carries rounding noise around $$4.31 \times 10^7 \times 10^{-16} \approx 4 \times 10^{-9}$$ — already larger than the final answer $$2.06 \times 10^{-9}$$. When massive positive and negative terms cancel, the signal vanishes and the rounding noise remains.

Computing $$e^{20}$$ first (all terms positive, zero subtraction) and taking $$1 / e^{20}$$ yields $$2.061153622438557 \times 10^{-9}$$, slashing the relative error from $$1.98$$ to $$4.01 \times 10^{-16}$$. Likewise, shifting by the mean first — $$\frac{1}{n}\sum (x_i - \bar{x})^2$$ — returns `1.25` exactly.

A second hazard is **gradual drift in long sums**. Summing the harmonic series $$H_{10^6} = \sum_{k=1}^{10^6} \frac{1}{k}$$ in `float32`:
- forward ($$k = 1 \to 10^6$$) gives $$14.357358$$ (error $$3.54 \times 10^{-2}$$);
- backward ($$k = 10^6 \to 1$$) gives $$14.392652$$ (error $$7.53 \times 10^{-5}$$, **470 times more accurate** against the `float64` reference $$14.392727$$).

## 3. Formal Definitions and Main Results

<div class="textbook-definition" markdown="1">
**Definition 1 (Forward and Backward Error).** For a problem $$y = f(x)$$ and an algorithm producing $$\tilde{y} = \tilde{f}(x)$$:
- the *forward error* is $$\lVert \tilde{y} - f(x) \rVert$$ (relative: $$\lVert \tilde{y} - f(x) \rVert / \lVert f(x) \rVert$$);
- the *backward error* is the smallest relative input perturbation that makes $$\tilde{y}$$ exact:

$$
\eta(\tilde{y}) = \inf \left\{ \frac{\lVert \Delta x \rVert}{\lVert x \rVert} \colon f(x + \Delta x) = \tilde{y} \right\}.
$$
</div>

<div class="textbook-definition" markdown="1">
**Definition 2 (Backward Stability).** An algorithm $$\tilde{f}$$ is *backward stable* if for every input $$x$$ there exists $$\Delta x$$ with $$\lVert \Delta x \rVert / \lVert x \rVert = O(u)$$ such that $$\tilde{f}(x) = f(x + \Delta x)$$.
</div>

<div class="textbook-theorem" markdown="1">
**Theorem 1 (Fundamental Theorem of Backward Error Analysis).** If $$\tilde{f}$$ is backward stable and $$f$$ has relative condition number $$\kappa_f(x)$$, then

$$
\frac{\lVert \tilde{f}(x) - f(x) \rVert}{\lVert f(x) \rVert} \lesssim \kappa_f(x) \cdot O(u).
$$
</div>

<div class="textbook-proof" markdown="1">
**Proof.** Write $$\tilde{f}(x) = f(x + \Delta x)$$ with $$\lVert \Delta x \rVert / \lVert x \rVert = O(u)$$. By definition of $$\kappa_f(x)$$, the relative output perturbation is bounded asymptotically by $$\kappa_f(x) \cdot (\lVert \Delta x \rVert / \lVert x \rVert) = \kappa_f(x) \cdot O(u)$$.
</div>

<div class="textbook-theorem" markdown="1">
**Theorem 2 (Sequential vs. Kahan Compensated Summation).** For sequential summation of $$n$$ reals with $$(n - 1)u < 1$$, the computed sum satisfies $$\tilde{S} = \sum_{i=1}^n x_i(1 + \theta_i)$$ with $$\lvert \theta_i \rvert \leq \gamma_{n-1} := \frac{(n - 1)u}{1 - (n - 1)u}$$, giving error $$O(nu)\sum \lvert x_i \rvert$$. **Kahan compensated summation** tracks the low-order bits lost at each addition in a running compensation variable, reducing the bound to

$$
\lvert \tilde{S}_{\text{Kahan}} - S \rvert \leq \bigl(2u + O(nu^2)\bigr) \sum_{i=1}^n \lvert x_i \rvert.
$$
</div>

<div class="textbook-proof" markdown="1">
**Proof (sequential bound).** Expanding $$s_k = (s_{k-1} + x_k)(1 + \delta_k)$$ with $$\lvert \delta_k \rvert \leq u$$ multiplies each $$x_k$$ by at most $$n - 1$$ factors $$(1 + \delta_j)$$. By Higham's lemma, $$\prod_{j=1}^m (1 + \delta_j) = 1 + \theta$$ with $$\lvert \theta \rvert \leq \frac{mu}{1 - mu} = \gamma_m$$ whenever $$mu < 1$$.
</div>

## 4. Worked Examples and Computation

<div class="textbook-example" markdown="1">
**Example 1 (Backward Stability of Subtraction).** For $$f(x, y) = x - y$$, $$\operatorname{fl}(x - y) = (x - y)(1 + \delta) = x(1 + \delta) - y(1 + \delta)$$ with $$\lvert \delta \rvert \leq u$$. Surprisingly, a single subtraction is **backward stable**. Catastrophic cancellation happens not because subtraction is unstable, but because subtraction has a huge condition number when $$x \approx y$$, amplifying errors already present in $$x$$ and $$y$$.
</div>

<div class="textbook-example" markdown="1">
**Example 2 (Kahan Summation in Python).**

```python
import numpy as np

def kahan_sum(xs):
    s = np.float32(0.0)
    c = np.float32(0.0)
    for x in xs:
        y = np.float32(x - c)
        t = np.float32(s + y)
        c = np.float32((t - s) - y)
        s = t
    return s
```

On $$H_{10^6}$$ in `float32`, `kahan_sum` achieves $$O(10^{-6})$$ accuracy—matching a single rounding—without sorting the summands.
</div>

## 5. Applications

- **Numerically stable `log-sum-exp` and `softmax`:** Shifting by $$m = \max_i z_i$$ and writing $$m + \ln \sum_i e^{z_i - m}$$ prevents both overflow ($$z_i > 709$$) and underflow ($$z_i < -745$$) in neural network loss layers.
- **Long-horizon physics simulations:** Accumulating billions of small position updates $$\Delta x$$ into large coordinates $$x$$ uses Kahan summation or local cell coordinates to avoid orbit drift.

## 6. Exercises and Extensions

### Tier 1: Computational

**Exercise 1.1.** Compute $$e^{-10}$$ with 50 Taylor terms directly at $$x = -10$$ and via $$1 / e^{10}$$ in Python. Compare their relative errors.

<details markdown="1">
<summary>Solution to Exercise 1.1</summary>

Exact value: $$4.539992976248485 \times 10^{-5}$$. Direct summation has relative error $$O(10^{-9})$$; $$1/e^{10}$$ achieves $$O(10^{-16})$$.

</details>

### Tier 2: Conceptual

**Exercise 2.1.** Why does `c = (t - s) - y` in Kahan summation not equal zero in floating-point arithmetic, and why can aggressive compiler flags like `-ffast-math` break it?

<details markdown="1">
<summary>Solution to Exercise 2.1</summary>

Because `t = fl(s + y)` drops the low bits of `y`, `t - s` recovers only the high bits of `y` that entered `s`, so `(t - s) - y` equals the negated lost bits. Flags like `-ffast-math` assume associativity and optimize `(t - s) - y` away to `0`.

</details>

### Tier 3: Analytical & Proofs

**Exercise 3.1.** Show that pairwise (binary-tree) summation of $$n = 2^k$$ positive numbers reduces the worst-case error factor from $$O(nu)$$ to $$O((\log_2 n)\,u)$$.

<details markdown="1">
<summary>Solution to Exercise 3.1</summary>

Each summand $$x_i$$ participates in exactly $$k = \log_2 n$$ additions along the path from leaf to root, picking up a product of $$k$$ rounding factors bounded by $$\gamma_{\log_2 n} \approx (\log_2 n)\,u$$.

</details>

### Tier 4: Comparative & Critical Thinking

**Exercise 4.1.** Compare `math.log(1 + x)` against `math.log1p(x)` for $$x = 10^{-12}$$. Where does the accuracy loss in `math.log(1 + x)` originate?

<details markdown="1">
<summary>Solution to Exercise 4.1</summary>

Computing `1 + x` rounds away the lowest 12 decimal digits of $$x$$ before `log` is ever called, leaving only 4 accurate digits. `log1p(x)` bypasses `1 + x` via a direct local approximation around $$0$$ and retains full 16-digit accuracy.

</details>

### Tier 5: Exploratory

**Exercise 5.1.** Implement **Welford's online algorithm** for sample variance, test it on $$\{10^9 + 1, 10^9 + 2, 10^9 + 3, 10^9 + 4\}$$, and prove the algebraic identity behind its one-pass update.

## Summary

<div class="content-box summary-box textbook-block" markdown="1">

- Catastrophic cancellation amplifies earlier roundoff whenever large, nearly equal quantities subtract (e.g., alternating Taylor series for $$e^{-20}$$ or one-pass variance).
- Backward error analysis separates problem sensitivity from algorithmic quality: $$\text{forward error} \lesssim \kappa_f \cdot \text{backward error}$$.
- Kahan compensated summation and pairwise summation eliminate $$O(nu)$$ drift in large sums.

</div>
