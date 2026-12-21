---
layout: post
title: "Truncation Error, Taylor Expansions, and Rates of Convergence"
chapter: '01'
order: 3
lang: en
categories:
- chapter01
lesson_type: required
excerpt: "Using Taylor's theorem with Lagrange remainder for a priori error bounds, and classifying linear, superlinear, and quadratic convergence."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- apply Taylor's theorem with Lagrange remainder to derive a priori truncation bounds and choose polynomial degrees for a target tolerance;
- distinguish step-size convergence $$O(h^p)$$ from iterative sequence convergence (linear, superlinear, quadratic);
- estimate iteration counts required to reach machine precision for each convergence class.

</div>

## 1. Opening Problem

Suppose we want $$\ln(1.5)$$ accurate to $$10^{-6}$$ using the Maclaurin polynomial of $$\ln(1 + x)$$:

$$
P_n(x) = x - \frac{x^2}{2} + \frac{x^3}{3} - \cdots + (-1)^{n-1}\frac{x^n}{n}.
$$

At $$n = 6$$, $$P_6(0.5) \approx 0.4046875$$ still misses $$\ln(1.5) \approx 0.4054651$$ by $$7.78 \times 10^{-4}$$. How large must $$n$$ be to *guarantee* error below $$10^{-6}$$ without already knowing $$\ln(1.5)$$?

Separately, compare two sequences converging to $$0$$: $$a_k = 2^{-k}$$ and $$b_k = 2^{-2^k}$$. After just 6 steps, $$a_6 \approx 1.56 \times 10^{-2}$$ while $$b_6 = 2^{-64} \approx 5.42 \times 10^{-20}$$ has already passed `float64` precision.

**Question:** How do we bound truncation error before running a computation, and how do we classify how fast iterative methods converge?

## 2. Intuition and Exploration

While IEEE 754 governs hardware roundoff, Taylor's theorem governs mathematical approximation. Finite differences, quadrature rules, Newton's method, and Runge–Kutta integrators are all derived by truncating a Taylor expansion, and the discarded remainder is the *truncation error*.

For iterative sequences $$x_k \to x^*$$ with error $$e_k = \lvert x_k - x^* \rvert$$:
- *Linear convergence* ($$e_{k+1} \approx \lambda e_k$$, $$0 < \lambda < 1$$) adds a fixed number of accurate digits per step.
- *Quadratic convergence* ($$e_{k+1} \approx C e_k^2$$) doubles the number of accurate digits at every step: $$1 \to 2 \to 4 \to 8 \to 16$$.

## 3. Formal Definitions and Main Results

<div class="textbook-theorem" markdown="1">
**Theorem 1 (Taylor's Theorem with Lagrange Remainder).** If $$f \in C^{n+1}[a, b]$$ and $$x_0, x \in [a, b]$$, then there exists $$\xi$$ between $$x_0$$ and $$x$$ such that

$$
f(x) = \sum_{k=0}^n \frac{f^{(k)}(x_0)}{k!}(x - x_0)^k + \frac{f^{(n+1)}(\xi)}{(n + 1)!}(x - x_0)^{n+1}.
$$
</div>

Bounding $$\lvert f^{(n+1)}(t) \rvert \leq M_{n+1}$$ on the interval between $$x_0$$ and $$x$$ yields the a priori bound $$\lvert R_n(x) \rvert \leq \frac{M_{n+1}}{(n + 1)!} \lvert x - x_0 \rvert^{n+1}$$.

<div class="textbook-definition" markdown="1">
**Definition 1 (Order of Convergence of a Sequence).** Let $$x_k \to x^*$$ with $$e_k = \lvert x_k - x^* \rvert > 0$$. The sequence converges with *order* $$q \geq 1$$ and *asymptotic error constant* $$\lambda > 0$$ if

$$
\lim_{k \to \infty} \frac{e_{k+1}}{e_k^q} = \lambda.
$$

- $$q = 1,\; 0 < \lambda < 1$$: **linear** convergence.
- $$q = 1,\; \lambda = 0$$ (i.e., $$e_{k+1}/e_k \to 0$$): **superlinear** convergence.
- $$q = 2$$: **quadratic** convergence.
</div>

<div class="textbook-theorem" markdown="1">
**Theorem 2 (Iteration Complexity).** Under linear convergence $$e_{k+1} \leq \lambda e_k$$ ($$0 < \lambda < 1$$), reaching $$e_k \leq \tau$$ requires at most

$$
k \geq \frac{\ln(e_0 / \tau)}{\ln(1 / \lambda)}
$$

iterations. Under quadratic convergence $$e_{k+1} \leq C e_k^2$$ with $$C e_0 < 1$$, we have $$C e_k \leq (C e_0)^{2^k}$$, so $$k = O(\log \log(1/\tau))$$.
</div>

<div class="textbook-proof" markdown="1">
**Proof.** Induction gives $$e_k \leq \lambda^k e_0$$ in the linear case and $$C e_k \leq (C e_0)^{2^k}$$ in the quadratic case; taking logarithms once (linear) or twice (quadratic) yields the bounds.
</div>

## 4. Worked Examples and Computation

<div class="textbook-example" markdown="1">
**Example 1 (A Priori Bound for $$\ln(1.5)$$ ).** For $$f(x) = \ln(1 + x)$$ on $$[0, 0.5]$$, $$\lvert f^{(n+1)}(t) \rvert = \frac{n!}{(1 + t)^{n+1}} \leq n!$$, giving $$\lvert R_n(0.5) \rvert \leq \frac{1}{(n + 1)2^{n+1}}$$:

| $$n$$ | $$P_n(0.5)$$ | Actual error | Lagrange bound |
| --- | --- | --- | --- |
| 1 | $$0.5000000000$$ | $$9.453 \times 10^{-2}$$ | $$1.250 \times 10^{-1}$$ |
| 2 | $$0.3750000000$$ | $$3.047 \times 10^{-2}$$ | $$4.167 \times 10^{-2}$$ |
| 4 | $$0.4010416667$$ | $$4.423 \times 10^{-3}$$ | $$6.250 \times 10^{-3}$$ |
| 6 | $$0.4046875000$$ | $$7.776 \times 10^{-4}$$ | $$1.116 \times 10^{-3}$$ |

For $$n = 15$$, $$\frac{1}{16 \cdot 2^{16}} \approx 9.54 \times 10^{-7} < 10^{-6}$$, guaranteeing six-digit accuracy.
</div>

<div class="textbook-example" markdown="1">
**Example 2 (Estimating Convergence Order from Three Consecutive Errors).** From $$e_{k+1} \approx \lambda e_k^q$$,

$$
q \approx \frac{\ln(e_{k+1} / e_k)}{\ln(e_k / e_{k-1})}.
$$

For Newton's method on $$\sqrt{2}$$ starting at $$x_0 = 1$$ ($$e_1 \approx 8.58 \times 10^{-2}$$, $$e_2 \approx 2.45 \times 10^{-3}$$, $$e_3 \approx 2.12 \times 10^{-6}$$), this yields $$q \approx 1.98 \approx 2$$.
</div>

## 5. Applications

- **Elementary math libraries (`libm`):** Functions like `sin`, `exp`, and `log` reduce arguments to a narrow interval and evaluate fixed-degree polynomials (Taylor or minimax) engineered so truncation error stays below $$0.5\;\text{ulp}$$.
- **Optimization solvers:** Gradient descent is linear, BFGS is superlinear, and Newton's method is quadratic — directly reflecting the iteration counts in Theorem 2.

## 6. Exercises and Extensions

### Tier 1: Computational

**Exercise 1.1.** Find the smallest Maclaurin degree $$n$$ for $$\sin x$$ that guarantees error below $$10^{-6}$$ on all of $$[-1, 1]$$.

<details markdown="1">
<summary>Solution to Exercise 1.1</summary>

Since $$\lvert f^{(k)} \rvert \leq 1$$ and even terms vanish, $$P_7$$ has remainder $$\leq 1/9! \approx 2.76 \times 10^{-6}$$ while $$P_9$$ has remainder $$\leq 1/11! \approx 2.5 \times 10^{-8} < 10^{-6}$$. Thus $$n = 9$$.

</details>

### Tier 2: Conceptual

**Exercise 2.1.** Classify the convergence rate to $$0$$ of (a) $$a_k = 1/k$$, (b) $$b_k = 1/k!$$, and (c) $$c_k = 10^{-2^k}$$.

<details markdown="1">
<summary>Solution to Exercise 2.1</summary>

(a) Sublinear; (b) superlinear; (c) quadratic ($$\lambda = 1$$).

</details>

### Tier 3: Analytical & Proofs

**Exercise 3.1.** Prove that $$\frac{f(x_0 + h) - 2f(x_0) + f(x_0 - h)}{h^2} = f''(x_0) + O(h^2)$$ for $$f \in C^4$$, and find the leading error coefficient.

<details markdown="1">
<summary>Solution to Exercise 3.1</summary>

Adding the degree-4 Taylor expansions of $$f(x_0 \pm h)$$ cancels odd powers and leaves $$\frac{h^2}{12} f^{(4)}(\xi)$$, so the leading error coefficient is $$\frac{1}{12} f^{(4)}(x_0)$$.

</details>

### Tier 4: Comparative & Critical Thinking

**Exercise 4.1.** Algorithm A converges linearly with $$\lambda = 0.1$$ (1 ms/step); Algorithm B converges quadratically with $$C = 1$$ (20 ms/step). Starting from $$e_0 = 0.5$$ to reach $$10^{-12}$$, which wins? What if $$\lambda = 0.9$$?

<details markdown="1">
<summary>Solution to Exercise 4.1</summary>

At $$\lambda = 0.1$$, A needs 12 steps (12 ms) while B needs 6 steps (120 ms) — **A is 10x faster**. At $$\lambda = 0.9$$, A needs 256 steps (256 ms), so **B wins** (120 ms). Always weigh convergence order against per-iteration cost.

</details>

### Tier 5: Exploratory

**Exercise 5.1.** Explain why the Maclaurin series of $$\ln(1 + x)$$ cannot compute $$\ln(3)$$ directly, and rewrite $$\ln(3)$$ using $$\ln\frac{1 + t}{1 - t}$$ to achieve $$10^{-10}$$ accuracy in fewer than 10 terms.

## Summary

<div class="content-box summary-box textbook-block" markdown="1">

- Taylor's theorem with Lagrange remainder supplies both discrete approximations and a priori truncation bounds.
- Linear convergence gains a constant number of digits per step; quadratic convergence doubles accurate digits per step.
- Real-world speed depends on convergence order, asymptotic constant, and cost per iteration combined.

</div>
