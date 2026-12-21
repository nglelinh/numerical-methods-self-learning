---
layout: post
title: "Problem Conditioning and Algorithm Stability"
chapter: '01'
order: 4
lang: en
categories:
- chapter01
lesson_type: required
excerpt: "Forward, mixed, and backward stability, exponential blow-up in forward recurrences, and how reversing a recurrence cures instability."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- state the definitions of *backward stability*, *mixed stability*, and *forward stability* and their implications;
- explain why the forward recurrence for $$I_n = \int_0^1 x^n e^{x - 1}\,dx$$ blows up exponentially and why running it backward achieves full machine precision;
- diagnose whether a faulty numerical output stems from ill-conditioning or algorithmic instability.

</div>

## 1. Opening Problem

Consider the integrals

$$
I_n = \int_0^1 x^n e^{x - 1}\,dx \qquad (n = 0, 1, \dots, 25).
$$

One integration by parts gives the exact recurrence

$$
I_0 = 1 - e^{-1}, \qquad I_n = 1 - n I_{n-1} \quad (n \geq 1).
$$

Clearly $$0 < I_n < \int_0^1 x^n\,dx = \frac{1}{n + 1}$$, so $$I_{25} \in (0, 0.0385)$$. Yet running `for n in range(1, 26): I = 1.0 - n * I` in `float64` produces a **huge negative number** (worse than $$-10^8$$).

**Question:** Every step is just one multiplication and one subtraction with no division by zero. Why did $$I_{25}$$ explode, and how can the exact same equation produce 16 accurate digits instead?

## 2. Intuition and Exploration

Track the error $$e_n = \tilde{I}_n - I_n$$ in the forward recurrence:

$$
e_n = -n e_{n-1} \implies \lvert e_n \rvert = n!\,\lvert e_0 \rvert.
$$

A tiny initial rounding error $$e_0 \approx 10^{-16}$$ in $$I_0 = 1 - e^{-1}$$ is multiplied by $$25! \approx 1.55 \times 10^{25}$$, swelling to $$O(10^9)$$!

Now solve the exact same relation backward for $$I_{n-1}$$:

$$
I_{n-1} = \frac{1 - I_n}{n}.
$$

Errors now *shrink* by a factor of $$n$$ at every step: $$\lvert e_{n-1} \rvert = \lvert e_n \rvert / n$$. Starting with the crude guess $$\tilde{I}_{40} = 0$$ (initial error $$< 1/41 \approx 0.024$$), stepping backward 15 times to $$n = 25$$ divides that error by $$40 \cdot 39 \cdots 26 > 10^{22}$$, pushing it below `float64` machine epsilon. One algebraic identity generates two algorithms: forward is catastrophic, backward is exact to all 16 digits.

## 3. Formal Definitions and Main Results

<div class="textbook-definition" markdown="1">
**Definition 1 (Backward, Mixed, and Forward Stability).** For a problem $$f \colon X \to Y$$ with condition number $$\kappa_f(x)$$ and an algorithm $$\tilde{f}$$:
1. **Backward stable:** $$\tilde{f}(x) = f(x + \Delta x)$$ for some $$\lVert \Delta x \rVert / \lVert x \rVert = O(u)$$.
2. **Mixed stable (stable in the sense of Trefethen–Bau):** $$\lVert \tilde{f}(x) - f(x + \Delta x) \rVert / \lVert f(x + \Delta x) \rVert = O(u)$$ for some $$\lVert \Delta x \rVert / \lVert x \rVert = O(u)$$.
3. **Forward stable:** $$\lVert \tilde{f}(x) - f(x) \rVert / \lVert f(x) \rVert = O(\kappa_f(x)\,u)$$.
</div>

These form a strict hierarchy:

$$
\text{Backward stable} \implies \text{Mixed stable} \implies \text{Forward stable}.
$$

<div class="textbook-theorem" markdown="1">
**Theorem 1 (Stability of First-Order Linear Recurrences).** For $$y_n = a_n y_{n-1} + b_n$$ with $$a_n \neq 0$$, a rounding perturbation $$\delta_k$$ introduced at step $$k$$ contributes

$$
\left(\prod_{j=k+1}^n a_j\right) \delta_k
$$

to $$y_n$$. Whenever $$\lvert a_n \rvert > 1$$ causes forward error amplification, the reversed recurrence $$y_{n-1} = (y_n - b_n)/a_n$$ damps errors by $$1/\lvert a_n \rvert < 1$$ per step.
</div>

<div class="textbook-proof" markdown="1">
**Proof.** Subtracting $$y_n = a_n y_{n-1} + b_n$$ from $$\tilde{y}_n = a_n \tilde{y}_{n-1} + b_n + \delta_n$$ gives $$e_n = a_n e_{n-1} + \delta_n$$. Unrolling yields $$e_n = \sum_{k=0}^n \left(\prod_{j=k+1}^n a_j\right)\delta_k$$. Reversing the recurrence replaces each multiplier $$a_j$$ by $$a_j^{-1}$$.
</div>

## 4. Worked Examples and Computation

<div class="textbook-example" markdown="1">
**Example 1 (Error Bound for Backward Recurrence on $$I_n$$).** Starting from $$\tilde{I}_{35} = 0$$ ($$\lvert e_{35} \rvert < 1/36$$) and stepping backward 10 times to $$n = 25$$ gives

$$
\lvert \tilde{I}_{25} - I_{25} \rvert \leq \frac{1}{36} \cdot \frac{25!}{35!} = \frac{25!}{36!} < 4.2 \times 10^{-17} < u.
$$

Ten subtractions and ten divisions deliver $$I_{25}, I_{24}, \dots, I_0$$ accurate to all 16 digits.
</div>

<div class="textbook-example" markdown="1">
**Example 2 (Four-Quadrant Diagnostic Matrix).**

| Case | Problem ($$\kappa_f$$) | Algorithm (backward stable?) | Correct remedy |
| --- | --- | --- | --- |
| Well-conditioned + Stable | Small | Yes | Result trustworthy to $$O(\kappa_f u)$$ |
| Well-conditioned + Unstable | Small | No | **Rewrite the algorithm** (rationalize, reverse recurrence, pivot) |
| Ill-conditioned + Stable | Large | Yes | **Reformulate/regularize** (Tikhonov, change basis) |
| Ill-conditioned + Unstable | Large | No | Fix both model and algorithm |
</div>

## 5. Applications

- **Special functions (Bessel $$J_n(x)$$):** Forward three-term recurrence $$J_{n+1}(x) = \frac{2n}{x} J_n(x) - J_{n-1}(x)$$ blows up for $$n > x$$ due to the growing Neumann solution $$Y_n(x)$$. Libraries such as `scipy.special` use **Miller's algorithm**, running the recurrence backward from $$N \gg n$$ and normalizing afterward.
- **Digital IIR filters:** A recursive signal filter is stable only when all poles lie inside the unit circle $$\lvert z \rvert < 1$$; any pole outside amplifies quantization noise exponentially just like the forward recurrence for $$I_n$$.

## 6. Exercises and Extensions

### Tier 1: Computational

**Exercise 1.1.** The recurrence $$y_n = 5 y_{n-1} - 1$$ has the exact constant solution $$y_n = 1/4$$. If $$\tilde{y}_0 = 0.25 + 10^{-10}$$, at what index $$n$$ does the absolute error first exceed $$1$$?

<details markdown="1">
<summary>Solution to Exercise 1.1</summary>

$$e_n = 5^n \cdot 10^{-10} > 1 \iff n > 10 / \log_{10} 5 \approx 14.3$$, so at $$n = 15$$ ($$e_{15} \approx 3.05$$).

</details>

### Tier 2: Conceptual

**Exercise 2.1.** The integrals $$E_n = \int_0^1 \frac{x^n}{x + 5}\,dx$$ satisfy $$E_n + 5 E_{n-1} = \frac{1}{n}$$. To compute $$E_{20}$$ to 12 digits, should you iterate forward or backward? Explain.

<details markdown="1">
<summary>Solution to Exercise 2.1</summary>

Iterate **backward** via $$E_{n-1} = \frac{1}{5}\left(\frac{1}{n} - E_n\right)$$. Forward iteration multiplies errors by $$-5$$ per step ($$5^{20} \approx 9.5 \times 10^{13}$$ amplification), whereas backward iteration divides errors by $$5$$ per step.

</details>

### Tier 3: Analytical & Proofs

**Exercise 3.1.** Prove $$\frac{1}{6(n + 1)} \leq E_n \leq \frac{1}{5(n + 1)}$$ for Exercise 2.1. Starting backward from $$\tilde{E}_N = 0$$, find the smallest $$N$$ guaranteeing $$\lvert \tilde{E}_{20} - E_{20} \rvert < 10^{-12}$$.

<details markdown="1">
<summary>Solution to Exercise 3.1</summary>

Since $$5 \leq x + 5 \leq 6$$ on $$[0, 1]$$, integrating $$x^n$$ gives the two-sided bound. Backward error satisfies $$\lvert e_{20} \rvert \leq \frac{1}{5^{N - 19}(N + 1)}$$; at $$N = 34$$, $$\frac{1}{5^{15} \cdot 35} \approx 9.36 \times 10^{-13} < 10^{-12}$$.

</details>

### Tier 4: Comparative & Critical Thinking

**Exercise 4.1.** True or false: *"A backward stable algorithm always achieves $$O(10^{-16})$$ relative error in `float64`."* Justify with a concrete example.

<details markdown="1">
<summary>Solution to Exercise 4.1</summary>

**False.** Backward stability guarantees only $$O(10^{-16})$$ *backward* error; forward error is still multiplied by $$\kappa_f(x)$$. Solving $$H_{10} x = b$$ with pivoted LU is backward stable yet incurs $$O(10^{-3})$$ forward error because $$\kappa_2(H_{10}) \approx 1.6 \times 10^{13}$$.

</details>

### Tier 5: Exploratory

**Exercise 5.1.** Implement Miller's backward recurrence for $$J_0(1), \dots, J_{15}(1)$$ normalized via $$J_0(x) + 2\sum_{k=1}^{\infty} J_{2k}(x) = 1$$, and compare its accuracy against both forward recurrence and `scipy.special.jv`.

## Summary

<div class="content-box summary-box textbook-block" markdown="1">

- Stability hierarchy: **backward stable $$\implies$$ mixed stable $$\implies$$ forward stable**, governed by $$\text{forward error} \lesssim \kappa_f \cdot \text{backward error}$$.
- Recurrences with $$\lvert a_n \rvert > 1$$ blow up forward but contract errors exponentially when reversed.
- Always diagnose faulty numerical output by separating problem conditioning from algorithm stability.

</div>
