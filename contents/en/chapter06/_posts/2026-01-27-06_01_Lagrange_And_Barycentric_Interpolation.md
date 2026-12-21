---
layout: post
title: "Lagrange Polynomial Interpolation and the Barycentric Form"
chapter: '06'
order: 1
lang: en
categories:
- chapter06
lesson_type: required
excerpt: "Existence and uniqueness of the degree-n interpolant, why Vandermonde matrices are ill-conditioned, Lagrange basis polynomials, and O(n) barycentric evaluation."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- prove existence and uniqueness of the polynomial of degree $$\le n$$ interpolating $$n + 1$$ points with distinct abscissae;
- construct the Lagrange basis polynomials $$\ell_j(x)$$ and state Cauchy's interpolation remainder formula;
- explain why solving the **Vandermonde system** directly is numerically fragile and how the **Barycentric Lagrange formula** evaluates $$P_n(x)$$ in $$O(n)$$ flops with backward stability.

</div>

## 1. Opening Problem

Given $$n + 1$$ data points $$(x_0, y_0), \dots, (x_n, y_n)$$ with distinct $$x_j$$, you want the unique polynomial $$P_n(x) = c_0 + c_1 x + \dots + c_n x^n$$ satisfying $$P_n(x_j) = y_j$$.

Setting up the linear system $$V c = y$$ with the **Vandermonde matrix** $$V_{ij} = x_i^j$$ looks straightforward—until you test $$n = 20$$ equispaced nodes on $$[0, 1]$$, where $$\kappa_2(V) > 10^{15}$$ wipes out `float64` precision! Lagrange's formula avoids linear solves altogether, yet its textbook form costs $$O(n^2)$$ per evaluation point and risks underflow/overflow. How does the **Barycentric form** fix both issues at once?

## 2. Intuition and Exploration

Instead of monomials $$1, x, \dots, x^n$$, Lagrange builds $$n + 1$$ "switch polynomials" $$\ell_0(x), \dots, \ell_n(x)$$ of degree $$n$$ satisfying $$\ell_j(x_k) = \delta_{jk}$$:

$$\ell_j(x) = \prod_{\substack{k=0 \\ k \ne j}}^{n} \frac{x - x_k}{x_j - x_k}, \qquad P_n(x) = \sum_{j=0}^{n} y_j \ell_j(x).$$

Define the nodal polynomial $$\omega(x) = \prod_{k=0}^n (x - x_k)$$ and the **barycentric weights** $$w_j = 1 / \prod_{k \ne j}(x_j - x_k)$$. Then $$P_n(x) = \omega(x) \sum_{j=0}^n \frac{w_j}{x - x_j} y_j$$. Applying the exact same identity to the constant function $$1$$ and dividing the two expressions cancels $$\omega(x)$$ cleanly:

$$P_n(x) = \frac{\sum_{j=0}^{n} \frac{w_j}{x - x_j} y_j}{\sum_{j=0}^{n} \frac{w_j}{x - x_j}}!$$

## 3. Formal Definitions and Main Results

### Theorem 6.1 (Existence and Uniqueness)
For any $$n + 1$$ distinct nodes $$x_0, \dots, x_n$$ and values $$y_0, \dots, y_n \in \mathbb{R}$$, there exists a **unique** polynomial $$P_n$$ of degree $$\le n$$ such that $$P_n(x_j) = y_j$$ for $$j = 0, \dots, n$$.

**Proof.** Lagrange's formula proves existence. If $$P_n$$ and $$Q_n$$ both interpolate the data, $$P_n - Q_n$$ has degree $$\le n$$ and at least $$n + 1$$ distinct roots, so $$P_n - Q_n \equiv 0$$. $$\square$$

### Theorem 6.2 (Cauchy Interpolation Error Formula)
If $$f \in C^{n+1}([a, b])$$ and $$x_0, \dots, x_n \in [a, b]$$, then for every $$x \in [a, b]$$ there exists $$\xi_x \in (a, b)$$ such that

$$f(x) - P_n(x) = \frac{f^{(n+1)}(\xi_x)}{(n + 1)!} \prod_{j=0}^{n} (x - x_j).$$

### Second Barycentric Formula
Precompute $$w_j$$ once ($$O(n^2)$$, or $$O(n)$$ in closed form for Chebyshev nodes). Evaluating $$P_n(x)$$ at any new $$x \ne x_j$$ then costs only **$$O(n)$$ flops**, and any common scale factor in $$w_j$$ cancels between numerator and denominator—preventing overflow/underflow even at $$n = 1000$$!

## 4. Worked Examples and Computation

### Example 6.1: Interpolating $$f(x) = \ln x$$ at $$x_0 = 1, x_1 = 2, x_2 = 4$$
With $$y = (0, \ln 2, \ln 4)$$, the weights are $$w = (1/3, -1/2, 1/6)$$; scaling by $$6$$ gives integer weights $$(2, -3, 1)$$. At $$x = 3$$:

$$P_2(3) = \frac{\frac{2}{2}(0) + \frac{-3}{1}(\ln 2) + \frac{1}{-1}(\ln 4)}{\frac{2}{2} + \frac{-3}{1} + \frac{1}{-1}} = \frac{-5 \ln 2}{-3} = \frac{5}{3}\ln 2 \approx 1.155245,$$

compared to $$\ln 3 \approx 1.098612$$ (error $$0.0566$$).

## 5. Applications

1. **`scipy.interpolate.BarycentricInterpolator` and `Chebfun`.** The second barycentric formula is the modern standard for evaluating high-degree interpolants stably.
2. **Shamir's Secret Sharing.** Splitting a cryptographic secret $$S = P_{k-1}(0)$$ across $$N$$ shares $$P_{k-1}(x_i)$$ over a finite field lets any $$k$$ participants recover $$S$$ via Lagrange interpolation at $$x = 0$$.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Find the Lagrange quadratic through $$(0, 1), (1, 3), (2, 7)$$ and simplify.
2. Compute simplified integer barycentric weights for the 4 nodes $$(-3, -1, 1, 3)$$.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$P_2(x) = x^2 + x + 1$$.
2. $$w_j \propto (1, -3, 3, -1)$$.

</details>

### Tier 2: Conceptual Understanding
3. Why can all barycentric weights $$w_j$$ be multiplied by any nonzero constant $$C$$ without changing $$P_n(x)$$, and why does this matter at $$n = 500$$?
4. What does Theorem 6.2 imply when $$f$$ is itself a polynomial of degree $$\le n$$?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. $$C$$ cancels between numerator and denominator, allowing us to rescale weights near $$O(1)$$ to prevent overflow/underflow.
4. $$f^{(n+1)} \equiv 0 \implies P_n \equiv f$$ exactly.

</details>

### Tier 3: Analysis and Proofs
5. Prove Theorem 6.2 by applying Rolle's theorem $$n + 1$$ times to $$g(t) = f(t) - P_n(t) - \frac{f(x) - P_n(x)}{\omega(x)} \omega(t)$$.
6. Prove that $$\sum_{j=0}^n \ell_j(x) \equiv 1$$ for all $$x \in \mathbb{R}$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. $$g$$ vanishes at $$n + 2$$ distinct points $$x_0, \dots, x_n, x$$, so $$g^{(n+1)}(\xi_x) = 0$$ for some $$\xi_x$$; since $$P_n^{(n+1)} \equiv 0$$ and $$\omega^{(n+1)} = (n+1)!$$, the formula follows.
6. $$Q(x) = \sum \ell_j(x)$$ has degree $$\le n$$ and equals $$1$$ at $$n + 1$$ nodes, so $$Q \equiv 1$$ by uniqueness.

</details>

### Tier 4: Comparison and Critical Thinking
7. If $$x$$ lies at distance $$10^{-15}$$ from a node $$x_j$$ (without equaling $$x_j$$), does the second barycentric formula lose precision? Explain.

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. No—both numerator and denominator are dominated by the same huge term $$w_j / (x - x_j)$$ multiplying $$y_j$$ and $$1$$ respectively, so the ratio smoothly and stably approaches $$y_j$$ (Higham 2004). Simply branch on exact equality `x == x_j`.

</details>

### Tier 5: Open Exploration
8. Implement the second barycentric formula in Python and compare its accuracy and evaluation speed on 1000 points against solving a Vandermonde system for $$f(x) = \sin(3x)$$ on $$n = 25$$ Chebyshev nodes.

## Summary
- A unique polynomial of degree $$\le n$$ interpolates any $$n + 1$$ points with distinct abscissae.
- Avoid Vandermonde systems due to exponential ill-conditioning; evaluate interpolants in $$O(n)$$ flops via the backward-stable second barycentric formula.
- Cauchy's remainder $$f(x) - P_n(x) = \frac{f^{(n+1)}(\xi)}{(n+1)!} \prod (x - x_j)$$ separates function smoothness from node placement.
