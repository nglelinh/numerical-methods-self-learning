---
layout: post
title: "Newton Divided Differences and Hermite Interpolation"
chapter: '06'
order: 2
lang: en
categories:
- chapter06
lesson_type: required
excerpt: "Incremental polynomial interpolation via Newton divided-difference tables, nested Horner evaluation, and Hermite interpolation matching derivatives."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- construct a **Newton divided-difference table** $$f[x_0, \dots, x_k]$$ and evaluate the Newton interpolant in $$O(n)$$ flops via nested Horner multiplication;
- append a new data point $$(x_{n+1}, y_{n+1})$$ without recomputing previous coefficients;
- connect $$k$$-th divided differences to $$k$$-th derivatives and extend the table directly to **Hermite interpolation** matching both $$f(x_i)$$ and $$f'(x_i)$$;
- state and apply the Hermite interpolation error bound.

</div>

## 1. Opening Problem

Suppose you have already built a degree-4 interpolant through 5 data points, and a sensor delivers a 6th point $$(x_5, y_5)$$. Standard Lagrange interpolation forces you to recompute all 6 basis polynomials from scratch. Moreover, in robotics or physics, each time sample $$t_i$$ often comes with both **position** $$f(t_i)$$ and **velocity** $$f'(t_i)$$. **Newton divided differences** solve both problems simultaneously in one unified framework.

## 2. Intuition and Exploration

Writing $$P_n$$ in the progressive **Newton basis**:

$$P_n(x) = c_0 + c_1(x - x_0) + c_2(x - x_0)(x - x_1) + \dots + c_n \prod_{j=0}^{n-1}(x - x_j)$$

makes the interpolation matrix lower triangular! Adding $$(x_{n+1}, y_{n+1})$$ leaves $$c_0, \dots, c_n$$ untouched and appends a single term $$c_{n+1} \prod_{j=0}^n (x - x_j)$$.

Even better, taking $$x_1 \to x_0$$ in $$f[x_0, x_1] = \frac{f(x_1) - f(x_0)}{x_1 - x_0}$$ produces $$f'(x_0)$$. To match both $$f(x_i)$$ and $$f'(x_i)$$ (**Hermite interpolation**), simply **duplicate each node** $$z_{2i} = z_{2i+1} = x_i$$ in the divided-difference table and replace the $$0/0$$ entries $$f[x_i, x_i]$$ with $$f'(x_i)$$!

## 3. Formal Definitions and Main Results

### Definition 6.1 (Newton Divided Differences)
$$f[x_i] = f(x_i)$$, and recursively for $$k \ge 1$$:

$$f[x_i, \dots, x_{i+k}] = \frac{f[x_{i+1}, \dots, x_{i+k}] - f[x_i, \dots, x_{i+k-1}]}{x_{i+k} - x_i}.$$

### Theorem 6.3 (Newton Form and Mean-Value Property)
1. $$P_n(x) = f[x_0] + f[x_0, x_1](x - x_0) + \dots + f[x_0, \dots, x_n] \prod_{j=0}^{n-1}(x - x_j)$$.
2. Divided differences are symmetric in their arguments, and for $$f \in C^k([a, b])$$ there exists $$\xi \in (a, b)$$ such that $$f[x_0, \dots, x_k] = f^{(k)}(\xi) / k!$$.

### Theorem 6.4 (Hermite Interpolation and Remainder)
Given $$n + 1$$ distinct nodes $$x_0, \dots, x_n$$ with values $$f(x_i)$$ and derivatives $$f'(x_i)$$, there exists a **unique** polynomial $$H_{2n+1}$$ of degree $$\le 2n + 1$$ satisfying $$H_{2n+1}(x_i) = f(x_i)$$ and $$H'_{2n+1}(x_i) = f'(x_i)$$. For $$f \in C^{2n+2}([a, b])$$,

$$f(x) - H_{2n+1}(x) = \frac{f^{(2n+2)}(\xi_x)}{(2n + 2)!} \prod_{i=0}^{n} (x - x_i)^2.$$

## 4. Worked Examples and Computation

### Example 6.2: Divided-Difference Table for $$(0, 1), (1, 2), (2, 1), (3, 10)$$

| $$x_i$$ | $$f[\cdot]$$ | Order 1 | Order 2 | Order 3 |
|---:|---:|---:|---:|---:|
| 0 | **1** | | | |
| 1 | 2 | **1** | | |
| 2 | 1 | $$-1$$ | **$$-1$$** | |
| 3 | 10 | 9 | 5 | **2** |

Reading the top diagonal gives $$P_3(x) = 1 + 1 \cdot x - 1 \cdot x(x - 1) + 2 \cdot x(x - 1)(x - 2)$$, which evaluates by nested Horner at $$x = 1.5$$ to $$1.0$$.

### Example 6.3: Cubic Hermite on $$[0, 1]$$
Matching $$f(0) = 0, f'(0) = 1, f(1) = 1, f'(1) = 0$$ with $$z = (0, 0, 1, 1)$$ yields $$f[0, 0] = 1, f[0, 1] = 1, f[1, 1] = 0$$, then $$f[0, 0, 1] = 0, f[0, 1, 1] = -1$$, and $$f[0, 0, 1, 1] = -1$$, giving $$H_3(x) = x - x^2(x - 1) = -x^3 + x^2 + x$$.

## 5. Applications

1. **Cubic Hermite and Bézier Curves in Computer Graphics.** CAD splines, vector fonts, and keyframe animation chains are piecewise cubic Hermite polynomials matching endpoints and tangents.
2. **Gaussian Quadrature Proofs.** Hermite interpolation directly establishes the exactness degree $$2n - 1$$ of $$n$$-point Gaussian quadrature (Lesson 7.5).

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Build the divided-difference table for $$(1, 0), (2, 3), (4, 15)$$, write $$P_2(x)$$, then append $$(5, 24)$$ to update to $$P_3(x)$$.
2. Find the cubic Hermite polynomial satisfying $$H(0) = 1, H'(0) = 0, H(1) = 0, H'(1) = 0$$.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$P_2(x) = x^2 - 1$$; appending $$(5, 24)$$ gives $$f[1, 2, 4, 5] = 0$$, so $$P_3(x) = x^2 - 1$$.
2. $$H(x) = 1 - 3x^2 + 2x^3$$.

</details>

### Tier 2: Conceptual Understanding
3. How can a Newton divided-difference table be computed **in place** using a single 1D array of length $$n + 1$$?
4. Geometrically, what happens to a cubic Hermite curve on $$[0, 1]$$ if you double both endpoint tangent magnitudes while keeping their directions fixed?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. At order $$k$$, loop backward `i = n, n-1, ..., k` updating `c[i] = (c[i] - c[i-1]) / (x[i] - x[i-k])`; `c[0..n]` finishes holding the exact top diagonal.
4. The curve retains the same endpoints and entry/exit angles, but bulges farther along the tangents before turning.

</details>

### Tier 3: Analysis and Proofs
5. Show that $$f[x_0, \dots, x_n]$$ equals the leading coefficient (of $$x^n$$) in $$P_n(x)$$.
6. Deduce from Theorem 6.4 that for $$f \in C^4([0, h])$$, the maximum error of cubic Hermite interpolation on $$[0, h]$$ is bounded by $$\frac{h^4}{384} \max_{[0, h]} \lvert f^{(4)} \rvert$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. Only the last term $$f[x_0, \dots, x_n] \prod_{j=0}^{n-1}(x - x_j)$$ contains $$x^n$$, with coefficient $$f[x_0, \dots, x_n]$$.
6. $$\max_{x \in [0, h]} x^2(h - x)^2 = (h/2)^4 = h^4/16$$; dividing by $$4! = 24$$ gives $$h^4 / 384$$.

</details>

### Tier 4: Comparison and Critical Thinking
7. Compare Newton's form vs. the second barycentric form for (a) streaming data points added one by one; (b) fixed high-degree Chebyshev nodes evaluated at 10,000 points.

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. (a) Newton wins since appending a node takes $$O(n)$$ without redoing prior work. (b) Barycentric Lagrange wins on high-degree stability ($$n > 30$$) with closed-form Chebyshev weights.

</details>

### Tier 5: Open Exploration
8. Implement in-place `newton_divided_diff(x, y)` and nested-Horner `newton_eval(x_nodes, coef, x_val)` in Python and test on $$f(x) = e^x$$ for $$n = 6$$.

## Summary
- Newton divided differences build interpolants incrementally ($$O(n)$$ per added node) and evaluate via nested Horner in $$O(n)$$ flops.
- Duplicating nodes and substituting $$f[x_i, x_i] = f'(x_i)$$ seamlessly produces **Hermite interpolation** matching values and derivatives.
- The Hermite error scales as $$\prod (x - x_i)^2 / (2n + 2)!$$, underpinning cubic Hermite and Bézier curves.
