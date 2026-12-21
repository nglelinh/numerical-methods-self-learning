---
layout: post
title: "Runge's Phenomenon, Lebesgue Constants, and Chebyshev Nodes"
chapter: '06'
order: 3
lang: en
categories:
- chapter06
lesson_type: required
excerpt: "Why higher-degree interpolation on equispaced nodes diverges to infinity, minimizing the nodal polynomial via Chebyshev nodes, and exponential convergence."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- explain **Runge's phenomenon** on $$f(x) = (1 + 25x^2)^{-1}$$ with equispaced nodes and why adding more equally spaced points can worsen accuracy;
- define the **Lebesgue constant** $$\Lambda_n$$ and contrast exponential growth $$O(2^n / (n\ln n))$$ (equispaced) with logarithmic growth $$O(\ln n)$$ (Chebyshev);
- state the minimax property of **Chebyshev polynomials** $$T_n(x) = \cos(n \arccos x)$$ and map **Chebyshev nodes** to any interval $$[a, b]$$;
- combine Chebyshev nodes with barycentric evaluation for rock-solid high-degree interpolation.

</div>

## 1. Opening Problem

Take the smooth, infinitely differentiable bell-shaped **Runge function**:

$$f(x) = \frac{1}{1 + 25 x^2}, \qquad x \in [-1, 1].$$

Interpolating $$f$$ at $$n + 1$$ **equispaced** nodes gives maximum error:
- $$n = 6$$: **$$0.617$$**;
- $$n = 10$$: **$$1.916$$**;
- $$n = 14$$: **$$7.195$$** (more than 7× the height of $$f$$ itself!)—diverging wildly to $$\infty$$ near $$\pm 1$$!

Now keep the exact same function and degree, and merely cluster the sample nodes toward the endpoints (**Chebyshev nodes**):
- $$n = 6$$: $$0.264$$;
- $$n = 10$$: $$0.109$$;
- $$n = 14$$: **$$0.0466$$**—converging exponentially to $$0$$!

Why does moving the sample locations turn catastrophic divergence into rapid convergence?

## 2. Intuition and Exploration

In Cauchy's remainder $$f(x) - P_n(x) = \frac{f^{(n+1)}(\xi)}{(n+1)!} \omega_{n+1}(x)$$, equispaced nodes make $$\omega_{n+1}(x) = \prod (x - x_j)$$ tiny at the center but **enormous near $$\pm 1$$**. Projecting equally spaced points on the **upper unit semicircle** vertically down onto $$[-1, 1]$$:

$$x_j = \cos\!\left(\frac{(2j + 1)\pi}{2(n + 1)}\right), \qquad j = 0, 1, \dots, n,$$

clusters nodes near $$\pm 1$$ with density $$\propto 1/\sqrt{1 - x^2}$$, flattening $$\lvert \omega_{n+1}(x) \rvert$$ evenly across $$[-1, 1]$$ to its **absolute mathematical minimum** $$2^{-n}$$!

## 3. Formal Definitions and Main Results

### Definition 6.2 (Chebyshev Polynomials and Nodes)
$$T_n(x) = \cos(n \arccos x)$$ satisfies $$T_0(x) = 1, \; T_1(x) = x, \; T_{n+1}(x) = 2x T_n(x) - T_{n-1}(x)$$, has leading coefficient $$2^{n-1}$$ ($$n \ge 1$$), and equioscillates between $$-1$$ and $$+1$$.

On a general interval $$[a, b]$$, the $$n + 1$$ **Chebyshev nodes** (roots of $$T_{n+1}$$) are:

$$x_j = \frac{a + b}{2} + \frac{b - a}{2} \cos\!\left(\frac{(2j + 1)\pi}{2(n + 1)}\right), \qquad j = 0, 1, \dots, n.$$

### Theorem 6.5 (Chebyshev Minimax Property)
Among all monic polynomials $$q$$ of degree $$n + 1$$ on $$[-1, 1]$$, $$2^{-n} T_{n+1}(x)$$ uniquely minimizes the uniform norm:

$$\min_{\text{monic } q \text{ deg } n+1} \max_{x \in [-1, 1]} \lvert q(x) \rvert = \frac{1}{2^n}.$$

### Definition 6.3 (Lebesgue Constant)
With $$\Lambda_n = \max_{x \in [-1, 1]} \sum_{j=0}^n \lvert \ell_j(x) \rvert$$, every continuous $$f$$ satisfies $$\lVert f - P_n \rVert_\infty \le (1 + \Lambda_n) E_n^*(f)$$:
- **Equispaced nodes:** $$\Lambda_n \sim \frac{2^{n+1}}{e \, n \ln n}$$ (exponential blow-up!).
- **Chebyshev nodes:** $$\Lambda_n \le \frac{2}{\pi} \ln(n + 1) + 1$$ (even at $$n = 1000$$, $$\Lambda_{1000} < 5.4$$!).

## 4. Worked Examples and Computation

### Example 6.4: Runge Function Error Comparison

| Degree $$n$$ | Max error (equispaced) | Max error (Chebyshev) |
|---:|---:|---:|
| 6 | $$6.17 \times 10^{-1}$$ | $$2.64 \times 10^{-1}$$ |
| 10 | $$1.92 \times 10^{0}$$ | $$1.09 \times 10^{-1}$$ |
| 14 | $$7.19 \times 10^{0}$$ | $$4.66 \times 10^{-2}$$ |

At $$n = 14$$, Chebyshev is already **154× more accurate**; by $$n = 50$$, Chebyshev drops to $$\sim 10^{-5}$$ while equispaced explodes past $$10^8$$!

### Example 6.5: Barycentric Chebyshev Interpolation in Python

```python
import numpy as np
from scipy.interpolate import BarycentricInterpolator

f = lambda x: 1.0 / (1.0 + 25.0 * x**2)
n = 30
j = np.arange(n + 1)
x_cheb = np.cos((2 * j + 1) * np.pi / (2 * (n + 1)))
p_cheb = BarycentricInterpolator(x_cheb, f(x_cheb))

xs = np.linspace(-1, 1, 2001)
print(f"n={n}, Chebyshev max error = {np.max(np.abs(f(xs) - p_cheb(xs))):.3e}")
```

## 5. Applications

1. **`Chebfun` (Oxford).** Represents smooth functions on $$[a, b]$$ as adaptive Chebyshev interpolants to full `1e-16` accuracy, turning calculus into fast polynomial algebra.
2. **Chebyshev Electronic Filters and Spectral Collocation.** Solves smooth PDEs with exponential accuracy on Chebyshev grids instead of second-order uniform grids.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Write $$T_2(x), T_3(x), T_4(x)$$ explicitly from $$T_{n+1}(x) = 2x T_n(x) - T_{n-1}(x)$$.
2. Compute the 4 Chebyshev nodes ($$n = 3$$) on $$[0, 4]$$.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$T_2 = 2x^2 - 1$$; $$T_3 = 4x^3 - 3x$$; $$T_4 = 8x^4 - 8x^2 + 1$$.
2. On $$[-1, 1]$$: $$\pm 0.9239, \pm 0.3827$$; mapped to $$[0, 4]$$: $$3.8478, 2.7654, 1.2346, 0.1522$$.

</details>

### Tier 2: Conceptual Understanding
3. Why does equispaced interpolation diverge on $$f(x) = 1/(1 + 25x^2)$$ even though $$f \in C^\infty(\mathbb{R})$$? (Hint: complex poles!)
4. When measurements are **forced to be equally spaced** in time, what should replace high-degree global polynomials?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. Complex poles at $$z = \pm 0.2 i$$ lie inside the equispaced convergence lens, causing $$f^{(n+1)}$$ to outgrow $$\omega_{n+1}/(n+1)!$$ near $$\pm 1$$.
4. Piecewise **Cubic Splines** (Lesson 6.4) or low-degree least-squares regression.

</details>

### Tier 3: Analysis and Proofs
5. Prove Theorem 6.5 by contradiction using the $$n + 2$$ alternating extrema $$t_k = \cos(k\pi/(n+1))$$ of $$T_{n+1}$$.
6. Prove that for $$f(x) = \sin x$$ on $$[-1, 1]$$ with $$n + 1$$ Chebyshev nodes, $$\max_{[-1, 1]} \lvert \sin x - P_n(x) \rvert \le \frac{1}{2^n (n+1)!}$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. If monic $$q$$ had $$\max \lvert q \rvert < 2^{-n}$$, then $$h = 2^{-n} T_{n+1} - q$$ would alternate sign at $$n + 2$$ points, forcing $$n + 1$$ roots despite $$\deg h \le n$$, contradiction.
6. Since $$\lvert (\sin x)^{(n+1)} \rvert \le 1$$ and $$\max \lvert \omega_{n+1} \rvert = 2^{-n}$$, Theorem 6.2 yields $$\frac{1}{2^n (n+1)!}$$.

</details>

### Tier 4: Comparison and Critical Thinking
7. How many Chebyshev nodes approximate $$\sin x$$ on $$[-1, 1]$$ to $$10^{-15}$$, compared to piecewise linear lookup tables (error $$h^2/8$$)?

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. Chebyshev: $$n = 13$$ (**14 nodes**). Piecewise linear: $$h^2/8 \le 10^{-15} \implies$$ **22 million nodes**!

</details>

### Tier 5: Open Exploration
8. Plot the Lebesgue function $$L_{15}(x) = \sum_{j=0}^{15} \lvert \ell_j(x) \rvert$$ in Python for equispaced vs. Chebyshev nodes on $$[-1, 1]$$ to visualize the 500× endpoint amplification of equispaced grids.

## Summary
- High-degree interpolation on equispaced nodes suffers Runge's phenomenon because its Lebesgue constant grows exponentially as $$O(2^n / (n\ln n))$$.
- **Chebyshev nodes** minimize $$\max \lvert \omega_{n+1} \rvert = 2^{-n}$$ and hold $$\Lambda_n = O(\ln n)$$, delivering exponential convergence for analytic functions.
- On fixed equispaced data, switch to piecewise **Cubic Splines** (Lesson 6.4) instead of raising global polynomial degree.
