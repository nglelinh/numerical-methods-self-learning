---
layout: post
title: "Cubic Spline Interpolation"
chapter: '06'
order: 4
lang: en
categories:
- chapter06
lesson_type: required
excerpt: "Eliminating Runge's phenomenon on arbitrary grids via C^2 piecewise cubics, an O(n) tridiagonal system, and minimum bending energy."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- define a $$C^2$$ **cubic spline** and count the $$4n$$ unknowns and $$4n - 2$$ interior continuity equations;
- distinguish **Natural**, **Clamped**, and **Not-a-Knot** boundary conditions (`scipy.interpolate.CubicSpline` default);
- assemble the strictly diagonally dominant **tridiagonal system** for $$M_i = S''(x_i)$$ and solve it in $$O(n)$$ via the Thomas algorithm (Lesson 3.5);
- state Holladay's **minimum bending energy** theorem and the $$O(h^4)$$ convergence bound.

</div>

## 1. Opening Problem

Often you cannot choose Chebyshev nodes: hourly weather readings, GPS tracks, or airfoil coordinates arrive on a fixed grid $$a = x_0 < x_1 < \dots < x_n = b$$. Global polynomial interpolation oscillates (Runge), while piecewise linear interpolation ($$C^0$$) has sharp corners with infinite acceleration.

Draftsmen historically bent a thin wooden strip (**spline**) through fixed pins; physics minimizes its **bending energy** $$\int (y'')^2 dx$$. Remarkably, the exact mathematical minimizer is the **Natural Cubic Spline**—piecewise cubic, globally $$C^2$$ smooth, immune to Runge's phenomenon, and computable in $$O(n)$$ flops!

## 2. Intuition and Exploration

On each subinterval $$[x_i, x_{i+1}]$$ ($$h_i = x_{i+1} - x_i$$), we place a cubic $$S_i(x)$$ ($$4n$$ coefficients total) subject to:
1. Interpolation at both endpoints of every subinterval ($$2n$$ equations);
2. $$C^1$$ continuity at all $$n - 1$$ interior knots ($$n - 1$$ equations);
3. $$C^2$$ continuity at all $$n - 1$$ interior knots ($$n - 1$$ equations).

That leaves **2 boundary conditions**:
- **Natural:** $$S''(x_0) = S''(x_n) = 0$$ (free ends).
- **Clamped:** $$S'(x_0) = f'(a), \; S'(x_n) = f'(b)$$ (uniform $$O(h^4)$$ accuracy to the boundary).
- **Not-a-Knot (SciPy/MATLAB default):** Forces $$S'''$$ continuous at $$x_1$$ and $$x_{n-1}$$ (achieves $$O(h^4)$$ without requiring derivative values!).

## 3. Formal Definitions and Main Results

### Tridiagonal System for Second Derivatives $$M_i = S''(x_i)$$
Integrating linear $$S_i''(x)$$ twice on $$[x_i, x_{i+1}]$$ gives:

$$S_i(x) = \frac{M_i}{6 h_i}(x_{i+1} - x)^3 + \frac{M_{i+1}}{6 h_i}(x - x_i)^3 + \left(\frac{y_i}{h_i} - \frac{M_i h_i}{6}\right)(x_{i+1} - x) + \left(\frac{y_{i+1}}{h_i} - \frac{M_{i+1} h_i}{6}\right)(x - x_i).$$

Enforcing $$S'_{i-1}(x_i) = S'_i(x_i)$$ for $$i = 1, \dots, n - 1$$ yields the **strictly diagonally dominant tridiagonal system**:

$$h_{i-1} M_{i-1} + 2(h_{i-1} + h_i) M_i + h_i M_{i+1} = 6 \left( \frac{y_{i+1} - y_i}{h_i} - \frac{y_i - y_{i-1}}{h_{i-1}} \right).$$

Because $$2(h_{i-1} + h_i) > h_{i-1} + h_i$$, Theorem 3.6 guarantees a unique solution via the $$O(n)$$ Thomas algorithm with zero pivoting!

### Theorem 6.6 (Holladay's Minimum Bending Energy Theorem)
Among all $$g \in C^2([a, b])$$ interpolating $$(x_0, y_0), \dots, (x_n, y_n)$$, the Natural Cubic Spline $$S$$ uniquely minimizes $$\int_a^b (g''(x))^2 dx$$. Moreover, for $$f \in C^4([a, b])$$ on a uniform grid $$h$$, Clamped and Not-a-Knot cubic splines satisfy

$$\max_{x \in [a, b]} \lvert f(x) - S(x) \rvert \le \frac{5}{384} h^4 \max_{x \in [a, b]} \lvert f^{(4)}(x) \rvert.$$

## 4. Worked Examples and Computation

### Example 6.6: Natural Cubic Spline Through $$(0, 0), (1, 1), (2, 0)$$
With $$h_0 = h_1 = 1$$ and $$M_0 = M_2 = 0$$, the single interior equation is $$4 M_1 = 6(-1 - 1) = -12 \implies M_1 = -3$$. Thus:
- On $$[0, 1]$$: $$S_0(x) = -\frac{1}{2}x^3 + \frac{3}{2}x$$;
- On $$[1, 2]$$: $$S_1(x) = -\frac{1}{2}(2 - x)^3 + \frac{3}{2}(2 - x)$$.

At $$x = 1$$: value $$1$$, first derivative $$0$$, second derivative $$-3$$—perfectly $$C^2$$!

### Example 6.7: Cubic Spline on Runge's Function in Python

```python
import numpy as np
from scipy.interpolate import CubicSpline

f = lambda x: 1.0 / (1.0 + 25.0 * x**2)
x_eq = np.linspace(-1, 1, 15)
cs = CubicSpline(x_eq, f(x_eq), bc_type="not-a-knot")

xs = np.linspace(-1, 1, 2001)
print(f"CubicSpline (15 equispaced nodes) max error = {np.max(np.abs(f(xs) - cs(xs))):.4e}")
```

## 5. Applications

1. **CAD/CAM and Robot Trajectory Planning.** $$C^2$$ continuity guarantees continuous acceleration (bounded jerk) through waypoints.
2. **Yield Curve Construction in Quantitative Finance.** Interpolating interest rates across discrete bond maturities (1Y, 2Y, 5Y, 10Y, 30Y).

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Find the Natural Cubic Spline through $$(0, 1), (1, 2), (2, 5)$$ and verify $$C^2$$ continuity at $$x = 1$$.
2. For $$n = 100$$ nodes, what is the tridiagonal system size for Natural Cubic Spline and roughly how many flops does Thomas take?

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$M_1 = 3, M_0 = M_2 = 0$$; $$S_0(x) = \frac{1}{2}x^3 + \frac{1}{2}x + 1$$, $$S_1(x) = \frac{1}{2}(2 - x)^3 + \frac{7}{2}x - 2$$.
2. $$99 \times 99$$ tridiagonal system, $$\approx 800$$ flops.

</details>

### Tier 2: Conceptual Understanding
3. Why does a Natural Cubic Spline **fail** to reproduce $$f(x) = x^3$$ on $$[0, 2]$$ exactly, whereas Not-a-Knot reproduces it **identically**?
4. Why does perturbing one data value $$y_k$$ affect a cubic spline mostly locally around $$x_k$$ rather than globally?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. Natural forces $$S''(2) = 0 \ne f''(2) = 12$$, whereas Not-a-Knot forces continuous $$S'''$$ and recovers the single global cubic $$x^3$$.
4. Entries of the inverse of a strictly diagonally dominant tridiagonal matrix decay exponentially away from the diagonal.

</details>

### Tier 3: Analysis and Proofs
5. Prove Theorem 6.6 by writing $$e = g - S$$, integrating $$\int_a^b S'' e'' dx = 0$$ by parts, and expanding $$\int_a^b (g'')^2$$.
6. Prove that on a uniform grid $$h_i = h$$, the Natural Cubic Spline tridiagonal matrix has $$\kappa_\infty \le 3$$ independent of $$n$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. Piecewise integration by parts cancels interior boundary terms via $$C^2$$ continuity and endpoint terms via $$S''(a) = S''(b) = 0$$, leaving $$-\sum S'''_i (e(x_{i+1}) - e(x_i)) = 0$$.
6. Rescaled matrix is $$4I + B$$ with $$\lVert B \rVert_\infty = 2$$, so $$\lVert A \rVert_\infty = 6$$ and $$\lVert A^{-1} \rVert_\infty \le 1/(4 - 2) = 1/2 \implies \kappa_\infty \le 3$$.

</details>

### Tier 4: Comparison and Critical Thinking
7. When measurements contain **substantial random noise**, why should you replace interpolating cubic splines with **smoothing splines**?

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. Interpolating splines faithfully wiggle through every noisy data point; smoothing splines minimize $$\sum (y_i - S(x_i))^2 + \lambda \int (S''(x))^2 dx$$ to trade fidelity against smoothness.

</details>

### Tier 5: Open Exploration
8. Verify $$O(h^4)$$ convergence of `CubicSpline` (`natural` vs. `not-a-knot` vs. `clamped`) in Python on $$f(x) = e^x \sin(2x)$$ over $$[0, 2]$$ for $$n = 10, 20, 40, 80$$.

## Summary
- Cubic splines piece together $$C^2$$ cubics, completely avoiding Runge's phenomenon on arbitrary grids.
- Solving for $$M_i = S''(x_i)$$ reduces to a strictly diagonally dominant tridiagonal system solved in $$O(n)$$ flops with $$\kappa_\infty \le 3$$.
- Natural cubic splines minimize bending energy $$\int (S'')^2 dx$$; Clamped and Not-a-Knot achieve uniform $$O(h^4)$$ accuracy.
