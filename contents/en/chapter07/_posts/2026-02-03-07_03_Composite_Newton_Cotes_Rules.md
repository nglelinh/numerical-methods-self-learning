---
layout: post
title: "Composite Newton–Cotes Rules: Trapezoidal and Simpson"
chapter: '07'
order: 3
lang: en
categories:
- chapter07
lesson_type: required
excerpt: "Closed and open Newton–Cotes quadrature rules, error bounds for composite trapezoidal O(h^2) and composite Simpson O(h^4) rules, and why high-order uniform rules fail."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Define the degree of precision of a numerical quadrature rule.
- Derive the midpoint, trapezoidal, and Simpson 1/3 rules together with their composite versions on $$m$$ uniform subintervals.
- Use analytical error bounds to choose the minimum subinterval count $$m$$ guaranteeing an error below a prescribed tolerance $$\varepsilon$$.
- Explain why high-degree Newton–Cotes rules ($$n \ge 8$$) develop negative weights and lose numerical stability.

</div>

## 1. Opening Problem

When computing the arc length of an ellipse or tail probabilities of the normal distribution $$\Phi(x) = \frac{1}{\sqrt{2\pi}} \int_{-\infty}^x e^{-t^2/2}\, dt$$, no elementary antiderivative exists. We approximate $$\int_a^b f(x)\, dx$$ by a weighted sum of function values:

$$Q(f) = \sum_{i=0}^{n} w_i f(x_i).$$

The most direct idea is to interpolate $$f$$ by a degree-$$n$$ polynomial at equally spaced nodes on $$[a, b]$$ and integrate that polynomial exactly—the **Newton–Cotes** family. Yet the Runge phenomenon from Chapter 6 immediately raises a warning: should we use a single high-degree polynomial across all of $$[a, b]$$, or subdivide $$[a, b]$$ into many small panels and stitch together low-order rules like trapezoidal and Simpson?

## 2. Intuition and Exploration

On equally spaced nodes, once $$n \ge 8$$, some Newton–Cotes weights $$w_i$$ turn **negative** and grow rapidly in magnitude. At $$n = 10$$, $$\sum \lvert w_i \rvert$$ already exceeds the interval length $$b - a$$ several times over, amplifying rounding errors in $$f(x_i)$$ and causing cancellation.

**Composite quadrature** avoids this completely: split $$[a, b]$$ into $$m$$ equal panels of width $$h = (b-a)/m$$ and apply a low-order rule with strictly positive weights on each panel. Because $$w_i > 0$$ and $$\sum w_i = b - a$$, any perturbation $$\delta$$ in the function evaluations alters the integral by at most $$(b-a)\delta$$, guaranteeing absolute numerical stability for arbitrarily large $$m$$.

Simpson's rule offers a pleasant bonus: built from a quadratic interpolant through 3 points, it might be expected to integrate polynomials only up to degree 2. By symmetry of the three nodes around the midpoint, the cubic error term integrates to zero, upgrading Simpson's rule to **degree of precision 3** and composite error $$O(h^4)$$.

## 3. Formal Definitions and Main Results

**Definition 3.1 (Degree of Precision).** A quadrature rule $$Q(f) = \sum_{i=0}^n w_i f(x_i)$$ has **degree of precision** $$d$$ if $$Q(p) = \int_a^b p(x)\, dx$$ for every polynomial $$p$$ of degree $$\le d$$, while failing for at least one polynomial of degree $$d + 1$$.

**Theorem 3.2 (Elementary Panel Rules on $$[a, b]$$).**

1. **Midpoint rule (open Newton–Cotes, degree 1):**
   $$\int_a^b f(x)\, dx = (b-a) f\left(\frac{a+b}{2}\right) + \frac{(b-a)^3}{24} f''(\xi).$$
2. **Trapezoidal rule (closed Newton–Cotes, degree 1):**
   $$\int_a^b f(x)\, dx = \frac{b-a}{2}\left[f(a) + f(b)\right] - \frac{(b-a)^3}{12} f''(\xi).$$
3. **Simpson 1/3 rule (closed Newton–Cotes, degree 3):** With $$c = (a+b)/2$$ and $$h = (b-a)/2$$:
   $$\int_a^b f(x)\, dx = \frac{h}{3}\left[f(a) + 4f(c) + f(b)\right] - \frac{h^5}{90} f^{(4)}(\xi).$$

**Theorem 3.3 (Composite Rules and Error Formulas).** Partition $$[a, b]$$ by $$x_j = a + jh$$ with $$h = (b-a)/m$$.

- **Composite trapezoidal rule (any $$m \ge 1$$):**
  $$T_m(f) = \frac{h}{2}\left[f(x_0) + 2\sum_{j=1}^{m-1} f(x_j) + f(x_m)\right],$$
  with error (for $$f \in C^2[a,b]$$):
  $$\int_a^b f(x)\, dx - T_m(f) = -\frac{b-a}{12} h^2 f''(\xi) = O(h^2).$$
- **Composite Simpson rule (even $$m$$):**
  $$S_m(f) = \frac{h}{3}\left[f(x_0) + 4\sum_{j \text{ odd}} f(x_j) + 2\sum_{j \text{ even}, \, 0 < j < m} f(x_j) + f(x_m)\right],$$
  with error (for $$f \in C^4[a,b]$$):
  $$\int_a^b f(x)\, dx - S_m(f) = -\frac{b-a}{180} h^4 f^{(4)}(\xi) = O(h^4).$$

*Proof (Composite Simpson).* Summing the single-panel error over the $$m/2$$ pairs $$[x_{2k-2}, x_{2k}]$$ gives

$$-\frac{h^5}{90} \sum_{k=1}^{m/2} f^{(4)}(\xi_k) = -\frac{h^5}{90} \cdot \frac{m}{2} \left(\frac{2}{m} \sum_{k=1}^{m/2} f^{(4)}(\xi_k)\right).$$

By continuity of $$f^{(4)}$$ and the intermediate value theorem, the average equals $$f^{(4)}(\xi)$$ for some $$\xi \in (a, b)$$. Substituting $$mh = b - a$$ yields $$-\frac{b-a}{180} h^4 f^{(4)}(\xi)$$.

**Remark on the midpoint rule:** Its leading error coefficient $$+1/24$$ has half the magnitude and opposite sign compared to trapezoidal's $$-1/12$$. Moreover, because it never evaluates $$f$$ at endpoints $$a, b$$, it handles integrable endpoint singularities directly.

## 4. Worked Examples and Computation

**Example 4.1 (Composite trapezoidal vs. Simpson for $$\int_0^1 e^x \, dx$$).** Exact value: $$e - 1 \approx 1.718281828459$$.

| Subintervals $$m$$ | Step $$h$$ | Trapezoidal $$T_m$$ | Error $$\lvert T_m - I \rvert$$ | Simpson $$S_m$$ | Error $$\lvert S_m - I \rvert$$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 2 | $$0.5$$ | $$1.75393109$$ | $$3.56 \times 10^{-2}$$ | $$1.71886115$$ | $$5.79 \times 10^{-4}$$ |
| 4 | $$0.25$$ | $$1.72722190$$ | $$8.94 \times 10^{-3}$$ | $$1.71831884$$ | $$3.70 \times 10^{-5}$$ |
| 8 | $$0.125$$ | $$1.72051859$$ | $$2.24 \times 10^{-3}$$ | $$1.71828415$$ | $$2.33 \times 10^{-6}$$ |

Doubling $$m$$ reduces trapezoidal error by a factor of 4 ($$O(h^2)$$) and Simpson error by a factor of ~16 ($$O(h^4)$$).

**Example 4.2 (A priori grid sizing for error $$\le 10^{-6}$$).** For $$\int_0^1 e^x \, dx$$, $$\max_{[0,1]} \lvert f'' \rvert = \max_{[0,1]} \lvert f^{(4)} \rvert = e < 2.72$$:
- Composite trapezoidal: $$\frac{2.72}{12 m^2} \le 10^{-6} \implies m \ge 477$$.
- Composite Simpson: $$\frac{2.72}{180 m^4} \le 10^{-6} \implies m \ge 11.1$$; rounding up to an even integer gives $$m = 12$$.

## 5. Applications

- **Integrating discrete sensor data:** When measurements arrive on a fixed grid (e.g., accelerometer velocity logs or flow-meter readings) and $$f(x)$$ cannot be queried at arbitrary points, composite trapezoidal (`scipy.integrate.trapezoid`) and Simpson (`scipy.integrate.simpson`) are the workhorses.
- **Spectral power integration:** Integrating discrete power spectral densities over frequency bands relies on composite trapezoidal rules.
- **Building blocks for higher algorithms:** Composite trapezoidal forms the base column of Romberg integration, while nested Simpson panels drive adaptive Simpson quadrature.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Tabulated data).** Given $$f(0)=1, f(0.5)=1.2, f(1.0)=1.8, f(1.5)=2.1, f(2.0)=2.0$$, approximate $$\int_0^2 f(x)\, dx$$ using composite trapezoidal and composite Simpson with $$m = 4$$.

<details markdown="1">
<summary>Suggested Solution</summary>

With $$h = 0.5$$:
- $$T_4 = \frac{0.5}{2}[1 + 2(1.2 + 1.8 + 2.1) + 2.0] = 3.30$$.
- $$S_4 = \frac{0.5}{3}[1 + 4(1.2 + 2.1) + 2(1.8) + 2.0] = 3.30$$.

</details>

**Exercise 2 (Tier 2 — Choosing $$m$$ a priori).** Find the smallest $$m$$ guaranteeing absolute error $$< 10^{-5}$$ for $$\int_1^2 \ln x \, dx$$ using (a) composite trapezoidal and (b) composite Simpson.

<details markdown="1">
<summary>Suggested Solution</summary>

On $$[1, 2]$$, $$\lvert f''(x) \rvert = x^{-2} \le 1$$ and $$\lvert f^{(4)}(x) \rvert = 6x^{-4} \le 6$$.
- Trapezoidal: $$\frac{1}{12 m^2} \le 10^{-5} \implies m \ge 92$$.
- Simpson: $$\frac{6}{180 m^4} \le 10^{-5} \implies m \ge 7.6$$, so the smallest even integer is $$m = 8$$.

</details>

**Exercise 3 (Tier 3 — Simpson 3/8 degree of precision).** Verify by testing $$1, x, x^2, x^3, x^4$$ on $$[0, 3]$$ that Simpson's 3/8 rule

$$Q_{3/8}(f) = \frac{3h}{8}\left[f(a) + 3f(a+h) + 3f(a+2h) + f(b)\right], \qquad h = \frac{b-a}{3},$$

has degree of precision $$d = 3$$.

<details markdown="1">
<summary>Suggested Solution</summary>

On $$[0, 3]$$ ($$h = 1$$), $$Q_{3/8}$$ matches exact integrals $$3, 4.5, 9, 20.25$$ for $$1, x, x^2, x^3$$, but gives $$49.5 \neq 48.6$$ for $$x^4$$. Thus $$d = 3$$.

</details>

**Exercise 4 (Tier 4 — Stability of positive weights).** Show that if a quadrature rule has degree of precision $$\ge 0$$ and all weights $$w_i \ge 0$$, then evaluation errors $$\lvert \tilde{f}(x_i) - f(x_i) \rvert \le \delta$$ perturb the integral by at most $$(b-a)\delta$$, regardless of $$n$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Exactness on $$f \equiv 1$$ gives $$\sum w_i = b - a$$. Since $$w_i \ge 0$$,

$$\left\lvert \sum_{i=0}^n w_i (\tilde{f}(x_i) - f(x_i)) \right\rvert \le \delta \sum_{i=0}^n w_i = (b-a)\delta.$$

</details>

**Exercise 5 (Tier 5 — Negative weights in high-order Newton–Cotes).** Write a Python script to compute closed Newton–Cotes weights on $$[0, n]$$ for $$n = 2, 4, 6, 8, 10, 12$$, evaluate the stability factor $$\kappa_n = \frac{1}{n}\sum_{i=0}^n \lvert w_i \rvert$$, and test the rules on Runge's function $$\int_{-1}^1 \frac{dx}{1+25x^2}$$.

## Summary

- Newton–Cotes rules integrate polynomial interpolants on uniform grids; midpoint and trapezoidal have degree 1, while Simpson reaches degree 3 by symmetry.
- Composite low-order rules (trapezoidal $$O(h^2)$$, Simpson $$O(h^4)$$) have positive weights and guaranteed numerical stability, whereas high-degree uniform rules suffer negative weights.
- A priori error bounds determine the needed panel count $$m$$ whenever derivative bounds are known.
- The midpoint rule halves the trapezoidal error constant and avoids endpoint evaluations.
