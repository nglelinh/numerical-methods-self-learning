---
layout: post
title: "Richardson Extrapolation and Romberg Integration"
chapter: '07'
order: 2
lang: en
categories:
- chapter07
lesson_type: required
excerpt: "Boosting convergence order via Richardson extrapolation from asymptotic error expansions, the Euler–Maclaurin formula, and the Romberg integration algorithm."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Apply Richardson extrapolation to cancel the leading error term $$c_p h^p$$ from two approximations at step sizes $$h$$ and $$h/2$$.
- Iterate Richardson extrapolation in a triangular tableau to raise accuracy systematically for differentiation and integration.
- Explain via the Euler–Maclaurin formula why composite trapezoidal error contains only even powers of $$h$$.
- Implement Romberg integration with node reuse and identify when endpoint singularities degrade its convergence.

</div>

## 1. Opening Problem

Suppose you approximate $$I = \int_0^1 e^x \, dx = e - 1 \approx 1.718281828459$$ with the composite trapezoidal rule. Using $$m = 2$$ subintervals ($$h = 1/2$$) gives $$T(h) \approx 1.75393109$$ (error $$3.56 \times 10^{-2}$$). Halving the step to $$m = 4$$ ($$h/2 = 1/4$$) gives $$T(h/2) \approx 1.72722190$$ (error $$8.94 \times 10^{-3}$$).

Notice the error ratio: $$3.56 \times 10^{-2} / 8.94 \times 10^{-3} \approx 3.98 \approx 4$$. Because the trapezoidal error drops by almost exactly a factor of 4 when $$h$$ is halved, can we combine the two numbers already computed to cancel the leading error without evaluating $$f$$ at a single additional point?

Compute the linear combination:

$$R = \frac{4 T(h/2) - T(h)}{3} = \frac{4(1.72722190) - 1.75393109}{3} \approx 1.71831884.$$

With one multiplication and one subtraction, the error plummets from $$8.94 \times 10^{-3}$$ to $$3.70 \times 10^{-5}$$—over 240 times more accurate for zero extra function evaluations. This mechanism is **Richardson extrapolation**, and repeating it across successive grid halvings produces **Romberg integration**.

## 2. Intuition and Exploration

Richardson extrapolation acts as an error filter. Suppose a discretization with step $$h$$ satisfies an asymptotic expansion

$$A(h) = I + c_1 h^p + c_2 h^q + c_3 h^r + \dots, \qquad 0 < p < q < r < \dots,$$

where the exponents $$p, q, r$$ are known from theory but the constants $$c_1, c_2, c_3$$ (which depend on unknown higher derivatives of $$f$$) are not. Evaluating at $$h/2$$ shrinks the first error term by exactly $$2^p$$ to $$2^{-p} c_1 h^p$$. Forming $$2^p A(h/2) - A(h)$$ eliminates $$c_1 h^p$$ completely, and dividing by $$2^p - 1$$ restores the coefficient of $$I$$ to 1, leaving an $$O(h^q)$$ error.

Because this linear combination preserves the power-series structure of the remaining terms, we can apply the exact same elimination to the new column to cancel $$O(h^q)$$, then $$O(h^r)$$, building a triangular tableau whose diagonal converges super-algebraically for smooth functions.

## 3. Formal Definitions and Main Results

**Theorem 3.1 (General Richardson Extrapolation).** Suppose $$A(h)$$ satisfies

$$A(h) = I + c_1 h^{p_1} + c_2 h^{p_2} + O(h^{p_3}), \qquad 0 < p_1 < p_2 < p_3,$$

with $$c_1, c_2$$ independent of $$h$$. For any refinement factor $$r > 1$$ (typically $$r = 2$$),

$$A_1(h) = \frac{r^{p_1} A(h/r) - A(h)}{r^{p_1} - 1}$$

satisfies $$A_1(h) = I + \tilde{c}_2 h^{p_2} + O(h^{p_3})$$ with $$\tilde{c}_2 = c_2 \frac{r^{p_1 - p_2} - 1}{r^{p_1} - 1}$$.

*Proof.* Substituting the expansions of $$A(h/r)$$ and $$A(h)$$ into the numerator gives

$$r^{p_1} A(h/r) - A(h) = (r^{p_1} - 1) I + c_1(1 - 1) h^{p_1} + c_2(r^{p_1 - p_2} - 1) h^{p_2} + O(h^{p_3}).$$

Dividing by $$r^{p_1} - 1$$ completes the proof.

**Theorem 3.2 (Euler–Maclaurin Expansion).** Let $$f \in C^{2k+2}[a, b]$$ and let $$T(h)$$ be the composite trapezoidal rule with $$m$$ equal subintervals of width $$h = (b-a)/m$$. Then

$$T(h) = \int_a^b f(x) \, dx + \sum_{j=1}^{k} \frac{B_{2j}}{(2j)!} \left[f^{(2j-1)}(b) - f^{(2j-1)}(a)\right] h^{2j} + O(h^{2k+2}),$$

where $$B_{2j}$$ are the Bernoulli numbers ($$B_2 = 1/6, B_4 = -1/30, B_6 = 1/42, \dots$$).

Crucially, $$T(h)$$ contains **only even powers** $$h^2, h^4, h^6, \dots$$, so each Richardson extrapolation step raises the convergence order by 2 ($$O(h^2) \to O(h^4) \to O(h^6) \to \dots$$).

**Definition 3.3 (Romberg Tableau).** For $$n = 0, 1, 2, \dots$$, let $$h_n = (b-a)/2^n$$ and set the first column to $$R_{n,0} = T(h_n)$$. Subsequent columns satisfy

$$R_{n, k} = R_{n, k-1} + \frac{R_{n, k-1} - R_{n-1, k-1}}{4^k - 1}, \qquad 1 \le k \le n.$$

Each new trapezoidal entry reuses all previously evaluated nodes, requiring only the midpoints of the previous subintervals:

$$R_{n, 0} = \frac{1}{2} R_{n-1, 0} + h_n \sum_{j=1}^{2^{n-1}} f\left(a + (2j-1) h_n\right).$$

Thus row $$n$$ costs only $$2^n + 1$$ total evaluations of $$f$$.

## 4. Worked Examples and Computation

**Example 4.1 (Romberg tableau for $$\int_0^1 e^x \, dx = e - 1 \approx 1.718281828459$$).** Computing $$R_{n,0}$$ for $$m = 1, 2, 4, 8$$ and applying divisors $$4^1 - 1 = 3$$, $$4^2 - 1 = 15$$, $$4^3 - 1 = 63$$ yields:

| $$n$$ | $$m = 2^n$$ | $$R_{n,0}$$ ($$O(h^2)$$) | $$R_{n,1}$$ ($$O(h^4)$$) | $$R_{n,2}$$ ($$O(h^6)$$) | $$R_{n,3}$$ ($$O(h^8)$$) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 0 | 1 | $$1.8591409142$$ | | | |
| 1 | 2 | $$1.7539310925$$ | $$1.7188611519$$ | | |
| 2 | 4 | $$1.7272219046$$ | $$1.7183188419$$ | $$1.7182826879$$ | |
| 3 | 8 | $$1.7205185922$$ | $$1.7182841547$$ | $$1.7182818422$$ | $$1.7182818288$$ |

Diagonal errors shrink dramatically:
- $$\lvert R_{0,0} - I \rvert = 1.41 \times 10^{-1}$$
- $$\lvert R_{1,1} - I \rvert = 5.79 \times 10^{-4}$$ (identical to composite Simpson with $$m = 2$$)
- $$\lvert R_{2,2} - I \rvert = 8.59 \times 10^{-7}$$ (Boole's rule)
- $$\lvert R_{3,3} - I \rvert = 3.2 \times 10^{-10}$$ — 9 accurate digits from just 9 function evaluations.

**Example 4.2 (When Romberg loses speed).** Consider $$\int_0^1 \sqrt{x} \, dx = 2/3$$. Because $$f'(x) = \frac{1}{2\sqrt{x}}$$ blows up at $$x = 0$$, the smoothness hypothesis of Euler–Maclaurin fails. The error expansion of $$T(h)$$ contains fractional powers such as $$O(h^{3/2})$$, so dividing by $$4^k - 1$$ fails to cancel the leading error and convergence slows sharply.

## 5. Applications

- **Spectral accuracy of the periodic trapezoidal rule:** By Euler–Maclaurin, if $$f$$ is smooth and periodic on $$[a, b]$$ so that $$f^{(2j-1)}(b) = f^{(2j-1)}(a)$$ for all $$j$$, every polynomial error term $$h^{2j}$$ vanishes identically! The plain trapezoidal rule then converges faster than any power of $$h$$—the foundation of discrete Fourier analysis and boundary integral methods.
- **Bulirsch–Stoer ODE solvers:** Combining modified midpoint integration with Richardson (or rational) extrapolation produces high-accuracy solvers favored in celestial mechanics.
- **Grid Convergence Index (GCI) in CFD:** Engineers run fluid simulations on two or three nested grids ($$h, h/2, h/4$$) and apply Richardson extrapolation to estimate the continuum limit and quantify discretization uncertainty.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Single extrapolation step).** A first-order method gives $$A(h) = 2.40$$ and $$A(h/2) = 2.25$$. Compute the Richardson extrapolated value $$A_1(h)$$. What would $$A_1(h)$$ be if the method were actually second-order?

<details markdown="1">
<summary>Suggested Solution</summary>

- For $$p = 1$$: $$A_1 = \frac{2(2.25) - 2.40}{1} = 2.10$$.
- For $$p = 2$$: $$A_1 = \frac{4(2.25) - 2.40}{3} = 2.20$$.

</details>

**Exercise 2 (Tier 2 — Equivalence of $$R_{1,1}$$ and Simpson's rule).** Prove algebraically that $$R_{1,1} = \frac{4 R_{1,0} - R_{0,0}}{3}$$ equals the single-panel Simpson rule on $$[a, b]$$:

$$S(a, b) = \frac{b-a}{6}\left[f(a) + 4 f\left(\frac{a+b}{2}\right) + f(b)\right].$$

<details markdown="1">
<summary>Suggested Solution</summary>

With $$m = (a+b)/2$$ and $$H = b - a$$, $$R_{0,0} = \frac{H}{2}[f(a)+f(b)]$$ and $$R_{1,0} = \frac{H}{4}[f(a)+2f(m)+f(b)]$$. Hence

$$\frac{4 R_{1,0} - R_{0,0}}{3} = \frac{H[f(a)+2f(m)+f(b)] - \frac{H}{2}[f(a)+f(b)]}{3} = \frac{H}{6}[f(a)+4f(m)+f(b)].$$

</details>

**Exercise 3 (Tier 3 — Empirical convergence order).** Suppose $$A(h) = I + c h^p + O(h^{p+1})$$ with unknown $$p$$, and you compute $$A(h)$$, $$A(h/2)$$, and $$A(h/4)$$. Show that

$$p \approx \log_2 \left\lvert \frac{A(h) - A(h/2)}{A(h/2) - A(h/4)} \right\rvert.$$

<details markdown="1">
<summary>Suggested Solution</summary>

Neglecting $$O(h^{p+1})$$, $$A(h) - A(h/2) \approx c h^p (1 - 2^{-p})$$ and $$A(h/2) - A(h/4) \approx 2^{-p} [A(h) - A(h/2)]$$. Taking the ratio and base-2 logarithm recovers $$p$$.

</details>

**Exercise 4 (Tier 4 — Hand Romberg calculation).** Compute $$R_{0,0}, R_{1,0}, R_{2,0}, R_{1,1}, R_{2,1}, R_{2,2}$$ for $$\int_0^1 \frac{4}{1+x^2}\, dx = \pi$$ and find the error of $$R_{2,2}$$.

<details markdown="1">
<summary>Suggested Solution</summary>

With $$f(0)=4, f(0.25)=64/17, f(0.5)=3.2, f(0.75)=2.56, f(1)=2$$:
- $$R_{0,0} = 3.00000000$$, $$R_{1,0} = 3.10000000$$, $$R_{2,0} = 3.13117647$$.
- $$R_{1,1} = 3.13333333$$, $$R_{2,1} = 3.14156863$$.
- $$R_{2,2} = (16 \cdot 3.14156863 - 3.13333333)/15 = 3.14211765$$ (error $$5.25 \times 10^{-4}$$).

</details>

**Exercise 5 (Tier 5 — Smooth periodic vs. singular integrand).** Implement `romberg(f, a, b, tol)` in Python with node reuse. Test it on (a) $$\int_0^{2\pi} e^{\cos x}\, dx$$, (b) $$\int_0^1 e^x\, dx$$, and (c) $$\int_0^1 \sqrt{x}\, dx$$. Compare function evaluations needed for $$10^{-10}$$ accuracy and explain the contrast via Euler–Maclaurin.

## Summary

- Richardson extrapolation combines approximations at multiple step sizes to cancel leading $$c_k h^{p_k}$$ error terms without knowing $$c_k$$.
- By Euler–Maclaurin, composite trapezoidal error on smooth functions contains only even powers $$h^2, h^4, h^6, \dots$$
- Romberg integration iterates extrapolation on halved trapezoidal grids, reusing all prior function evaluations and boosting accuracy to $$O(h^{2k+2})$$ in column $$k$$.
- Endpoint derivative singularities break the even-power expansion; handle them via change of variables or adaptive quadrature instead.
