---
layout: post
title: "Gaussian Quadrature (Gauss–Legendre and Gauss–Chebyshev)"
chapter: '07'
order: 5
lang: en
categories:
- chapter07
lesson_type: required
excerpt: "Optimizing both nodes and weights simultaneously to reach maximum degree of precision 2n-1, connections to orthogonal polynomial roots, interval mapping, and the Golub–Welsch eigenvalue algorithm."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Prove why an $$n$$-point quadrature rule has maximum degree of precision $$2n - 1$$ and achieves it uniquely at the roots of the degree-$$n$$ orthogonal polynomial.
- Apply Gauss–Legendre (with linear interval mapping from $$[a, b]$$ to $$[-1, 1]$$) and Gauss–Chebyshev quadrature.
- Use the Golub–Welsch theorem to compute Gaussian nodes and weights from the eigenvalues and eigenvectors of a symmetric tridiagonal Jacobi matrix.
- Compare the convergence of Gaussian quadrature, composite Simpson, and Romberg on both analytic and low-regularity integrands.

</div>

## 1. Opening Problem

In Lesson 07_03, composite Simpson with $$m = 8$$ subintervals (9 function evaluations) approximated $$\int_0^1 e^x\, dx$$ with error $$2.33 \times 10^{-6}$$. Now try a rule using just **3** carefully chosen points on $$[0, 1]$$:

$$x_1 = \frac{1}{2}\left(1 - \sqrt{\frac{3}{5}}\right), \qquad x_2 = \frac{1}{2}, \qquad x_3 = \frac{1}{2}\left(1 + \sqrt{\frac{3}{5}}\right),$$

with weights $$w_1 = \frac{5}{18}$$, $$w_2 = \frac{4}{9}$$, $$w_3 = \frac{5}{18}$$. The result is $$1.718281004373$$—an error of only $$8.24 \times 10^{-7}$$, nearly three times more accurate than 9-point Simpson at **one-third the cost**.

Why? Newton–Cotes rules fix equally spaced nodes in advance and optimize only the $$n$$ weights $$w_i$$, throwing away half the degrees of freedom. Carl Friedrich Gauss asked: if we optimize **both the $$n$$ nodes $$x_i$$ and the $$n$$ weights $$w_i$$** ($$2n$$ parameters total), can we integrate every polynomial up to degree $$2n - 1$$ exactly?

## 2. Intuition and Exploration

Demanding exactness on $$1, x, \dots, x^{2n-1}$$ produces $$2n$$ nonlinear equations in $$2n$$ unknowns—intractable to solve directly for large $$n$$. Orthogonal polynomials (Lesson 06_05) turn this into a three-line proof.

Divide any polynomial $$p(x)$$ of degree $$\le 2n - 1$$ by the degree-$$n$$ orthogonal polynomial $$\phi_n(x)$$ (orthogonal to all lower-degree polynomials with respect to weight $$\omega(x) > 0$$):

$$p(x) = q(x) \phi_n(x) + r(x), \qquad \deg q \le n - 1, \quad \deg r \le n - 1.$$

Under the weighted integral, $$\int_a^b \omega(x) q(x) \phi_n(x)\, dx = 0$$ by orthogonality. On the quadrature side, choosing $$x_1, \dots, x_n$$ as the $$n$$ **roots of $$\phi_n(x)$$** forces $$\phi_n(x_i) = 0$$, killing $$q(x_i)\phi_n(x_i)$$ as well. Only $$r(x)$$ of degree $$\le n - 1$$ remains, which any interpolatory rule with Lagrange weights integrates exactly.

## 3. Formal Definitions and Main Results

**Theorem 3.1 (Gaussian Quadrature Theorem).** Let $$\omega(x) \ge 0$$ on $$(a, b)$$ and let $$\phi_n(x)$$ be the degree-$$n$$ orthogonal polynomial for $$\langle f, g \rangle = \int_a^b \omega(x) f(x) g(x)\, dx$$.
1. $$\phi_n(x)$$ has $$n$$ distinct real roots $$x_1 < x_2 < \dots < x_n$$ strictly inside $$(a, b)$$.
2. With weights $$w_i = \int_a^b \omega(x) \ell_i(x)\, dx$$ (Lagrange basis polynomials at $$x_1, \dots, x_n$$), every weight is **strictly positive** ($$w_i > 0$$) and
   $$G_n(f) = \sum_{i=1}^n w_i f(x_i)$$
   has degree of precision $$2n - 1$$.
3. No $$n$$-point rule can achieve degree $$2n$$ (test $$p(x) = \prod_{i=1}^n (x - x_i)^2 \ge 0$$: $$G_n(p) = 0 < \int_a^b \omega(x) p(x)\, dx$$).

*Proof of positivity.* Since $$\deg(\ell_i^2) = 2n - 2 \le 2n - 1$$, Gaussian quadrature integrates $$\ell_i^2$$ exactly:

$$0 < \int_a^b \omega(x) \ell_i(x)^2\, dx = \sum_{j=1}^n w_j \ell_i(x_j)^2 = w_i.$$

Because $$w_i > 0$$ and $$\sum w_i = \int_a^b \omega(x)\, dx$$, Gaussian quadrature is **unconditionally stable** for arbitrarily large $$n$$.

**Theorem 3.2 (Gaussian Quadrature Error).** For $$f \in C^{2n}[a, b]$$, there exists $$\xi \in (a, b)$$ such that

$$\int_a^b \omega(x) f(x)\, dx - \sum_{i=1}^n w_i f(x_i) = \frac{f^{(2n)}(\xi)}{(2n)!} \int_a^b \omega(x) \left(\tilde{\phi}_n(x)\right)^2 dx,$$

where $$\tilde{\phi}_n$$ is the monic orthogonal polynomial of degree $$n$$. For Gauss–Legendre on $$[-1, 1]$$,

$$E_n(f) = \frac{2^{2n+1} (n!)^4}{(2n+1)[(2n)!]^3} f^{(2n)}(\xi).$$

**Classical Gaussian Quadrature Families:**

| Family | Interval | Weight $$\omega(x)$$ | Orthogonal Polynomials |
| :--- | :--- | :--- | :--- |
| Gauss–Legendre | $$[-1, 1]$$ | $$1$$ | Legendre $$P_n(x)$$ |
| Gauss–Chebyshev | $$[-1, 1]$$ | $$(1-x^2)^{-1/2}$$ | Chebyshev $$T_n(x)$$; $$x_k = \cos\frac{(2k-1)\pi}{2n}$$, $$w_k = \frac{\pi}{n}$$ |
| Gauss–Laguerre | $$[0, \infty)$$ | $$e^{-x}$$ | Laguerre $$L_n(x)$$ |
| Gauss–Hermite | $$(-\infty, \infty)$$ | $$e^{-x^2}$$ | Hermite $$H_n(x)$$ |

**Linear mapping to $$[a, b]$$:** Set $$x = \frac{b-a}{2} t + \frac{a+b}{2}$$ for $$t \in [-1, 1]$$:

$$\int_a^b f(x)\, dx \approx \frac{b-a}{2} \sum_{i=1}^n w_i f\left(\frac{b-a}{2} t_i + \frac{a+b}{2}\right).$$

**Theorem 3.3 (Golub–Welsch Algorithm).** Orthonormal polynomials satisfy a three-term recurrence $$x p_{k-1}(x) = \beta_{k-1} p_{k-2}(x) + \alpha_k p_{k-1}(x) + \beta_k p_k(x)$$. Form the symmetric tridiagonal Jacobi matrix $$J_n \in \mathbb{R}^{n \times n}$$ with diagonal $$\alpha_1, \dots, \alpha_n$$ and off-diagonal $$\beta_1, \dots, \beta_{n-1}$$. Then:
- The Gaussian nodes $$x_1, \dots, x_n$$ are the **eigenvalues** of $$J_n$$.
- The Gaussian weights are $$w_i = \mu_0 v_{1, i}^2$$, where $$\mu_0 = \int_a^b \omega(x)\, dx$$ and $$v_{1, i}$$ is the first component of the normalized eigenvector for $$x_i$$.

For Gauss–Legendre on $$[-1, 1]$$, $$\alpha_k = 0$$, $$\beta_k = \frac{k}{\sqrt{4k^2 - 1}}$$, and $$\mu_0 = 2$$, enabling $$O(n^2)$$ machine-precision node/weight generation via standard symmetric eigensolvers (Chapter 5).

## 4. Worked Examples and Computation

**Example 4.1 (2-point and 3-point Gauss–Legendre for $$\int_0^1 e^x \, dx$$).** Mapping $$x = \frac{1}{2}(t+1)$$ with Jacobian $$\frac{1}{2}$$:
- **$$n = 2$$** ($$t_{1,2} = \pm 1/\sqrt{3}$$, $$w_1 = w_2 = 1$$):
  $$G_2 = \frac{1}{2}\left(e^{\frac{1 - 1/\sqrt{3}}{2}} + e^{\frac{1 + 1/\sqrt{3}}{2}}\right) \approx 1.717896378008,$$
  absolute error $$3.85 \times 10^{-4}$$ (beating 3-point Simpson with only 2 points).
- **$$n = 3$$** ($$t = -\sqrt{3/5}, 0, \sqrt{3/5}$$, $$w = 5/9, 8/9, 5/9$$):
  $$G_3 = \frac{1}{2}\left[\frac{5}{9} e^{\frac{1-\sqrt{3/5}}{2}} + \frac{8}{9} e^{1/2} + \frac{5}{9} e^{\frac{1+\sqrt{3/5}}{2}}\right] \approx 1.718281004373,$$
  absolute error $$8.24 \times 10^{-7}$$.

**Example 4.2 (Gauss–Chebyshev on an endpoint singularity).** For $$\int_{-1}^1 \frac{\cos x}{\sqrt{1-x^2}}\, dx = \pi J_0(1) \approx 2.4039394306$$, identifying $$\omega(x) = (1-x^2)^{-1/2}$$ yields

$$G_n^{\text{Cheb}} = \frac{\pi}{n} \sum_{k=1}^n \cos\left(\cos \frac{(2k-1)\pi}{2n}\right).$$

Just $$n = 4$$ nodes produce $$2.40393935$$ (error $$8 \times 10^{-8}$$), bypassing the $$\pm 1$$ singularities entirely.

## 5. Applications

- **Finite Element Method (FEM — Chapter 9):** Element stiffness matrices require integrating polynomials of degree $$2p - 2$$ on reference elements; $$p$$-point Gauss–Legendre evaluates them **exactly** at minimal cost.
- **Gauss–Kronrod nested pairs:** Because $$G_n$$ and $$G_{2n}$$ share almost no nodes, Kronrod augmented the $$n$$ Gauss nodes with $$n + 1$$ optimal points to build nested pairs $$(G_n, K_{2n+1})$$ of degree $$3n + 1$$—the engine inside MATLAB and SciPy's `quad`.
- **Gaussian expectations in Kalman filtering and Bayesian ML:** Integrals of the form $$\mathbb{E}_{X \sim \mathcal{N}(\mu, \sigma^2)}[g(X)]$$ map directly to Gauss–Hermite quadrature.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Direct derivation of $$n = 2$$ Gauss–Legendre).** Solve the 4 nonlinear equations $$\sum_{i=1}^2 w_i x_i^k = \int_{-1}^1 x^k\, dx$$ for $$k = 0, 1, 2, 3$$ directly without using Legendre polynomials.

<details markdown="1">
<summary>Suggested Solution</summary>

From $$w_1 x_1 + w_2 x_2 = 0$$ and $$w_1 x_1^3 + w_2 x_2^3 = 0$$, we get $$w_1 x_1 (x_1^2 - x_2^2) = 0 \implies x_1 = -x_2$$. Then $$w_1 = w_2 = 1$$ and $$2x_2^2 = 2/3 \implies x_{1,2} = \pm 1/\sqrt{3}$$.

</details>

**Exercise 2 (Tier 2 — Interval mapping).** Approximate $$\int_1^3 \frac{dx}{x} = \ln 3 \approx 1.09861229$$ using 2-point Gauss–Legendre and compute the absolute error.

<details markdown="1">
<summary>Suggested Solution</summary>

With $$x = t + 2$$, $$dx = dt$$, the nodes are $$2 \pm 1/\sqrt{3}$$ with weights $$1, 1$$:

$$G_2 = \frac{1}{2 - 1/\sqrt{3}} + \frac{1}{2 + 1/\sqrt{3}} = \frac{4}{4 - 1/3} = \frac{12}{11} \approx 1.09090909,$$

error $$7.70 \times 10^{-3}$$.

</details>

**Exercise 3 (Tier 3 — All roots of $$\phi_n$$ are real, simple, and interior).** Prove by contradiction that $$\phi_n$$ must change sign at least $$n$$ times inside $$(a, b)$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Suppose $$\phi_n$$ changes sign at only $$k < n$$ points $$r_1, \dots, r_k \in (a, b)$$. Let $$q(x) = \prod_{j=1}^k (x - r_j)$$ (or $$1$$ if $$k = 0$$). Then $$\deg q < n$$, yet $$\phi_n(x) q(x)$$ never changes sign on $$(a, b)$$, forcing $$\int_a^b \omega(x) \phi_n(x) q(x)\, dx \neq 0$$—contradicting orthogonality.

</details>

**Exercise 4 (Tier 4 — Golub–Welsch for $$n = 3$$).** Build the $$3 \times 3$$ Legendre Jacobi matrix $$J_3$$ from $$\alpha_k = 0, \beta_k = \frac{k}{\sqrt{4k^2-1}}$$ and verify its eigenvalues $$\pm \sqrt{3/5}, 0$$ and weights $$5/9, 8/9, 5/9$$.

<details markdown="1">
<summary>Suggested Solution</summary>

With $$\beta_1 = 1/\sqrt{3}$$ and $$\beta_2 = 2/\sqrt{15}$$, the characteristic polynomial is $$-\lambda(\lambda^2 - 1/3 - 4/15) = -\lambda(\lambda^2 - 3/5)$$, giving $$\lambda = 0, \pm\sqrt{3/5}$$. For $$\lambda = 0$$, the unit eigenvector is $$(2/3, 0, -\sqrt{5}/3)^T$$, so $$w = 2(4/9) = 8/9$$; similarly $$v_1^2 = 5/18$$ gives $$w = 5/9$$ for $$\pm\sqrt{3/5}$$.

</details>

**Exercise 5 (Tier 5 — Golub–Welsch in Python).** Write a 10-line Python function using `numpy.linalg.eigh` to generate $$n$$-point Gauss–Legendre rules for $$n = 2, 4, \dots, 32$$. Compare convergence against composite Simpson on (a) $$\int_{-1}^1 \frac{dx}{1+25x^2}$$ (analytic) and (b) $$\int_{-1}^1 \lvert x \rvert^3\, dx$$ (only $$C^2$$), and explain the difference.

## Summary

- Gaussian quadrature optimizes both $$n$$ nodes (orthogonal polynomial roots) and $$n$$ positive weights to achieve the maximum possible degree of precision $$2n - 1$$.
- On analytic functions, Gauss–Legendre converges exponentially in $$n$$, far outperforming composite Newton–Cotes rules.
- Matching weight functions (Chebyshev, Laguerre, Hermite) absorbs singularities and infinite domains naturally.
- The Golub–Welsch algorithm computes nodes and weights stably in $$O(n^2)$$ via symmetric tridiagonal eigendecomposition.
