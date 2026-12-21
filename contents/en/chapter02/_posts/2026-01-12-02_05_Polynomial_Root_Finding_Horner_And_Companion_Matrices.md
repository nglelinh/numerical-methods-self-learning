---
layout: post
title: "Polynomial Root-Finding: Horner's Method, Deflation, and Companion Matrices"
chapter: '02'
order: 5
lang: en
categories:
- chapter02
lesson_type: required
excerpt: "O(n) polynomial and derivative evaluation via double Horner, forward vs. backward deflation stability, Wilkinson's polynomial, and how NumPy computes all roots via companion matrix eigenvalues."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- evaluate a degree-$$n$$ polynomial $$P(x)$$ and its derivative $$P'(x)$$ simultaneously in $$2n$$ multiplications using double Horner's scheme;
- explain why polynomial deflation can destabilize remaining roots and apply the rule of deflating roots in order of increasing magnitude (plus polishing in the original polynomial);
- compute the root condition number of a polynomial and explain Wilkinson's polynomial phenomenon;
- construct the Frobenius companion matrix of a monic polynomial and explain how `numpy.roots` finds all real and complex roots simultaneously.

</div>

## 1. Opening Problem

Consider the degree-20 **Wilkinson polynomial**

$$W_{20}(x) = \prod_{k=1}^{20} (x - k) = x^{20} - 210 x^{19} + 20615 x^{18} - \cdots + 20!$$

Its roots are the twenty well-separated integers $$1, 2, \dots, 20$$. Now perturb a **single** coefficient—change $$-210$$ on $$x^{19}$$ by just $$-2^{-23} \approx -1.19 \times 10^{-7}$$, a relative change of less than one part in $$10^9$$. What happens to the roots?

Rather than nudging slightly, the roots from $$10$$ to $$20$$ shatter into **five complex conjugate pairs**, with $$16$$ and $$17$$ jumping off the real axis to $$16.73 \pm 2.81 i$$! Wilkinson's discovery in 1959 stunned numerical analysts: converting a polynomial into its expanded monomial coefficients can make its roots extraordinarily ill-conditioned—even when every root is simple and spaced a full unit apart. How should we evaluate polynomials, deflate found roots, and compute all roots reliably in practice?

## 2. Intuition and Exploration

To evaluate $$P(x) = a_n x^n + a_{n-1} x^{n-1} + \dots + a_1 x + a_0$$ at $$x = r$$, computing each power $$x^k$$ separately takes $$\sim n^2/2$$ multiplications (or $$2n - 1$$ with running powers). Nested multiplication—**Horner's scheme**—rewrites $$P(x)$$ as

$$P(x) = \bigl(\dots((a_n x + a_{n-1})x + a_{n-2})x + \dots + a_1\bigr)x + a_0,$$

requiring only $$n$$ multiplications and $$n$$ additions. Even better, the intermediate numbers $$b_n, b_{n-1}, \dots, b_1$$ produced during Horner's loop are **automatically the coefficients of the quotient polynomial** $$Q(x)$$ in

$$P(x) = (x - r) Q(x) + b_0, \qquad b_0 = P(r).$$

Differentiating both sides at $$x = r$$ gives

$$P'(r) = Q(r)!$$

Running Horner's loop a **second time** on $$Q(x)$$ evaluates $$P'(r)$$ in another $$n - 1$$ multiplications—giving both $$P(r)$$ and $$P'(r)$$ for Newton's method in $$O(n)$$ flops, plus the deflated polynomial $$Q(x)$$ for free once $$r$$ converges.

## 3. Formal Definitions and Main Results

### Algorithm 2.2 (Double Horner for $$P(r)$$, $$P'(r)$$, and Quotient $$Q(x)$$)
Given coefficients $$a_n, a_{n-1}, \dots, a_0$$ and a point $$r$$:

1. Initialize $$b_n = a_n$$ and $$c_n = a_n$$.
2. For $$k = n - 1, n - 2, \dots, 1$$:
   $$b_k = a_k + r \, b_{k+1}, \qquad c_k = b_k + r \, c_{k+1}.$$
3. Compute $$b_0 = a_0 + r \, b_1$$.

Then $$P(r) = b_0$$, $$P'(r) = c_1$$, and $$Q(x) = b_n x^{n-1} + b_{n-1} x^{n-2} + \dots + b_1$$ satisfies $$P(x) = (x - r)Q(x) + P(r)$$.

### Theorem 2.7 (Root Sensitivity of a Polynomial)
Let $$r$$ be a simple root of $$P(x) = \sum_{j=0}^{n} a_j x^j$$. If coefficient $$a_k$$ is perturbed to $$a_k + \delta a_k$$, then to first order the perturbed root $$r + \delta r$$ satisfies

$$\delta r \approx -\frac{r^k}{P'(r)} \delta a_k.$$

Consequently, the relative condition number of the root $$r$$ with respect to relative perturbations in $$a_k$$ is

$$\kappa(r; a_k) = \left\lvert \frac{a_k \, r^{k-1}}{P'(r)} \right\rvert.$$

For Wilkinson's polynomial $$W_{20}(x)$$ at $$r = 16$$ and $$k = 19$$, $$\lvert W_{20}'(16) \rvert = 15! \cdot 4! \approx 3.14 \times 10^{13}$$, whereas $$210 \cdot 16^{18} \approx 9.9 \times 10^{23}$$, yielding an astronomical condition number $$\kappa \approx 3.2 \times 10^{10}$$!

### Theorem 2.8 (Frobenius Companion Matrix)
For a monic polynomial $$P(x) = x^n + c_{n-1} x^{n-1} + \dots + c_1 x + c_0$$, define the $$n \times n$$ **companion matrix**

$$C(P) = \begin{pmatrix} 0 & 0 & \dots & 0 & -c_0 \\ 1 & 0 & \dots & 0 & -c_1 \\ 0 & 1 & \dots & 0 & -c_2 \\ \vdots & \vdots & \ddots & \vdots & \vdots \\ 0 & 0 & \dots & 1 & -c_{n-1} \end{pmatrix}.$$

Then the characteristic polynomial of $$C(P)$$ is $$\det(\lambda I - C(P)) = P(\lambda)$$. Therefore, **the roots of $$P$$ are precisely the eigenvalues of $$C(P)$$**.

This bridge between polynomial root-finding and numerical linear algebra is how `numpy.roots` and MATLAB's `roots` work: they normalize $$P$$ to be monic, form $$C(P)$$, and compute its eigenvalues via the backward-stable QR algorithm (Chapter 5)—finding **all** real and complex roots simultaneously without needing initial guesses or risky sequential deflation.

### Deflation Stability Rule
If you do use sequential Newton + deflation:
1. **Find roots in order of increasing magnitude** ($$\lvert r_1 \rvert \le \lvert r_2 \rvert \le \dots \le \lvert r_n \rvert$$) when using forward synthetic division (from $$a_n$$ down to $$a_0$$); dividing out a large root first amplifies rounding errors in the smaller roots.
2. **Polish every root** by running 1–2 Newton iterations on the **original** un-deflated polynomial $$P(x)$$ using the root found from the deflated quotient as the initial guess.

## 4. Worked Examples and Computation

### Example 2.12: Double Horner on $$P(x) = 2x^3 - 6x^2 + 2x - 1$$ at $$r = 3$$
Coefficients are $$(a_3, a_2, a_1, a_0) = (2, -6, 2, -1)$$.

- $$b_3 = 2, \; c_3 = 2$$
- $$k = 2$$: $$b_2 = -6 + 3(2) = 0$$; $$c_2 = 0 + 3(2) = 6$$
- $$k = 1$$: $$b_1 = 2 + 3(0) = 2$$; $$c_1 = 2 + 3(6) = 20$$
- $$k = 0$$: $$b_0 = -1 + 3(2) = 5$$

Thus $$P(3) = 5$$, $$P'(3) = 20$$, and $$Q(x) = 2x^2 + 0x + 2 = 2x^2 + 2$$. Checking directly: $$(x - 3)(2x^2 + 2) + 5 = 2x^3 - 6x^2 + 2x - 1$$, and $$P'(3) = 6(9) - 12(3) + 2 = 20$$. One Newton step from $$x_0 = 3$$ immediately gives $$x_1 = 3 - 5/20 = 2.75$$.

### Example 2.13: Companion Matrix Eigenvalues in Python

```python
import numpy as np

# P(x) = 2x^3 - 6x^2 + 2x - 1  -> monic: x^3 - 3x^2 + x - 0.5
coeffs = [2.0, -6.0, 2.0, -1.0]
c = np.array(coeffs[1:]) / coeffs[0]  # [-3.0, 1.0, -0.5]

C = np.array([
    [0.0, 0.0, -c[2]],
    [1.0, 0.0, -c[1]],
    [0.0, 1.0, -c[0]],
])
eig_roots = np.linalg.eigvals(C)
np_roots = np.roots(coeffs)
print("Companion eigvals:", np.sort_complex(eig_roots))
print("numpy.roots:      ", np.sort_complex(np_roots))
# Both give: 0.16565947 - 0.39100991j, 0.16565947 + 0.39100991j, 2.66868106 + 0j
```

## 5. Applications

1. **Control Theory and Filter Design.** Checking whether a linear time-invariant (LTI) system or digital IIR filter is stable requires verifying that all poles (roots of the denominator polynomial) lie in the left half-plane (continuous time) or inside the unit circle (discrete time). High-order filters are therefore factored into cascaded second-order sections (biquads) rather than stored as a single expanded monomial polynomial—specifically to avoid Wilkinson-type sensitivity!
2. **Computer Graphics (Ray–Surface Intersection).** Tracing rays against algebraic surfaces (torus, Bézier patches) produces quartic or higher-degree polynomials evaluated millions of times per frame; Horner's method with FMA (fused multiply-add) instructions is the standard inner loop.
3. **Spectral Methods and Chebyshev Roots.** Because monomial coefficients are notoriously ill-conditioned at high degree, modern packages such as `Chebfun` represent polynomials in the **Chebyshev basis** and compute their roots via the **colleague matrix**—the Chebyshev analogue of the Frobenius companion matrix.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Use double Horner's scheme to evaluate $$P(2)$$ and $$P'(2)$$ for $$P(x) = x^4 - 3x^3 + 2x^2 - x + 5$$, and write out the quotient $$Q(x)$$.
2. Construct the $$3 \times 3$$ companion matrix for $$P(x) = 3x^3 - 6x^2 + 9x - 12$$ (remember to normalize to monic first).
3. Count the exact number of floating-point multiplications and additions required by double Horner for a degree-$$n$$ polynomial.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$b = (1, -1, 0, -1, 3)$$ and $$c = (1, 1, 2, 3)$$, so $$P(2) = 3$$, $$P'(2) = 3$$, and $$Q(x) = x^3 - x^2 - 1$$.
2. Monic polynomial: $$x^3 - 2x^2 + 3x - 4$$, so $$c_2 = -2, c_1 = 3, c_0 = -4$$ and
   $$C(P) = \begin{pmatrix} 0 & 0 & 4 \\ 1 & 0 & -3 \\ 0 & 1 & 2 \end{pmatrix}.$$
3. $$b_k$$ loop uses $$n$$ multiplications and $$n$$ additions; $$c_k$$ loop uses $$n - 1$$ multiplications and $$n - 1$$ additions; total: $$2n - 1$$ multiplications and $$2n - 1$$ additions.

</details>

### Tier 2: Conceptual Understanding
4. Why does `numpy.roots` prefer forming a companion matrix and running an $$O(n^3)$$ eigenvalue solver over running $$O(n^2)$$ Newton + deflation?
5. Explain why storing a high-degree filter transfer function as a product of quadratic factors is numerically superior to storing its expanded monomial coefficients.

<details markdown="1">
<summary>Answers (Tier 2)</summary>

4. Companion-matrix QR is **globally convergent** (no initial guesses needed), handles **complex conjugate pairs** and **clustered roots** automatically without deflation drift, and is backward stable. For typical polynomial degrees ($$n \le 100$$), $$O(n^3)$$ takes microseconds while eliminating entire classes of deflation failure.
5. In factored quadratic form, a relative perturbation $$\varepsilon$$ in one quadratic's coefficients perturbs only that pair of roots with condition number $$O(1)$$, instead of coupling through high powers $$r^k / P'(r)$$ across all $$n$$ roots as in Wilkinson's polynomial.

</details>

### Tier 3: Analysis and Proofs
6. Prove Theorem 2.8 by expanding $$\det(\lambda I - C(P))$$ along the last column (or by verifying that $$v = (1, \lambda, \dots, \lambda^{n-1})^T$$ is a left eigenvector of $$C(P)$$ whenever $$P(\lambda) = 0$$).
7. Prove **Cauchy's root bound**: every root $$r \in \mathbb{C}$$ of $$P(x) = x^n + c_{n-1}x^{n-1} + \dots + c_0$$ satisfies $$\lvert r \rvert \le 1 + \max_{0 \le k \le n-1} \lvert c_k \rvert$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

6. Let $$w^T = (1, \lambda, \lambda^2, \dots, \lambda^{n-1})$$. Then the first $$n - 1$$ entries of $$w^T C(P)$$ are $$\lambda, \lambda^2, \dots, \lambda^{n-1}$$, matching $$\lambda w^T$$, while the last entry is $$-(c_0 + c_1 \lambda + \dots + c_{n-1}\lambda^{n-1}) = \lambda^n - P(\lambda)$$. Thus $$w^T C(P) = \lambda w^T \iff P(\lambda) = 0$$.
7. If $$\lvert r \rvert \le 1$$, the bound holds trivially. If $$\lvert r \rvert > 1$$, let $$M = \max_k \lvert c_k \rvert$$. From $$r^n = -\sum_{k=0}^{n-1} c_k r^k$$, the triangle inequality gives $$\lvert r \rvert^n \le M \sum_{k=0}^{n-1} \lvert r \rvert^k = M \frac{\lvert r \rvert^n - 1}{\lvert r \rvert - 1} < \frac{M \lvert r \rvert^n}{\lvert r \rvert - 1}$$. Dividing by $$\lvert r \rvert^n$$ gives $$\lvert r \rvert - 1 < M \implies \lvert r \rvert < 1 + M$$.

</details>

### Tier 4: Comparison and Critical Thinking
8. Consider $$P(x) = (x - 10^{-4})(x - 10^4) = x^2 - (10^4 + 10^{-4})x + 1$$. Suppose you find an approximate root $$\hat{r}_1 = 10^4 + 10^{-4}$$ first and deflate forward to get the second root, versus finding $$\hat{r}_2 = 10^{-4}$$ first. Which order preserves accuracy in `float64`?

<details markdown="1">
<summary>Answers (Tier 4)</summary>

8. Deflating the large root $$\hat{r}_1 = 10^4 + 10^{-4}$$ gives quotient $$x - (10^4 + 10^{-4} - \hat{r}_1) = x - 0$$, completely wiping out the small root $$10^{-4}$$ (100% relative error!). Deflating the small root $$\hat{r}_2 \approx 10^{-4}$$ first leaves $$x - 10^4$$, preserving the large root accurately. This illustrates why forward deflation should proceed from smallest to largest magnitude.

</details>

### Tier 5: Open Exploration
9. In Python, compute the roots of $$W_{20}(x)$$ using `numpy.roots` after perturbing only the $$x^{19}$$ coefficient by $$-2^{-23}$$, and plot the 20 perturbed roots in the complex plane alongside the original integers $$1, \dots, 20$$. Then repeat the experiment in the Chebyshev basis (`numpy.polynomial.chebyshev.chebroots`) and compare the sensitivity!

## Summary
- Double Horner's scheme computes $$P(r)$$, $$P'(r)$$, and the deflated quotient $$Q(x)$$ in $$O(n)$$ operations with minimal rounding error.
- Expanding a high-degree polynomial into monomial coefficients can catastrophically amplify root sensitivity (Wilkinson's polynomial), quantified by $$\kappa(r; a_k) = \lvert a_k r^{k-1} / P'(r) \rvert$$.
- Finding all real and complex roots reliably in practice is best done by computing eigenvalues of the Frobenius companion matrix (or, when deflating sequentially, deflating smallest roots first and polishing in the original polynomial).
