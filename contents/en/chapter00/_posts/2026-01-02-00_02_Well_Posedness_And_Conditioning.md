---
layout: post
title: "Well-Posedness, Conditioning, and Sensitivity"
chapter: '00'
order: 2
lang: en
categories:
- chapter00
lesson_type: required
excerpt: "Separating ill-conditioned problems from unstable algorithms through Wilkinson's polynomial and Hilbert matrices."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- state Hadamard's three conditions for a well-posed problem;
- compute the relative condition number $$\kappa_f(x)$$ of a differentiable map and interpret it as an error amplification factor;
- distinguish *conditioning* (a property of the mathematical problem) from *stability* (a property of an algorithm).

</div>

## 1. Opening Problem

Consider the linear system $$H_n x = b$$ where $$H_n$$ is the $$n \times n$$ Hilbert matrix with entries $$(H_n)_{ij} = \frac{1}{i + j - 1}$$. Set the exact solution to $$x^* = (1, 1, \dots, 1)^T$$ and compute $$b = H_n x^*$$.

Now perturb $$b$$ in the 14th decimal digit (relative perturbation $$10^{-14}$$) and solve $$H_n \tilde{x} = \tilde{b}$$ using a standard LAPACK solver. For $$n = 3$$, the computed solution retains roughly 11 correct digits. For $$n = 10$$, several components of $$\tilde{x}$$ flip sign.

**Question:** Did the linear solver fail, or is $$H_{10}$$ intrinsically that sensitive to tiny changes in the right-hand side?

## 2. Intuition and Exploration

Two separate questions must never be conflated:

- **Is the problem itself sensitive to input perturbations?** This depends solely on the mathematical mapping $$x \mapsto f(x)$$, not on the computer or algorithm. If a $$10^{-6}$$ measurement error in the input moves the exact answer by $$10^{-1}$$, no algorithm can recover lost digits.
- **Does the algorithm introduce extra sensitivity?** In Lesson 0.1, finding the small root of $$x^2 - 10^8 x + 1 = 0$$ is a perfectly well-conditioned problem, yet the naive formula loses $$25.5\%$$ relative accuracy on its own.

Hadamard introduced *well-posedness* to classify problems that are solvable in principle. In numerical computing, mere continuity is too qualitative: we need to know *how much* relative input noise gets amplified. That amplification factor is the **condition number**.

## 3. Formal Definitions and Main Results

<div class="textbook-definition" markdown="1">
**Definition 1 (Hadamard Well-Posedness).** A problem $$y = f(x)$$ is *well-posed* if:
1. **Existence:** a solution $$y$$ exists for every admissible input $$x$$;
2. **Uniqueness:** the solution is unique;
3. **Continuity:** $$y$$ depends continuously on $$x$$.

If any condition fails, the problem is *ill-posed*.
</div>

<div class="textbook-definition" markdown="1">
**Definition 2 (Relative Condition Number).** For a map $$f \colon X \to Y$$ between normed spaces, the *relative condition number* at $$x \neq 0$$ (with $$f(x) \neq 0$$) is

$$
\kappa_f(x) = \lim_{\delta \to 0^+} \sup_{0 < \lVert \Delta x \rVert \leq \delta} \frac{\lVert f(x + \Delta x) - f(x) \rVert / \lVert f(x) \rVert}{\lVert \Delta x \rVert / \lVert x \rVert}.
$$

For a differentiable scalar function $$f \colon \mathbb{R} \to \mathbb{R}$$, this simplifies to

$$
\kappa_f(x) = \frac{\lvert x f'(x) \rvert}{\lvert f(x) \rvert}.
$$
</div>

<div class="textbook-theorem" markdown="1">
**Theorem 1 (Rule of Thumb for Digit Loss).** If a problem $$y = f(x)$$ has relative condition number $$\kappa_f(x) \approx 10^k$$ and the input has relative uncertainty $$\varepsilon$$ (about $$10^{-16}$$ in `float64`), then the relative error in $$y$$ satisfies

$$
\frac{\lVert \Delta y \rVert}{\lVert y \rVert} \approx \kappa_f(x) \cdot \frac{\lVert \Delta x \rVert}{\lVert x \rVert} \approx 10^k \varepsilon.
$$

Thus a condition number of $$10^k$$ costs roughly $$k$$ decimal digits of accuracy, regardless of the algorithm used.
</div>

<div class="textbook-proof" markdown="1">
**Proof.** For differentiable $$f \colon \mathbb{R} \to \mathbb{R}$$, linearizing gives $$\Delta y = f'(x)\Delta x + o(\Delta x)$$. Dividing by $$f(x)$$ and factoring out $$\Delta x / x$$ yields

$$
\frac{\Delta y}{y} = \frac{x f'(x)}{f(x)} \cdot \frac{\Delta x}{x} + o\!\left(\frac{\Delta x}{x}\right).
$$

Taking absolute values identifies $$\kappa_f(x) = \lvert x f'(x)/f(x) \rvert$$ as the local relative amplification factor.
</div>

## 4. Worked Examples and Computation

<div class="textbook-example" markdown="1">
**Example 1 (Condition Number of Subtraction).** For $$f(x) = x - c$$ with $$c \neq 0$$, we have $$f'(x) = 1$$ and

$$
\kappa_f(x) = \frac{\lvert x \rvert}{\lvert x - c \rvert}.
$$

At $$x = 1.000001$$ and $$c = 1$$, $$\kappa_f(x) \approx 10^6$$: subtracting two nearly equal numbers is inherently ill-conditioned and destroys 6 significant digits.
</div>

<div class="textbook-example" markdown="1">
**Example 2 (Wilkinson's Polynomial and Hilbert Matrices).**
1. *Wilkinson's polynomial:* For $$W(x) = \prod_{k=1}^{20}(x - k) = x^{20} - 210x^{19} + \cdots + 20!$$, perturbing only the $$x^{19}$$ coefficient by $$2^{-23} \approx 1.19 \times 10^{-7}$$ turns the real roots $$16$$ and $$17$$ into the complex conjugate pair $$16.73 \pm 2.81 i$$. Finding roots of high-degree polynomials from monomial coefficients is severely ill-conditioned.
2. *Hilbert matrices:* In the Euclidean 2-norm (Chapter 3), $$\kappa_2(H_n)$$ grows exponentially with $$n$$:

| Size $$n$$ | $$\kappa_2(H_n)$$ | Digits lost in `float64` |
| --- | --- | --- |
| 3 | $$5.241 \times 10^2$$ | $$\approx 3$$ |
| 5 | $$4.766 \times 10^5$$ | $$\approx 6$$ |
| 8 | $$1.526 \times 10^{10}$$ | $$\approx 10$$ |
| 10 | $$1.602 \times 10^{13}$$ | $$\approx 13$$ |

At $$n = 10$$, $$\kappa_2(H_{10}) \approx 1.6 \times 10^{13}$$ amplifies a $$10^{-14}$$ perturbation in $$b$$ to $$O(10^{-1})$$ error in $$x$$. The fault lies with $$H_{10}$$, not with the solver.
</div>

## 5. Applications

- **Image deblurring and tomography:** Blurring is a smoothing integral operator; inverting it is ill-posed and requires Tikhonov regularization to restore a manageable condition number.
- **Collinear linear regression:** Highly correlated features make $$X^T X$$ nearly singular; ridge regression adds $$\lambda I$$ specifically to bound the condition number of the normal equations.

## 6. Exercises and Extensions

### Tier 1: Computational

**Exercise 1.1.** Compute $$\kappa_f(x)$$ and identify ill-conditioned regions for: (a) $$f(x) = \sqrt{x}$$ ($$x > 0$$); (b) $$f(x) = \ln x$$ ($$x > 0$$); (c) $$f(x) = \cos x$$.

<details markdown="1">
<summary>Solution to Exercise 1.1</summary>

(a) $$\kappa_f(x) = \frac{1}{2}$$ (well-conditioned everywhere on $$(0, \infty)$$); (b) $$\kappa_f(x) = \frac{1}{\lvert \ln x \rvert}$$ (ill-conditioned near $$x = 1$$); (c) $$\kappa_f(x) = \lvert x \tan x \rvert$$ (ill-conditioned near $$x = \frac{\pi}{2} + k\pi$$ and for large $$\lvert x \rvert$$).

</details>

### Tier 2: Conceptual

**Exercise 2.1.** Classify each pair by problem conditioning and algorithm stability: (a) solving $$x^2 - 10^8 x + 1 = 0$$ via $$(b - \sqrt{b^2 - 4})/2$$; (b) solving $$H_{12} x = b$$ via Gaussian elimination with partial pivoting.

<details markdown="1">
<summary>Solution to Exercise 2.1</summary>

(a) Well-conditioned problem, unstable algorithm. (b) Ill-conditioned problem ($$\kappa_2(H_{12}) > 10^{16}$$), stable algorithm.

</details>

### Tier 3: Analytical & Proofs

**Exercise 3.1.** Compute $$\kappa_f(x)$$ for $$f(x) = x^n$$, and prove the chain rule for condition numbers: $$\kappa_{g \circ f}(x) = \kappa_g(f(x)) \cdot \kappa_f(x)$$ for differentiable $$f, g$$ with nonzero values.

<details markdown="1">
<summary>Solution to Exercise 3.1</summary>

For $$f(x) = x^n$$, $$\kappa_f(x) = n$$. For $$h = g \circ f$$,

$$
\kappa_h(x) = \left\lvert \frac{x g'(f(x)) f'(x)}{g(f(x))} \right\rvert = \left\lvert \frac{f(x) g'(f(x))}{g(f(x))} \right\rvert \left\lvert \frac{x f'(x)}{f(x)} \right\rvert = \kappa_g(f(x)) \kappa_f(x).
$$

</details>

### Tier 4: Comparative & Critical Thinking

**Exercise 4.1.** Both $$\sqrt{x + 1} - \sqrt{x}$$ and $$\frac{1}{\sqrt{x + 1} + \sqrt{x}}$$ define the same function $$f(x)$$. Compute $$\kappa_f(x)$$ and explain why the first formula loses digits even though $$f$$ itself is well-conditioned.

<details markdown="1">
<summary>Solution to Exercise 4.1</summary>

One finds $$\kappa_f(x) = \frac{1}{2}\sqrt{\frac{x}{x + 1}} < \frac{1}{2}$$, so $$f$$ is very well-conditioned. The first formula decomposes $$f$$ through an ill-conditioned intermediate subtraction of condition number $$O(x)$$; the second uses only addition of positive numbers and division, both well-conditioned.

</details>

### Tier 5: Exploratory

**Exercise 5.1.** Using Python, compare the root sensitivity of a degree-10 polynomial expressed in the monomial basis $$\{1, x, \dots, x^{10}\}$$ versus the Chebyshev basis $$\{T_0(x), \dots, T_{10}(x)\}$$ on $$[-1, 1]$$ under $$10^{-8}$$ coefficient perturbations.

## Summary

<div class="content-box summary-box textbook-block" markdown="1">

- Well-posed problems (Hadamard) have existence, uniqueness, and continuous dependence on input data.
- The **relative condition number** $$\kappa_f(x)$$ measures the intrinsic sensitivity of the problem; $$\kappa \approx 10^k$$ implies roughly $$k$$ lost digits in `float64`.
- Always separate ill-conditioning of the problem from instability of the algorithm.

</div>
