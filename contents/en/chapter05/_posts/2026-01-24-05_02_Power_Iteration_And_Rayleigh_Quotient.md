---
layout: post
title: "Power Iteration, Inverse Iteration, and Rayleigh Quotient Iteration"
chapter: '05'
order: 2
lang: en
categories:
- chapter05
lesson_type: required
excerpt: "Finding dominant eigenvalues by repeated matvecs, linear rate |lambda_2/lambda_1|^k, shifted inverse iteration, and cubic convergence of Rayleigh quotient iteration."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- implement normalized **Power Iteration** and prove its linear convergence rate $$\lvert \lambda_2 / \lambda_1 \rvert^k$$;
- use the **Rayleigh quotient** $$r(v) = v^T A v / (v^T v)$$ to double the accurate digits of a symmetric eigenvalue;
- apply **Shifted Inverse Iteration** with $$(A - \mu I)^{-1}$$ to target the eigenvalue closest to any shift $$\mu$$;
- explain why **Rayleigh Quotient Iteration (RQI)** achieves **cubic convergence** on symmetric matrices.

</div>

## 1. Opening Problem

Google PageRank needs **one single eigenvector** corresponding to the dominant eigenvalue $$\lambda_1 = 1$$ of a web transition matrix with billions of rows and columns. You cannot—and need not—compute all billion eigenvalues; simply multiply repeatedly and normalize:

$$v^{(k+1)} = \frac{A v^{(k)}}{\lVert A v^{(k)} \rVert_2}.$$

That single loop steers $$v^{(k)}$$ straight toward the dominant eigenvector $$q_1$$! What if instead you want the **smallest** eigenvalue (such as a bridge's fundamental vibration frequency), or want machine precision in 3 iterations instead of 300?

## 2. Intuition and Exploration

Let $$A$$ be symmetric with eigenvalues $$\lvert \lambda_1 \rvert > \lvert \lambda_2 \rvert \ge \dots \ge \lvert \lambda_n \rvert$$ and orthonormal eigenvectors $$q_1, \dots, q_n$$. Expanding $$v^{(0)} = \sum_{j=1}^n c_j q_j$$ (with $$c_1 \ne 0$$) gives

$$A^k v^{(0)} = \lambda_1^k \left( c_1 q_1 + c_2 \left(\frac{\lambda_2}{\lambda_1}\right)^k q_2 + \dots + c_n \left(\frac{\lambda_n}{\lambda_1}\right)^k q_n \right).$$

Because $$\lvert \lambda_j / \lambda_1 \rvert < 1$$ for $$j \ge 2$$, all subdominant components decay geometrically at rate $$\lvert \lambda_2 / \lambda_1 \rvert^k$$, leaving $$q_1$$!

**Shifted Inverse Iteration:** The eigenvalues of $$(A - \mu I)^{-1}$$ are $$1/(\lambda_j - \mu)$$. Choosing $$\mu$$ near a target eigenvalue $$\lambda_m$$ makes $$1/(\lambda_m - \mu)$$ the **huge dominant eigenvalue** of $$(A - \mu I)^{-1}$$, so power iteration on $$(A - \mu I)^{-1}$$ (solving $$(A - \mu I) w = v^{(k)}$$ via one upfront LU factorization) locks onto $$\lambda_m$$ rapidly!

**Rayleigh Quotient Iteration (RQI):** Updating $$\mu_k = r(v^{(k)}) = (v^{(k)})^T A v^{(k)}$$ at every step exploits the stationarity of the Rayleigh quotient on symmetric matrices: $$\lvert \mu_k - \lambda \rvert = O(\theta_k^2)$$, so the next inverse step yields $$\theta_{k+1} = O(\lvert \mu_k - \lambda \rvert \theta_k) = O(\theta_k^3)$$—**cubic convergence**!

## 3. Formal Definitions and Main Results

### Algorithm 5.1 (Power Iteration and Rayleigh Quotient Iteration)
- **Power Iteration:** Initialize unit vector $$v^{(0)}$$. For $$k = 1, 2, \dots$$:
  $$w = A v^{(k-1)}, \qquad v^{(k)} = \frac{w}{\lVert w \rVert_2}, \qquad \lambda^{(k)} = (v^{(k)})^T A v^{(k)}.$$
- **Rayleigh Quotient Iteration (RQI, symmetric $$A$$):** For $$k = 1, 2, \dots$$:
  $$\mu_{k-1} = (v^{(k-1)})^T A v^{(k-1)}, \qquad \text{solve } (A - \mu_{k-1} I) w = v^{(k-1)}, \qquad v^{(k)} = \frac{w}{\lVert w \rVert_2}.$$

### Theorem 5.3 (Stationarity of the Rayleigh Quotient)
For real symmetric $$A$$, the **Rayleigh quotient** $$r(v) = \frac{v^T A v}{v^T v}$$ satisfies $$\nabla r(q) = 0$$ at every eigenvector $$q$$. Hence if $$\lVert v - q \rVert_2 = O(\varepsilon)$$ (unit vectors), then

$$\lvert r(v) - \lambda \rvert = O(\varepsilon^2).$$

Four accurate digits in $$v$$ automatically give **eight accurate digits** in $$r(v)$$!

### Theorem 5.4 (Convergence Rates)
- **Power Iteration:** $$\lVert v^{(k)} - (\pm q_1) \rVert_2 = O(\lvert \lambda_2 / \lambda_1 \rvert^k)$$, and for symmetric $$A$$, $$\lvert \lambda^{(k)} - \lambda_1 \rvert = O(\lvert \lambda_2 / \lambda_1 \rvert^{2k})$$.
- **Shifted Inverse Iteration:** Linear at rate $$\lvert (\lambda_m - \mu)/(\lambda_{\text{next}} - \mu) \rvert^k$$.
- **Rayleigh Quotient Iteration (symmetric $$A$$):** Locally **cubic** ($$\theta_{k+1} \le C \theta_k^3$$): $$10^{-1} \to 10^{-3} \to 10^{-9} \to 10^{-16}$$ in 3 steps!

## 4. Worked Examples and Computation

### Example 5.2: Power Iteration on $$M = \begin{pmatrix} 2 & 1 \\ 1 & 3 \end{pmatrix}$$
Exact eigenvalues are $$\lambda_1 = \frac{5 + \sqrt{5}}{2} \approx 3.61803399$$ and $$\lambda_2 = \frac{5 - \sqrt{5}}{2} \approx 1.38196601$$. Because $$M$$ is symmetric, the Rayleigh quotient error shrinks by $$(\lambda_2 / \lambda_1)^2 \approx 0.1459$$ per step. Starting from $$v^{(0)} = (1, 0)^T$$:

| Step $$k$$ | Rayleigh Quotient $$\lambda^{(k)}$$ | Error $$\lvert \lambda^{(k)} - \lambda_1 \rvert$$ | Ratio |
|---:|---:|---:|---:|
| 1 | 3.00000000 | $$6.18 \times 10^{-1}$$ | — |
| 2 | 3.50000000 | $$1.18 \times 10^{-1}$$ | 0.191 |
| 3 | 3.60000000 | $$1.80 \times 10^{-2}$$ | 0.153 |
| 4 | 3.61538462 | $$2.65 \times 10^{-3}$$ | 0.147 |
| 5 | 3.61764706 | $$3.87 \times 10^{-4}$$ | 0.146 |

The empirical error ratio hits $$0.146$$ cleanly, matching $$(\lambda_2/\lambda_1)^2$$.

## 5. Applications

1. **Google PageRank.** With damping factor $$\alpha = 0.85$$, $$\lvert \lambda_2 / \lambda_1 \rvert \le 0.85$$ guarantees convergence of sparse power iteration in ~50–100 iterations on billion-node web graphs.
2. **Structural Modal Analysis.** Engineers need the **lowest** vibration frequencies of a structure (smallest eigenvalues of $$K u = \omega^2 M u$$), computed directly by inverse iteration with $$\mu = 0$$.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Run 2 steps of Power Iteration from $$v^{(0)} = (1, 0)^T$$ on $$A = \begin{pmatrix} 5 & 2 \\ 2 & 2 \end{pmatrix}$$ and compute the Rayleigh quotient at each step.
2. If symmetric $$A$$ has $$\lambda_1 = 10, \; \lambda_2 = 9$$, approximately how many power iterations are needed to reduce the Rayleigh quotient error by $$10^{-10}$$?

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. Exact $$\lambda_1 = 6, \lambda_2 = 1$$. $$k = 1$$: $$w = (5, 2)^T, r = 169/29 \approx 5.8276$$; $$k = 2$$: $$w = (29, 14)^T, r \approx 5.9952$$.
2. $$(0.9)^{2k} = (0.81)^k \le 10^{-10} \implies k \ge \frac{-10}{\log_{10}(0.81)} \approx 109$$ iterations.

</details>

### Tier 2: Conceptual Understanding
3. Why does Power Iteration fail to converge when $$\lambda_1 = -\lambda_2$$ or when the dominant eigenvalues are a complex conjugate pair?
4. In RQI, as $$\mu_k \to \lambda$$, the matrix $$A - \mu_k I$$ becomes nearly singular—yet why does the normalized eigenvector $$v^{(k+1)} = w / \lVert w \rVert_2$$ remain accurate to machine precision?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. Neither dominant mode decays relative to the other, so $$v^{(k)}$$ oscillates inside a 2D invariant subspace instead of converging to a single line.
4. Because $$(A - \mu_k I)^{-1}$$ amplifies the exact eigenvector direction $$q$$ enormously, the largest component of rounding error also points **along $$q$$**! Normalization removes the scale factor, leaving tiny orthogonal error.

</details>

### Tier 3: Analysis and Proofs
5. Prove Theorem 5.3: for $$A = A^T$$, compute $$\nabla r(v) = \frac{2}{v^T v}(A v - r(v) v)$$ and conclude $$\nabla r(q) = 0$$ at every eigenvector $$q$$.
6. Prove that for symmetric $$A$$ and all $$v \ne 0$$, $$\lambda_{\min}(A) \le r(v) \le \lambda_{\max}(A)$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. By the quotient rule on $$r(v) = (v^T A v)/(v^T v)$$, $$\nabla r(v) = \frac{2}{v^T v}(A v - r(v) v)$$, which vanishes whenever $$A q = \lambda q$$.
6. Expanding $$v = \sum c_i q_i$$ in an orthonormal eigenbasis gives $$r(v) = \frac{\sum \lambda_i c_i^2}{\sum c_i^2}$$, a convex combination of the eigenvalues.

</details>

### Tier 4: Comparison and Critical Thinking
7. Compare per-step costs of fixed-shift inverse iteration vs. RQI on a dense $$n \times n$$ matrix. When does RQI shine?

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. Fixed shift factors $$A - \mu I$$ once ($$O(n^3)$$) and solves in $$O(n^2)$$ per step. RQI changes $$\mu_k$$ every step ($$O(n^3)$$ dense), but converges cubically in 3–4 steps—and once $$A$$ is reduced to symmetric tridiagonal form (Lesson 5.3), each RQI solve costs only $$O(n)$$!

</details>

### Tier 5: Open Exploration
8. Implement Power Iteration and RQI in Python on a random $$10 \times 10$$ symmetric matrix and print a table of $$\lvert \mu_k - \lambda \rvert$$ vs. $$k$$ to observe linear vs. cubic convergence firsthand.

## Summary
- Power iteration finds the dominant eigenpair at linear rate $$\lvert \lambda_2 / \lambda_1 \rvert^k$$ (squared rate for the Rayleigh quotient of symmetric matrices).
- Shifted inverse iteration targets the eigenvalue nearest $$\mu$$ via $$(A - \mu I)^{-1}$$.
- Rayleigh quotient iteration updates $$\mu_k = r(v^{(k)})$$ every step, achieving **cubic convergence** on symmetric matrices.
