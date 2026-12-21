---
layout: post
title: "Singular Value Decomposition (SVD), Pseudoinverse, and Low-Rank Approximation"
chapter: '04'
order: 5
lang: en
categories:
- chapter04
lesson_type: required
excerpt: "Universal decomposition A = U Sigma V^T, Eckart–Young–Mirsky theorem for rank-k compression, Moore–Penrose pseudoinverse, and rank-deficient least squares."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- state the Singular Value Decomposition $$A = U \Sigma V^T$$ for any rectangular matrix $$A \in \mathbb{R}^{m \times n}$$ and read rank, 2-norm, Frobenius norm, and $$\kappa_2(A)$$ directly from $$\Sigma$$;
- construct the **Moore–Penrose pseudoinverse** $$A^+ = V \Sigma^+ U^T$$ to compute the minimum-norm least-squares solution even when $$A$$ is rank-deficient;
- apply the **Eckart–Young–Mirsky theorem** to build the optimal rank-$$k$$ approximation $$A_k = \sum_{i=1}^k \sigma_i u_i v_i^T$$;
- explain how Truncated SVD powers PCA, image compression, and regularization of ill-posed inverse problems.

</div>

## 1. Opening Problem

Suppose a least-squares matrix $$A \in \mathbb{R}^{m \times n}$$ is **rank-deficient** (or has a tiny singular value $$\sigma_n = 10^{-14}$$ from nearly collinear columns). Both normal equations and unpivoted QR break down: there are infinitely many least-squares minimizers (or a unique one that explodes to $$10^{14}$$ from dividing by $$\sigma_n$$).

We need a factorization that exists for **every** rectangular matrix, exposes near-singular directions cleanly so they can be truncated, and simultaneously gives the mathematically optimal low-rank compression of large data matrices. That factorization is the **Singular Value Decomposition (SVD)**.

## 2. Intuition and Exploration

Geometrically, any linear map $$A : \mathbb{R}^n \to \mathbb{R}^m$$ transforms the **unit sphere** in $$\mathbb{R}^n$$ into a **hyperellipsoid** in $$\mathbb{R}^m$$. SVD factors $$A$$ into three elementary operations:

1. **Rotate ($$V^T$$):** Align input coordinates with orthogonal right singular vectors $$v_1, \dots, v_n$$.
2. **Stretch ($$\Sigma$$):** Scale each axis by nonnegative singular values $$\sigma_1 \ge \sigma_2 \ge \dots \ge \sigma_r > 0$$ (the ellipsoid semiaxes).
3. **Rotate ($$U$$):** Align with orthogonal left singular vectors $$u_1, \dots, u_m$$ in $$\mathbb{R}^m$$.

Written as a sum of rank-1 matrices:

$$A = \sum_{i=1}^{r} \sigma_i u_i v_i^T.$$

When the leading $$k$$ singular values capture almost all the energy ($$\sum_{i=1}^k \sigma_i^2 \approx \sum_{i=1}^r \sigma_i^2$$), keeping only those $$k$$ outer products reproduces $$A$$ accurately at a fraction of the storage cost!

## 3. Formal Definitions and Main Results

### Theorem 4.7 (Existence of the SVD)
For **every** matrix $$A \in \mathbb{R}^{m \times n}$$, there exist orthogonal matrices $$U \in \mathbb{R}^{m \times m}$$ and $$V \in \mathbb{R}^{n \times n}$$ and a rectangular diagonal matrix $$\Sigma \in \mathbb{R}^{m \times n}$$ with diagonal entries $$\sigma_1 \ge \sigma_2 \ge \dots \ge \sigma_p \ge 0$$ ($$p = \min(m, n)$$) such that

$$A = U \Sigma V^T.$$

Immediate properties (with $$r = \operatorname{rank}(A)$$ = number of nonzero singular values):
- $$\lVert A \rVert_2 = \sigma_1$$ and $$\lVert A \rVert_F = \sqrt{\sigma_1^2 + \dots + \sigma_r^2}$$.
- For square nonsingular $$A$$: $$\kappa_2(A) = \sigma_1 / \sigma_n$$.
- $$\{u_1, \dots, u_r\}$$ is an orthonormal basis for $$\operatorname{col}(A)$$; $$\{v_{r+1}, \dots, v_n\}$$ is an orthonormal basis for $$\ker(A)$$.

### Definition 4.3 (Moore–Penrose Pseudoinverse and Minimum-Norm Solution)
The **Moore–Penrose pseudoinverse** of $$A = U \Sigma V^T$$ is

$$A^+ = V \Sigma^+ U^T,$$

where $$\Sigma^+ \in \mathbb{R}^{n \times m}$$ transposes $$\Sigma$$ and replaces every positive $$\sigma_i$$ with $$1/\sigma_i$$ (leaving zeros untouched). The vector

$$x^+ = A^+ b = \sum_{i=1}^{r} \frac{u_i^T b}{\sigma_i} v_i$$

is the **unique minimum-Euclidean-norm** solution to $$\min_x \lVert Ax - b \rVert_2$$. In numerical software, setting a cutoff `rcond` zeroes out any $$\sigma_i \le \text{tol} \cdot \sigma_1$$ (Truncated SVD) to prevent noise amplification.

### Theorem 4.8 (Eckart–Young–Mirsky Theorem)
For any $$1 \le k < r$$, the truncated sum $$A_k = \sum_{i=1}^k \sigma_i u_i v_i^T$$ is the **best rank-$$\le k$$ approximation** to $$A$$ in both the 2-norm and Frobenius norm:

$$\min_{\operatorname{rank}(B) \le k} \lVert A - B \rVert_2 = \lVert A - A_k \rVert_2 = \sigma_{k+1}, \qquad \min_{\operatorname{rank}(B) \le k} \lVert A - B \rVert_F = \lVert A - A_k \rVert_F = \sqrt{\sum_{i=k+1}^{r} \sigma_i^2}.$$

## 4. Worked Examples and Computation

### Example 4.8: Hand SVD of a Rank-1 $$2 \times 2$$ Matrix
Let $$A = \begin{pmatrix} 3 & 0 \\ 4 & 0 \end{pmatrix}$$. Then $$A^T A = \begin{pmatrix} 25 & 0 \\ 0 & 0 \end{pmatrix}$$ gives $$\sigma_1 = 5, \; \sigma_2 = 0$$, $$v_1 = (1, 0)^T, \; v_2 = (0, 1)^T$$, $$u_1 = \frac{1}{5} A v_1 = (3/5, 4/5)^T$$, and $$u_2 = (-4/5, 3/5)^T$$.
The pseudoinverse is

$$A^+ = \frac{1}{5} v_1 u_1^T = \frac{1}{25} \begin{pmatrix} 3 & 4 \\ 0 & 0 \end{pmatrix}.$$

For $$b = (5, 0)^T$$, $$x^+ = A^+ b = (3/5, 0)^T$$ automatically sets the free variable $$x_2 = 0$$ to minimize $$\lVert x \rVert_2$$.

### Example 4.9: Rank-Deficient Least Squares via Truncated SVD in Python

```python
import numpy as np

A = np.array([[1.0, 2.0], [2.0, 4.0], [3.0, 6.0]])
b = np.array([1.0, 2.0, 3.0])

U, s, Vt = np.linalg.svd(A, full_matrices=False)
tol = 1e-12 * s[0]
s_inv = np.where(s > tol, 1.0 / s, 0.0)
x_min_norm = Vt.T @ (s_inv * (U.T @ b))
print("s =", s)
print("x_min_norm =", x_min_norm)  # [0.2, 0.4]
```

## 5. Applications

1. **Principal Component Analysis (PCA).** For a column-centered data matrix $$X \in \mathbb{R}^{m \times n}$$, the principal components are the right singular vectors $$v_1, \dots, v_k$$ of $$X$$—computed directly via SVD without squaring $$\kappa(X)$$ in $$X^T X$$!
2. **Image Compression and Recommender Systems.** Keeping the top $$k = 40$$ singular triplets of a $$1000 \times 1000$$ grayscale image stores $$40(1000 + 1000 + 1) \approx 80\,000$$ numbers instead of $$10^6$$ (12× compression) with negligible visual loss.
3. **Regularizing Inverse Problems (Image Deblurring, CT Scans).** Dropping small singular values in $$x = \sum_{i=1}^k \frac{u_i^T b}{\sigma_i} v_i$$ stops measurement noise in $$b$$ from being amplified by $$1/\sigma_i$$.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. A matrix $$A \in \mathbb{R}^{4 \times 3}$$ has singular values $$\sigma_1 = 6, \; \sigma_2 = 3, \; \sigma_3 = 1$$. Find $$\lVert A \rVert_2$$, $$\lVert A \rVert_F$$, $$\kappa_2(A)$$, and the best rank-1 approximation error in both norms.
2. Compute the pseudoinverse $$a^+$$ of the column vector $$a = (1, 2, 2)^T \in \mathbb{R}^{3 \times 1}$$.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$\lVert A \rVert_2 = 6$$; $$\lVert A \rVert_F = \sqrt{46}$$; $$\kappa_2(A) = 6$$; $$\lVert A - A_1 \rVert_2 = 3$$; $$\lVert A - A_1 \rVert_F = \sqrt{10}$$.
2. $$a^+ = \frac{a^T}{\lVert a \rVert_2^2} = \frac{1}{9}(1, 2, 2)$$.

</details>

### Tier 2: Conceptual Understanding
3. Why does `numpy.linalg.matrix_rank(A)` determine numerical rank via **thresholded SVD** rather than counting nonzero pivots in Gaussian elimination?
4. Why is the fraction of retained energy in rank-$$k$$ SVD measured by $$\sum_{i=1}^k \sigma_i^2 / \sum_{i=1}^r \sigma_i^2$$ (squares of $$\sigma_i$$) rather than sums of $$\sigma_i$$?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. Rounding turns zero pivots into $$\sim 10^{-16}$$, and on non-normal matrices (like Kahan matrices) small pivots can misrepresent near-singularity. SVD measures the exact 2-norm distance to the nearest lower-rank matrix.
4. By Eckart–Young–Mirsky in the Frobenius norm, $$\lVert A_k \rVert_F^2 = \sum_{i=1}^k \sigma_i^2$$ (which also equals explained variance in PCA).

</details>

### Tier 3: Analysis and Proofs
5. Verify that $$A^+ = V \Sigma^+ U^T$$ satisfies all four Penrose identities: $$A A^+ A = A$$, $$A^+ A A^+ = A^+$$, $$(A A^+)^T = A A^+$$, and $$(A^+ A)^T = A^+ A$$.
6. Prove that the 2-norm distance from a nonsingular matrix $$A \in \mathbb{R}^{n \times n}$$ to the set of singular matrices equals $$\sigma_n(A) = 1 / \lVert A^{-1} \rVert_2$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. Substitute $$A = U \Sigma V^T$$ and $$A^+ = V \Sigma^+ U^T$$ and use $$U^T U = I, V^T V = I$$ together with diagonal identities $$\Sigma \Sigma^+ \Sigma = \Sigma$$ and $$\Sigma^+ \Sigma \Sigma^+ = \Sigma^+$$.
6. Every singular matrix has rank $$\le n - 1$$; Theorem 4.8 with $$k = n - 1$$ gives $$\min_{\det(B)=0} \lVert A - B \rVert_2 = \sigma_n(A)$$.

</details>

### Tier 4: Comparison and Critical Thinking
7. Compare normal equations + Cholesky, Householder QR, and SVD for linear least squares across speed, numerical stability, and rank-deficiency handling.

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. Normal equations: fastest ($$mn^2 + n^3/3$$) but squares $$\kappa(A)$$ and fails on rank deficiency. Householder QR: moderate cost ($$2mn^2 - 2n^3/3$$), preserves $$\kappa(A)$$, needs column pivoting for rank deficiency. SVD: slowest but maximally stable and handles rank deficiency/truncation natively.

</details>

### Tier 5: Open Exploration
8. Load a grayscale image in Python (`scipy.datasets.ascent()` or a synthetic image matrix), compute its SVD, and display rank-$$k$$ reconstructions for $$k = 5, 20, 50, 100$$ alongside a semilog plot of $$\sigma_k$$.

## Summary
- Every matrix $$A \in \mathbb{R}^{m \times n}$$ admits an SVD $$A = U \Sigma V^T$$ with singular values $$\sigma_1 \ge \dots \ge \sigma_p \ge 0$$.
- The Moore–Penrose pseudoinverse $$A^+ = V \Sigma^+ U^T$$ computes the unique minimum-norm least-squares solution even on rank-deficient problems.
- By Eckart–Young–Mirsky, $$A_k = \sum_{i=1}^k \sigma_i u_i v_i^T$$ is the optimal rank-$$k$$ approximation in both 2-norm and Frobenius norm.
