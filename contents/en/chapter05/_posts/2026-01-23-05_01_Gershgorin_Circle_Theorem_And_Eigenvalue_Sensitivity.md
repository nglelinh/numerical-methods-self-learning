---
layout: post
title: "Gershgorin Circle Theorem and Eigenvalue Sensitivity"
chapter: '05'
order: 1
lang: en
categories:
- chapter05
lesson_type: required
excerpt: "Locating eigenvalues without characteristic polynomials, Bauer–Fike and Weyl perturbation bounds, and why symmetric eigenvalues are perfectly conditioned."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- explain why general eigenvalue algorithms for $$n \ge 5$$ must be **iterative** (Abel–Ruffini theorem) and why forming the characteristic polynomial is numerically disastrous;
- state and apply the **Gershgorin Circle Theorem** to localize eigenvalues and count them in disjoint disk unions;
- use **Bauer–Fike** and **Weyl's theorem** to contrast eigenvalue sensitivity for symmetric vs. nonsymmetric (Jordan-block) matrices;
- tighten Gershgorin disks using diagonal similarity transforms $$D^{-1} A D$$.

</div>

## 1. Opening Problem

Introductory linear algebra computes eigenvalues by forming $$\det(A - \lambda I) = 0$$ and finding roots of the degree-$$n$$ characteristic polynomial. In scientific computing, that route is **strictly forbidden** for two reasons:

1. By the **Abel–Ruffini theorem**, no finite radical formula exists for polynomials of degree $$n \ge 5$$, so **every** general eigenvalue solver must be iterative.
2. Worse, as Wilkinson's polynomial showed in Lesson 2.5, converting a matrix to monomial characteristic coefficients can amplify rounding errors by billions!

Even bypassing characteristic polynomials, compare perturbing the bottom-left entry by $$\varepsilon = 10^{-10}$$ on two matrices:
- Symmetric $$S = \operatorname{diag}(1, 2)$$: eigenvalues move by at most $$10^{-10}$$.
- A $$10 \times 10$$ Jordan block $$J_{10}$$ (zeros on diagonal, ones on superdiagonal): adding $$10^{-10}$$ at entry $$(10, 1)$$ explodes all 10 eigenvalues onto a circle of radius $$(10^{-10})^{1/10} = \mathbf{0.1}$$—a **billion-fold amplification**!

How can we bound eigenvalues immediately by simple addition, and tell well-conditioned eigenvalue problems from ill-conditioned ones?

## 2. Intuition and Exploration

If $$A x = \lambda x$$ with $$x \ne 0$$, pick the largest component $$\lvert x_i \rvert = \max_j \lvert x_j \rvert > 0$$. Row $$i$$ reads:

$$(\lambda - a_{ii}) x_i = \sum_{j \ne i} a_{ij} x_j \implies \lvert \lambda - a_{ii} \rvert \le \sum_{j \ne i} \lvert a_{ij} \rvert \frac{\lvert x_j \rvert}{\lvert x_i \rvert} \le \sum_{j \ne i} \lvert a_{ij} \rvert = R_i.$$

In **two lines of algebra**, every eigenvalue must lie in the union of disks centered at $$a_{ii}$$ with radii $$R_i$$! When off-diagonal entries are small, the disks shrink tightly around the diagonal entries.

## 3. Formal Definitions and Main Results

### Theorem 5.1 (Gershgorin Circle Theorem)
For $$A \in \mathbb{C}^{n \times n}$$, let $$R_i = \sum_{j \ne i} \lvert a_{ij} \rvert$$ and define the $$i$$-th Gershgorin disk

$$D_i = \{ z \in \mathbb{C} : \lvert z - a_{ii} \rvert \le R_i \}.$$

Then:
1. Every eigenvalue of $$A$$ lies in $$\bigcup_{i=1}^n D_i$$.
2. Any connected union of $$k$$ disks disjoint from the remaining $$n - k$$ disks contains **exact $$k$$ eigenvalues** (counting algebraic multiplicity).
3. Since $$A$$ and $$A^T$$ share the same eigenvalues, the identical statement holds for **column** disks $$C_j$$ with radii $$\sum_{i \ne j} \lvert a_{ij} \rvert$$.

### Theorem 5.2 (Bauer–Fike and Weyl's Theorem)
1. **Bauer–Fike (Diagonalizable $$A = V \Lambda V^{-1}$$):** Every eigenvalue $$\mu$$ of $$A + E$$ lies near some eigenvalue $$\lambda$$ of $$A$$ with
   $$\lvert \mu - \lambda \rvert \le \kappa_2(V) \lVert E \rVert_2.$$
2. **Weyl's Theorem (Symmetric / Hermitian $$A, E$$):** Since $$V$$ is orthogonal ($$\kappa_2(V) = 1$$), the ordered real eigenvalues satisfy for every $$i = 1, \dots, n$$:
   $$\lvert \mu_i - \lambda_i \rvert \le \lVert E \rVert_2.$$

Takeaway: **Symmetric eigenvalue problems are always perfectly conditioned** ($$\kappa = 1$$), even with clustered or repeated eigenvalues! Nonsymmetric matrices with skewed eigenvector bases ($$\kappa_2(V) \gg 1$$) or defective Jordan blocks can be extraordinarily sensitive.

## 4. Worked Examples and Computation

### Example 5.1: Localizing and Shrinking Disks
For

$$A = \begin{pmatrix} 10 & 0.1 & -0.2 \\ 0.1 & 2 & 0.3 \\ -0.2 & 0.3 & -4 \end{pmatrix},$$

the row disks are $$D_1(10, 0.3)$$, $$D_2(2, 0.4)$$, and $$D_3(-4, 0.5)$$. All three are mutually disjoint, and since $$A$$ is real symmetric, each real interval $$[9.7, 10.3], [1.6, 2.4], [-4.5, -3.5]$$ contains exactly one real eigenvalue.

Applying diagonal similarity $$D^{-1} A D$$ with $$D = \operatorname{diag}(5, 1, 1)$$ preserves all eigenvalues while dividing the off-diagonal entries of row 1 by $$5$$, shrinking the disk radius around $$10$$ from $$0.3$$ down to $$0.06$$!

## 5. Applications

1. **Control System Stability Certification.** A linear system $$\dot{x} = A x$$ is asymptotically stable if all eigenvalues lie in the open left half-plane. If $$a_{ii} + R_i < 0$$ for all $$i$$, Gershgorin certifies stability instantly without running an eigensolver.
2. **Spectral Graph Theory.** A graph Laplacian $$L = D - W$$ satisfies $$L_{ii} = \sum_{j \ne i} \lvert L_{ij} \rvert$$, so Gershgorin immediately proves all eigenvalues lie in $$[0, 2 d_{\max}]$$ (positive semidefinite).

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Find the row and column Gershgorin disks for $$A = \begin{pmatrix} 5 & 1 & 0 \\ 0.5 & 1 & 0.2 \\ 0 & 0.2 & -3 \end{pmatrix}$$ and count eigenvalues in each disk.
2. By Weyl's theorem, if a symmetric matrix $$A$$ is perturbed by symmetric $$E$$ with $$\lVert E \rVert_2 = 10^{-7}$$, by how much can any eigenvalue move?

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. Rows: $$D_1(5, 1), D_2(1, 0.7), D_3(-3, 0.2)$$ (disjoint, 1 eigenvalue each). Columns: $$C_1(5, 0.5), C_2(1, 1.2), C_3(-3, 0.2)$$ (even tighter on disks 1 and 3).
2. At most $$10^{-7}$$ (independent of $$n$$ and eigenvalue spacing).

</details>

### Tier 2: Conceptual Understanding
3. Use Gershgorin's theorem to prove that every strictly row diagonally dominant matrix with positive diagonal entries has eigenvalues with strictly positive real parts (and is thus nonsingular).
4. Why do similar matrices $$A$$ and $$S^{-1} A S$$ share identical eigenvalues yet have different Gershgorin disks?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. Since $$a_{ii} > R_i$$, every disk lies strictly inside $$\operatorname{Re}(z) > 0$$, excluding $$0$$, so $$\lambda = 0$$ cannot be an eigenvalue.
4. Similarity preserves eigenvalues but rescales off-diagonal entries $$a_{ij}$$, changing the radii $$R_i$$—allowing us to tighten bounds.

</details>

### Tier 3: Analysis and Proofs
5. Prove the Bauer–Fike theorem (Theorem 5.2 part 1) by considering $$V^{-1}(A + E - \mu I)V = (\Lambda - \mu I) + V^{-1} E V$$ when $$\mu$$ is not an eigenvalue of $$A$$.
6. For the $$n \times n$$ Jordan block $$J_n$$ plus perturbation $$E$$ having sole nonzero entry $$e_{n,1} = \varepsilon > 0$$, find all $$n$$ eigenvalues of $$J_n + E$$ explicitly.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. Singularity of $$(\Lambda - \mu I) + V^{-1} E V$$ implies singularity of $$I + (\Lambda - \mu I)^{-1} V^{-1} E V$$, so $$1 \le \lVert (\Lambda - \mu I)^{-1} V^{-1} E V \rVert_2 \le \frac{\kappa_2(V) \lVert E \rVert_2}{\min_i \lvert \lambda_i - \mu \rvert}$$.
6. $$\det(\lambda I - (J_n + E)) = \lambda^n - \varepsilon = 0 \implies \lambda_k = \varepsilon^{1/n} e^{2\pi i k / n}$$ for $$k = 0, \dots, n - 1$$.

</details>

### Tier 4: Comparison and Critical Thinking
7. A student computes eigenvalues of a $$50 \times 50$$ symmetric matrix via `np.roots(np.poly(A))` instead of `np.linalg.eigvalsh(A)`. Identify two major numerical flaws in that approach.

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. (1) Converting a perfectly conditioned symmetric matrix ($$\kappa = 1$$) into a monomial polynomial creates Wilkinson-type ill-conditioning and even spurious complex eigenvalues; (2) `np.roots` internally runs a nonsymmetric companion-matrix eigensolver anyway!

</details>

### Tier 5: Open Exploration
8. In Python, add $$\varepsilon = 10^{-16}$$ to entry $$(16, 1)$$ of a $$16 \times 16$$ Jordan block $$J_{16}$$, compute its eigenvalues with `np.linalg.eigvals`, and plot them in the complex plane.

## Summary
- General eigenvalue algorithms for $$n \ge 5$$ are necessarily iterative; never compute eigenvalues through the characteristic polynomial.
- Gershgorin's theorem localizes eigenvalues around diagonal entries and counts them inside disjoint disk components.
- Symmetric eigenvalues are perfectly conditioned ($$\lvert \Delta \lambda \rvert \le \lVert E \rVert_2$$ by Weyl's theorem), whereas nonsymmetric matrices can amplify perturbations by $$\kappa_2(V)$$ or $$\varepsilon^{1/m}$$.
