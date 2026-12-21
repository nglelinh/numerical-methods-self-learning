---
layout: post
title: "Krylov Subspaces: Lanczos, Arnoldi, and Large-Scale SVD"
chapter: '05'
order: 4
lang: en
categories:
- chapter05
lesson_type: required
excerpt: "Projecting million-dimensional sparse eigenproblems onto tiny k x k Hessenberg/tridiagonal matrices: Arnoldi, 3-term Lanczos, Ritz values, and Randomized SVD."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- explain why dense $$O(n^3)$$ eigensolvers fail at $$n = 10^6$$ and how Rayleigh–Ritz projection onto the **Krylov subspace** $$\mathcal{K}_k(A, b)$$ resolves the bottleneck;
- write the **Arnoldi** (upper Hessenberg $$H_k$$) and **Lanczos** (3-term symmetric tridiagonal $$T_k$$) recurrences;
- compute extreme or interior eigenvalues and singular triplets of huge sparse matrices using `scipy.sparse.linalg.eigsh` and `svds`;
- explain how **Randomized SVD** computes low-rank approximations of massive data matrices in just 2–4 passes.

</div>

## 1. Opening Problem

Suppose you need the **10 lowest energy states** (10 smallest eigenvalues) of a sparse $$10^6 \times 10^6$$ quantum Hamiltonian, or the **top 20 singular vectors** (PCA) of a $$10^6 \times 10^5$$ user–item matrix.

Dense Householder reduction would require $$\frac{4}{3} \cdot 10^{18}$$ flops and 8000 TB of RAM! We can only afford matrix–vector products $$v \mapsto A v$$. Power iteration throws away $$b, Ab, \dots, A^{k-1} b$$ and keeps only $$A^k b$$—wasting a goldmine of spectral information! What happens if we retain and orthonormalize the entire Krylov subspace $$\mathcal{K}_k(A, b)$$?

## 2. Intuition and Exploration

**Rayleigh–Ritz projection** builds an orthonormal basis $$Q_k = [q_1, \dots, q_k] \in \mathbb{R}^{n \times k}$$ (with $$k \ll n$$, e.g. $$k = 50$$) for

$$\mathcal{K}_k(A, b) = \operatorname{span}\{b, A b, A^2 b, \dots, A^{k-1} b\},$$

and projects $$A$$ onto the tiny $$k \times k$$ matrix

$$H_k = Q_k^T A Q_k.$$

The eigenvalues of $$H_k$$ (**Ritz values**) take microseconds to compute by dense QR and converge rapidly to the extremal eigenvalues of $$A$$!
- For general $$A$$, $$H_k$$ is **upper Hessenberg** (**Arnoldi iteration**).
- For symmetric $$A$$, $$H_k = Q_k^T A Q_k$$ is automatically **symmetric tridiagonal** $$T_k$$, meaning each new vector $$q_{k+1}$$ only needs orthogonalizing against the **previous two vectors** $$q_k, q_{k-1}$$ (**Lanczos iteration**)!

## 3. Formal Definitions and Main Results

### Algorithm 5.3 (Arnoldi Iteration — General $$A$$)
Set $$q_1 = b / \lVert b \rVert_2$$. For $$j = 1, 2, \dots, k$$:

1. $$w = A q_j$$.
2. Modified Gram–Schmidt: for $$i = 1, \dots, j$$, set $$h_{ij} = q_i^T w$$ and $$w \leftarrow w - h_{ij} q_i$$.
3. Set $$h_{j+1, j} = \lVert w \rVert_2$$; if $$h_{j+1, j} = 0$$ stop (exact invariant subspace found!); else $$q_{j+1} = w / h_{j+1, j}$$.

This yields $$A Q_k = Q_k H_k + h_{k+1,k} q_{k+1} e_k^T$$.

### Algorithm 5.4 (Lanczos Iteration — Symmetric $$A$$)
Set $$q_0 = 0, \; \beta_0 = 0, \; q_1 = b / \lVert b \rVert_2$$. For $$j = 1, 2, \dots, k$$:

1. $$w = A q_j - \beta_{j-1} q_{j-1}$$.
2. $$\alpha_j = q_j^T w$$, then $$w \leftarrow w - \alpha_j q_j$$.
3. $$\beta_j = \lVert w \rVert_2$$; if $$\beta_j = 0$$ stop; else $$q_{j+1} = w / \beta_j$$.

The projected matrix is $$T_k = \operatorname{tridiag}(\beta_{j-1}, \alpha_j, \beta_j)$$.

**Practical caveat:** In `float64`, rounding gradually erodes orthogonality of Lanczos vectors once a Ritz value converges (producing duplicate "ghost" eigenvalues). Production libraries like ARPACK (`eigsh`, `eigs`, `svds`) use **Implicitly Restarted Arnoldi/Lanczos** with selective reorthogonalization.

### Randomized SVD (Halko, Martinsson, Tropp 2011)
To compute a rank-$$k$$ SVD of a massive matrix $$A \in \mathbb{R}^{m \times n}$$ in just **2 passes over $$A$$**:
1. Draw random Gaussian $$\Omega \in \mathbb{R}^{n \times (k + p)}$$ (oversampling $$p \approx 10$$) and form $$Y = A \Omega$$.
2. Compute reduced QR: $$Y = Q R$$ ($$Q$$ captures the dominant column space of $$A$$).
3. Form small $$B = Q^T A \in \mathbb{R}^{(k+p) \times n}$$, compute its SVD $$B = \tilde{U} \Sigma V^T$$, and recover $$U = Q \tilde{U}$$.

## 4. Worked Examples and Computation

### Example 5.4: Five Smallest Eigenvalues of a $$10\,000 \times 10\,000$$ Sparse Matrix (`eigsh`)

```python
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

n = 10_000
A = diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(n, n), format="csr")

# 5 smallest eigenvalues via shift-invert at sigma=0
evals, evecs = eigsh(A, k=5, sigma=0.0, which="LM")
exact = [4.0 * np.sin(j * np.pi / (2 * (n + 1)))**2 for j in range(1, 6)]
print("Lanczos eigsh:", np.round(evals, 12))
print("Exact:        ", np.round(exact, 12))
```

This finishes in milliseconds—whereas dense `eigvalsh` would take tens of seconds and nearly 1 GB of RAM!

## 5. Applications

1. **Quantum Chemistry and Solid-State Physics.** Computing ground states and low-lying excitations of million-dimensional sparse Hamiltonians via Lanczos / Davidson methods.
2. **Spectral Clustering and Large-Scale PCA.** `scikit-learn`'s `TruncatedSVD` uses Randomized SVD (default) or ARPACK (`svds`) to extract leading components from million-document TF-IDF matrices.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Perform 2 steps of Lanczos by hand on $$A = \begin{pmatrix} 2 & 1 & 0 \\ 1 & 2 & 1 \\ 0 & 1 & 2 \end{pmatrix}$$ starting from $$q_1 = (1, 0, 0)^T$$ to find $$T_2$$.
2. Compare matvec count and memory of 30 Lanczos steps on a sparse $$10^6 \times 10^6$$ matrix (10 nonzeros/row) against dense `eigvalsh`.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$j = 1$$: $$\alpha_1 = 2, \beta_1 = 1, q_2 = (0, 1, 0)^T$$. $$j = 2$$: $$\alpha_2 = 2, \beta_2 = 1$$. Hence $$T_2 = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$$.
2. Lanczos: 30 matvecs ($$3 \times 10^8$$ flops) and ~240 MB RAM. Dense `eigvalsh`: $$1.3 \times 10^{18}$$ flops and 8000 TB RAM.

</details>

### Tier 2: Conceptual Understanding
3. Why does `eigsh(A, k=5, sigma=0.0, which="LM")` use shift-invert (`sigma=0.0, which="LM"`) instead of running Lanczos directly with `which="SM"`?
4. In Randomized SVD, why add power iterations $$Y = (A A^T)^q A \Omega$$ ($$q = 1$$ or $$2$$) when singular values decay slowly?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. Lanczos converges fastest to well-separated **largest** eigenvalues; shift-invert maps tightly clustered small eigenvalues near $$0$$ to huge well-separated eigenvalues of $$A^{-1}$$.
4. Multiplying by $$(A A^T)^q$$ raises singular values from $$\sigma_i$$ to $$\sigma_i^{2q+1}$$, widening the gap between $$\sigma_k$$ and $$\sigma_{k+1}$$ exponentially.

</details>

### Tier 3: Analysis and Proofs
5. Prove that if $$\beta_j = 0$$ at step $$j$$ of Lanczos, every eigenvalue of $$T_j$$ is an **exact** eigenvalue of $$A$$.
6. Show that the symmetric block matrix $$B = \begin{pmatrix} 0 & A \\ A^T & 0 \end{pmatrix}$$ has eigenvalues $$\pm \sigma_1, \dots, \pm \sigma_r$$ (and $$0$$), connecting Lanczos directly to SVD.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. When $$\beta_j = 0$$, $$A Q_j = Q_j T_j$$, so $$T_j s = \theta s \implies A(Q_j s) = \theta(Q_j s)$$ with $$Q_j s \ne 0$$.
6. Since $$A v_i = \sigma_i u_i$$ and $$A^T u_i = \sigma_i v_i$$, $$B \begin{pmatrix} u_i \\ \pm v_i \end{pmatrix} = \pm \sigma_i \begin{pmatrix} u_i \\ \pm v_i \end{pmatrix}$$.

</details>

### Tier 4: Comparison and Critical Thinking
7. When should you prefer Randomized SVD over `scipy.sparse.linalg.svds` (ARPACK/Lanczos)?

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. Randomized SVD excels on large dense or GPU/out-of-core matrices (using parallel BLAS-3 matrix products $$A \Omega$$ in 2–4 passes) when moderate accuracy ($$10^{-3}\text{–}10^{-6}$$) suffices. `svds` is preferred for very sparse matrices needing machine accuracy ($$10^{-14}$$).

</details>

### Tier 5: Open Exploration
8. Implement Randomized SVD in 10 lines of NumPy and measure $$\lVert A - U_k \Sigma_k V_k^T \rVert_2 / \sigma_{k+1}$$ on a $$1000 \times 1000$$ matrix with $$\sigma_j = j^{-2}$$ for $$k = 20$$ and $$q = 0, 1, 2$$.

## Summary
- Arnoldi and Lanczos project massive sparse eigenproblems onto tiny $$k \times k$$ Hessenberg or symmetric tridiagonal matrices over $$\mathcal{K}_k(A, b)$$.
- For symmetric matrices, Lanczos needs only a 3-term recurrence and pairs with shift-invert (`eigsh`) for rapid convergence to interior or smallest eigenvalues.
- Randomized SVD extracts accurate rank-$$k$$ approximations of huge data matrices in just a few parallel matrix passes.
