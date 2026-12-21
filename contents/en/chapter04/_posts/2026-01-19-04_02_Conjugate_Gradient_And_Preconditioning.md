---
layout: post
title: "Conjugate Gradient (CG) and Preconditioning"
chapter: '04'
order: 2
lang: en
categories:
- chapter04
lesson_type: required
excerpt: "Reframing SPD systems as quadratic minimization, A-conjugate search directions, the sqrt(kappa) convergence speedup, and Preconditioned CG."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- recast an SPD linear system $$Ax = b$$ as minimizing the strictly convex quadratic $$\phi(x) = \frac{1}{2} x^T A x - b^T x$$;
- explain why steepest descent zigzags when $$\kappa_2(A)$$ is large and how **Conjugate Gradient (CG)** constructs $$A$$-conjugate directions to terminate in at most $$n$$ steps in exact arithmetic;
- apply the energy-norm error bound $$\lVert e_k \rVert_A \le 2 \left(\frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1}\right)^k \lVert e_0 \rVert_A$$ to estimate iteration counts;
- explain how **Preconditioned CG (PCG)** clusters eigenvalues to accelerate convergence on large sparse systems.

</div>

## 1. Opening Problem

Suppose you must solve a sparse SPD system $$Ax = b$$ of size $$n = 500\,000$$ with condition number $$\kappa_2(A) = 10^4$$. Ordinary steepest descent on $$\phi(x) = \frac{1}{2} x^T A x - b^T x$$ shrinks the error by $$\frac{\kappa - 1}{\kappa + 1} \approx 0.9998$$ per step—requiring roughly **70,000 iterations** to drop the error by $$10^{-6}$$!

By adding just **one scalar** $$\beta_k$$ and keeping the previous search direction $$p_{k-1}$$, the **Conjugate Gradient (CG)** method of Hestenes and Stiefel (1952) replaces $$\kappa$$ with **$$\sqrt{\kappa}$$**! With $$\sqrt{\kappa} = 100$$, the iteration count plunges from 70,000 down to roughly **700**! What geometric insight turns $$\kappa$$ into $$\sqrt{\kappa}$$?

## 2. Intuition and Exploration

For an SPD matrix $$A$$, the quadratic function

$$\phi(x) = \frac{1}{2} x^T A x - b^T x$$

is strictly convex with gradient $$\nabla \phi(x) = Ax - b = -r(x)$$, so its unique minimizer solves $$Ax = b$$.

Level sets of $$\phi$$ are ellipsoids with axis ratio $$\sqrt{\kappa_2(A)}$$. When $$\kappa_2(A)$$ is large, the valley is long and narrow: steepest descent moves perpendicular to the contour walls and zigzags back and forth.

CG instead generates search directions $$p_0, p_1, \dots, p_{n-1}$$ that are **$$A$$-conjugate**:

$$p_i^T A p_j = 0 \qquad (i \ne j).$$

Under the coordinate change $$y = A^{1/2} x$$, the ellipsoid becomes a **perfect sphere**, and $$A$$-conjugate directions become **orthogonal axes**! Minimizing once along each orthogonal axis hits the exact center in at most $$n$$ steps—and far fewer when eigenvalues cluster!

## 3. Formal Definitions and Main Results

### Algorithm 4.1 (Conjugate Gradient — CG)
Given SPD $$A \in \mathbb{R}^{n \times n}$$, $$b \in \mathbb{R}^n$$, and initial guess $$x_0$$:

1. Set $$r_0 = b - A x_0$$, $$p_0 = r_0$$.
2. For $$k = 0, 1, 2, \dots$$ until $$\lVert r_k \rVert_2 \le \varepsilon \lVert b \rVert_2$$:
   $$\alpha_k = \frac{r_k^T r_k}{p_k^T A p_k}, \qquad x_{k+1} = x_k + \alpha_k p_k, \qquad r_{k+1} = r_k - \alpha_k A p_k,$$
   $$\beta_k = \frac{r_{k+1}^T r_{k+1}}{r_k^T r_k}, \qquad p_{k+1} = r_{k+1} + \beta_k p_k.$$

**Cost per iteration:** Exactly **1 matrix–vector product** $$A p_k$$, 2 dot products, and 3 vector updates (`axpy`), storing only 4 vectors of length $$n$$!

### Theorem 4.3 (Krylov Optimality and CG Convergence Bound)
In exact arithmetic, iterate $$x_k$$ minimizes the **$$A$$-norm (energy norm)** error $$\lVert e \rVert_A = \sqrt{e^T A e}$$ over the entire affine Krylov subspace $$x_0 + \mathcal{K}_k(A, r_0)$$, where $$\mathcal{K}_k(A, r_0) = \operatorname{span}\{r_0, A r_0, \dots, A^{k-1} r_0\}$$. Consequently:

1. CG terminates with the exact solution in at most $$n$$ steps (and at most $$m$$ steps if $$A$$ has only $$m$$ distinct eigenvalues).
2. For all $$k \ge 1$$ with $$\kappa = \kappa_2(A)$$:
   $$\lVert x_k - x^* \rVert_A \le 2 \left( \frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1} \right)^k \lVert x_0 - x^* \rVert_A.$$

### Preconditioned Conjugate Gradient (PCG)
When $$\kappa_2(A)$$ is large, choose an SPD preconditioner $$M \approx A$$ such that $$M z = r$$ is cheap to solve (Jacobi diagonal, incomplete Cholesky IC(0), or a Multigrid V-cycle). Applying CG to $$M^{-1/2} A M^{-1/2} \tilde{x} = M^{-1/2} b$$ requires only one solve $$M z_k = r_k$$ per iteration (never forming $$M^{-1/2}$$) and reduces the effective condition number from $$\kappa(A)$$ to $$\kappa(M^{-1} A) \ll \kappa(A)$$.

## 4. Worked Examples and Computation

### Example 4.2: Two Hand Steps of CG on a $$2 \times 2$$ System
Solve $$A x = b$$ with $$A = \begin{pmatrix} 4 & 1 \\ 1 & 3 \end{pmatrix}$$, $$b = \begin{pmatrix} 1 \\ 2 \end{pmatrix}$$, starting at $$x_0 = (0, 0)^T$$:

- **Init:** $$r_0 = p_0 = (1, 2)^T$$.
- **Step $$k = 0$$:** $$A p_0 = (6, 7)^T$$, $$r_0^T r_0 = 5$$, $$p_0^T A p_0 = 20$$.
  $$\alpha_0 = \frac{1}{4}, \qquad x_1 = \begin{pmatrix} 0.25 \\ 0.50 \end{pmatrix}, \qquad r_1 = \begin{pmatrix} -0.5 \\ 0.25 \end{pmatrix}.$$
  Notice $$r_1^T r_0 = 0$$ (orthogonal residuals!).
  $$\beta_0 = \frac{5/16}{5} = \frac{1}{16}, \qquad p_1 = r_1 + \frac{1}{16} p_0 = \begin{pmatrix} -7/16 \\ 6/16 \end{pmatrix}.$$
- **Step $$k = 1$$:** Verify $$A$$-conjugacy: $$p_0^T A p_1 = (6, 7) \cdot (-7/16, 6/16)^T = 0$$!
  Next $$A p_1 = (-22/16, 11/16)^T$$, $$p_1^T A p_1 = 220/256$$, $$\alpha_1 = 4/11$$:
  $$x_2 = \begin{pmatrix} 1/4 \\ 1/2 \end{pmatrix} + \frac{4}{11}\begin{pmatrix} -7/16 \\ 6/16 \end{pmatrix} = \begin{pmatrix} 1/11 \\ 7/11 \end{pmatrix}.$$

Checking: $$4(1/11) + 7/11 = 1$$ and $$1/11 + 3(7/11) = 2$$—**exact in $$n = 2$$ steps**!

### Example 4.3: Sparse CG in Python (`scipy.sparse.linalg.cg`)

```python
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import cg

n = 1000
A = diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(n, n), format="csr")
b = np.ones(n)
x, info = cg(A, b, rtol=1e-10)
print(f"info={info}, rel_res={np.linalg.norm(b - A @ x) / np.linalg.norm(b):.2e}")
```

## 5. Applications

1. **Million-Unknown 3D Finite Element Simulations.** PCG paired with Algebraic Multigrid (AMG) or incomplete Cholesky is the standard solver in structural mechanics, electromagnetics, and geophysics.
2. **Hessian-Free Deep Learning and TRPO.** Second-order optimizers solve $$H s = -g$$ for million-parameter Hessians without ever forming $$H$$ explicitly—CG needs only Hessian–vector products $$H p$$ computed via automatic differentiation.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. For $$\kappa_2(A) = 100$$, use Theorem 4.3 to bound the number of CG steps needed to reduce $$\lVert e_k \rVert_A$$ by $$10^{-6}$$.
2. If a $$1000 \times 1000$$ SPD matrix has only **3 distinct eigenvalues**, at most how many CG steps are required in exact arithmetic?

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$2(9/11)^k \le 10^{-6} \implies k \ge \frac{\ln(5 \times 10^{-7})}{\ln(9/11)} \approx 72.4 \implies k = 73$$ steps.
2. At most **3 steps** (regardless of $$n = 1000$$!).

</details>

### Tier 2: Conceptual Understanding
3. What goes wrong if you run standard CG on a **symmetric indefinite** or **nonsymmetric** matrix?
4. Why is CG treated in practice as an **iterative** method rather than a direct $$n$$-step solver in `float64`?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. On indefinite matrices, $$p_k^T A p_k$$ can be zero or negative, causing division by zero or uphill steps; use **MINRES** (symmetric indefinite) or **GMRES / BiCGSTAB** (nonsymmetric).
4. Rounding error gradually destroys residual orthogonality in `float64`, so finite termination at $$k = n$$ is lost; however, with good preconditioning CG typically converges in $$k \ll n$$ steps anyway.

</details>

### Tier 3: Analysis and Proofs
5. Prove that $$\alpha_k = \frac{r_k^T p_k}{p_k^T A p_k}$$ is the exact 1D line-search minimizer of $$\phi(x_k + \alpha p_k)$$.
6. Show that minimizing $$\phi(x) = \frac{1}{2} x^T A x - b^T x$$ is equivalent to minimizing $$\lVert x - x^* \rVert_A^2$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. $$\frac{d}{d\alpha} \phi(x_k + \alpha p_k) = p_k^T(A(x_k + \alpha p_k) - b) = -p_k^T r_k + \alpha p_k^T A p_k = 0 \implies \alpha_k = \frac{r_k^T p_k}{p_k^T A p_k}$$.
6. $$\frac{1}{2}\lVert x - x^* \rVert_A^2 = \frac{1}{2}x^T A x - x^T A x^* + \frac{1}{2}(x^*)^T A x^* = \phi(x) + \text{const}$$.

</details>

### Tier 4: Comparison and Critical Thinking
7. Compare total flops for a 2D Poisson system of size $$n = 10^6$$ ($$\kappa_2(A) \approx 4 \times 10^5$$) using dense Cholesky ($$\frac{1}{3}n^3$$), Steepest Descent ($$O(\kappa)$$), and unpreconditioned CG ($$O(\sqrt{\kappa})$$).

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. Dense Cholesky: $$\approx 3 \times 10^{17}$$ flops (impossible). Steepest Descent: $$\sim 10^6 \times 5n \approx 5 \times 10^{12}$$ flops. Unpreconditioned CG: $$\sim 10^3 \times 5n \approx 5 \times 10^9$$ flops (seconds!).

</details>

### Tier 5: Open Exploration
8. Implement `cg(A, b)` from scratch in Python and compare residual norms $$\lVert r_k \rVert_2$$ of Steepest Descent, CG, and Jacobi-PCG on an SPD matrix with $$\kappa_2(A) = 10^4$$.

## Summary
- Conjugate Gradient minimizes the energy error $$\lVert x - x^* \rVert_A$$ over the Krylov subspace $$\mathcal{K}_k(A, r_0)$$ using only 1 matrix–vector product per step.
- Its convergence factor $$\frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1}$$ improves on steepest descent by a factor of $$\sqrt{\kappa}$$.
- Preconditioning (PCG) reduces $$\kappa(A)$$ to $$\kappa(M^{-1} A) \approx 1$$ and makes CG the solver of choice for large sparse SPD systems.
