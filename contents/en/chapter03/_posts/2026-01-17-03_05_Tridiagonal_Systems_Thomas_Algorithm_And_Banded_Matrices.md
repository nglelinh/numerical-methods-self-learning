---
layout: post
title: "Tridiagonal Systems, the Thomas Algorithm, and Banded Matrices"
chapter: '03'
order: 5
lang: en
categories:
- chapter03
lesson_type: required
excerpt: "Exploiting sparsity to drop complexity from O(n^3) to O(n) via the Thomas algorithm (8n flops), strict diagonal dominance, and fill-in on sparse matrices."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- recognize tridiagonal and banded linear systems with bandwidths $$(p, q)$$ arising in finite differences and spline interpolation;
- derive and implement the **Thomas algorithm** (TDMA) solving an $$n \times n$$ tridiagonal system in $$8n - 7$$ flops and $$O(n)$$ memory;
- state the **strict diagonal dominance** condition that guarantees stability of the Thomas algorithm without pivoting;
- compute the $$O(n p q)$$ cost of banded LU and explain how **fill-in** occurs in general sparse matrices.

</div>

## 1. Opening Problem

Discretizing the 1D steady heat equation $$-u''(x) = f(x)$$ on $$[0, 1]$$ with $$n = 100\,000$$ grid points using central differences produces the $$n \times n$$ linear system

$$-u_{i-1} + 2 u_i - u_{i+1} = h^2 f(x_i), \qquad i = 1, \dots, n.$$

Storing $$A$$ as a dense `float64` array would consume $$10^{10} \times 8 = 80\text{ GB}$$ of RAM—crashing a laptop—and dense Gaussian elimination would take $$\frac{2}{3} \cdot 10^{15}$$ flops (hours of compute)!

Yet every row of $$A$$ has at most **3 nonzero entries**, sitting on the main diagonal and its two immediate neighbors. Exploiting this **tridiagonal** structure via the Thomas algorithm needs only **3.2 MB of RAM** and **800,000 flops**—finishing in under a millisecond!

## 2. Intuition and Exploration

Consider an $$n \times n$$ tridiagonal matrix

$$A = \begin{pmatrix} d_1 & c_1 & 0 & \dots & 0 \\ a_2 & d_2 & c_2 & \dots & 0 \\ 0 & a_3 & d_3 & \ddots & \vdots \\ \vdots & \vdots & \ddots & \ddots & c_{n-1} \\ 0 & 0 & \dots & a_n & d_n \end{pmatrix}.$$

Run unpivoted Gaussian elimination on $$A$$:
- At step $$k = 1$$, only a **single entry** $$a_2$$ in row 2 needs to be eliminated (rows $$3, \dots, n$$ already have zeros in column 1!). Subtracting a multiple of row 1 from row 2 modifies only $$d_2$$ and $$b_2$$—creating **zero new nonzeros** outside the three diagonals!
- Continuing for $$k = 2, \dots, n - 1$$ yields $$A = LU$$ where $$L$$ is **lower bidiagonal** and $$U$$ is **upper bidiagonal**.

Instead of $$O(n^2)$$ work per column, each step takes a constant number of operations!

## 3. Formal Definitions and Main Results

### Algorithm 3.3 (Thomas Algorithm / TDMA)
Given the tridiagonal system $$a_i x_{i-1} + d_i x_i + c_i x_{i+1} = b_i$$ ($$i = 1, \dots, n$$, with $$a_1 = c_n = 0$$):

1. **Forward sweep** ($$i = 2, 3, \dots, n$$):
   $$m_i = \frac{a_i}{d_{i-1}}, \qquad d_i \leftarrow d_i - m_i c_{i-1}, \qquad b_i \leftarrow b_i - m_i b_{i-1}.$$
2. **Back substitution**:
   $$x_n = \frac{b_n}{d_n}, \qquad x_i = \frac{b_i - c_i x_{i+1}}{d_i} \quad (i = n - 1, \dots, 1).$$

**Operation count:** The forward sweep takes $$5(n - 1)$$ flops and back substitution takes $$3n - 2$$ flops—exactly $$8n - 7$$ flops ($$O(n)$$) and $$4n$$ scalars of storage!

### Definition 3.5 (Strictly Diagonally Dominant Matrix)
A matrix $$A \in \mathbb{R}^{n \times n}$$ is **strictly diagonally dominant by rows** if for every $$i = 1, \dots, n$$,

$$\lvert a_{ii} \rvert > \sum_{j \ne i} \lvert a_{ij} \rvert.$$

### Theorem 3.6 (Stability of the Thomas Algorithm Without Pivoting)
If a tridiagonal matrix $$A$$ is **strictly diagonally dominant** (or SPD, or irreducibly diagonally dominant such as the Dirichlet Poisson matrix $$-1, 2, -1$$), then:

1. $$A$$ is nonsingular and every intermediate pivot $$d_i$$ in Algorithm 3.3 stays strictly nonzero;
2. multipliers and ratios stay bounded ($$\lvert c_{i-1}/d_{i-1} \rvert < 1$$ for row dominance, $$\lvert m_i \rvert < 1$$ for column dominance), guaranteeing numerical stability **without pivoting**.

### Banded Matrices and Fill-In
A matrix has **lower bandwidth $$p$$** and **upper bandwidth $$q$$** if $$a_{ij} = 0$$ whenever $$i - j > p$$ or $$j - i > q$$.
- Without pivoting, $$L$$ keeps lower bandwidth $$p$$ and $$U$$ keeps upper bandwidth $$q$$, reducing LU cost to $$O(n p q)$$.
- With partial pivoting, the upper bandwidth of $$U$$ grows at most to $$p + q$$, still linear in $$n$$ when $$p, q \ll n$$ (`scipy.linalg.solve_banded`).
- **Fill-in warning:** If a sparse matrix has nonzeros far from the diagonal (such as an arrowhead matrix with a full first row and first column), naive Gaussian elimination fills the entire zero interior with nonzeros (**fill-in**), driving cost back up to $$O(n^3)$$! Simply renumbering the first variable to be last eliminates fill-in completely.

## 4. Worked Examples and Computation

### Example 3.9: 1D Poisson Problem $$-u''(x) = 1$$ on $$[0, 1]$$
With $$u(0) = u(1) = 0$$ and step size $$h = 0.2$$ (4 interior points $$x_i = 0.2, 0.4, 0.6, 0.8$$), the tridiagonal system is $$T u = 0.04 \cdot \mathbf{1}$$ with $$a_i = -1, \; d_i = 2, \; c_i = -1$$ and $$b = (0.04, 0.04, 0.04, 0.04)^T$$:

- **Forward sweep:**
  - $$i = 2$$: $$m_2 = -1/2 = -0.5$$; $$d_2 = 2 - (-0.5)(-1) = 1.5$$; $$b_2 = 0.04 - (-0.5)(0.04) = 0.06$$.
  - $$i = 3$$: $$m_3 = -1/1.5 = -2/3$$; $$d_3 = 2 - (-2/3)(-1) = 4/3$$; $$b_3 = 0.04 - (-2/3)(0.06) = 0.08$$.
  - $$i = 4$$: $$m_4 = -1/(4/3) = -3/4$$; $$d_4 = 2 - (-3/4)(-1) = 5/4$$; $$b_4 = 0.04 - (-3/4)(0.08) = 0.10$$.
- **Back substitution:**
  - $$u_4 = 0.10 / (5/4) = 0.08$$,
  - $$u_3 = (0.08 + 0.08) / (4/3) = 0.12$$,
  - $$u_2 = (0.06 + 0.12) / 1.5 = 0.12$$,
  - $$u_1 = (0.04 + 0.12) / 2 = 0.08$$.

Compare with the exact solution $$u(x) = \frac{1}{2}x(1 - x)$$ at $$0.2, 0.4, 0.6, 0.8$$: $$(0.08, 0.12, 0.12, 0.08)$$—exact to machine precision because the fourth derivative of a quadratic vanishes!

### Example 3.10: Thomas Algorithm and `scipy.linalg.solve_banded` in Python

```python
import numpy as np
from scipy.linalg import solve_banded

def thomas_solve(a, d, c, b):
    """Solve tridiagonal system: a[1:] subdiag, d diag, c[:-1] superdiag."""
    n = len(d)
    d = d.astype(float).copy()
    b = b.astype(float).copy()
    for i in range(1, n):
        m = a[i] / d[i - 1]
        d[i] -= m * c[i - 1]
        b[i] -= m * b[i - 1]
    x = np.zeros(n)
    x[-1] = b[-1] / d[-1]
    for i in range(n - 2, -1, -1):
        x[i] = (b[i] - c[i] * x[i + 1]) / d[i]
    return x

n = 4
a = np.array([0.0, -1.0, -1.0, -1.0])
d = np.array([2.0, 2.0, 2.0, 2.0])
c = np.array([-1.0, -1.0, -1.0, 0.0])
b = np.full(n, 0.04)
print("Thomas:", thomas_solve(a, d, c, b))  # [0.08 0.12 0.12 0.08]

# SciPy banded solver (uses partial pivoting safely for any banded matrix)
ab = np.vstack([np.r_[0.0, c[:-1]], d, np.r_[a[1:], 0.0]])
print("SciPy: ", solve_banded((1, 1), ab, b))
```

## 5. Applications

1. **Natural Cubic Spline Interpolation (Chapter 6).** Solving for the second derivatives $$M_i$$ at $$n$$ interpolation knots produces a strictly diagonally dominant tridiagonal system solved in $$O(n)$$ via the Thomas algorithm.
2. **Crank–Nicolson Time-Stepping for 1D Heat and Black–Scholes PDEs (Chapter 9).** Every implicit time step reduces to one strictly diagonally dominant tridiagonal solve, enabling hundreds of thousands of time steps in seconds.
3. **Fill-Reducing Orderings in 2D/3D Finite Elements.** Graph reorderings such as Reverse Cuthill–McKee (bandwidth minimization) and Nested Dissection enable sparse direct solvers (`scipy.sparse.linalg.spsolve` / SuperLU) to factor meshes with millions of unknowns.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Use the Thomas algorithm to solve $$T x = (1, 0, 0, 1)^T$$ where $$T$$ is the $$4 \times 4$$ matrix from Example 3.9 (main diagonal $$2$$, off-diagonals $$-1$$).
2. Determine whether $$A = \begin{pmatrix} 4 & -1 & 0 \\ -2 & 5 & -2 \\ 0 & -1 & 3 \end{pmatrix}$$ is strictly diagonally dominant by rows.
3. Estimate the flop count of the Thomas algorithm for a tridiagonal system of size $$n = 10^6$$.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$x = (1, 1, 1, 1)^T$$ (check: $$2 - 1 = 1$$, $$-1 + 2 - 1 = 0$$, $$-1 + 2 - 1 = 0$$, $$-1 + 2 = 1$$).
2. Row 1: $$4 > 1$$; Row 2: $$5 > 2 + 2 = 4$$; Row 3: $$3 > 1$$. Yes, strictly diagonally dominant by rows.
3. $$\approx 8 \times 10^6$$ flops (under 10 milliseconds on a standard CPU).

</details>

### Tier 2: Conceptual Understanding
4. Give an example of a **nonsingular** tridiagonal matrix on which the unpivoted Thomas algorithm divides by zero at step $$i = 2$$.
5. An $$n \times n$$ arrowhead matrix has nonzeros on its main diagonal, first row, and first column. What happens after just one step of Gaussian elimination on column 1?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

4. $$A = \begin{pmatrix} 0 & 1 & 0 \\ 1 & 0 & 1 \\ 0 & 1 & 2 \end{pmatrix}$$ ($$\det(A) = -2 \ne 0$$, yet $$d_1 = 0$$ causes division by zero in $$m_2 = a_2 / d_1$$).
5. Eliminating column 1 subtracts multiples of the dense first row from rows $$2 \dots n$$, turning the entire $$(n - 1) \times (n - 1)$$ trailing submatrix **completely dense** (100% fill-in)! Moving row/column 1 to position $$n$$ produces zero fill-in.

</details>

### Tier 3: Analysis and Proofs
6. Prove by induction that if $$A$$ is tridiagonal and strictly diagonally dominant by rows ($$\lvert d_i \rvert > \lvert a_i \rvert + \lvert c_i \rvert$$), then every updated pivot in the Thomas forward sweep satisfies $$\lvert d_i^{\text{new}} \rvert > \lvert c_i \rvert$$ (hence $$d_i^{\text{new}} \ne 0$$).
7. Prove directly (by contradiction) that every strictly diagonally dominant matrix is nonsingular.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

6. Base case $$i = 1$$: $$\lvert d_1 \rvert > \lvert c_1 \rvert$$ (since $$a_1 = 0$$). Inductive step: if $$\lvert d_{i-1}' \rvert > \lvert c_{i-1} \rvert$$, then $$\lvert c_{i-1}/d_{i-1}' \rvert < 1$$, so $$\lvert d_i' \rvert = \lvert d_i - a_i(c_{i-1}/d_{i-1}') \rvert \ge \lvert d_i \rvert - \lvert a_i \rvert > \lvert c_i \rvert$$.
7. Suppose $$Ax = 0$$ for some $$x \ne 0$$, and pick $$k$$ maximizing $$\lvert x_k \rvert > 0$$. Then $$\lvert a_{kk} \rvert \lvert x_k \rvert \le \sum_{j \ne k} \lvert a_{kj} \rvert \lvert x_j \rvert \le (\sum_{j \ne k} \lvert a_{kj} \rvert) \lvert x_k \rvert$$, contradicting strict diagonal dominance.

</details>

### Tier 4: Comparison and Critical Thinking
8. A **cyclic tridiagonal** system (with extra corner entries $$a_{1n} \ne 0$$ and $$a_{n1} \ne 0$$ from periodic boundary conditions) breaks the plain Thomas algorithm. Explain how the Sherman–Morrison formula still solves it in $$O(n)$$ flops.

<details markdown="1">
<summary>Answers (Tier 4)</summary>

8. Write $$A_{\text{cyc}} = T + u v^T$$ where $$T$$ is purely tridiagonal and $$u v^T$$ is a rank-1 update capturing the two corners $$a_{1n}, a_{n1}$$. Solve two tridiagonal systems $$T y = b$$ and $$T z = u$$ by the Thomas algorithm, then combine via Sherman–Morrison: $$x = y - \frac{v^T y}{1 + v^T z} z$$—still only $$\approx 16n$$ flops!

</details>

### Tier 5: Open Exploration
9. Benchmark `np.linalg.solve` (dense), `solve_banded`, and your own `thomas_solve` in Python on the 1D Poisson system for $$n = 500, 1000, 2000, 5000$$, and plot the timings on a log–log scale to verify the $$O(n^3)$$ vs. $$O(n)$$ slopes.

## Summary
- The Thomas algorithm is unpivoted Gaussian elimination specialized to tridiagonal matrices, solving size $$n$$ in $$8n - 7$$ flops and $$O(n)$$ memory.
- Strict diagonal dominance (or SPD structure) guarantees nonzero pivots and numerical stability without pivoting.
- General banded matrices with bandwidths $$(p, q)$$ factor in $$O(n p q)$$ flops; for arbitrary sparse matrices, variable ordering is critical to prevent fill-in.
