---
layout: post
title: "Newton's Method and Broyden's Method for Nonlinear Systems"
chapter: '09'
order: 1
lang: en
categories:
- chapter09
lesson_type: required
excerpt: "Multivariate Newton's method via Jacobian linear systems (never inverting the Jacobian), local quadratic convergence, backtracking line search, and Broyden's rank-one quasi-Newton update."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Construct the Jacobian matrix $$J_F(x)$$ and formulate multivariate Newton's method for $$F(x) = 0$$.
- Execute each Newton step by solving the linear system $$J_F(x_k) s_k = -F(x_k)$$ via LU factorization rather than forming $$J_F^{-1}$$.
- State the local quadratic convergence theorem and use backtracking line search (damped Newton) to enlarge the basin of attraction.
- Apply **Broyden's method** (rank-one quasi-Newton) to cut per-step cost from $$O(n^3)$$ to $$O(n^2)$$ when Jacobians are expensive.

</div>

## 1. Opening Problem

Find an intersection of a circle of radius 2 and an exponential curve:

$$F(x, y) = \begin{pmatrix} x^2 + y^2 - 4 \\ e^x + y - 1 \end{pmatrix} = \begin{pmatrix} 0 \\ 0 \end{pmatrix}.$$

Unlike 1D root-finding in Chapter 2, there is no sign-change bracket for bisection in $$\mathbb{R}^n$$. Starting from a rough guess $$(x_0, y_0) = (1.0, -1.7)$$, multivariate Newton's method reaches full machine precision in just **4 iterations**:

- $$k = 1$$: $$(1.0042555693, -1.7298496651)$$, $$\lVert F \rVert_2 = 1.12 \times 10^{-1}$$
- $$k = 2$$: $$(1.0041687462, -1.7296372978)$$, $$\lVert F \rVert_2 = 9.09 \times 10^{-4}$$
- $$k = 3$$: $$(1.0041687385, -1.7296372870)$$, $$\lVert F \rVert_2 = 5.36 \times 10^{-8}$$
- $$k = 4$$: $$(1.0041687385, -1.7296372870)$$, $$\lVert F \rVert_2 = 0.00$$

Correct digits double at every step ($$10^{-1} \to 10^{-4} \to 10^{-8} \to 0$$)—the signature of quadratic convergence.

## 2. Intuition and Exploration

In 1D, Newton replaces $$f(x)$$ by its tangent line; in $$\mathbb{R}^n$$, it replaces $$F(x)$$ by its first-order tangent plane via the Jacobian matrix $$(J_F)_{ij} = \partial F_i / \partial x_j$$:

$$F(x_k + s) \approx F(x_k) + J_F(x_k) s = 0 \implies J_F(x_k) s_k = -F(x_k), \qquad x_{k+1} = x_k + s_k.$$

For large $$n$$, evaluating $$n^2$$ partial derivatives and factoring an $$n \times n$$ Jacobian every step costs $$O(n^3)$$. Charles Broyden (1965) generalized the secant method to $$\mathbb{R}^n$$: update an approximate Jacobian $$B_k$$ by the minimum-Frobenius-norm **rank-one matrix** satisfying the secant equation $$B_{k+1} s_k = y_k = F(x_{k+1}) - F(x_k)$$.

## 3. Formal Definitions and Main Results

**Definition 3.1 (Multivariate Newton's Method).** Given $$x_0$$, repeat for $$k = 0, 1, \dots$$:
1. Evaluate $$F(x_k)$$ and $$J_F(x_k)$$.
2. Solve $$J_F(x_k) s_k = -F(x_k)$$ (never compute $$J_F(x_k)^{-1}$$ explicitly).
3. Update $$x_{k+1} = x_k + s_k$$ until $$\lVert s_k \rVert \le \text{tol}$$ and $$\lVert F(x_{k+1}) \rVert \le \text{tol}$$.

**Theorem 3.2 (Local Quadratic Convergence).** If $$F(x^*) = 0$$, $$J_F(x^*)$$ is nonsingular, and $$J_F$$ is Lipschitz continuous near $$x^*$$, then there exist $$\delta > 0$$ and $$C > 0$$ such that for all $$\lVert x_0 - x^* \rVert < \delta$$,

$$\lVert x_{k+1} - x^* \rVert \le C \lVert x_k - x^* \rVert^2.$$

*Globalizing via Damped Newton:* Define the merit function $$\phi(x) = \frac{1}{2}\lVert F(x) \rVert_2^2$$. Because $$\nabla \phi(x_k)^T s_k = -\lVert F(x_k) \rVert_2^2 < 0$$, the Newton step $$s_k$$ is always a descent direction for $$\phi$$. Choosing $$\alpha_k \in (0, 1]$$ by backtracking line search so $$\phi(x_k + \alpha_k s_k) < \phi(x_k)$$ prevents wild overshoots far from $$x^*$$ while automatically taking $$\alpha_k = 1$$ near $$x^*$$.

**Definition 3.3 (Broyden's Rank-One Method).** Starting from $$B_0 = J_F(x_0)$$ (or $$I$$), solve $$B_k s_k = -F(x_k)$$, set $$x_{k+1} = x_k + s_k$$ and $$y_k = F(x_{k+1}) - F(x_k)$$, and update

$$B_{k+1} = B_k + \frac{(y_k - B_k s_k) s_k^T}{s_k^T s_k}.$$

By the **Sherman–Morrison formula**, updating $$H_k = B_k^{-1}$$ directly costs only $$O(n^2)$$ operations per step:

$$H_{k+1} = H_k + \frac{(s_k - H_k y_k) s_k^T H_k}{s_k^T H_k y_k},$$

achieving **superlinear convergence** without recomputing or factoring the Jacobian.

## 4. Worked Examples and Computation

**Example 4.1 (First Newton step on the opening system).** With $$J_F(x, y) = \begin{pmatrix} 2x & 2y \\ e^x & 1 \end{pmatrix}$$ at $$(1.0, -1.7)$$:
- $$F(1.0, -1.7) = (-0.11, \; 0.0182818)^T$$, $$J_F = \begin{pmatrix} 2.0 & -3.4 \\ 2.7182818 & 1.0 \end{pmatrix}$$.
- Solving $$J_F s_0 = -F$$ gives $$s_0 \approx (0.0042556, \; -0.0298497)^T$$ and $$(x_1, y_1) = (1.0042556, \; -1.7298497)$$, converging to machine zero by $$k = 4$$.

**Example 4.2 (Secant and no-change properties of Broyden).** Direct multiplication verifies $$B_{k+1} s_k = y_k$$ and $$B_{k+1} v = B_k v$$ for every $$v \perp s_k$$: Broyden leaves $$B_k$$ untouched along directions orthogonal to the latest step.

## 5. Applications

- **Implicit ODE/PDE solvers (Newton–Krylov):** Solving huge nonlinear algebraic systems at each BDF or nonlinear FEM step combines outer Newton iterations with inner GMRES (Chapter 4).
- **AC/DC power-flow analysis:** Electrical grids compute bus voltages and phase angles daily via sparse Newton–Raphson.
- **Robotics inverse kinematics:** Finding joint angles $$(\theta_1, \dots, \theta_6)$$ to place an end-effector at a 3D target uses damped Newton / Levenberg–Marquardt.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — One hand Newton step).** Compute $$(x_1, y_1)$$ from $$(1, 1)$$ for $$x^2 - y - 1 = 0, \; x - y^2 + 1 = 0$$.

<details markdown="1">
<summary>Suggested Solution</summary>

$$F(1,1) = (-1, 1)^T$$ and $$J_F(1,1) = \begin{pmatrix} 2 & -1 \\ 1 & -2 \end{pmatrix}$$. Solving $$J_F s_0 = (1, -1)^T$$ gives $$s_0 = (1, 1)^T$$, so $$(x_1, y_1) = (2, 2)$$.

</details>

**Exercise 2 (Tier 2 — Descent direction proof).** Show that $$\nabla \phi(x) = J_F(x)^T F(x)$$ for $$\phi(x) = \frac{1}{2}\lVert F(x) \rVert_2^2$$ and deduce $$\nabla \phi(x)^T s = -\lVert F(x) \rVert_2^2 < 0$$.

<details markdown="1">
<summary>Suggested Solution</summary>

By the chain rule, $$\nabla \phi(x) = J_F(x)^T F(x)$$, so $$\nabla \phi(x)^T (-J_F(x)^{-1} F(x)) = -F(x)^T F(x) = -\lVert F(x) \rVert_2^2 < 0$$ whenever $$F(x) \neq 0$$.

</details>

**Exercise 3 (Tier 3 — Hand Broyden update).** Given $$B_0 = I_2$$, $$s_0 = (1, 0)^T$$, and $$y_0 = (2, 1)^T$$, compute $$B_1$$ and verify $$B_1 s_0 = y_0$$ and $$B_1 (0, 1)^T = (0, 1)^T$$.

<details markdown="1">
<summary>Suggested Solution</summary>

$$B_1 = I_2 + \begin{pmatrix} 1 \\ 1 \end{pmatrix}\begin{pmatrix} 1 & 0 \end{pmatrix} = \begin{pmatrix} 2 & 0 \\ 1 & 1 \end{pmatrix}$$, satisfying both equalities.

</details>

**Exercise 4 (Tier 4 — Singular Jacobian at a tangent root).** For $$G(x, y) = (x^2 + y^2 - 1, \; (x-2)^2 + y^2 - 1)^T$$, show that $$J_G(1, 0)$$ is singular and state the resulting convergence rate of Newton's method.

<details markdown="1">
<summary>Suggested Solution</summary>

$$J_G(1, 0) = \begin{pmatrix} 2 & 0 \\ -2 & 0 \end{pmatrix}$$ has zero determinant; convergence degrades from quadratic to linear with rate $$1/2$$.

</details>

**Exercise 5 (Tier 5 — Newton vs. Broyden in Python).** Implement both Newton (`np.linalg.solve`) and Broyden (Sherman–Morrison update of $$H_k$$) on the opening problem from $$(1.0, -1.7)$$ to tolerance $$10^{-12}$$ and compare residual histories $$\lVert F(x_k) \rVert_2$$.

## Summary

- Multivariate Newton linearizes $$F(x) = 0$$ via the Jacobian and solves $$J_F(x_k) s_k = -F(x_k)$$ at each step.
- Near a simple root (nonsingular $$J_F(x^*)$$), Newton converges quadratically; backtracking line search globalizes convergence.
- Broyden's rank-one quasi-Newton method updates $$H_k = B_k^{-1}$$ in $$O(n^2)$$ via Sherman–Morrison, achieving superlinear convergence without re-evaluating Jacobians.
