---
layout: post
title: "Introduction to the 1D Finite Element Method (FEM)"
chapter: '09'
order: 5
lang: en
categories:
- chapter09
lesson_type: required
excerpt: "Weak formulation via integration by parts, Galerkin projection onto piecewise linear hat functions, element stiffness and load assembly with Gaussian quadrature, and Céa's optimality lemma."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Convert a second-order BVP from **strong form** to **weak (variational) form** via integration by parts, distinguishing essential (Dirichlet) from natural (Neumann) boundary conditions.
- Construct **piecewise linear hat basis functions** $$\phi_j$$ on an arbitrary nonuniform mesh.
- Compute element stiffness matrices $$K^{(e)}$$ and load vectors $$F^{(e)}$$ (using Gaussian quadrature from Chapter 7) and assemble the global SPD linear system $$K c = F$$.
- State Galerkin orthogonality and **Céa's Lemma**, explaining why the FEM solution is the best approximation in the energy norm.

</div>

## 1. Opening Problem

Finite differences shine on uniform intervals and rectangles, but struggle on curved turbine blades, composite structures with discontinuous conductivity $$a(x)$$, or meshes refined locally around cracks. The **Finite Element Method (FEM)** overcomes these barriers by rewriting the PDE in **weak form** (lowering derivatives from second order to first order via integration by parts), partitioning the domain into arbitrary elements, and finding the energy-optimal piecewise polynomial approximation.

## 2. Intuition and Exploration

Consider heterogeneous 1D heat conduction

$$-\frac{d}{dx}\left(a(x) u'(x)\right) = f(x), \qquad x \in (0, 1), \qquad u(0) = u(1) = 0,$$

where $$a(x) \ge a_0 > 0$$ may jump discontinuously across material interfaces. Multiply by any smooth **test function** $$v(x)$$ vanishing at $$0$$ and $$1$$, integrate over $$[0, 1]$$, and **integrate by parts**:

$$\int_0^1 a(x) u'(x) v'(x)\, dx = \int_0^1 f(x) v(x)\, dx.$$

Two breakthroughs happen at once:
1. Second derivatives $$u''$$ and derivatives of $$a(x)$$ disappear—only square-integrable first derivatives are needed, so **piecewise linear hat functions** (with corners at nodes!) are completely valid.
2. The bilinear form $$B(u, v) = \int_0^1 a(x) u'(x) v'(x)\, dx$$ is **symmetric and positive definite**, defining an energy inner product.

Projecting onto the finite-dimensional span $$V_h = \operatorname{span}\{\phi_1, \dots, \phi_{N-1}\}$$ produces a sparse SPD linear system $$K c = F$$.

## 3. Formal Definitions and Main Results

**Definition 3.1 (Weak Form and Galerkin FEM).** Define

$$B(u, v) = \int_0^1 \left[a(x) u'(x) v'(x) + q(x) u(x) v(x)\right] dx, \qquad L(v) = \int_0^1 f(x) v(x)\, dx.$$

Given a finite-dimensional subspace $$V_h = \operatorname{span}\{\phi_1, \dots, \phi_m\} \subset H_0^1(0, 1)$$, the **Galerkin approximation** $$u_h = \sum_{j=1}^m c_j \phi_j$$ solves

$$B(u_h, \phi_i) = L(\phi_i), \qquad i = 1, \dots, m,$$

which is the linear system $$K c = F$$ with **stiffness matrix** $$K_{ij} = B(\phi_j, \phi_i)$$ and **load vector** $$F_i = L(\phi_i)$$.

**Definition 3.2 (Piecewise Linear Hat Functions).** On any mesh $$0 = x_0 < x_1 < \dots < x_N = 1$$ with element widths $$h_e = x_e - x_{e-1}$$, the hat function $$\phi_j$$ equals $$1$$ at $$x_j$$, $$0$$ at all other nodes, and is linear on each element:

$$\phi_j(x) = \begin{cases} \frac{x - x_{j-1}}{h_j} & x \in [x_{j-1}, x_j], \\ \frac{x_{j+1} - x}{h_{j+1}} & x \in [x_j, x_{j+1}], \\ 0 & \text{otherwise.} \end{cases}$$

Because $$\phi_i$$ and $$\phi_j$$ overlap only when $$\lvert i - j \rvert \le 1$$, $$K$$ is automatically **tridiagonal and SPD**.

**Theorem 3.3 (Galerkin Orthogonality and Céa's Lemma).** For the weak solution $$u$$ and FEM solution $$u_h \in V_h$$:
1. **Galerkin orthogonality:** $$B(u - u_h, v_h) = 0$$ for all $$v_h \in V_h$$.
2. **Céa's Lemma (Energy optimality):** With energy norm $$\lVert w \rVert_E = \sqrt{B(w, w)}$$,
   $$\lVert u - u_h \rVert_E = \min_{v_h \in V_h} \lVert u - v_h \rVert_E.$$

*Proof.* Subtracting $$B(u_h, v_h) = L(v_h)$$ from $$B(u, v_h) = L(v_h)$$ gives orthogonality. Writing $$u - v_h = (u - u_h) + (u_h - v_h)$$ and applying the Pythagorean theorem in the $$B$$-inner product yields $$\lVert u - v_h \rVert_E^2 = \lVert u - u_h \rVert_E^2 + \lVert u_h - v_h \rVert_E^2 \ge \lVert u - u_h \rVert_E^2$$.

Combining Céa's Lemma with piecewise linear interpolation bounds yields optimal convergence rates:

$$\lVert u - u_h \rVert_E = O(h), \qquad \lVert u - u_h \rVert_{L^2} = O(h^2).$$

## 4. Worked Examples and Computation

**Example 4.1 (Element assembly for $$-u'' = f(x), \; u(0) = u(1) = 0$$).** On element $$e = [x_{e-1}, x_e]$$ of length $$h_e$$, the two active local hat functions have constant slopes $$\pm 1/h_e$$, giving the $$2 \times 2$$ **element stiffness matrix**:

$$K^{(e)} = \frac{1}{h_e} \begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix},$$

and **element load vector** $$F^{(e)}_1 = \int_{x_{e-1}}^{x_e} f(x)\frac{x_e - x}{h_e}\, dx$$, $$F^{(e)}_2 = \int_{x_{e-1}}^{x_e} f(x)\frac{x - x_{e-1}}{h_e}\, dx$$ (evaluated via 2-point Gauss–Legendre quadrature from Lesson 07_05). Summing all $$K^{(e)}$$ into the global matrix and dropping boundary rows/columns yields $$K_{jj} = \frac{1}{h_j} + \frac{1}{h_{j+1}}$$ and $$K_{j,j+1} = -\frac{1}{h_{j+1}}$$.

**Example 4.2 (Natural Neumann boundary condition).** If $$a(1) u'(1) = g$$ is prescribed instead of $$u(1) = 0$$, we leave $$v(1)$$ free; integration by parts produces

$$\int_0^1 a u' v'\, dx = \int_0^1 f v\, dx + g v(1),$$

so $$g$$ simply adds into the last load entry $$F_N$$—no ghost node required.

## 5. Applications

- **Engineering simulation (ANSYS, Abaqus, COMSOL, FEniCS):** Structural stress analysis, crashworthiness, electromagnetics, and fluid-structure interaction on unstructured 3D meshes all rely on FEM.
- **Capstone synthesis of this course:** A modern FEM solver brings together every major topic we studied: polynomial interpolation on elements (Chapter 6), Gaussian quadrature (Chapter 7), sparse linear solvers and CG (Chapters 3–4), multivariate Newton for nonlinear materials (Lesson 09_01), and Crank–Nicolson/BDF for time-dependent PDEs (Chapter 8 and Lesson 09_03).

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Hand assembly on a nonuniform mesh).** Assemble $$K$$ and $$F$$ for $$-u'' = 1, \; u(0) = u(1) = 0$$ on $$x_0 = 0, x_1 = 0.25, x_2 = 0.75, x_3 = 1$$ and solve for $$u_h(0.25), u_h(0.75)$$.

<details markdown="1">
<summary>Suggested Solution</summary>

With $$h_1 = 0.25, h_2 = 0.5, h_3 = 0.25$$: $$K = \begin{pmatrix} 6 & -2 \\ -2 & 6 \end{pmatrix}$$ and $$F = (0.375, 0.375)^T$$, giving $$c_1 = c_2 = 0.09375$$—matching the exact solution $$\frac{1}{2}x(1-x)$$ **identically** at both nodes!

</details>

**Exercise 2 (Tier 2 — Element mass matrix).** Compute the $$2 \times 2$$ element mass matrix $$M^{(e)}_{ab} = \int_{x_{e-1}}^{x_e} \psi_a(x)\psi_b(x)\, dx$$ for linear hat functions on an element of length $$h_e$$.

<details markdown="1">
<summary>Suggested Solution</summary>

Mapping to $$\xi \in [0, 1]$$ with $$\psi_1 = 1-\xi, \; \psi_2 = \xi$$ gives $$M^{(e)} = \frac{h_e}{6}\begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$$.

</details>

**Exercise 3 (Tier 3 — Discontinuous conductivity).** For $$-(a(x)u')' = 1$$ with $$a(x) = 1$$ on $$[0, 0.5)$$ and $$a(x) = 10$$ on $$(0.5, 1]$$, explain why placing a node at $$x = 0.5$$ makes FEM exact at the interface kink.

<details markdown="1">
<summary>Suggested Solution</summary>

With a node at $$x = 0.5$$, $$a(x)$$ is constant on every element ($$K^{(e)} = \frac{a_e}{h_e}\begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix}$$), and the hat basis naturally allows a slope jump at $$x = 0.5$$ matching continuous flux $$a u'$$.

</details>

**Exercise 4 (Tier 4 — Nodal exactness for $$-u'' = f$$).** Prove why 1D linear FEM for $$-u'' = f, \; u(0) = u(1) = 0$$ matches the exact solution $$u(x_j)$$ at every node $$x_j$$.

<details markdown="1">
<summary>Suggested Solution</summary>

The Green's function $$G(x, x_j)$$ of $$-d^2/dx^2$$ is piecewise linear with a single kink at $$x_j$$, so $$G(\cdot, x_j) \in V_h$$. By Galerkin orthogonality, $$(u - u_h)(x_j) = B(u - u_h, G(\cdot, x_j)) = 0$$.

</details>

**Exercise 5 (Tier 5 — 1D FEM solver in Python).** Write a ~40-line Python script solving $$-(a(x)u')' + q(x)u = f(x)$$ on an arbitrary nonuniform mesh using 2-point Gauss–Legendre quadrature for element assembly and `scipy.sparse.linalg.spsolve`. Verify $$O(h^2)$$ convergence in $$L^2$$ and $$O(h)$$ in the energy norm.

## Summary

- FEM converts a BVP into **weak form** via integration by parts, lowering derivative orders and handling discontinuous coefficients and Neumann boundaries naturally.
- Piecewise linear hat functions on arbitrary meshes assemble into a sparse SPD stiffness matrix $$K$$.
- By Galerkin orthogonality and **Céa's Lemma**, the FEM solution minimizes error in the energy norm, converging at $$O(h)$$ in energy and $$O(h^2)$$ in $$L^2$$.
- Element-by-element assembly with Gaussian quadrature generalizes seamlessly to complex 2D and 3D geometries.
