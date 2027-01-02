---
layout: post
title: Course Contents
chapter: home
lang: en
order: 1
---

This course presents the core undergraduate numerical methods: from floating-point arithmetic, nonlinear equations, numerical linear algebra, interpolation, and quadrature, to ordinary differential equations and finite-difference schemes for partial differential equations. Every lesson includes quantitative error proofs, hand-calculated examples verified digit-by-digit, and five tiers of exercises.

## Learning Outcomes

Upon completing this course, you will be able to:

- analyze the two primary sources of computational error (IEEE 754 rounding error and approximation truncation error), and clearly distinguish problem conditioning from algorithm stability;
- select and implement algorithms for nonlinear equations, linear systems (direct and iterative), least-squares problems, and eigenvalue problems;
- construct interpolating polynomials, cubic splines, numerical differentiation formulas, and Gaussian quadrature rules, and determine their orders of convergence;
- solve initial-value and boundary-value problems for ODEs, recognize stiff problems, and formulate stable finite-difference schemes for fundamental PDEs.

## Course Outline

### Part I: Errors, Computer Arithmetic, and Nonlinear Equations

- **Chapter 0 — Introduction to Numerical Methods:** Analytical vs. computational mathematics; well-posedness and condition numbers; Python/NumPy lab environment and algorithm verification.
- **Chapter 1 — Floating-Point Arithmetic and Error Analysis:** IEEE 754 standard and machine epsilon; rounding error, catastrophic cancellation, and backward stability; Taylor truncation error and convergence rates; conditioning vs. stability.
- **Chapter 2 — Solving Single-Variable Nonlinear Equations:** Bisection; fixed-point iteration and contraction mappings; Newton–Raphson; secant method, Brent's method, and multiple roots; Horner's scheme and polynomial root-finding.

### Part II: Numerical Linear Algebra

- **Chapter 3 — Direct Methods for Linear Systems:** Gaussian elimination and LU factorization; pivoting strategies; Cholesky factorization; matrix norms and condition number $$\kappa(A)$$; Thomas algorithm for tridiagonal matrices.
- **Chapter 4 — Iterative Methods for Linear Systems and Least Squares:** Jacobi, Gauss–Seidel, and SOR; spectral radius and convergence; Conjugate Gradient (CG) and preconditioning; normal equations; QR factorization (Householder, Givens) and SVD.
- **Chapter 5 — Eigenvalue and Eigenvector Problems:** Gershgorin's circle theorem; power method, inverse iteration, and Rayleigh quotient; shifted QR algorithm and Hessenberg reduction; computing the SVD and Krylov subspaces (Lanczos, Arnoldi).

### Part III: Interpolation, Function Approximation, Numerical Differentiation and Integration

- **Chapter 6 — Interpolation and Function Approximation:** Lagrange interpolation; Newton interpolation and Runge's phenomenon; Chebyshev nodes; Hermite interpolation and cubic splines; orthogonal polynomials and the Fast Fourier Transform (FFT).
- **Chapter 7 — Numerical Differentiation and Integration:** Finite differences and error trade-offs; Richardson extrapolation; Newton–Cotes formulas (trapezoidal, Simpson); Romberg integration and adaptive quadrature; Gaussian quadrature.

### Part IV: Differential Equations and Nonlinear Systems

- **Chapter 8 — Initial-Value Problems for ODEs:** Explicit Euler, local and global error; Runge–Kutta family (RK2, RK4, RKF45); Adams multistep methods; stiffness and absolute stability; implicit Euler, BDF, and symplectic integrators.
- **Chapter 9 — Boundary-Value Problems, Nonlinear Systems, and Introduction to PDEs:** Newton and Broyden methods for nonlinear systems; two-point boundary-value problems (shooting and finite differences); heat equation and the CFL condition; wave equation and von Neumann stability analysis; Laplace/Poisson equations and an introduction to FEM.

## Primary Textbooks

- R. L. Burden, J. D. Faires, A. M. Burden, *Numerical Analysis*, 10th ed., Cengage Learning, 2016.
- L. N. Trefethen, D. Bau III, *Numerical Linear Algebra*, SIAM, 1997.
- T. Sauer, *Numerical Analysis*, 3rd ed., Pearson, 2018.

## References

- K. E. Atkinson, *An Introduction to Numerical Analysis*, 2nd ed., Wiley, 1989.
- A. Quarteroni, R. Sacco, F. Saleri, *Numerical Mathematics*, 2nd ed., Springer, 2007.
- E. Hairer, S. P. Nørsett, G. Wanner, *Solving Ordinary Differential Equations I & II*, Springer, 1993–1996.
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM, 2002.
