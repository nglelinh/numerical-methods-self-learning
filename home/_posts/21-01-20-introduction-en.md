---
layout: post
title: Introduction
chapter: home
lang: en
order: 3
---

# Numerical Methods Self-Learning

Most problems arising in physics, engineering, and machine learning have no closed-form solution. The integral $$\int_0^1 e^{-x^2}\,dx$$ has no elementary antiderivative; polynomials of degree five and higher have no general formula in radicals; a linear system with a million unknowns cannot be solved by Cramer's rule. Numerical methods study how to replace a continuous problem with a finite sequence of computer operations that is both fast and backed by tight error bounds.

## Prerequisites

To follow the proofs and examples in this course smoothly, you should be comfortable with:

- **Single- and multivariable calculus:** limits, derivatives, Taylor's formula with Lagrange remainder, Riemann integrals, and power series.
- **Linear algebra:** linear systems, vector spaces, vector norms, eigenvalues, eigenvectors, and diagonalization.
- **Basic differential equations:** initial-value problems for first- and second-order linear ODEs (used in Part IV).
- **Basic programming:** writing loops, functions, and array operations in Python/NumPy to reproduce the numerical experiments.

## How to Study Effectively

Every lesson follows a consistent structure: starting from a concrete computational scenario (often where a familiar analytical formula breaks down on a computer), building geometric intuition or running a numerical experiment, and then stating the theorem, proving the error bound, and working a hand-calculated example checked digit-by-digit.

At the end of each lesson are five tiers of exercises, ranging from basic computation to convergence analysis, algorithm critique, and open-ended questions. Re-implement each algorithm yourself in a few dozen lines of Python rather than calling library black boxes: only when you watch subtracting two nearly equal numbers wipe out 8 significant digits does *numerical stability* truly click.
