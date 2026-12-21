---
layout: post
title: "Explicit Euler, Local vs. Global Truncation Error"
chapter: '08'
order: 1
lang: en
categories:
- chapter08
lesson_type: required
excerpt: "Initial-value problems (IVPs), Lipschitz well-posedness, the explicit Euler method, why O(h^2) one-step errors accumulate to O(h) global error, and discrete Gronwall bounds."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:
- Formulate initial-value problems (IVPs) and state the Picard–Lindelöf uniqueness theorem via the Lipschitz condition.
- Apply explicit Euler to scalar ODEs and first-order vector systems.
- Distinguish **local truncation error** (LTE) from **global error** and explain why summing over $$N = T/h$$ steps reduces the accuracy order by one.
- Prove the $$O(h)$$ global error bound for explicit Euler using a discrete Gronwall induction argument.

</div>

## 1. Opening Problem

Most laws of physics, biology, and economics—from orbital mechanics and chemical kinetics to epidemic models—take the form of an **initial-value problem (IVP)**:

$$y'(t) = f(t, y(t)), \qquad t \in [t_0, T], \qquad y(t_0) = y_0.$$

Analytic closed-form solutions exist only for narrow families of equations; even the three-body problem or the chaotic Lorenz system requires numerical integration.

Leonhard Euler's 1768 method replaces the unknown solution curve by a polygonal chain of tangent segments on a grid $$t_n = t_0 + nh$$:

$$y_{n+1} = y_n + h f(t_n, y_n).$$

Testing on $$y' = y, \; y(0) = 1$$ at $$t = 1$$ (exact value $$e \approx 2.7182818285$$):
- $$h = 0.5$$ (2 steps): $$y_2 = 2.250000$$, error $$4.68 \times 10^{-1}$$.
- $$h = 0.25$$ (4 steps): $$y_4 = 2.441406$$, error $$2.77 \times 10^{-1}$$.
- $$h = 0.1$$ (10 steps): $$y_{10} = 2.593742$$, error $$1.25 \times 10^{-1}$$.

If each single step only misses the curve by $$O(h^2)$$, why does the final error at $$t = 1$$ shrink only as $$O(h)$$?

## 2. Intuition and Exploration

Picture following a velocity field $$f(t, y)$$. Over one step $$h$$, Euler freezes the velocity at the left endpoint $$t_n$$, drifting off the true trajectory by $$\frac{1}{2} h^2 y''(t_n) = O(h^2)$$.

At the next step, however, you no longer sit on the original solution curve—you sit on a **different** integral curve passing through the perturbed point $$y_{n+1}$$. Not only do $$N = (T - t_0)/h$$ local errors add up (turning $$N \cdot O(h^2)$$ into $$O(h)$$), previously incurred errors can also grow exponentially whenever neighboring trajectories diverge (controlled by the Lipschitz constant $$L$$).

## 3. Formal Definitions and Main Results

**Definition 3.1 (Lipschitz Condition and Well-Posedness).** A function $$f(t, y)$$ is Lipschitz continuous in $$y$$ with constant $$L > 0$$ on $$D = [t_0, T] \times \mathbb{R}^d$$ if

$$\lVert f(t, u) - f(t, v) \rVert \le L \lVert u - v \rVert \qquad \forall (t, u), (t, v) \in D.$$

By the **Picard–Lindelöf Theorem**, if $$f$$ is continuous on $$D$$ and Lipschitz in $$y$$, the IVP has a **unique solution** on $$[t_0, T]$$ that depends continuously on $$y_0$$. (For $$C^1$$ functions, one may take $$L = \sup_D \lVert \partial f / \partial y \rVert$$.)

**Definition 3.2 (Local Truncation Error vs. Global Error).** For a one-step method $$y_{n+1} = y_n + h \Phi(t_n, y_n; h)$$:
- **Global error:** $$e_n = y(t_n) - y_n$$.
- **Local truncation error (LTE):**
  $$\tau_{n+1}(h) = \frac{y(t_{n+1}) - y(t_n)}{h} - \Phi(t_n, y(t_n); h).$$
  The method is **consistent** if $$\max_n \lvert \tau_n(h) \rvert \to 0$$ as $$h \to 0$$, and has **order $$p$$** if $$\tau_n(h) = O(h^p)$$ (equivalently, one-step error $$h \tau_{n+1}(h) = O(h^{p+1})$$).

For explicit Euler ($$\Phi = f$$), $$\tau_{n+1}(h) = \frac{h}{2} y''(\xi_n) = O(h)$$, so explicit Euler is **first-order**.

**Theorem 3.3 (Global Convergence of Explicit Euler).** If $$f$$ is Lipschitz in $$y$$ with constant $$L$$ and $$y \in C^2[t_0, T]$$ with $$M = \max_{[t_0, T]} \lVert y''(t) \rVert$$, then for all $$n = 0, \dots, N$$:

$$\lVert y(t_n) - y_n \rVert \le \frac{h M}{2 L}\left(e^{L(t_n - t_0)} - 1\right) = O(h).$$

*Proof.* Subtracting $$y_{n+1} = y_n + h f(t_n, y_n)$$ from $$y(t_{n+1}) = y(t_n) + h f(t_n, y(t_n)) + \frac{h^2}{2} y''(\xi_n)$$ and applying the Lipschitz bound gives

$$\lVert e_{n+1} \rVert \le (1 + hL)\lVert e_n \rVert + \frac{h^2 M}{2}.$$

Unrolling the recurrence from $$e_0 = 0$$ and using $$1 + x \le e^x$$ yields

$$\lVert e_n \rVert \le \frac{h^2 M}{2} \frac{(1 + hL)^n - 1}{hL} \le \frac{hM}{2L}\left(e^{nhL} - 1\right).$$

**Reduction of higher-order ODEs:** Any $$m$$-th order ODE $$u^{(m)} = g(t, u, u', \dots, u^{(m-1)})$$ reduces to a first-order system for $$y = (u, u', \dots, u^{(m-1)})^T \in \mathbb{R}^m$$, so every solver for $$y' = f(t, y)$$ applies immediately.

## 4. Worked Examples and Computation

**Example 4.1 (Error table for $$y' = y, \; y(0) = 1$$ at $$t = 1$$).** Exact value: $$e \approx 2.7182818285$$; explicit Euler gives $$y_N = (1 + h)^N$$:

| Step $$h$$ | Steps $$N$$ | Approximation $$y_N$$ | Global error $$\lvert e - y_N \rvert$$ | Ratio error / $$h$$ |
| :--- | :--- | :--- | :--- | :--- |
| $$0.5$$ | 2 | $$2.250000$$ | $$4.68 \times 10^{-1}$$ | $$0.937$$ |
| $$0.25$$ | 4 | $$2.441406$$ | $$2.77 \times 10^{-1}$$ | $$1.108$$ |
| $$0.1$$ | 10 | $$2.593742$$ | $$1.25 \times 10^{-1}$$ | $$1.245$$ |
| $$0.01$$ | 100 | $$2.704814$$ | $$1.35 \times 10^{-2}$$ | $$1.347$$ |

The ratio converges to $$e/2 \approx 1.359$$, confirming $$O(h)$$ convergence. Reaching $$10^{-6}$$ accuracy requires over $$1.36 \times 10^6$$ steps.

**Example 4.2 (Simple pendulum as a first-order system).** Setting $$y = (\theta, \theta')^T$$ transforms $$\theta'' + \frac{g}{\ell}\sin\theta = 0$$ into

$$y' = \begin{pmatrix} y_2 \\ -\frac{g}{\ell}\sin y_1 \end{pmatrix}.$$

Under explicit Euler, mechanical energy drifts upward monotonically (trajectories spiral outward), motivating RK4 and symplectic integrators in later lessons.

## 5. Applications

- **Real-time physics engines:** Game and robotics simulators running at 60–1000 Hz use explicit or semi-implicit (symplectic) Euler for its single force evaluation per frame.
- **Gradient descent as an ODE:** The optimization update $$x_{k+1} = x_k - \eta \nabla F(x_k)$$ is literally explicit Euler with step $$h = \eta$$ on gradient flow $$\dot{x} = -\nabla F(x)$$.
- **Residual Networks (ResNets) and Neural ODEs:** The residual block $$h_{k+1} = h_k + f(h_k, \theta_k)$$ mirrors an explicit Euler step with $$h = 1$$.

## 6. Exercises and Extensions

**Exercise 1 (Tier 1 — Hand computation).** Use explicit Euler with $$h = 0.2$$ to approximate $$y(0.6)$$ for $$y' = t - y, \; y(0) = 1$$, and compare with $$y(t) = t - 1 + 2e^{-t}$$.

<details markdown="1">
<summary>Suggested Solution</summary>

$$y_0 = 1 \to y_1 = 0.8 \to y_2 = 0.68 \to y_3 = 0.624$$. Exact $$y(0.6) \approx 0.697623$$; absolute error $$7.36 \times 10^{-2}$$.

</details>

**Exercise 2 (Tier 2 — Applying Theorem 3.3).** For $$y' = -2y + 1, \; y(0) = 0$$ on $$[0, 1]$$ (exact $$y(t) = \frac{1}{2}(1 - e^{-2t})$$), find $$L$$ and $$M = \max_{[0,1]} \lvert y''(t) \rvert$$, and determine $$h$$ so Theorem 3.3 guarantees error $$\le 10^{-2}$$ at $$t = 1$$.

<details markdown="1">
<summary>Suggested Solution</summary>

$$L = 2$$ and $$M = \max \lvert -2e^{-2t} \rvert = 2$$. Theorem 3.3 gives $$\lvert e_N \rvert \le \frac{h}{2}(e^2 - 1) \approx 3.1945 h \le 10^{-2} \implies h \le 0.00313$$.

</details>

**Exercise 3 (Tier 3 — Stability preview).** For $$y' = -10 y, \; y(0) = 1$$, find the range of $$h > 0$$ such that explicit Euler $$y_n = (1 - 10h)^n \to 0$$. What happens at $$h = 0.25$$?

<details markdown="1">
<summary>Suggested Solution</summary>

$$\lvert 1 - 10h \rvert < 1 \iff 0 < h < 0.2$$. At $$h = 0.25$$, $$y_n = (-1.5)^n$$ oscillates and blows up to infinity.

</details>

**Exercise 4 (Tier 4 — Energy drift in the harmonic oscillator).** Show that explicit Euler applied to $$u' = v, \; v' = -u$$ satisfies $$E_{n+1} = (1 + h^2) E_n$$ where $$E_n = u_n^2 + v_n^2$$.

<details markdown="1">
<summary>Suggested Solution</summary>

$$u_{n+1}^2 + v_{n+1}^2 = (u_n + hv_n)^2 + (v_n - hu_n)^2 = (1 + h^2)(u_n^2 + v_n^2)$$. Energy grows exponentially for every $$h > 0$$.

</details>

**Exercise 5 (Tier 5 — Convergence and phase-space experiment).** Implement explicit Euler in Python for $$y' = y(1-y), \; y(0) = 0.1$$ on $$[0, 5]$$ with $$h = 0.5, 0.25, 0.125, 0.0625, 0.03125$$. Verify slope 1 on a log-log error plot, and compare harmonic-oscillator orbits between explicit Euler and semi-implicit Euler.

## Summary

- Lipschitz continuity guarantees a unique, well-posed IVP solution on $$[t_0, T]$$.
- Explicit Euler $$y_{n+1} = y_n + h f(t_n, y_n)$$ has local truncation error $$\tau_n = O(h)$$ (one-step error $$O(h^2)$$) and global error $$O(h)$$.
- Global convergence follows from the discrete Gronwall inequality $$\lVert e_{n+1} \rVert \le (1 + hL)\lVert e_n \rVert + C h^2$$.
- Explicit Euler is simple but converges too slowly for scientific accuracy and artificially pumps energy into conservative oscillators.
