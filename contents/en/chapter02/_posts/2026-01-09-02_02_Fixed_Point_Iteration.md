---
layout: post
title: "Fixed-Point Iteration and the Contraction Mapping Theorem"
chapter: '02'
order: 2
lang: en
categories:
- chapter02
lesson_type: required
excerpt: "Rewriting f(x) = 0 as x = g(x), Banach's fixed-point theorem, linear convergence rate |g'(x*)|, and why equivalent rearrangements can diverge."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- reformulate a root-finding problem $$f(x) = 0$$ as a fixed-point problem $$x = g(x)$$ and recognize why different choices of $$g$$ behave dramatically differently;
- state and apply the Contraction Mapping Theorem (Banach fixed-point theorem) to prove existence, uniqueness, and global convergence on a closed interval $$[a, b]$$;
- compute the asymptotic linear convergence factor $$\lambda = \lvert g'(x^*) \rvert$$ and verify local convergence or divergence from $$g'(x^*)$$;
- accelerate slowly convergent fixed-point sequences using Aitken's $$\Delta^2$$ process.

</div>

## 1. Opening Problem

Take a scientific calculator, switch it to radians, enter $$0.5$$, and press the `cos` key repeatedly:

$$0.5 \to 0.87758 \to 0.63901 \to 0.80269 \to 0.69478 \to \cdots \to 0.73908513\dots$$

No matter what starting number you type, the display spirals inward to the **Dottie number** $$x^* \approx 0.7390851332151607$$, the unique real solution of $$\cos x = x$$.

Now try solving $$x^3 - x - 2 = 0$$ (from Lesson 2.1, root $$x^* \approx 1.52138$$) by the same idea. Two algebraically equivalent rearrangements are

$$g_1(x) = x^3 - 2 \qquad \text{and} \qquad g_2(x) = (x + 2)^{1/3}.$$

Starting from $$x_0 = 1.5$$, iterating $$x_{k+1} = g_1(x_k)$$ gives $$1.5 \to 1.375 \to 0.5996 \to -1.7844 \to -7.682$$—exploding to $$-\infty$$. Iterating $$x_{k+1} = g_2(x_k)$$ from the exact same $$x_0 = 1.5$$ gives $$1.5 \to 1.51829 \to 1.52093 \to 1.52131 \to 1.52137$$, locking onto $$x^*$$ in a few steps. Both maps share the exact same fixed point, so what geometric property makes $$g_2$$ pull iterates in while $$g_1$$ flings them away?

## 2. Intuition and Exploration

Geometrically, a fixed point of $$g$$ is an intersection of the curve $$y = g(x)$$ with the diagonal line $$y = x$$. Starting at $$x_0$$, we move vertically to $$(x_0, g(x_0))$$, horizontally to the diagonal at $$(x_1, x_1)$$, vertically to $$(x_1, g(x_1))$$, and so on—producing a **cobweb diagram**.

Near $$x^*$$, linearizing $$g$$ gives

$$x_{k+1} - x^* = g(x_k) - g(x^*) \approx g'(x^*)(x_k - x^*).$$

The slope $$\lvert g'(x^*) \rvert$$ acts as an amplification factor at every step:

- If $$\lvert g'(x^*) \rvert < 1$$, the curve $$y = g(x)$$ is flatter than the diagonal $$y = x$$, so the error shrinks by roughly a constant factor $$\lvert g'(x^*) \rvert$$ each iteration (monotone staircase if $$g'(x^*) > 0$$, inward spiral if $$g'(x^*) < 0$$).
- If $$\lvert g'(x^*) \rvert > 1$$, the curve is steeper than the diagonal, so tiny perturbations are amplified and the iterates flee from $$x^*$$.

For our opening cubics at $$x^* \approx 1.52138$$: $$g_1'(x^*) = 3(x^*)^2 \approx 6.94 > 1$$ (strongly repelling), whereas $$g_2'(x^*) = \frac{1}{3}(x^* + 2)^{-2/3} \approx 0.144 < 1$$ (strongly attracting, cutting the error by almost a factor of 7 each step).

## 3. Formal Definitions and Main Results

### Definition 2.2 (Fixed Point and Contraction)
A point $$x^* \in [a, b]$$ is a **fixed point** of $$g : [a, b] \to \mathbb{R}$$ if $$g(x^*) = x^*$$. A function $$g : [a, b] \to [a, b]$$ is a **contraction** on $$[a, b]$$ with Lipschitz constant $$L \in [0, 1)$$ if

$$\lvert g(x) - g(y) \rvert \le L \lvert x - y \rvert \qquad \text{for all } x, y \in [a, b].$$

### Theorem 2.2 (Banach Contraction Mapping Theorem on $$[a, b]$$)
Suppose $$g : [a, b] \to \mathbb{R}$$ satisfies two conditions:

1. (**Self-mapping**) $$g(x) \in [a, b]$$ for all $$x \in [a, b]$$;
2. (**Contraction**) there exists $$L \in [0, 1)$$ such that $$\lvert g(x) - g(y) \rvert \le L \lvert x - y \rvert$$ for all $$x, y \in [a, b]$$ (in particular, this holds if $$g \in C^1([a, b])$$ and $$\max_{x \in [a, b]} \lvert g'(x) \rvert \le L < 1$$).

Then:
- $$g$$ has a **unique** fixed point $$x^* \in [a, b]$$;
- for **any** starting point $$x_0 \in [a, b]$$, the iteration $$x_{k+1} = g(x_k)$$ converges to $$x^*$$;
- the error satisfies both the **a priori** and **a posteriori** bounds

$$\lvert x_k - x^* \rvert \le \frac{L^k}{1 - L} \lvert x_1 - x_0 \rvert, \qquad \lvert x_k - x^* \rvert \le \frac{L}{1 - L} \lvert x_k - x_{k-1} \rvert.$$

**Proof.** By induction, $$\lvert x_{k+1} - x_k \rvert \le L^k \lvert x_1 - x_0 \rvert$$. For any $$m > k$$, the triangle inequality gives

$$\lvert x_m - x_k \rvert \le \sum_{j=k}^{m-1} \lvert x_{j+1} - x_j \rvert \le \lvert x_1 - x_0 \rvert \sum_{j=k}^{m-1} L^j \le \frac{L^k}{1 - L} \lvert x_1 - x_0 \rvert.$$

Because $$L^k \to 0$$, $$\{x_k\}$$ is a Cauchy sequence in the closed interval $$[a, b]$$ and hence converges to some $$x^* \in [a, b]$$. Continuity of $$g$$ yields $$x^* = \lim x_{k+1} = g(\lim x_k) = g(x^*)$$. Uniqueness follows immediately: if $$y^* = g(y^*)$$, then $$\lvert x^* - y^* \rvert = \lvert g(x^*) - g(y^*) \rvert \le L \lvert x^* - y^* \rvert$$, forcing $$x^* = y^*$$ since $$L < 1$$. Letting $$m \to \infty$$ in the Cauchy bound establishes the a priori estimate, and repeating the same geometric sum starting from $$\lvert x_k - x_{k-1} \rvert$$ yields the a posteriori bound. $$\square$$

### Definition 2.3 (Order of Convergence)
Let $$\{x_k\}$$ converge to $$x^*$$ with errors $$e_k = \lvert x_k - x^* \rvert > 0$$. The sequence converges with **order** $$p \ge 1$$ and **asymptotic error constant** $$C > 0$$ if

$$\lim_{k \to \infty} \frac{e_{k+1}}{e_k^p} = C.$$

- When $$p = 1$$ and $$0 < C < 1$$, convergence is **linear**.
- When $$p = 2$$, convergence is **quadratic** (the number of correct digits roughly doubles each step).
- When $$1 < p < 2$$, convergence is **superlinear**.

### Theorem 2.3 (Local Convergence of Fixed-Point Iteration)
Let $$g \in C^1$$ in a neighborhood of a fixed point $$x^*$$. If $$\lvert g'(x^*) \rvert < 1$$, there exists $$\delta > 0$$ such that for every $$x_0 \in [x^* - \delta, x^* + \delta]$$, the iteration $$x_{k+1} = g(x_k)$$ converges to $$x^*$$. Moreover, if $$g'(x^*) \ne 0$$, convergence is linear with asymptotic error constant $$\lambda = \lvert g'(x^*) \rvert$$. If $$g'(x^*) = 0$$ and $$g \in C^2$$, convergence is at least quadratic:

$$\lim_{k \to \infty} \frac{\lvert x_{k+1} - x^* \rvert}{\lvert x_k - x^* \rvert^2} = \frac{\lvert g''(x^*) \rvert}{2}.$$

This last case—choosing $$g$$ so that $$g'(x^*) = 0$$—is the exact algebraic doorway to Newton's method in Lesson 2.3.

## 4. Worked Examples and Computation

### Example 2.4: The Dottie Number via $$g(x) = \cos x$$
On $$[0, 1]$$, $$\cos(0) = 1$$ and $$\cos(1) \approx 0.5403$$, so $$g([0, 1]) \subseteq [0.5403, 1] \subset [0, 1]$$. Also $$\lvert g'(x) \rvert = \lvert \sin x \rvert \le \sin(1) \approx 0.8415 < 1$$ on $$[0, 1]$$. Both hypotheses of Theorem 2.2 hold with $$L = \sin(1)$$, guaranteeing global convergence from any $$x_0 \in [0, 1]$$ (and in fact any $$x_0 \in \mathbb{R}$$, since $$x_1 = \cos(x_0) \in [-1, 1]$$ and $$x_2 \in [0.5403, 1]$$).

At the fixed point $$x^* \approx 0.7390851332151607$$, the local contraction rate is $$\lvert g'(x^*) \rvert = \sin(x^*) \approx 0.6736$$. Starting from $$x_0 = 0.5$$:

| $$k$$ | $$x_k$$ | $$e_k = \lvert x_k - x^* \rvert$$ | Ratio $$e_k / e_{k-1}$$ |
|---:|---:|---:|---:|
| 0 | 0.50000000 | $$2.391 \times 10^{-1}$$ | — |
| 1 | 0.87758256 | $$1.385 \times 10^{-1}$$ | 0.579 |
| 2 | 0.63901249 | $$1.001 \times 10^{-1}$$ | 0.723 |
| 3 | 0.80268510 | $$6.360 \times 10^{-2}$$ | 0.636 |
| 4 | 0.69477803 | $$4.431 \times 10^{-2}$$ | 0.697 |
| 5 | 0.76819583 | $$2.911 \times 10^{-2}$$ | 0.657 |
| 6 | 0.71916545 | $$1.992 \times 10^{-2}$$ | 0.684 |
| 7 | 0.75235576 | $$1.327 \times 10^{-2}$$ | 0.666 |

The error ratio $$e_k / e_{k-1}$$ oscillates tightly around $$\sin(x^*) \approx 0.6736$$, confirming linear convergence.

### Example 2.5: Accelerating with Aitken's $$\Delta^2$$ Process
When a sequence converges linearly ($$x_{k+1} - x^* \approx \lambda(x_k - x^*)$$), three consecutive iterates $$x_k, x_{k+1}, x_{k+2}$$ allow us to solve for $$x^*$$ directly:

$$\hat{x}_k = x_k - \frac{(x_{k+1} - x_k)^2}{x_{k+2} - 2x_{k+1} + x_k}.$$

Applying this formula to $$x_5, x_6, x_7$$ from Example 2.4 gives

$$\hat{x}_5 = 0.76819583 - \frac{(-0.04903038)^2}{0.08222069} \approx 0.738957,$$

dropping the error from $$1.33 \times 10^{-2}$$ down to $$1.28 \times 10^{-4}$$ in a single extrapolation—equivalent to roughly 12 extra iterations of $$\cos x$$! Feeding $$\hat{x}_k$$ back into $$g$$ as the next starting value produces **Steffensen's method**, which achieves quadratic convergence without evaluating $$g'$$.

## 5. Applications

1. **Google PageRank.** The stationary distribution vector $$\pi$$ of a random web surfer satisfies the matrix fixed-point equation $$\pi = \alpha P^T \pi + (1 - \alpha) v$$, where the damping factor $$\alpha \approx 0.85$$ acts directly as the contraction constant $$L = \alpha < 1$$ in the $$\ell_1$$ norm. Because $$0.85^{50} \approx 3 \times 10^{-4}$$, power iteration converges reliably on graphs with billions of pages.
2. **Dynamic Programming and Reinforcement Learning.** The Bellman optimality operator $$\mathcal{T}$$ for discounted Markov Decision Processes is a contraction in the $$\ell_\infty$$ norm with factor $$\gamma \in (0, 1)$$. Value iteration $$V_{k+1} = \mathcal{T} V_k$$ is literally Banach fixed-point iteration in $$\mathbb{R}^{\lvert \mathcal{S} \rvert}$$.
3. **Implicit Time-Stepping for Stiff ODEs.** Solving an implicit Euler step $$y_{n+1} = y_n + h f(t_{n+1}, y_{n+1})$$ by simple fixed-point iteration converges whenever $$h \lvert \partial f/\partial y \rvert < 1$$, which immediately exposes the step-size stability barrier that motivates Newton's method for stiff systems (Chapter 8).

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Verify whether $$g(x) = \frac{1}{2}(x + 3/x)$$ has a fixed point at $$x^* = \sqrt{3}$$, compute $$g'(x^*)$$, and state the order of convergence.
2. For $$x^2 - 2x - 3 = 0$$ (positive root $$x^* = 3$$), classify each fixed-point map as locally convergent or divergent near $$x^* = 3$$:
   (a) $$g_1(x) = \sqrt{2x + 3}$$; (b) $$g_2(x) = \frac{3}{x - 2}$$; (c) $$g_3(x) = \frac{x^2 - 3}{2}$$.
3. Using the a posteriori bound with $$L = 0.6$$, if $$\lvert x_{10} - x_9 \rvert = 2 \times 10^{-5}$$, give an upper bound on $$\lvert x_{10} - x^* \rvert$$.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$g(\sqrt{3}) = \frac{1}{2}(\sqrt{3} + \sqrt{3}) = \sqrt{3}$$, and $$g'(x) = \frac{1}{2}(1 - 3/x^2)$$ so $$g'(\sqrt{3}) = 0$$. Since $$g''(\sqrt{3}) = 3/(\sqrt{3})^3 \ne 0$$, convergence is **quadratic** ($$p = 2$$).
2. (a) $$g_1'(3) = 1/3 < 1$$ (convergent); (b) $$g_2'(3) = -3$$, $$\lvert g_2'(3) \rvert = 3 > 1$$ (divergent); (c) $$g_3'(3) = 3 > 1$$ (divergent).
3. $$\lvert x_{10} - x^* \rvert \le \frac{L}{1 - L} \lvert x_{10} - x_9 \rvert = \frac{0.6}{0.4} (2 \times 10^{-5}) = 3 \times 10^{-5}$$.

</details>

### Tier 2: Conceptual Understanding
4. Can a fixed-point iteration with $$\lvert x_{k+1} - x_k \rvert < 10^{-8}$$ still be far from $$x^*$$? Explain using the factor $$L/(1 - L)$$ when $$L = 0.9999$$.
5. Give an example of a function $$g \in C^1([0, 1])$$ satisfying $$g([0, 1]) \subseteq [0, 1]$$ and $$\lvert g'(x) \rvert < 1$$ for all $$x \in (0, 1)$$ yet failing to be a contraction with a single constant $$L < 1$$ on $$[0, 1]$$.

<details markdown="1">
<summary>Answers (Tier 2)</summary>

4. Yes. When $$L = 0.9999$$, $$L/(1 - L) = 9999$$, so a step size of $$10^{-8}$$ only guarantees $$\lvert x_{k+1} - x^* \rvert \le 10^{-4}$$—four orders of magnitude larger than the step!
5. Take $$g(x) = x - \frac{1}{2}x^2$$ on $$[0, 1]$$. Then $$g([0, 1]) = [0, 1/2] \subset [0, 1]$$ and $$g'(x) = 1 - x < 1$$ on $$(0, 1]$$, but $$g'(0) = 1$$, so $$\sup_{x \in [0, 1]} \lvert g'(x) \rvert = 1$$. Iterates converge to $$x^* = 0$$ sublinearly (like $$2/k$$).

</details>

### Tier 3: Analysis and Proofs
6. Prove that if $$g \in C^2$$ near a fixed point $$x^*$$ and $$g'(x^*) = 0$$, then $$x_{k+1} - x^* = \frac{1}{2}g''(\xi_k)(x_k - x^*)^2$$ for some $$\xi_k$$ between $$x_k$$ and $$x^*$$.
7. Given $$f(x) = 0$$ with $$f'(x^*) \ne 0$$, consider the relaxed iteration $$g_\omega(x) = x - \omega f(x)$$. Find the exact range of $$\omega$$ for local convergence and the optimal value $$\omega^*$$ that yields $$g_{\omega^*}'(x^*) = 0$$.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

6. Apply Taylor's theorem with Lagrange remainder to $$g(x_k)$$ around $$x^*$$: $$g(x_k) = g(x^*) + g'(x^*)(x_k - x^*) + \frac{1}{2}g''(\xi_k)(x_k - x^*)^2$$. Substituting $$g(x^*) = x^*$$ and $$g'(x^*) = 0$$ yields the identity immediately.
7. $$g_\omega'(x^*) = 1 - \omega f'(x^*)$$, so $$\lvert g_\omega'(x^*) \rvert < 1 \iff 0 < \omega f'(x^*) < 2$$. The optimal parameter is $$\omega^* = 1/f'(x^*)$$; replacing the unknown $$f'(x^*)$$ by $$f'(x_k)$$ at each step gives Newton's method.

</details>

### Tier 4: Comparison and Critical Thinking
8. Compare the bisection method (Lesson 2.1) with fixed-point iteration $$g(x) = \cos x$$ on $$[0, 1]$$ for solving $$\cos x - x = 0$$. Which method requires fewer evaluations of $$\cos x$$ to reach $$10^{-10}$$ accuracy?

<details markdown="1">
<summary>Answers (Tier 4)</summary>

8. Bisection cuts the error by $$0.5$$ per evaluation ($$\lceil 10 / \log_{10} 2 \rceil = 34$$ evaluations). Fixed-point iteration $$x_{k+1} = \cos(x_k)$$ cuts the error by $$\sin(x^*) \approx 0.6736$$ per evaluation, requiring $$\approx 10 / (-\log_{10} 0.6736) \approx 58$$ evaluations. Here bisection is noticeably faster—fixed-point iteration beats bisection only when $$\lvert g'(x^*) \rvert < 0.5$$.

</details>

### Tier 5: Open Exploration
9. Implement Steffensen's method (restarting fixed-point iteration with Aitken's $$\Delta^2$$ extrapolate every two steps) in Python for $$g(x) = \cos x$$ starting at $$x_0 = 0.5$$. Print the error at each outer iteration and verify empirically that the convergence order jumps from $$1$$ to $$2$$.

## Summary
- Fixed-point iteration $$x_{k+1} = g(x_k)$$ converges globally and uniquely on $$[a, b]$$ whenever $$g$$ maps $$[a, b]$$ into itself and is a contraction with constant $$L < 1$$.
- Locally near a fixed point $$x^*$$, the slope $$\lvert g'(x^*) \rvert$$ governs convergence: $$\lvert g'(x^*) \rvert < 1$$ gives linear convergence with factor $$\lvert g'(x^*) \rvert$$, $$\lvert g'(x^*) \rvert > 1$$ causes divergence, and $$g'(x^*) = 0$$ unlocks quadratic convergence.
- Never stop a linearly convergent iteration solely on $$\lvert x_k - x_{k-1} \rvert < \varepsilon$$ when $$L$$ is close to $$1$$; scale by $$L/(1 - L)$$ or accelerate with Aitken's $$\Delta^2$$ process.
