---
layout: post
title: "Orthogonal Polynomials, Least-Squares Approximation, and the FFT"
chapter: '06'
order: 5
lang: en
categories:
- chapter06
lesson_type: required
excerpt: "Eliminating Hilbert matrices via Legendre and Chebyshev orthogonal polynomials, the unitary DFT, and Cooley–Tukey O(N log N) FFT."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- solve continuous least-squares approximation $$\min_{P \in \mathcal{P}_n} \int_a^b w(x)(f(x) - P(x))^2 dx$$ using **orthogonal polynomials** (Legendre, Chebyshev) so the normal matrix becomes **diagonal**;
- state the **three-term recurrence** for orthogonal polynomial families;
- define the **Discrete Fourier Transform (DFT)** and derive the **Cooley–Tukey FFT** divide-and-conquer reduction from $$O(N^2)$$ to $$O(N \log_2 N)$$;
- use `numpy.fft` for spectral denoising and fast polynomial multiplication.

</div>

## 1. Opening Problem

In Lesson 3.3, approximating a continuous function on $$[0, 1]$$ by a degree-$$n$$ monomial polynomial produced the catastrophically ill-conditioned Hilbert matrix ($$\kappa_2(H_{12}) > 10^{16}$$). Yet the problem itself is perfectly well-posed—the culprit is the nearly collinear monomial basis $$1, x, \dots, x^n$$! Switching to **orthogonal polynomials** makes the normal matrix **diagonal** ($$\kappa = 1$$). And for periodic functions, the natural orthogonal basis is complex exponentials $$e^{2\pi i k x}$$, leading directly to the **Fast Fourier Transform (FFT)**.

## 2. Intuition and Exploration

With weighted inner product $$\langle f, g \rangle_w = \int_a^b w(x) f(x) g(x) \, dx$$ and orthogonal polynomials $$\langle \phi_j, \phi_k \rangle_w = 0$$ ($$j \ne k$$), the best least-squares approximant $$P_n^*(x) = \sum_{k=0}^n c_k \phi_k(x)$$ has **decoupled coefficients**:

$$c_k = \frac{\langle f, \phi_k \rangle_w}{\langle \phi_k, \phi_k \rangle_w}!$$

For the **DFT** $$X_k = \sum_{j=0}^{N-1} x_j \, \omega_N^{jk}$$ ($$\omega_N = e^{-2\pi i / N}$$), direct evaluation costs $$O(N^2)$$. When $$N$$ is even, splitting into even indices $$2m$$ and odd indices $$2m + 1$$ gives the **butterfly** identity:

$$X_k = E_k + \omega_N^k O_k, \qquad X_{k + N/2} = E_k - \omega_N^k O_k \qquad (k = 0, \dots, N/2 - 1),$$

yielding recurrence $$T(N) = 2 T(N/2) + O(N) \implies O(N \log_2 N)$$—a **50,000× speedup** at $$N = 10^6$$!

## 3. Formal Definitions and Main Results

### Classical Orthogonal Families on $$[-1, 1]$$
1. **Legendre $$P_n(x)$$** ($$w(x) = 1$$): $$P_0 = 1, P_1 = x, (n + 1)P_{n+1} = (2n + 1)x P_n - n P_{n-1}$$, $$\langle P_n, P_n \rangle = \frac{2}{2n + 1}$$.
2. **Chebyshev $$T_n(x)$$** ($$w(x) = (1 - x^2)^{-1/2}$$): $$T_0 = 1, T_1 = x, T_{n+1} = 2x T_n - T_{n-1}$$, $$\langle T_n, T_n \rangle_w = \pi$$ ($$n = 0$$) or $$\pi/2$$ ($$n \ge 1$$).

### Theorem 6.7 (Unitary DFT and Convolution Theorem)
1. The normalized DFT matrix $$F_N = \frac{1}{\sqrt{N}}[\omega_N^{jk}]$$ is **unitary** ($$F_N^* F_N = I_N$$, $$\kappa_2(F_N) = 1$$).
2. **Convolution Theorem:** $$\operatorname{DFT}(a * b) = \operatorname{DFT}(a) \odot \operatorname{DFT}(b)$$, multiplying two degree-$$N$$ polynomials in $$O(N \log N)$$ instead of $$O(N^2)$$!

## 4. Worked Examples and Computation

### Example 6.8: Degree-2 Legendre Approximation of $$e^x$$ on $$[-1, 1]$$
- $$c_0 = \frac{1}{2}\int_{-1}^1 e^x dx = \sinh(1) \approx 1.175201$$,
- $$c_1 = \frac{3}{2}\int_{-1}^1 x e^x dx = 3 e^{-1} \approx 1.103638$$,
- $$c_2 = \frac{5}{2}\int_{-1}^1 \frac{3x^2 - 1}{2} e^x dx \approx 0.357814$$.

Hence $$P_2^*(x) \approx 0.9963 + 1.1036 x + 0.5367 x^2$$—far more accurate across $$[-1, 1]$$ than the Taylor quadratic $$1 + x + 0.5x^2$$.

### Example 6.9: Spectral Denoising with `numpy.fft`

```python
import numpy as np

N = 1024
t = np.linspace(0, 1, N, endpoint=False)
sig = np.sin(2 * np.pi * 5 * t) + 0.5 * np.sin(2 * np.pi * 20 * t)
noisy = sig + 0.8 * np.random.default_rng(0).standard_normal(N)

spec = np.fft.rfft(noisy)
denoised = np.fft.irfft(np.where(np.abs(spec) > 100, spec, 0.0), n=N)
print(f"Noisy RMSE = {np.sqrt(np.mean((noisy - sig)**2)):.3f}, "
      f"Denoised RMSE = {np.sqrt(np.mean((denoised - sig)**2)):.3f}")
```

## 5. Applications

1. **Signal Processing, Audio (MP3), Images (JPEG), and 5G/OFDM.** Modern wireless communications and media compression run on FFT/DCT.
2. **Fast Multiplication and Spectral PDE Solvers.** Multiplying billion-digit integers and solving periodic 2D Poisson equations on $$N \times N$$ grids in $$O(N^2 \log N)$$ via `fft2`/`ifft2`.

## 6. Exercises and Extensions

### Tier 1: Basic Computation
1. Verify $$\int_{-1}^1 P_1(x) P_2(x) dx = 0$$ and $$\int_{-1}^1 P_0(x) P_2(x) dx = 0$$ for $$P_2(x) = \frac{1}{2}(3x^2 - 1)$$.
2. Compute the 4-point DFT of $$x = (1, 0, -1, 0)^T$$ by hand.

<details markdown="1">
<summary>Answers (Tier 1)</summary>

1. $$P_1 P_2$$ is odd (integral $$0$$), and $$\int_{-1}^1 \frac{3x^2 - 1}{2} dx = 0$$.
2. $$X = (0, 2, 0, 2)^T$$.

</details>

### Tier 2: Conceptual Understanding
3. Why does orthogonal least-squares approximation outperform a same-degree Taylor polynomial across $$[-1, 1]$$?
4. Why is `np.fft.fft` slower when $$N$$ is a large prime than when $$N = 2^m$$?

<details markdown="1">
<summary>Answers (Tier 2)</summary>

3. Taylor concentrates all accuracy at $$x = 0$$ and degrades near $$\pm 1$$; least squares distributes error evenly over $$[-1, 1]$$.
4. Cooley–Tukey relies on small prime factors; large prime $$N$$ falls back to Bluestein's algorithm, so zero-padding to $$2^m$$ is faster.

</details>

### Tier 3: Analysis and Proofs
5. Prove Parseval's identity for the DFT: $$\sum_{k=0}^{N-1} \lvert X_k \rvert^2 = N \sum_{j=0}^{N-1} \lvert x_j \rvert^2$$.
6. Prove that all $$n$$ roots of an orthogonal polynomial $$\phi_n$$ (with $$w > 0$$ on $$(a, b)$$) are **real, simple, and strictly inside $$(a, b)$$**.

<details markdown="1">
<summary>Answers (Tier 3)</summary>

5. Unitarity of $$F_N = \frac{1}{\sqrt{N}}[\omega_N^{jk}]$$ gives $$\lVert F_N x \rVert_2^2 = \lVert x \rVert_2^2$$; multiplying by $$N$$ yields the identity.
6. If $$\phi_n$$ changed sign at only $$k < n$$ points $$r_1, \dots, r_k \in (a, b)$$, then $$q(x) = \prod (x - r_j)$$ has degree $$k < n$$ and $$\phi_n q$$ never changes sign, contradicting $$\langle \phi_n, q \rangle_w = 0$$.

</details>

### Tier 4: Comparison and Critical Thinking
7. Compare direct $$O(N^2)$$ polynomial multiplication against FFT multiplication $$O(N \log_2 N)$$ at degree $$N = 100\,000$$.

<details markdown="1">
<summary>Answers (Tier 4)</summary>

7. Direct: $$\approx 10^{10}$$ flops. FFT (padded to $$2^{18}$$): $$\approx 7 \times 10^7$$ flops—over **140× faster**.

</details>

### Tier 5: Open Exploration
8. Write a Python function to multiply two degree-50,000 polynomials using `np.fft.rfft` / `irfft` and compare timing and accuracy against `np.convolve`.

## Summary
- **Orthogonal polynomials** (Legendre, Chebyshev) diagonalize continuous least-squares normal equations ($$\kappa = 1$$), eliminating Hilbert ill-conditioning.
- The normalized DFT is unitary ($$\kappa_2 = 1$$), and the **Cooley–Tukey FFT** reduces its cost from $$O(N^2)$$ to $$O(N \log_2 N)$$.
- Combining FFT with the Convolution Theorem enables spectral denoising, fast polynomial multiplication, and $$O(N \log N)$$ periodic PDE solvers.
