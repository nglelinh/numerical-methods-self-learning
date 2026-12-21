---
layout: post
title: "IEEE 754 Floating-Point Representation and Machine Epsilon"
chapter: '01'
order: 1
lang: en
categories:
- chapter01
lesson_type: required
excerpt: "The 64-bit floating-point bit layout, why 0.1 + 0.2 differs from 0.3, subnormal numbers, and unit roundoff."
---

<div class="textbook-objectives" markdown="1">

**Learning Objectives.** After this lesson, you will be able to:

- encode and decode real numbers in IEEE 754 `float64` format (1 sign bit, 11 biased exponent bits, 52 fraction bits);
- compute the spacing between adjacent floating-point numbers (ULP) and state the exact definitions of machine epsilon $$\varepsilon_{\text{mach}}$$ and unit roundoff $$u$$;
- explain the roles of subnormal numbers, overflow (`Inf`), underflow (`0`), and `NaN`.

</div>

## 1. Opening Problem

Type `0.1 + 0.2 == 0.3` into Python, C++, Java, or JavaScript, and every language returns `False`. Printing 20 decimal digits of each `float64` value reveals why:

- `0.1` is stored as $$0.100000000000000005551\ldots$$
- `0.2` is stored as $$0.200000000000000011102\ldots$$
- `0.1 + 0.2` evaluates to $$0.300000000000000044409\ldots$$
- `0.3` is stored as $$0.299999999999999988898\ldots$$

Nothing is broken in the hardware. Just as $$1/3 = 0.3333\ldots$$ repeats forever in base 10, $$1/10$$ repeats forever in base 2:

$$
(0.1)_{10} = (0.00011001100110011\ldots)_2 = 1.\overline{1001}_2 \times 2^{-4}.
$$

**Question:** How does IEEE 754 round this infinite binary expansion into 64 bits, and what is the tightest upper bound on the resulting relative error?

## 2. Intuition and Exploration

To represent numbers spanning atomic scales ($$10^{-300}$$) and astronomical scales ($$10^{300}$$) in a single 64-bit register, computers use binary scientific notation:

$$
x = (-1)^s \cdot (1.b_1 b_2 \cdots b_{52})_2 \cdot 2^e.
$$

Because every nonzero normalized binary number begins with `1.` before the binary point, IEEE 754 omits that leading `1` (the *hidden bit*), giving 53 bits of significand precision for the price of 52 stored bits.

Crucially, floating-point numbers are **not** uniformly spaced on the real line. Each power-of-two binade $$[2^e, 2^{e+1})$$ holds exactly $$2^{52}$$ evenly spaced numbers separated by $$\text{ulp}(x) = 2^{e - 52}$$:

- On $$[1, 2)$$, adjacent floats differ by $$2^{-52} \approx 2.22 \times 10^{-16}$$.
- On $$[2^{52}, 2^{53})$$, adjacent floats differ by exactly $$1$$: every integer up to $$2^{53} \approx 9.007 \times 10^{15}$$ is exact, whereas $$2^{53} + 1$$ rounds back to $$2^{53}$$.
- On $$[2^{53}, 2^{54})$$, only even integers exist.

Because the spacing scales proportionally with $$2^e$$, the *relative* rounding error stays bounded by a single tiny constant across the entire normal range.

## 3. Formal Definitions and Main Results

<div class="textbook-definition" markdown="1">
**Definition 1 (IEEE 754 `binary64` / `float64`).** A 64-bit floating-point word consists of three fields:
- $$1$$ sign bit $$s \in \{0, 1\}$$;
- $$11$$ exponent bits storing an unsigned integer $$E \in \{0, 1, \dots, 2047\}$$ with bias $$1023$$;
- $$52$$ fraction bits representing $$f = \sum_{k=1}^{52} b_k 2^{-k}$$.

Its value is determined by $$E$$:
1. **Normal numbers** ($$1 \leq E \leq 2046$$): $$x = (-1)^s (1 + f)\,2^{E - 1023}$$.
2. **Subnormal numbers** ($$E = 0$$): $$x = (-1)^s f \cdot 2^{-1022}$$ (gradual underflow near zero; $$f = 0$$ encodes $$+0$$ and $$-0$$).
3. **Special values** ($$E = 2047$$): $$\pm \infty$$ if $$f = 0$$, and `NaN` if $$f \neq 0$$.
</div>

| Format | Total bits | Exponent (bias) | Fraction ($$p$$) | $$\varepsilon_{\text{mach}} = 2^{-(p-1)}$$ | Positive normal range |
| --- | --- | --- | --- | --- | --- |
| `float32` | 32 | 8 (127) | 23 ($$p = 24$$) | $$2^{-23} \approx 1.19 \times 10^{-7}$$ | $$[1.18 \times 10^{-38},\; 3.40 \times 10^{38}]$$ |
| `float64` | 64 | 11 (1023) | 52 ($$p = 53$$) | $$2^{-52} \approx 2.22 \times 10^{-16}$$ | $$[2.23 \times 10^{-308},\; 1.80 \times 10^{308}]$$ |

<div class="textbook-definition" markdown="1">
**Definition 2 (Machine Epsilon and Unit Roundoff).** *Machine epsilon* $$\varepsilon_{\text{mach}}$$ is the distance from $$1$$ to the next larger floating-point number:

$$
\varepsilon_{\text{mach}} = 2^{-(p - 1)} \qquad (= 2^{-52} \approx 2.220446 \times 10^{-16} \text{ in } \texttt{float64}).
$$

*Unit roundoff* $$u$$ is the worst-case relative error under round-to-nearest-even:

$$
u = \frac{1}{2}\varepsilon_{\text{mach}} = 2^{-p} \qquad (= 2^{-53} \approx 1.110223 \times 10^{-16} \text{ in } \texttt{float64}).
$$
</div>

<div class="textbook-theorem" markdown="1">
**Theorem 1 (Fundamental Model of IEEE 754 Rounding).** For every real number $$x$$ in the normal range of `float64`, the rounded value $$\operatorname{fl}(x)$$ satisfies

$$
\operatorname{fl}(x) = x(1 + \delta), \qquad \lvert \delta \rvert \leq u = \frac{1}{2}\varepsilon_{\text{mach}} = 2^{-53}.
$$
</div>

<div class="textbook-proof" markdown="1">
**Proof.** Assume $$x > 0$$ with $$2^e \leq x < 2^{e+1}$$. Since adjacent floats in $$[2^e, 2^{e+1})$$ are spaced by $$2^{e - 52}$$, rounding to the nearest float incurs absolute error at most $$\frac{1}{2} \cdot 2^{e - 52} = 2^{e - 53}$$. Dividing by $$x \geq 2^e$$ yields $$\lvert \delta \rvert \leq 2^{-53} = u$$.
</div>

IEEE 754 further guarantees *correctly rounded* basic operations $$\circ \in \{+, -, \times, /, \sqrt{\cdot}\}$$, meaning $$\operatorname{fl}(x \circ y) = (x \circ y)(1 + \delta)$$ with $$\lvert \delta \rvert \leq u$$ whenever no overflow or underflow occurs.

## 4. Worked Examples and Computation

<div class="textbook-example" markdown="1">
**Example 1 (Encoding $$-6.5$$ in IEEE 754 `float64`).** Sign $$s = 1$$; $$6.5 = (110.1)_2 = 1.101_2 \times 2^2$$; biased exponent $$E = 2 + 1023 = 1025 = (10000000001)_2$$; fraction bits `101000...0`. Since $$6.5$$ is a finite sum of powers of $$2$$, its representation is exact.
</div>

<div class="textbook-example" markdown="1">
**Example 2 (Bit-level explanation of `0.1 + 0.2 != 0.3`).** In `0.1` $$= 1.\overline{1001}_2 \times 2^{-4}$$, bit 53 is `1` with nonzero trailing bits, so round-to-nearest rounds **up**, changing the last four bits from `1001` to `1010`. Both `0.1` and `0.2` round up, and their sum rounds up again to $$0.3000000000000000444\ldots$$, whereas `0.3` rounds **down** to $$0.2999999999999999889\ldots$$ — differing by exactly $$1\;\text{ulp}(0.3) = 2^{-54}$$.
</div>

## 5. Applications

- **Financial accounting:** Monetary balances are stored as integer minor units (cents) or decimal floating-point (`Decimal`), never binary `float64`, to prevent $$10^{-17}$$ rounding drift across millions of ledger entries.
- **Mixed-precision deep learning (`float16` / `bfloat16`):** Standard `float16` has only 5 exponent bits (overflowing at $$65\,504$$), requiring loss scaling. Google's `bfloat16` trims the fraction to 7 bits while keeping all 8 exponent bits of `float32`, preserving dynamic range during backpropagation.

## 6. Exercises and Extensions

### Tier 1: Computational

**Exercise 1.1.** Write the IEEE 754 `float64` encoding ($$s$$, 11-bit $$E$$, and leading fraction bits) for (a) $$12.75$$ and (b) $$-0.375$$.

<details markdown="1">
<summary>Solution to Exercise 1.1</summary>

(a) $$12.75 = 1.10011_2 \times 2^3$$: $$s = 0$$, $$E = 1026 = (10000000010)_2$$, fraction `1001100...0`. (b) $$-0.375 = -1.1_2 \times 2^{-2}$$: $$s = 1$$, $$E = 1021 = (01111111101)_2$$, fraction `1000...0`.

</details>

**Exercise 1.2.** Evaluate $$\operatorname{fl}(1 + 2^{-53})$$ and $$\operatorname{fl}(\operatorname{fl}(1 + 2^{-53}) + 2^{-53})$$ in `float64` under round-to-nearest-even.

<details markdown="1">
<summary>Solution to Exercise 1.2</summary>

$$1 + 2^{-53}$$ lies halfway between $$1$$ (even LSB) and $$1 + 2^{-52}$$ (odd LSB), so it rounds to $$1$$. Adding $$2^{-53}$$ a second time still yields $$1$$, even though $$1 + (2^{-53} + 2^{-53}) = 1 + 2^{-52}$$.

</details>

### Tier 2: Conceptual

**Exercise 2.1.** Why does IEEE 754 include *subnormal* numbers instead of flushing everything below $$2^{-1022}$$ straight to zero?

<details markdown="1">
<summary>Solution to Exercise 2.1</summary>

Without subnormals, distinct normal numbers $$x, y$$ near $$2^{-1022}$$ could have $$x - y$$ underflow to $$0$$, violating $$x - y = 0 \iff x = y$$. Subnormals preserve that equivalence across all finite floats.

</details>

### Tier 3: Analytical & Proofs

**Exercise 3.1.** Prove that the smallest positive normal `float64` is $$2^{-1022}$$ and the smallest positive subnormal is $$2^{-1074}$$. How many positive normal `float64` numbers exist?

<details markdown="1">
<summary>Solution to Exercise 3.1</summary>

Smallest normal: $$E = 1, f = 0 \implies 2^{-1022}$$. Smallest subnormal: $$E = 0, b_{52} = 1 \implies 2^{-52}\cdot 2^{-1022} = 2^{-1074}$$. Count of positive normals: $$2046 \times 2^{52}$$.

</details>

### Tier 4: Comparative & Critical Thinking

**Exercise 4.1.** Which of commutativity, associativity, and distributivity survive in IEEE 754 floating-point arithmetic? Give explicit counterexamples for those that fail.

<details markdown="1">
<summary>Solution to Exercise 4.1</summary>

Commutativity holds. Associativity fails: $$(10^{16} + (-10^{16})) + 1 = 1$$ whereas $$10^{16} + ((-10^{16}) + 1) = 0$$. Distributivity also fails (e.g., $$a = 1/3, b = 1, c = 2$$ can differ by 1 ULP).

</details>

### Tier 5: Exploratory

**Exercise 5.1.** Use Python's `struct` module to inspect the raw 64 bits of `0.0`, `-0.0`, `float('inf')`, `float('nan')`, and `2.0**-1074`. Test `0.0 == -0.0` and compare `1.0 / 0.0` against `1.0 / (-0.0)` in NumPy.

## Summary

<div class="content-box summary-box textbook-block" markdown="1">

- IEEE 754 `float64` allocates 1 sign bit, 11 biased exponent bits, and 52 fraction bits (53 bits of significand via the hidden bit).
- Binade-scaled spacing keeps relative rounding error bounded everywhere in the normal range by $$u = \frac{1}{2}\varepsilon_{\text{mach}} = 2^{-53} \approx 1.11 \times 10^{-16}$$.
- Floating-point arithmetic is commutative but neither associative nor distributive.

</div>
