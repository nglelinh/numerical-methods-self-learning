---
layout: post
title: "10-01-00 Final Mock Test — Numerical Methods (Semester I 2026–2027, code 2713)"
chapter: "10"
order: 1
lang: en
categories:
- chapter10
excerpt: "Final mock test in Numerical Methods, code 2713 (09/12/2026): 15 fill-in questions on Newton, Jacobi, natural cubic splines, fourth-order Runge–Kutta, and the explicit scheme for the heat equation, with answers and solutions."
---

<style>
.exam-compact { font-size: 0.97em; }
.exam-compact h2 { margin: 1.1em 0 0.4em; font-size: 1.25em; }
.exam-compact p, .exam-compact ul { margin: 0.3em 0; }
.exam-gallery { display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 8px; margin: 6px 0; }
.exam-gallery figure { margin: 0; text-align: center; }
.exam-gallery img { width: 100%; height: auto; border: 1px solid #d0d7de; border-radius: 4px; display: block; }
.exam-gallery figcaption { font-size: 0.85em; color: #57606a; margin-top: 2px; }
.exam-compact table { font-size: 0.92em; margin: 6px 0; }
.exam-compact th, .exam-compact td { padding: 2px 8px; }
.exam-compact details { border: 1px solid #d0d7de; border-radius: 6px; padding: 4px 10px; margin: 6px 0; }
.exam-compact details[open] { background: #fafbfc; }
.exam-compact summary { cursor: pointer; font-weight: 600; padding: 2px 0; }
.exam-compact summary .exam-refs { font-weight: 400; font-size: 0.9em; color: #57606a; }
.exam-compact details > ul { padding-left: 1.2em; }
.exam-compact details li { margin: 0.35em 0; }
.exam-compact details li > ul { margin: 0.1em 0; }
@media (max-width: 760px) { .exam-gallery { grid-template-columns: repeat(2, minmax(0, 1fr)); } }
@media (max-width: 480px) { .exam-gallery { grid-template-columns: 1fr; } }
</style>
<div class="exam-compact" markdown="1">

Final mock test in **Numerical Methods**, semester I of academic year 2026–2027, held on 09/12/2026 · code 2713 · 15 fill-in questions · 70 minutes. Answers are rounded to four decimal places. The questions and the original solutions (with CASIO calculator instructions) are in the images below; the solutions on this page keep only the computational steps. All 15 answers were recomputed independently and agree with the original solutions.

## 1. Original test and solutions (5 pages)

<div class="exam-gallery">
<figure><a href="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p1.jpg" target="_blank" rel="noopener"><img src="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p1.jpg" alt="Numerical Methods mock test, code 2713, page 1" loading="lazy" width="1448" height="2048"></a><figcaption>Page 1</figcaption></figure>
<figure><a href="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p2.jpg" target="_blank" rel="noopener"><img src="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p2.jpg" alt="Numerical Methods mock test, code 2713, page 2" loading="lazy" width="1448" height="2048"></a><figcaption>Page 2</figcaption></figure>
<figure><a href="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p3.jpg" target="_blank" rel="noopener"><img src="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p3.jpg" alt="Numerical Methods mock test, code 2713, page 3" loading="lazy" width="1448" height="2048"></a><figcaption>Page 3</figcaption></figure>
<figure><a href="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p4.jpg" target="_blank" rel="noopener"><img src="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p4.jpg" alt="Numerical Methods mock test, code 2713, page 4" loading="lazy" width="1448" height="2048"></a><figcaption>Page 4</figcaption></figure>
<figure><a href="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p5.jpg" target="_blank" rel="noopener"><img src="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p5.jpg" alt="Numerical Methods mock test, code 2713, page 5" loading="lazy" width="1448" height="2048"></a><figcaption>Page 5</figcaption></figure>
</div>

<p class="exam-note"><small>Click an image to view it at full size.</small></p>

## 2. Answer key and lesson references

| Question | Answer | Topic | Lesson reference |
|---:|:---:|---|---|
| [Q1](#g1-3) | $$1.7500$$ | Newton: $$x_1$$ | [02-03]({{ '/contents/en/chapter02/02_03_Newton_Raphson_Method/' | relative_url }}) |
| [Q2](#g1-3) | $$1.7321$$ | Newton: $$x_2$$ | [02-03]({{ '/contents/en/chapter02/02_03_Newton_Raphson_Method/' | relative_url }}) |
| [Q3](#g1-3) | $$0.0179$$ | Newton: $$\lvert x_2-x_1\rvert$$ | [02-03]({{ '/contents/en/chapter02/02_03_Newton_Raphson_Method/' | relative_url }}), [02-02]({{ '/contents/en/chapter02/02_02_Fixed_Point_Iteration/' | relative_url }}) |
| [Q4](#g4-6) | $$0.9667$$ | Jacobi: first component of $$X^{(2)}$$ | [Chapter 04]({{ '/contents/en/chapter04/' | relative_url }}), [03-03]({{ '/contents/en/chapter03/03_03_Matrix_Norms_And_Condition_Numbers/' | relative_url }}) |
| [Q5](#g4-6) | $$0.9667$$ | Jacobi: second component of $$X^{(2)}$$ | [Chapter 04]({{ '/contents/en/chapter04/' | relative_url }}) |
| [Q6](#g4-6) | $$0.0417$$ | Jacobi: a posteriori error bound | [Chapter 04]({{ '/contents/en/chapter04/' | relative_url }}), [02-02]({{ '/contents/en/chapter02/02_02_Fixed_Point_Iteration/' | relative_url }}) |
| [Q7](#g7-9) | $$-3$$ | Natural cubic spline: $$M_1=S''(1)$$ | [Chapter 06]({{ '/contents/en/chapter06/' | relative_url }}), [03-05]({{ '/contents/en/chapter03/03_05_Tridiagonal_Systems_Thomas_Algorithm_And_Banded_Matrices/' | relative_url }}) |
| [Q8](#g7-9) | $$0.6875$$ | Spline: $$S(0.5)$$ | [Chapter 06]({{ '/contents/en/chapter06/' | relative_url }}) |
| [Q9](#g7-9) | $$1.1250$$ | Spline: $$S'(0.5)$$ | [Chapter 06]({{ '/contents/en/chapter06/' | relative_url }}) |
| [Q10](#g10-12) | $$0.2200$$ | Fourth-order Runge–Kutta: $$K_2$$ | [Chapter 08]({{ '/contents/en/chapter08/' | relative_url }}) |
| [Q11](#g10-12) | $$0.2444$$ | Fourth-order Runge–Kutta: $$K_4$$ | [Chapter 08]({{ '/contents/en/chapter08/' | relative_url }}) |
| [Q12](#g10-12) | $$1.2214$$ | Fourth-order Runge–Kutta: $$y(0.2)$$ | [Chapter 08]({{ '/contents/en/chapter08/' | relative_url }}), [01-03]({{ '/contents/en/chapter01/01_03_Truncation_Error_And_Convergence_Rates/' | relative_url }}) |
| [Q13](#g13-15) | $$0.0156$$ | Heat equation, FTCS: $$\Delta t$$ | [Chapter 09]({{ '/contents/en/chapter09/' | relative_url }}) |
| [Q14](#g13-15) | $$0.1250$$ | FTCS: $$u(0.25,\Delta t)$$ | [Chapter 09]({{ '/contents/en/chapter09/' | relative_url }}), [03-05]({{ '/contents/en/chapter03/03_05_Tridiagonal_Systems_Thomas_Algorithm_And_Banded_Matrices/' | relative_url }}) |
| [Q15](#g13-15) | $$0.1875$$ | FTCS: $$u(0.5,\Delta t)$$ | [Chapter 09]({{ '/contents/en/chapter09/' | relative_url }}), [03-05]({{ '/contents/en/chapter03/03_05_Tridiagonal_Systems_Thomas_Algorithm_And_Banded_Matrices/' | relative_url }}) |

## 3. Short solutions by question group

Click a group heading to expand its solutions. The full questions are in the original images above.

<details markdown="1" id="g1-3">
<summary>Questions 1–3: Newton for $$x^2-3=0$$ <span class="exam-refs">— Lessons: <a href="{{ '/contents/en/chapter02/02_03_Newton_Raphson_Method/' | relative_url }}">02-03</a>, <a href="{{ '/contents/en/chapter02/02_02_Fixed_Point_Iteration/' | relative_url }}">02-02</a></span></summary>

For $$f(x)=x^2-3$$, the Newton formula ([02-03]({{ '/contents/en/chapter02/02_03_Newton_Raphson_Method/' | relative_url }})) reduces to $$x_{n+1}=\dfrac{1}{2}\left(x_n+\dfrac{3}{x_n}\right)$$, $$x_0=2$$.

- **Q1 ($$1.7500$$):** $$x_1=\dfrac{1}{2}\left(2+\dfrac{3}{2}\right)=\dfrac{7}{4}=1.75$$.
- **Q2 ($$1.7321$$):** $$x_2=\dfrac{1}{2}\left(\dfrac{7}{4}+\dfrac{12}{7}\right)=\dfrac{97}{56}\approx 1.732143$$.
- **Q3 ($$0.0179$$):** With exact values, $$\lvert x_2-x_1\rvert=\left\lvert\dfrac{97}{56}-\dfrac{7}{4}\right\rvert=\dfrac{1}{56}\approx 0.017857$$. This is the difference between two consecutive iterates, the quantity used in stopping criteria ([02-02]({{ '/contents/en/chapter02/02_02_Fixed_Point_Iteration/' | relative_url }})).

</details>

<details markdown="1" id="g4-6">
<summary>Questions 4–6: Jacobi iteration and the a posteriori error bound <span class="exam-refs">— Lessons: <a href="{{ '/contents/en/chapter04/' | relative_url }}">Chapter 04</a>, <a href="{{ '/contents/en/chapter02/02_02_Fixed_Point_Iteration/' | relative_url }}">02-02</a>, <a href="{{ '/contents/en/chapter03/03_03_Matrix_Norms_And_Condition_Numbers/' | relative_url }}">03-03</a></span></summary>

The system $$6x-y=5$$, $$-x+5y=4$$ gives the iteration $$x=\dfrac{5+y}{6}$$, $$y=\dfrac{4+x}{5}$$, starting from $$X^{(0)}=(0,0)$$. The Jacobi iteration matrix satisfies $$q=\lVert B\rVert_\infty=\max\left\{\tfrac16,\tfrac15\right\}=\tfrac15$$ ([03-03]({{ '/contents/en/chapter03/03_03_Matrix_Norms_And_Condition_Numbers/' | relative_url }})).

- **Iteration 1:** $$X^{(1)}=\left(\tfrac56,\tfrac45\right)\approx(0.8333,\,0.8)$$.
- **Q4 ($$0.9667$$):** $$x^{(2)}=\dfrac{5+4/5}{6}=\dfrac{29}{30}\approx 0.966667$$.
- **Q5 ($$0.9667$$):** $$y^{(2)}=\dfrac{4+5/6}{5}=\dfrac{29}{30}\approx 0.966667$$.
- **Q6 ($$0.0417$$):** $$\lVert X^{(2)}-X^{(1)}\rVert_\infty=\max\left\{\left\lvert\tfrac{29}{30}-\tfrac56\right\rvert,\left\lvert\tfrac{29}{30}-\tfrac45\right\rvert\right\}=\max\left\{\tfrac{2}{15},\tfrac16\right\}=\tfrac16$$. The a posteriori bound for a contraction ([02-02]({{ '/contents/en/chapter02/02_02_Fixed_Point_Iteration/' | relative_url }})) gives $$\dfrac{q}{1-q}\lVert X^{(2)}-X^{(1)}\rVert_\infty=\dfrac{0.2}{0.8}\cdot\dfrac16=\dfrac{1}{24}\approx 0.041667$$. The exact solution is $$(1,1)$$, so the actual error $$\tfrac{1}{30}\approx 0.0333$$ is below this bound.

</details>

<details markdown="1" id="g7-9">
<summary>Questions 7–9: Natural cubic spline <span class="exam-refs">— Lessons: <a href="{{ '/contents/en/chapter06/' | relative_url }}">Chapter 06</a>, <a href="{{ '/contents/en/chapter03/03_05_Tridiagonal_Systems_Thomas_Algorithm_And_Banded_Matrices/' | relative_url }}">03-05</a></span></summary>

Nodes $$(0,0)$$, $$(1,1)$$, $$(2,0)$$, $$h_0=h_1=1$$, natural conditions $$M_0=M_2=0$$. The system for $$M_j=S''(x_j)$$ is tridiagonal ([03-05]({{ '/contents/en/chapter03/03_05_Tridiagonal_Systems_Thomas_Algorithm_And_Banded_Matrices/' | relative_url }})).

- **Q7 ($$-3$$):** The equation at the middle node is $$2(h_0+h_1)M_1=6\left(\dfrac{y_2-y_1}{h_1}-\dfrac{y_1-y_0}{h_0}\right)=6(-1-1)=-12$$, so $$M_1=-3$$. The original solution uses $$c_j=M_j/2$$ and obtains $$c_1=-1.5$$, hence $$M_1=2c_1=-3$$.
- **Q8 ($$0.6875$$):** On $$[0,1]$$: $$a_0=0$$, $$b_0=\dfrac{y_1-y_0}{h_0}-\dfrac{h_0}{3}(2c_0+c_1)=1-\dfrac13(-1.5)=1.5$$, $$d_0=\dfrac{c_1-c_0}{3h_0}=-0.5$$. Thus $$S_0(x)=1.5x-0.5x^3$$ and $$S(0.5)=0.75-0.5\cdot 0.125=0.6875$$.
- **Q9 ($$1.1250$$):** $$S_0'(x)=1.5-1.5x^2$$, so $$S'(0.5)=1.5-1.5\cdot 0.25=1.125$$.

</details>

<details markdown="1" id="g10-12">
<summary>Questions 10–12: Fourth-order Runge–Kutta for $$y'=y$$ <span class="exam-refs">— Lessons: <a href="{{ '/contents/en/chapter08/' | relative_url }}">Chapter 08</a>, <a href="{{ '/contents/en/chapter01/01_03_Truncation_Error_And_Convergence_Rates/' | relative_url }}">01-03</a></span></summary>

$$y'=f(t,y)=y$$, $$y(0)=1$$, $$h=0.2$$, with $$K_1=hf(t_0,y_0)$$, $$K_2=hf\!\left(t_0+\tfrac h2,\,y_0+\tfrac{K_1}{2}\right)$$, $$K_3=hf\!\left(t_0+\tfrac h2,\,y_0+\tfrac{K_2}{2}\right)$$, $$K_4=hf(t_0+h,\,y_0+K_3)$$.

- $$K_1=0.2\cdot 1=0.2$$.
- **Q10 ($$0.2200$$):** $$K_2=0.2\left(1+\tfrac{0.2}{2}\right)=0.2\cdot 1.1=0.22$$.
- $$K_3=0.2\left(1+\tfrac{0.22}{2}\right)=0.2\cdot 1.11=0.222$$.
- **Q11 ($$0.2444$$):** $$K_4=0.2\,(1+0.222)=0.2\cdot 1.222=0.2444$$.
- **Q12 ($$1.2214$$):** $$y(0.2)\approx y_0+\dfrac{1}{6}(K_1+2K_2+2K_3+K_4)=1+\dfrac{0.2+0.44+0.444+0.2444}{6}=1.2214$$. The exact value is $$e^{0.2}\approx 1.221403$$, an error of about $$2.8\cdot 10^{-6}$$ ([01-03]({{ '/contents/en/chapter01/01_03_Truncation_Error_And_Convergence_Rates/' | relative_url }})).

</details>

<details markdown="1" id="g13-15">
<summary>Questions 13–15: Heat equation, explicit FTCS scheme <span class="exam-refs">— Lessons: <a href="{{ '/contents/en/chapter09/' | relative_url }}">Chapter 09</a>, <a href="{{ '/contents/en/chapter03/03_05_Tridiagonal_Systems_Thomas_Algorithm_And_Banded_Matrices/' | relative_url }}">03-05</a></span></summary>

$$u_t=2u_{xx}$$ on $$0<x<1$$, $$u(0,t)=u(1,t)=0$$, $$u(x,0)=x(1-x)$$, $$\Delta x=0.25$$, $$\lambda=\dfrac{2\Delta t}{(\Delta x)^2}=0.5$$. The explicit scheme is $$u_i^{n+1}=\lambda u_{i-1}^n+(1-2\lambda)u_i^n+\lambda u_{i+1}^n$$.

- **Q13 ($$0.0156$$):** $$\Delta t=\dfrac{\lambda(\Delta x)^2}{2}=\dfrac{0.5\cdot 0.0625}{2}=0.015625\approx 0.0156$$.
- **Grid:** interior nodes $$x_1=0.25$$, $$x_2=0.5$$, $$x_3=0.75$$, $$U^{(0)}=(0.1875,\,0.25,\,0.1875)^{\mathsf T}$$. For $$\lambda=0.5$$, $$U^{(1)}=A U^{(0)}$$, where $$A$$ is the tridiagonal matrix ([03-05]({{ '/contents/en/chapter03/03_05_Tridiagonal_Systems_Thomas_Algorithm_And_Banded_Matrices/' | relative_url }})) with main diagonal $$0$$ and off-diagonals $$0.5$$.
- **Q14 ($$0.1250$$):** $$u(0.25,\Delta t)=0.5\cdot u(0.5,0)=0.5\cdot 0.25=0.125$$.
- **Q15 ($$0.1875$$):** $$u(0.5,\Delta t)=0.5\cdot 0.1875+0.5\cdot 0.1875=0.1875$$.

</details>

</div>
