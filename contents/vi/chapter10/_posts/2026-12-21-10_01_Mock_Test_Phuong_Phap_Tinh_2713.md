---
layout: post
title: "10-01-00 Mock Test cuối kỳ — Phương pháp tính (HK I 2026–2027, mã đề 2713)"
chapter: "10"
order: 1
lang: vi
categories:
- chapter10
excerpt: "Mock Test cuối kỳ Phương pháp tính, mã đề 2713 (09/12/2026): 15 câu điền đáp số về Newton, Jacobi, spline bậc ba tự nhiên, Runge–Kutta bậc 4 và sai phân hiện cho phương trình nhiệt, kèm đáp án và lời giải."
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

Mock Test cuối kỳ môn **Phương pháp tính**, học kỳ I năm học 2026–2027, ngày 09/12/2026 · mã đề 2713 · 15 câu điền đáp số · 70 phút. Đề yêu cầu làm tròn đến bốn chữ số thập phân sau dấu phẩy. Đề bài và lời giải gốc (có hướng dẫn bấm máy CASIO) nằm trong ảnh bên dưới; phần lời giải trên trang chỉ giữ các bước tính. Toàn bộ 15 đáp án đã được kiểm chứng lại và khớp với lời giải gốc.

## 1. Đề và lời giải gốc (5 trang)

<div class="exam-gallery">
<figure><a href="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p1.jpg" target="_blank" rel="noopener"><img src="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p1.jpg" alt="Mock Test Phương pháp tính, mã đề 2713, trang 1" loading="lazy" width="1448" height="2048"></a><figcaption>Trang 1</figcaption></figure>
<figure><a href="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p2.jpg" target="_blank" rel="noopener"><img src="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p2.jpg" alt="Mock Test Phương pháp tính, mã đề 2713, trang 2" loading="lazy" width="1448" height="2048"></a><figcaption>Trang 2</figcaption></figure>
<figure><a href="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p3.jpg" target="_blank" rel="noopener"><img src="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p3.jpg" alt="Mock Test Phương pháp tính, mã đề 2713, trang 3" loading="lazy" width="1448" height="2048"></a><figcaption>Trang 3</figcaption></figure>
<figure><a href="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p4.jpg" target="_blank" rel="noopener"><img src="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p4.jpg" alt="Mock Test Phương pháp tính, mã đề 2713, trang 4" loading="lazy" width="1448" height="2048"></a><figcaption>Trang 4</figcaption></figure>
<figure><a href="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p5.jpg" target="_blank" rel="noopener"><img src="{{ site.baseurl }}/img/chapter10/ppt-mock2713-p5.jpg" alt="Mock Test Phương pháp tính, mã đề 2713, trang 5" loading="lazy" width="1448" height="2048"></a><figcaption>Trang 5</figcaption></figure>
</div>

<p class="exam-note"><small>Bấm vào ảnh để xem kích thước đầy đủ.</small></p>

## 2. Bảng đáp án và bài học tham chiếu

| Câu | Đáp án | Chủ đề | Bài học tham chiếu |
|---:|:---:|---|---|
| [Câu 1](#g1-3) | $$1.7500$$ | Newton: $$x_1$$ | [02-03]({{ '/contents/vi/chapter02/02_03_Phuong_Phap_Newton_Raphson/' | relative_url }}) |
| [Câu 2](#g1-3) | $$1.7321$$ | Newton: $$x_2$$ | [02-03]({{ '/contents/vi/chapter02/02_03_Phuong_Phap_Newton_Raphson/' | relative_url }}) |
| [Câu 3](#g1-3) | $$0.0179$$ | Newton: $$\lvert x_2-x_1\rvert$$ | [02-03]({{ '/contents/vi/chapter02/02_03_Phuong_Phap_Newton_Raphson/' | relative_url }}), [02-02]({{ '/contents/vi/chapter02/02_02_Lap_Diem_Bat_Dong/' | relative_url }}) |
| [Câu 4](#g4-6) | $$0.9667$$ | Jacobi: thành phần thứ nhất của $$X^{(2)}$$ | [Chương 04]({{ '/contents/vi/chapter04/' | relative_url }}), [03-03]({{ '/contents/vi/chapter03/03_03_Chuan_Ma_Tran_Va_So_Dieu_Kien/' | relative_url }}) |
| [Câu 5](#g4-6) | $$0.9667$$ | Jacobi: thành phần thứ hai của $$X^{(2)}$$ | [Chương 04]({{ '/contents/vi/chapter04/' | relative_url }}) |
| [Câu 6](#g4-6) | $$0.0417$$ | Jacobi: cận sai số hậu nghiệm | [Chương 04]({{ '/contents/vi/chapter04/' | relative_url }}), [02-02]({{ '/contents/vi/chapter02/02_02_Lap_Diem_Bat_Dong/' | relative_url }}) |
| [Câu 7](#g7-9) | $$-3$$ | Spline bậc ba tự nhiên: $$M_1=S''(1)$$ | [Chương 06]({{ '/contents/vi/chapter06/' | relative_url }}), [03-05]({{ '/contents/vi/chapter03/03_05_He_Ba_Duong_Cheo_Thuat_Toan_Thomas_Va_Ma_Tran_Dai/' | relative_url }}) |
| [Câu 8](#g7-9) | $$0.6875$$ | Spline: $$S(0.5)$$ | [Chương 06]({{ '/contents/vi/chapter06/' | relative_url }}) |
| [Câu 9](#g7-9) | $$1.1250$$ | Spline: $$S'(0.5)$$ | [Chương 06]({{ '/contents/vi/chapter06/' | relative_url }}) |
| [Câu 10](#g10-12) | $$0.2200$$ | Runge–Kutta bậc 4: $$K_2$$ | [Chương 08]({{ '/contents/vi/chapter08/' | relative_url }}) |
| [Câu 11](#g10-12) | $$0.2444$$ | Runge–Kutta bậc 4: $$K_4$$ | [Chương 08]({{ '/contents/vi/chapter08/' | relative_url }}) |
| [Câu 12](#g10-12) | $$1.2214$$ | Runge–Kutta bậc 4: $$y(0.2)$$ | [Chương 08]({{ '/contents/vi/chapter08/' | relative_url }}), [01-03]({{ '/contents/vi/chapter01/01_03_Sai_So_Chat_Cut_Va_Toc_Do_Hoi_Tu/' | relative_url }}) |
| [Câu 13](#g13-15) | $$0.0156$$ | Phương trình nhiệt, FTCS: $$\Delta t$$ | [Chương 09]({{ '/contents/vi/chapter09/' | relative_url }}) |
| [Câu 14](#g13-15) | $$0.1250$$ | FTCS: $$u(0.25,\Delta t)$$ | [Chương 09]({{ '/contents/vi/chapter09/' | relative_url }}), [03-05]({{ '/contents/vi/chapter03/03_05_He_Ba_Duong_Cheo_Thuat_Toan_Thomas_Va_Ma_Tran_Dai/' | relative_url }}) |
| [Câu 15](#g13-15) | $$0.1875$$ | FTCS: $$u(0.5,\Delta t)$$ | [Chương 09]({{ '/contents/vi/chapter09/' | relative_url }}), [03-05]({{ '/contents/vi/chapter03/03_05_He_Ba_Duong_Cheo_Thuat_Toan_Thomas_Va_Ma_Tran_Dai/' | relative_url }}) |

## 3. Lời giải ngắn gọn theo nhóm câu

Bấm vào tiêu đề nhóm để mở lời giải. Đề bài chi tiết xem ở ảnh gốc phía trên.

<details markdown="1" id="g1-3">
<summary>Câu 1–3: Newton cho $$x^2-3=0$$ <span class="exam-refs">— Bài học: <a href="{{ '/contents/vi/chapter02/02_03_Phuong_Phap_Newton_Raphson/' | relative_url }}">02-03</a>, <a href="{{ '/contents/vi/chapter02/02_02_Lap_Diem_Bat_Dong/' | relative_url }}">02-02</a></span></summary>

Với $$f(x)=x^2-3$$, công thức Newton ([02-03]({{ '/contents/vi/chapter02/02_03_Phuong_Phap_Newton_Raphson/' | relative_url }})) rút gọn thành $$x_{n+1}=\dfrac{1}{2}\left(x_n+\dfrac{3}{x_n}\right)$$, $$x_0=2$$.

- **Câu 1 ($$1.7500$$):** $$x_1=\dfrac{1}{2}\left(2+\dfrac{3}{2}\right)=\dfrac{7}{4}=1.75$$.
- **Câu 2 ($$1.7321$$):** $$x_2=\dfrac{1}{2}\left(\dfrac{7}{4}+\dfrac{12}{7}\right)=\dfrac{97}{56}\approx 1.732143$$.
- **Câu 3 ($$0.0179$$):** Dùng giá trị chính xác: $$\lvert x_2-x_1\rvert=\left\lvert\dfrac{97}{56}-\dfrac{7}{4}\right\rvert=\dfrac{1}{56}\approx 0.017857$$. Đây là sai số giữa hai bước lặp liên tiếp, đại lượng dùng trong điều kiện dừng ([02-02]({{ '/contents/vi/chapter02/02_02_Lap_Diem_Bat_Dong/' | relative_url }})).

</details>

<details markdown="1" id="g4-6">
<summary>Câu 4–6: Lặp Jacobi và cận sai số hậu nghiệm <span class="exam-refs">— Bài học: <a href="{{ '/contents/vi/chapter04/' | relative_url }}">Chương 04</a>, <a href="{{ '/contents/vi/chapter02/02_02_Lap_Diem_Bat_Dong/' | relative_url }}">02-02</a>, <a href="{{ '/contents/vi/chapter03/03_03_Chuan_Ma_Tran_Va_So_Dieu_Kien/' | relative_url }}">03-03</a></span></summary>

Hệ $$6x-y=5$$, $$-x+5y=4$$ cho dạng lặp $$x=\dfrac{5+y}{6}$$, $$y=\dfrac{4+x}{5}$$, xuất phát từ $$X^{(0)}=(0,0)$$. Ma trận lặp Jacobi có $$q=\lVert B\rVert_\infty=\max\left\{\tfrac16,\tfrac15\right\}=\tfrac15$$ ([03-03]({{ '/contents/vi/chapter03/03_03_Chuan_Ma_Tran_Va_So_Dieu_Kien/' | relative_url }})).

- **Lần lặp 1:** $$X^{(1)}=\left(\tfrac56,\tfrac45\right)\approx(0.8333,\,0.8)$$.
- **Câu 4 ($$0.9667$$):** $$x^{(2)}=\dfrac{5+4/5}{6}=\dfrac{29}{30}\approx 0.966667$$.
- **Câu 5 ($$0.9667$$):** $$y^{(2)}=\dfrac{4+5/6}{5}=\dfrac{29}{30}\approx 0.966667$$.
- **Câu 6 ($$0.0417$$):** $$\lVert X^{(2)}-X^{(1)}\rVert_\infty=\max\left\{\left\lvert\tfrac{29}{30}-\tfrac56\right\rvert,\left\lvert\tfrac{29}{30}-\tfrac45\right\rvert\right\}=\max\left\{\tfrac{2}{15},\tfrac16\right\}=\tfrac16$$. Cận hậu nghiệm của ánh xạ co ([02-02]({{ '/contents/vi/chapter02/02_02_Lap_Diem_Bat_Dong/' | relative_url }})): $$\dfrac{q}{1-q}\lVert X^{(2)}-X^{(1)}\rVert_\infty=\dfrac{0.2}{0.8}\cdot\dfrac16=\dfrac{1}{24}\approx 0.041667$$. Nghiệm đúng là $$(1,1)$$, sai số thực $$\tfrac{1}{30}\approx 0.0333$$ nhỏ hơn cận này.

</details>

<details markdown="1" id="g7-9">
<summary>Câu 7–9: Spline bậc ba tự nhiên <span class="exam-refs">— Bài học: <a href="{{ '/contents/vi/chapter06/' | relative_url }}">Chương 06</a>, <a href="{{ '/contents/vi/chapter03/03_05_He_Ba_Duong_Cheo_Thuat_Toan_Thomas_Va_Ma_Tran_Dai/' | relative_url }}">03-05</a></span></summary>

Các nút $$(0,0)$$, $$(1,1)$$, $$(2,0)$$, $$h_0=h_1=1$$, điều kiện tự nhiên $$M_0=M_2=0$$. Hệ xác định $$M_j=S''(x_j)$$ là hệ ba đường chéo ([03-05]({{ '/contents/vi/chapter03/03_05_He_Ba_Duong_Cheo_Thuat_Toan_Thomas_Va_Ma_Tran_Dai/' | relative_url }})).

- **Câu 7 ($$-3$$):** Phương trình tại nút giữa: $$2(h_0+h_1)M_1=6\left(\dfrac{y_2-y_1}{h_1}-\dfrac{y_1-y_0}{h_0}\right)=6(-1-1)=-12$$, nên $$M_1=-3$$. Lời giải gốc dùng $$c_j=M_j/2$$, thu được $$c_1=-1.5$$ và $$M_1=2c_1=-3$$.
- **Câu 8 ($$0.6875$$):** Trên $$[0,1]$$: $$a_0=0$$, $$b_0=\dfrac{y_1-y_0}{h_0}-\dfrac{h_0}{3}(2c_0+c_1)=1-\dfrac13(-1.5)=1.5$$, $$d_0=\dfrac{c_1-c_0}{3h_0}=-0.5$$. Vậy $$S_0(x)=1.5x-0.5x^3$$ và $$S(0.5)=0.75-0.5\cdot 0.125=0.6875$$.
- **Câu 9 ($$1.1250$$):** $$S_0'(x)=1.5-1.5x^2$$, nên $$S'(0.5)=1.5-1.5\cdot 0.25=1.125$$.

</details>

<details markdown="1" id="g10-12">
<summary>Câu 10–12: Runge–Kutta bậc 4 cho $$y'=y$$ <span class="exam-refs">— Bài học: <a href="{{ '/contents/vi/chapter08/' | relative_url }}">Chương 08</a>, <a href="{{ '/contents/vi/chapter01/01_03_Sai_So_Chat_Cut_Va_Toc_Do_Hoi_Tu/' | relative_url }}">01-03</a></span></summary>

$$y'=f(t,y)=y$$, $$y(0)=1$$, $$h=0.2$$, với $$K_1=hf(t_0,y_0)$$, $$K_2=hf\!\left(t_0+\tfrac h2,\,y_0+\tfrac{K_1}{2}\right)$$, $$K_3=hf\!\left(t_0+\tfrac h2,\,y_0+\tfrac{K_2}{2}\right)$$, $$K_4=hf(t_0+h,\,y_0+K_3)$$.

- $$K_1=0.2\cdot 1=0.2$$.
- **Câu 10 ($$0.2200$$):** $$K_2=0.2\left(1+\tfrac{0.2}{2}\right)=0.2\cdot 1.1=0.22$$.
- $$K_3=0.2\left(1+\tfrac{0.22}{2}\right)=0.2\cdot 1.11=0.222$$.
- **Câu 11 ($$0.2444$$):** $$K_4=0.2\,(1+0.222)=0.2\cdot 1.222=0.2444$$.
- **Câu 12 ($$1.2214$$):** $$y(0.2)\approx y_0+\dfrac{1}{6}(K_1+2K_2+2K_3+K_4)=1+\dfrac{0.2+0.44+0.444+0.2444}{6}=1.2214$$. Giá trị đúng $$e^{0.2}\approx 1.221403$$, sai số khoảng $$2.8\cdot 10^{-6}$$ ([01-03]({{ '/contents/vi/chapter01/01_03_Sai_So_Chat_Cut_Va_Toc_Do_Hoi_Tu/' | relative_url }})).

</details>

<details markdown="1" id="g13-15">
<summary>Câu 13–15: Phương trình nhiệt, sai phân hiện FTCS <span class="exam-refs">— Bài học: <a href="{{ '/contents/vi/chapter09/' | relative_url }}">Chương 09</a>, <a href="{{ '/contents/vi/chapter03/03_05_He_Ba_Duong_Cheo_Thuat_Toan_Thomas_Va_Ma_Tran_Dai/' | relative_url }}">03-05</a></span></summary>

$$u_t=2u_{xx}$$ trên $$0<x<1$$, $$u(0,t)=u(1,t)=0$$, $$u(x,0)=x(1-x)$$, $$\Delta x=0.25$$, $$\lambda=\dfrac{2\Delta t}{(\Delta x)^2}=0.5$$. Sơ đồ hiện: $$u_i^{n+1}=\lambda u_{i-1}^n+(1-2\lambda)u_i^n+\lambda u_{i+1}^n$$.

- **Câu 13 ($$0.0156$$):** $$\Delta t=\dfrac{\lambda(\Delta x)^2}{2}=\dfrac{0.5\cdot 0.0625}{2}=0.015625\approx 0.0156$$.
- **Lưới:** các nút trong $$x_1=0.25$$, $$x_2=0.5$$, $$x_3=0.75$$, $$U^{(0)}=(0.1875,\,0.25,\,0.1875)^{\mathsf T}$$. Với $$\lambda=0.5$$, $$U^{(1)}=A U^{(0)}$$ trong đó $$A$$ là ma trận ba đường chéo ([03-05]({{ '/contents/vi/chapter03/03_05_He_Ba_Duong_Cheo_Thuat_Toan_Thomas_Va_Ma_Tran_Dai/' | relative_url }})) có đường chéo chính $$0$$ và hai đường chéo phụ $$0.5$$.
- **Câu 14 ($$0.1250$$):** $$u(0.25,\Delta t)=0.5\cdot u(0.5,0)=0.5\cdot 0.25=0.125$$.
- **Câu 15 ($$0.1875$$):** $$u(0.5,\Delta t)=0.5\cdot 0.1875+0.5\cdot 0.1875=0.1875$$.

</details>

</div>
