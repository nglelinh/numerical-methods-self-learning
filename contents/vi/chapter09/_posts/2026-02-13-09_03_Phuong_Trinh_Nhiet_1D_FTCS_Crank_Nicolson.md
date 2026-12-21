---
layout: post
title: "Phương trình nhiệt 1D: FTCS, Crank–Nicolson và ổn định Von Neumann"
chapter: '09'
order: 3
lang: vi
categories:
- chapter09
lesson_type: required
excerpt: "Phân loại PDE (parabolic, hyperbolic, elliptic), lược đồ hiện FTCS và giới hạn khắt khe r <= 1/2, phân tích ổn định Von Neumann, và lược đồ Crank–Nicolson ổn định vô điều kiện bậc hai."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Phân biệt ba họ phương trình đạo hàm riêng (PDE) tuyến tính cấp hai: **parabolic** (truyền nhiệt), **hyperbolic** (truyền sóng), và **elliptic** (Laplace/Poisson).
- Thiết lập lược đồ hiện **FTCS** (Forward-Time Central-Space) và chứng minh điều kiện ổn định $$r = \frac{\alpha \Delta t}{(\Delta x)^2} \le \frac{1}{2}$$ bằng **phân tích ổn định Von Neumann**.
- Cài đặt lược đồ ẩn **Crank–Nicolson** ($$O(\Delta t^2 + \Delta x^2)$$, ổn định vô điều kiện) giải hệ ba đường chéo trong $$O(N)$$ ở mỗi bước thời gian.
- Phát biểu Định lý tương đương Lax cho bài toán tiến hóa tuyến tính (tương thích + ổn định $$\iff$$ hội tụ).

</div>

## 1. Bài toán mở đầu

Một thanh kim loại dài $$L = 1$$ có hệ số khuếch tán nhiệt $$\alpha > 0$$, nhiệt độ ban đầu $$u(x, 0) = u_0(x)$$ và hai đầu giữ ở $$0^\circ\text{C}$$. Sự tiến hóa của nhiệt độ $$u(x, t)$$ tuân theo **phương trình nhiệt 1D** (một PDE parabolic):

$$\frac{\partial u}{\partial t} = \alpha \frac{\partial^2 u}{\partial x^2}, \qquad x \in (0, 1), \; t > 0, \qquad u(0, t) = u(1, t) = 0.$$

Rời rạc hóa không gian bằng lưới $$\Delta x = 1/N$$ và thời gian bằng bước $$\Delta t$$, cách đơn giản nhất là dùng sai phân tiến theo thời gian và sai phân trung tâm theo không gian (lược đồ **FTCS**):

$$u_j^{n+1} = u_j^n + r \left(u_{j-1}^n - 2 u_j^n + u_{j+1}^n\right), \qquad r = \frac{\alpha \Delta t}{(\Delta x)^2}.$$

Một cú sốc lập tức xuất hiện khi chạy thử: với $$r = 0.49$$, nghiệm mượt mà tắt dần đúng như vật lý. Nhưng chỉ cần nhích nhẹ lên $$r = 0.51$$, sau 30 bước thời gian nghiệm biến thành những gai răng cưa đổi dấu bùng nổ lên $$10^{12}$$! Tệ hơn nữa, điều kiện $$r \le 1/2$$ nghĩa là $$\Delta t \le \frac{(\Delta x)^2}{2\alpha}$$: muốn chia mịn không gian 10 lần ($$\Delta x / 10$$), bạn phải giảm bước thời gian **100 lần** (tăng tổng chi phí tính toán lên **1.000 lần**)! Làm sao phá vỡ gông cùm $$\Delta t \propto (\Delta x)^2$$ đó?

## 2. Trực giác và khám phá

Nhìn lại công thức FTCS viết dưới dạng trung bình có trọng số:

$$u_j^{n+1} = r u_{j-1}^n + (1 - 2r) u_j^n + r u_{j+1}^n.$$

Khi $$0 < r \le 1/2$$, cả ba trọng số $$r, 1-2r, r$$ đều **không âm** và có tổng bằng $$1$$! Khi đó $$u_j^{n+1}$$ là trung bình lồi của ba điểm lân cận ở bước trước, nên nghiệm số thỏa mãn **nguyên lý cực đại rời rạc** (nhiệt độ cực đại không bao giờ tăng lên) và không thể bùng nổ. Khi $$r > 1/2$$, trọng số giữa $$1 - 2r$$ trở thành **âm**: nếu có một sóng răng cưa cực ngắn $$(-1)^j$$, ở bước tiếp theo nó bị nhân với $$1 - 4r < -1$$, đảo dấu và phóng đại theo hàm mũ!

Dưới góc nhìn Chương 8 (Method of Lines), rời rạc hóa không gian biến phương trình nhiệt thành hệ ODE tuyến tính $$U'(t) = \frac{\alpha}{(\Delta x)^2} L U(t)$$, trong đó ma trận $$L$$ có trị riêng âm lớn nhất cỡ $$-4/(\Delta x)^2$$—một **hệ ODE cực cứng**! Vì FTCS chính là Euler hiện, nó bị trói bởi $$\Delta t \le 2 / \lvert \lambda_{\max} \rvert = (\Delta x)^2 / (2\alpha)$$. Chỉ cần thay Euler hiện bằng **Euler ẩn (BTCS)** hoặc **quy tắc hình thang (Crank–Nicolson)**, hệ trở nên **ổn định vô điều kiện** với mọi $$\Delta t > 0$$!

## 3. Định nghĩa hình thức và kết quả chính

**Định lý 3.1 (Phân tích ổn định Von Neumann).** Để kiểm tra sự tăng trưởng của mọi thành phần tần số không gian, ta thay nghiệm sóng Fourier thử $$u_j^n = G^n e^{i k j \Delta x}$$ (với số sóng $$k$$ và đặt $$\theta = k \Delta x \in [-\pi, \pi]$$) vào lược đồ sai phân. Đại lượng $$G(\theta)$$ được gọi là **hệ số khuếch đại** (amplification factor). Điều kiện ổn định Von Neumann là:

$$\lvert G(\theta) \rvert \le 1 \qquad \forall \theta \in [-\pi, \pi].$$

Áp dụng cho ba lược đồ kinh điển của phương trình nhiệt 1D (đặt $$r = \frac{\alpha \Delta t}{(\Delta x)^2}$$):

1. **FTCS (hiện, bậc $$O(\Delta t + \Delta x^2)$$):**
   $$G(\theta) = 1 + r\left(e^{-i\theta} - 2 + e^{i\theta}\right) = 1 - 4r \sin^2\left(\frac{\theta}{2}\right).$$
   Để $$-1 \le 1 - 4r \sin^2(\theta/2) \le 1$$ với mọi $$\theta$$ (xấu nhất tại $$\theta = \pi$$, $$\sin^2(\pi/2) = 1$$), điều kiện cần và đủ là:
   $$r = \frac{\alpha \Delta t}{(\Delta x)^2} \le \frac{1}{2}.$$
2. **BTCS (Euler ẩn, bậc $$O(\Delta t + \Delta x^2)$$):**
   $$u_j^{n+1} - r\left(u_{j-1}^{n+1} - 2u_j^{n+1} + u_{j+1}^{n+1}\right) = u_j^n \implies G(\theta) = \frac{1}{1 + 4r \sin^2(\theta/2)}.$$
   Vì $$0 < G(\theta) \le 1$$ với mọi $$r > 0$$ và mọi $$\theta$$, BTCS **ổn định vô điều kiện**.
3. **Crank–Nicolson (ẩn, bậc $$O(\Delta t^2 + \Delta x^2)$$):** Lấy trung bình đạo hàm không gian ở bước $$n$$ và $$n+1$$:
   $$u_j^{n+1} - \frac{r}{2}\left(u_{j-1}^{n+1} - 2u_j^{n+1} + u_{j+1}^{n+1}\right) = u_j^n + \frac{r}{2}\left(u_{j-1}^n - 2u_j^n + u_{j+1}^n\right).$$
   Hệ số khuếch đại là:
   $$G(\theta) = \frac{1 - 2r \sin^2(\theta/2)}{1 + 2r \sin^2(\theta/2)}.$$
   Ta luôn có $$\lvert G(\theta) \rvert \le 1$$ với **mọi $$r > 0$$** (ổn định vô điều kiện), đồng thời đạt **bậc hai theo cả thời gian lẫn không gian**!

**Định lý 3.2 (Định lý tương đương Lax).** Đối với một bài toán tiến hóa PDE tuyến tính đặt đúng, một lược đồ sai phân tương thích là **hội tụ** (khi $$\Delta t, \Delta x \to 0$$) khi và chỉ khi nó **ổn định**.

*Lưu ý về chi phí Crank–Nicolson:* Ở mỗi bước thời gian, ta cần giải hệ tuyến tính ba đường chéo đối xứng xác định dương $$(I - \frac{r}{2} L) U^{n+1} = (I + \frac{r}{2} L) U^n$$. Vì ma trận hệ số không đổi theo thời gian, ta chỉ cần phân tích LU ba đường chéo **một lần duy nhất** rồi giải tiến/lùi trong $$O(N)$$ phép tính mỗi bước—rẻ ngang với FTCS nhưng cho phép chọn bước thời gian $$\Delta t \sim \Delta x$$ lớn hơn hàng trăm lần!

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Kiểm tra hệ số khuếch đại tại chế độ răng cưa $$\theta = \pi$$).** Tại $$\theta = \pi$$ ($$\sin^2(\pi/2) = 1$$):
- Với FTCS tại $$r = 0.51$$: $$G(\pi) = 1 - 4(0.51) = -1.04$$. Sau 100 bước, nhiễu tăng lên $$(-1.04)^{100} \approx 50.5$$; sau 1.000 bước tăng lên $$1.08 \times 10^{17}$$.
- Với Crank–Nicolson tại $$r = 10$$: $$G(\pi) = \frac{1 - 20}{1 + 20} = -\frac{19}{21} \approx -0.905$$. Tuy ổn định ($$\lvert G \rvert < 1$$), nhưng vì $$G(\pi)$$ gần $$-1$$, nếu điều kiện ban đầu $$u_0(x)$$ có bước nhảy gián đoạn (như thanh kim loại đột ngột chạm nguồn nóng), Crank–Nicolson có thể tạo dao động tắt chậm (tương tự quy tắc hình thang ở Bài 08_05). Trong thực tế kỹ sư thường chạy 2 bước nhỏ BTCS đầu tiên (làm mượt gián đoạn — Rannacher smoothing) rồi mới chuyển sang Crank–Nicolson!

**Ví dụ 4.2 (Lập hệ ma trận Crank–Nicolson cho $$N = 4$$, $$r = 1$$).** Với 3 nút trong $$u_1, u_2, u_3$$ và biên $$u_0 = u_4 = 0$$, vế trái là $$(I - \frac{1}{2} L)$$ với đường chéo chính $$1 + r = 2$$ và đường chéo phụ $$-r/2 = -0.5$$:

$$\begin{pmatrix} 2 & -0.5 & 0 \\ -0.5 & 2 & -0.5 \\ 0 & -0.5 & 2 \end{pmatrix} \begin{pmatrix} u_1^{n+1} \\ u_2^{n+1} \\ u_3^{n+1} \end{pmatrix} = \begin{pmatrix} 0 & 0.5 & 0 \\ 0.5 & 0 & 0.5 \\ 0 & 0.5 & 0 \end{pmatrix} \begin{pmatrix} u_1^n \\ u_2^n \\ u_3^n \end{pmatrix}.$$

## 5. Ứng dụng thực tế

- **Định giá quyền chọn tài chính (Phương trình Black–Scholes):** Sau phép đổi biến logarit giá tài sản, phương trình Black–Scholes biến đổi chính xác về phương trình nhiệt 1D chạy ngược thời gian. Lược đồ Crank–Nicolson (kèm Rannacher smoothing tại điểm gãy payoff $$\max(S - K, 0)$$) là tiêu chuẩn vàng trong ngân hàng đầu tư.
- **Mô phỏng khuếch tán nhiệt và bán dẫn:** Dự đoán phân bố nhiệt độ trong pin xe điện, chip vi xử lý và khuếch tán chất pha tạp trong chế tạo bán dẫn.

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Tính bước thời gian lớn nhất cho FTCS).** Giải phương trình nhiệt $$u_t = 0.02 u_{xx}$$ trên $$[0, 1]$$ bằng FTCS với $$N = 50$$ khoảng ($$\Delta x = 0.02$$). Bước thời gian $$\Delta t$$ lớn nhất để FTCS ổn định là bao nhiêu? Nếu tăng $$N = 100$$, $$\Delta t_{\max}$$ thay đổi thế nào?

<details markdown="1">
<summary>Lời giải gợi ý</summary>

$$\Delta t_{\max} = \frac{(\Delta x)^2}{2\alpha} = \frac{(0.02)^2}{2(0.02)} = 0.01$$. Khi tăng $$N = 100$$ ($$\Delta x = 0.01$$), $$\Delta t_{\max}$$ giảm 4 lần xuống $$0.0025$$.

</details>

**Bài tập 2 (Bậc 2 — Kiểm tra nguyên lý cực đại rời rạc của BTCS).** Chứng minh rằng với lược đồ BTCS $$(1 + 2r) u_j^{n+1} - r(u_{j-1}^{n+1} + u_{j+1}^{n+1}) = u_j^n$$ ($$r > 0$$) và biên $$0$$, ta luôn có $$\max_j \lvert u_j^{n+1} \rvert \le \max_j \lvert u_j^n \rvert$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Gọi $$m$$ là chỉ số đạt cực đại $$\lvert u_m^{n+1} \rvert = \max_j \lvert u_j^{n+1} \rvert$$. Áp dụng bất đẳng thức tam giác cho phương trình tại $$m$$:

$$(1 + 2r)\lvert u_m^{n+1} \rvert \le \lvert u_m^n \rvert + r\lvert u_{m-1}^{n+1} \rvert + r\lvert u_{m+1}^{n+1} \rvert \le \lvert u_m^n \rvert + 2r \lvert u_m^{n+1} \rvert.$$

Triệt tiêu $$2r\lvert u_m^{n+1} \rvert$$ ở hai vế cho $$\lvert u_m^{n+1} \rvert \le \lvert u_m^n \rvert \le \max_j \lvert u_j^n \rvert$$.

</details>

**Bài tập 3 (Bậc 3 — Phân tích Von Neumann cho lược đồ $$\theta$$-method).** Xét họ lược đồ tổng quát kết hợp trọng số $$\sigma \in [0, 1]$$ ($$\sigma = 0$$ là FTCS, $$\sigma = 1/2$$ là Crank–Nicolson, $$\sigma = 1$$ là BTCS):

$$\frac{u_j^{n+1} - u_j^n}{\Delta t} = \alpha \left[\sigma D_0^2 u_j^{n+1} + (1 - \sigma) D_0^2 u_j^n\right].$$

Chứng minh bằng Von Neumann rằng lược đồ ổn định vô điều kiện khi và chỉ khi $$\sigma \ge 1/2$$, còn khi $$0 \le \sigma < 1/2$$ điều kiện ổn định là $$r \le \frac{1}{2(1 - 2\sigma)}$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Đặt $$s = 4r \sin^2(\theta/2) \ge 0$$. Hệ số khuếch đại là $$G = \frac{1 - (1-\sigma) s}{1 + \sigma s}$$. Bất đẳng thức $$G \le 1$$ luôn đúng. Bất đẳng thức $$G \ge -1$$ tương đương $$1 - (1-\sigma)s \ge -1 - \sigma s \iff (1 - 2\sigma) s \le 2$$. Nếu $$\sigma \ge 1/2$$, vế trái $$\le 0 < 2$$ luôn đúng với mọi $$r > 0$$. Nếu $$\sigma < 1/2$$, xấu nhất tại $$s = 4r$$ cho $$4r(1 - 2\sigma) \le 2 \iff r \le \frac{1}{2(1 - 2\sigma)}$$.

</details>

**Bài tập 4 (Bậc 4 — Tính bậc chặt cụt $$O(\Delta t^2 + \Delta x^2)$$ của Crank–Nicolson).** Giải thích tại sao viết khai triển Taylor của phương trình Crank–Nicolson quanh điểm trung tâm $$(x_j, t_{n+1/2})$$ cho thấy sai số chặt cụt là $$O(\Delta t^2 + \Delta x^2)$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Quanh $$t_{n+1/2}$$: $$\frac{u^{n+1} - u^n}{\Delta t} = u_t(x_j, t_{n+1/2}) + O(\Delta t^2)$$ (sai phân trung tâm bước $$\Delta t/2$$), và $$\frac{1}{2}(D_0^2 u^{n+1} + D_0^2 u^n) = u_{xx}(x_j, t_{n+1/2}) + O(\Delta t^2 + \Delta x^2)$$. Do đó toàn bộ sai số chặt cụt là $$O(\Delta t^2 + \Delta x^2)$$.

</details>

**Bài tập 5 (Bậc 5 — Thí nghiệm FTCS vs. Crank–Nicolson).** Viết mã Python giải $$u_t = u_{xx}$$ trên $$[0, 1]$$ với $$u(x, 0) = \sin(\pi x)$$ và biên $$0$$ đến $$T = 0.5$$ (nghiệm đúng $$e^{-\pi^2 t} \sin(\pi x)$$). Chạy FTCS tại $$r = 0.49$$ và $$r = 0.51$$ để quan sát bùng nổ ổn định, rồi chạy Crank–Nicolson với $$r = 5$$ và kiểm chứng bậc hội tụ $$O(\Delta x^2)$$ khi giảm đôi lưới.

## Tóm tắt

- Phương trình nhiệt 1D là hình mẫu của PDE parabolic; rời rạc hóa không gian biến nó thành hệ ODE cứng có trị riêng cỡ $$-4\alpha/(\Delta x)^2$$.
- Phân tích ổn định Von Neumann thay sóng Fourier $$G^n e^{ikj\Delta x}$$ vào lược đồ và yêu cầu $$\lvert G(\theta) \rvert \le 1$$ với mọi $$\theta$$.
- FTCS chỉ ổn định khi $$r = \frac{\alpha \Delta t}{(\Delta x)^2} \le \frac{1}{2}$$; BTCS và Crank–Nicolson ổn định vô điều kiện với mọi $$r > 0$$.
- Crank–Nicolson đạt bậc hai theo cả thời gian và không gian $$O(\Delta t^2 + \Delta x^2)$$ với chi phí chỉ $$O(N)$$ mỗi bước nhờ hệ ba đường chéo.
