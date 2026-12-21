---
layout: post
title: "Phương pháp đa bước Adams–Bashforth, Adams–Moulton và dự báo – hiệu chỉnh"
chapter: '08'
order: 4
lang: vi
categories:
- chapter08
lesson_type: required
excerpt: "Xây dựng các lược đồ đa bước tuyến tính bằng tích phân đa thức nội suy qua các điểm quá khứ, cặp dự báo–hiệu chỉnh PECE, và định lý tương đương Dahlquist (ổn định không + tương thích = hội tụ)."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Thiết lập công thức Adams–Bashforth (hiện) và Adams–Moulton (ẩn) bậc 2 đến 4 bằng cách tích phân đa thức nội suy trên các mốc quá khứ.
- Cài đặt thuật toán **dự báo – hiệu chỉnh** (Predictor–Corrector, PECE) kết hợp AB4 và AM4 để đạt bậc 4 chỉ với 2 lần đánh giá hàm $$f$$ mỗi bước.
- Kiểm tra điều kiện **ổn định không** (zero-stability / điều kiện gốc Dahlquist) và tính tương thích cho một phương pháp đa bước tuyến tính tổng quát.
- So sánh ưu nhược điểm giữa phương pháp một bước (Runge–Kutta) và phương pháp đa bước (Adams) trong tính toán quy mô lớn.

</div>

## 1. Bài toán mở đầu

Mỗi bước của RK4 đòi hỏi **4 lần đánh giá hàm $$f(t, y)$$**—rồi sau khi sang bước tiếp theo, nó vứt bỏ sạch sẽ mọi giá trị $$f(t_n, y_n)$$ vừa tính ở các bước trước. Nếu bài toán của bạn là mô phỏng động lực học phân tử hay cơ học thiên thể, nơi mỗi lần gọi $$f(t, y)$$ tốn hàng triệu phép tính lực tương tác, thì việc vứt bỏ lịch sử vừa tính là một sự lãng phí lớn.

Các **phương pháp đa bước tuyến tính** (Linear Multistep Methods, LMM) khai thác chính lịch sử $$f_n, f_{n-1}, \dots, f_{n-k+1}$$ đã lưu sẵn trong bộ nhớ để đạt bậc chính xác 4, 5 hay thậm chí cao hơn mà chỉ cần **1 hoặc 2 lần đánh giá hàm $$f$$ mỗi bước**! Tuy nhiên, sử dụng quá khứ đi kèm một cái giá tinh tế: nếu không thỏa mãn điều kiện **ổn định không** (zero-stability), các nghiệm ký sinh sẽ tự sinh ra và phá hủy nghiệm số ngay cả khi $$h \to 0$$.

## 2. Trực giác và khám phá

Xuất phát từ dạng tích phân chính xác của ODE trên $$[t_n, t_{n+1}]$$:

$$y(t_{n+1}) = y(t_n) + \int_{t_n}^{t_{n+1}} f(t, y(t)) \, dt.$$

Thay vì đánh giá $$f$$ ở các điểm giữa như Runge–Kutta, ta nội suy $$f(t, y(t))$$ bằng một đa thức $$P(t)$$ đi qua các giá trị $$f$$ đã biết:
- Nếu $$P(t)$$ chỉ đi qua các điểm quá khứ $$(t_n, f_n), (t_{n-1}, f_{n-1}), \dots, (t_{n-k+1}, f_{n-k+1})$$, ta phải **ngoại suy** đa thức sang đoạn $$[t_n, t_{n+1}]$$ rồi lấy tích phân—thu được họ **Adams–Bashforth hiện (AB$$k$$)**.
- Nếu $$P(t)$$ đi qua thêm cả điểm tương lai chưa biết $$(t_{n+1}, f_{n+1})$$, ta đang **nội suy** ngay trên đoạn $$[t_n, t_{n+1}]$$—thu được họ **Adams–Moulton ẩn (AM$$k$$)**. Vì nội suy chính xác hơn ngoại suy nhiều lần, AM bậc 4 có hằng số sai số nhỏ hơn AB bậc 4 tới **hơn 13 lần** và miền ổn định lớn hơn hẳn!

Để hưởng độ chính xác của AM ẩn mà không phải giải phương trình phi tuyến nặng nề bằng Newton ở mỗi bước, ta dùng chế độ **Dự báo – Hiệu chỉnh (PECE)**: dùng AB dự báo nhanh $$y_{n+1}^{(p)}$$ (**P**), đánh giá $$f_{n+1}^{(p)}$$ (**E**), thay vào công thức AM để hiệu chỉnh $$y_{n+1}$$ (**C**), rồi đánh giá lại $$f_{n+1}$$ (**E**) để lưu cho bước sau.

## 3. Định nghĩa hình thức và kết quả chính

**Định nghĩa 3.1 (Phương pháp đa bước tuyến tính $$k$$ bước).** Dạng tổng quát với bước đều $$h$$ là

$$\sum_{j=0}^{k} \alpha_j y_{n+j} = h \sum_{j=0}^{k} \beta_j f(t_{n+j}, y_{n+j}), \qquad \alpha_k = 1.$$

Phương pháp là **hiện** nếu $$\beta_k = 0$$ và **ẩn** nếu $$\beta_k \neq 0$$.

**Các công thức Adams kinh điển (với $$f_j = f(t_j, y_j)$$):**
- **AB2 (bậc 2, hiện):**
  $$y_{n+1} = y_n + \frac{h}{2}\left(3 f_n - f_{n-1}\right).$$
- **AB4 (bậc 4, hiện):**
  $$y_{n+1} = y_n + \frac{h}{24}\left(55 f_n - 59 f_{n-1} + 37 f_{n-2} - 9 f_{n-3}\right), \qquad \tau_n = \frac{251}{720} h^4 y^{(5)}(\xi).$$
- **AM2 (Quy tắc hình thang, bậc 2, ẩn):**
  $$y_{n+1} = y_n + \frac{h}{2}\left(f_{n+1} + f_n\right).$$
- **AM4 (3 bước, bậc 4, ẩn):**
  $$y_{n+1} = y_n + \frac{h}{24}\left(9 f_{n+1} + 19 f_n - 5 f_{n-1} + f_{n-2}\right), \qquad \tau_n = -\frac{19}{720} h^4 y^{(5)}(\xi).$$

**Định nghĩa 3.2 (Đa thức đặc trưng thứ nhất và điều kiện gốc Dahlquist).** Đặt đa thức đặc trưng thứ nhất và thứ hai:

$$\rho(z) = \sum_{j=0}^{k} \alpha_j z^j, \qquad \sigma(z) = \sum_{j=0}^{k} \beta_j z^j.$$

Phương pháp đa bước tuyến tính gọi là **ổn định không (zero-stable)** nếu mọi nghiệm $$z_i$$ của $$\rho(z) = 0$$ đều thỏa mãn $$\lvert z_i \rvert \le 1$$, và mọi nghiệm nằm trên đường tròn đơn vị ($$\lvert z_i \rvert = 1$$) đều là **nghiệm đơn**.

Phương pháp là **tương thích** (consistent, bậc $$\ge 1$$) khi và chỉ khi $$\rho(1) = 0$$ và $$\rho'(1) = \sigma(1)$$.

**Định lý 3.3 (Định lý tương đương Dahlquist).** Một phương pháp đa bước tuyến tính tương thích là **hội tụ** khi $$h \to 0$$ khi và chỉ khi nó **ổn định không**.

*Ý nghĩa thực tiễn:* Với mọi phương pháp họ Adams, $$\rho(z) = z^k - z^{k-1} = z^{k-1}(z - 1)$$ chỉ có các nghiệm $$z = 1$$ (đơn) và $$z = 0$$ (nằm hẳn trong đường tròn đơn vị), nên **mọi phương pháp Adams đều tự động ổn định không**! Ngược lại, một phương pháp ghép tùy tiện dù có bậc chặt cụt cao vẫn có thể sụp đổ hoàn toàn nếu $$\rho(z)$$ có nghiệm nằm ngoài đường tròn đơn vị.

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Thiết lập AB2 bằng tích phân đa thức tuyến tính).** Nội suy $$f(t)$$ qua hai điểm $$(t_{n-1}, f_{n-1})$$ và $$(t_n, f_n)$$:

$$P_1(t) = f_n + \frac{f_n - f_{n-1}}{h}(t - t_n).$$

Tích phân từ $$t_n$$ đến $$t_{n+1} = t_n + h$$ (đổi biến $$s = (t - t_n)/h \in [0, 1]$$):

$$\int_{t_n}^{t_{n+1}} P_1(t)\, dt = h \int_0^1 \left[f_n + (f_n - f_{n-1}) s\right] ds = h\left(f_n + \frac{1}{2}(f_n - f_{n-1})\right) = \frac{h}{2}(3 f_n - f_{n-1}).$$

**Ví dụ 4.2 (Cảnh báo về phương pháp bậc cao nhưng mất ổn định không).** Xét phương pháp 2 bước:

$$y_{n+2} + 4 y_{n+1} - 5 y_n = h\left(4 f_{n+1} + 2 f_n\right).$$

Kiểm tra khai triển Taylor cho thấy phương pháp này đạt tận bậc 3 ($$\tau_n = O(h^3)$$, vượt xa AB2!). Thế nhưng đa thức đặc trưng thứ nhất là

$$\rho(z) = z^2 + 4z - 5 = (z - 1)(z + 5),$$

có nghiệm $$z_2 = -5$$ với $$\lvert -5 \rvert = 5 > 1$$! Khi giải bài toán tầm thường $$y' = 0, \; y(0) = 1$$ với nhiễu làm tròn nhỏ nhất $$\varepsilon = 10^{-16}$$ ở $$y_1$$, nghiệm số sẽ chứa thành phần ký sinh $$\varepsilon (-5)^n$$, bùng nổ lên $$10^{10}$$ chỉ sau 37 bước dù $$h$$ nhỏ đến đâu!

**Ví dụ 4.3 (Khởi động phương pháp đa bước).** Để chạy AB4 từ $$n = 3$$, ta cần sẵn $$y_0, y_1, y_2, y_3$$. Trong thực tế, ta luôn dùng một phương pháp một bước cùng bậc (như RK4) để tính 3 bước đầu $$y_1, y_2, y_3$$, rồi mới chuyển sang vòng lặp AB4/AM4 PECE.

## 5. Ứng dụng thực tế

- **Mô phỏng quỹ đạo hành tinh dài hạn:** Các bộ giải đa bước bậc biến thiên (variable-order Adams–Bashforth–Moulton như `ode113` trong MATLAB hay bộ giải Adams trong SUNDIALS/CVODE) vượt trội hơn RK45 khi hàm lực $$f(t, y)$$ cực kỳ tốn kém và cần dung sai rất chặt ($$10^{-10}$$–$$10^{-13}$$).
- **Trạng thái hỗn hợp không cứng/cứng (LSODA):** Bộ giải nổi tiếng `LSODA` (có sẵn trong `scipy.integrate.solve_ivp`) tự động chuyển đổi giữa phương pháp **Adams** (khi bài toán không cứng) và phương pháp **BDF** (Bài 08_05, khi bài toán trở nên cứng).

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Thực hành tay AB2 và PECE).** Cho $$y' = y, \; y(0) = 1$$ với $$h = 0.1$$ và giả sử đã khởi động được $$y_1 = e^{0.1} \approx 1.105171$$. Tính $$y_2$$ bằng (a) AB2 và (b) cặp dự báo–hiệu chỉnh AB2–AM2 (PECE). So sánh với $$e^{0.2} \approx 1.221403$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Ta có $$f_0 = 1$$ và $$f_1 = 1.105171$$.
- (a) AB2: $$y_2^{(p)} = 1.105171 + 0.05(3 \cdot 1.105171 - 1) = 1.220947$$ (sai số $$4.56 \times 10^{-4}$$).
- (b) PECE (AM2): $$f_2^{(p)} = 1.220947$$, nên $$y_2 = 1.105171 + 0.05(1.105171 + 1.220947) = 1.221477$$ (sai số chỉ $$7.4 \times 10^{-5}$$).

</details>

**Bài tập 2 (Bậc 2 — Kiểm tra điều kiện ổn định không).** Xét phương pháp bước nhảy cóc (midpoint / leapfrog): $$y_{n+2} - y_n = 2h f_{n+1}$$. Tìm các nghiệm của $$\rho(z)$$, kiểm tra tính ổn định không và tính tương thích.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Ta có $$\rho(z) = z^2 - 1 = (z - 1)(z + 1)$$ và $$\sigma(z) = 2z$$. Hai nghiệm của $$\rho$$ là $$z_1 = 1$$ và $$z_2 = -1$$, đều có môđun bằng $$1$$ và đều là nghiệm đơn, nên phương pháp **ổn định không**. Hơn nữa $$\rho(1) = 0$$ và $$\rho'(1) = 2 = \sigma(1)$$, nên tương thích (và hội tụ bậc 2). (Tuy nhiên nghiệm $$z_2 = -1$$ làm phương pháp này yếu ổn định khi $$\lambda < 0$$.)

</details>

**Bài tập 3 (Bậc 3 — Thiết lập công thức AM3).** Dùng đa thức nội suy bậc 2 qua $$(t_{n-1}, f_{n-1}), (t_n, f_n), (t_{n+1}, f_{n+1})$$ để chứng minh công thức Adams–Moulton bậc 3:

$$y_{n+1} = y_n + \frac{h}{12}\left(5 f_{n+1} + 8 f_n - f_{n-1}\right).$$

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Đặt $$s = (t - t_n)/h$$, tích phân trên $$s \in [0, 1]$$ các đa thức cơ sở Lagrange ứng với nút $$-1, 0, 1$$:
- $$\int_0^1 \frac{s(s+1)}{2}\, ds = \frac{1}{2}(\frac{1}{3} + \frac{1}{2}) = \frac{5}{12}$$ (hệ số của $$f_{n+1}$$).
- $$\int_0^1 (1 - s^2)\, ds = 1 - \frac{1}{3} = \frac{2}{3} = \frac{8}{12}$$ (hệ số của $$f_n$$).
- $$\int_0^1 \frac{s(s-1)}{2}\, ds = \frac{1}{2}(\frac{1}{3} - \frac{1}{2}) = -\frac{1}{12}$$ (hệ số của $$f_{n-1}$$).

</details>

**Bài tập 4 (Bậc 4 — Ước lượng sai số địa phương từ cặp PECE).** Từ sai số chặt cụt của AB4 ($$\frac{251}{720} h^5 y^{(5)}$$) và AM4 ($$-\frac{19}{720} h^5 y^{(5)}$$), chứng minh rằng hiệu giữa nghiệm hiệu chỉnh và nghiệm dự báo cung cấp ước lượng sai số địa phương:

$$\lvert y(t_{n+1}) - y_{n+1} \rvert \approx \frac{19}{270} \lvert y_{n+1} - y_{n+1}^{(p)} \rvert.$$

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Ta có $$y(t_{n+1}) - y_{n+1}^{(p)} \approx \frac{251}{720} h^5 y^{(5)}$$ và $$y(t_{n+1}) - y_{n+1} \approx -\frac{19}{720} h^5 y^{(5)}$$. Trừ hai phương trình cho nhau: $$y_{n+1} - y_{n+1}^{(p)} \approx \frac{251 + 19}{720} h^5 y^{(5)} = \frac{270}{720} h^5 y^{(5)}$$. Chia lại thu được ước lượng $$\frac{19}{270} \lvert y_{n+1} - y_{n+1}^{(p)} \rvert$$.

</details>

**Bài tập 5 (Bậc 5 — So sánh tốc độ AB4–AM4 PECE với RK4).** Cài đặt thuật toán AB4–AM4 PECE (khởi động 3 bước đầu bằng RK4) trong Python để giải $$y' = -2 t y^2, \; y(0) = 1$$ trên $$[0, 5]$$ (nghiệm đúng $$y(t) = \frac{1}{1+t^2}$$). So sánh sai số cuối cùng theo **tổng số lần gọi hàm $$f$$** giữa RK4 và AB4–AM4 PECE.

## Tóm tắt

- Phương pháp đa bước tái sử dụng các giá trị $$f(t_j, y_j)$$ đã tính ở quá khứ để đạt bậc cao với chỉ 1–2 lần đánh giá hàm mỗi bước.
- Họ Adams–Bashforth (hiện) ngoại suy đa thức, còn Adams–Moulton (ẩn) nội suy trên $$[t_n, t_{n+1}]$$ nên có hằng số sai số nhỏ hơn nhiều lần.
- Chế độ dự báo–hiệu chỉnh (PECE) kết hợp tốc độ của AB với độ chính xác của AM mà không cần giải hệ phi tuyến.
- Theo định lý Dahlquist, một phương pháp đa bước tương thích hội tụ khi và chỉ khi nó ổn định không (mọi nghiệm của $$\rho(z)$$ nằm trong đĩa đơn vị đóng và đơn trên biên).
