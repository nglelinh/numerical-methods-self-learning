---
layout: post
title: "Họ phương pháp Runge–Kutta: RK2, RK4 và bảng Butcher"
chapter: '08'
order: 2
lang: vi
categories:
- chapter08
lesson_type: required
excerpt: "Nâng bậc hội tụ mà không cần tính đạo hàm giải tích của f: phương pháp Heun, điểm giữa, RK4 cổ điển bậc 4, biểu diễn tổng quát bằng bảng Butcher và phân tích chi phí."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Thiết lập họ phương pháp Runge–Kutta bậc 2 (Heun, điểm giữa, Ralston) bằng cách khớp khai triển Taylor đến $$O(h^2)$$.
- Cài đặt và thực hành phương pháp Runge–Kutta cổ điển bậc 4 (RK4) cho phương trình và hệ phương trình vi phân thường.
- Đọc và viết một phương pháp Runge–Kutta hiện dưới dạng **bảng Butcher** (Butcher tableau) và kiểm tra điều kiện bậc thấp.
- So sánh hiệu quả thực tế giữa Euler hiện và RK4 theo tổng số lần đánh giá hàm $$f$$ để đạt cùng một độ chính xác.

</div>

## 1. Bài toán mở đầu

Trong Bài 08_01, để giải $$y' = y, \; y(0) = 1$$ tại $$t = 1$$ bằng phương pháp Euler hiện với bước $$h = 0.1$$ (10 lần đánh giá hàm $$f$$), sai số còn tới $$1.25 \times 10^{-1}$$. Muốn nâng độ chính xác bằng phương pháp chuỗi Taylor $$y_{n+1} = y_n + h y' + \frac{h^2}{2} y'' + \dots$$, ta lại phải tính tay các đạo hàm toàn phần $$y'' = f_t + f_y f$$, $$y''' = \dots$$—cực kỳ cồng kềnh với các hệ phi tuyến phức tạp.

Carl Runge (1895) và Wilhelm Kutta (1901) tìm ra một lối đi xuất sắc: đạt cùng độ chính xác của chuỗi Taylor bậc cao mà **chỉ cần đánh giá chính hàm $$f(t, y)$$ tại một vài điểm thử bên trong bước $$[t_n, t_{n+1}]$$**, hoàn toàn không cần đạo hàm riêng nào của $$f$$!

Kết quả gây ấn tượng ngay lập tức trên chính bài toán $$y' = y, \; y(0) = 1$$ tại $$t = 1$$:
- Với $$h = 0.5$$ (chỉ 2 bước, 8 lần đánh giá $$f$$): RK4 cho $$2.7173461914$$, sai số $$9.36 \times 10^{-4}$$—chính xác hơn Euler 10 bước tới hơn 130 lần!
- Với $$h = 0.1$$ (10 bước, 40 lần đánh giá $$f$$): RK4 cho $$2.7182797441$$, sai số tụt xuống $$2.08 \times 10^{-6}$$.

## 2. Trực giác và khám phá

Vì sao Euler hiện kém chính xác? Vì nó dùng độ dốc tại điểm đầu $$t_n$$ cho cả đoạn $$[t_n, t_{n+1}]$$, tương đương với việc xấp xỉ tích phân

$$y(t_{n+1}) - y(t_n) = \int_{t_n}^{t_{n+1}} f(t, y(t)) \, dt$$

bằng quy tắc hình chữ nhật trái $$O(h^2)$$ một bước! Nếu ta áp dụng tư duy của Chương 7—thay quy tắc hình chữ nhật trái bằng **quy tắc hình thang** hoặc **quy tắc Simpson**—ta sẽ thu được độ chính xác bậc cao hơn hẳn:
- Dùng **quy tắc hình thang** (trung bình độ dốc đầu và độ dốc ước lượng ở cuối bước bằng một bước Euler nháp) cho **phương pháp Heun (RK2)**: $$k_1 = f(t_n, y_n)$$, $$k_2 = f(t_n + h, y_n + h k_1)$$, $$y_{n+1} = y_n + \frac{h}{2}(k_1 + k_2)$$.
- Dùng **quy tắc điểm giữa** (đi nửa bước Euler nháp rồi lấy độ dốc tại trung điểm) cho **phương pháp điểm giữa hiện (RK2)**: $$k_2 = f(t_n + \frac{h}{2}, y_n + \frac{h}{2} k_1)$$, $$y_{n+1} = y_n + h k_2$$.
- Dùng **quy tắc Simpson 1/3** với hai ước lượng độ dốc độc lập tại trung điểm cho **RK4 cổ điển**: trọng số độ dốc là $$(1/6, 2/6, 2/6, 1/6)$$.

## 3. Định nghĩa hình thức và kết quả chính

**Định nghĩa 3.1 (Phương pháp Runge–Kutta hiện $$s$$ tầng và bảng Butcher).** Một phương pháp Runge–Kutta hiện $$s$$ tầng có dạng:

$$k_i = f\left(t_n + c_i h, \; y_n + h \sum_{j=1}^{i-1} a_{ij} k_j\right), \qquad i = 1, \dots, s,$$

$$y_{n+1} = y_n + h \sum_{i=1}^{s} b_i k_i.$$

Các hệ số được gom gọn trong **bảng Butcher**: ma trận tam giác dưới chặt $$A = (a_{ij})$$, vector nút thời gian $$c = (c_1, \dots, c_s)^T$$ (thường thỏa điều kiện tổng hàng $$c_i = \sum_{j=1}^{i-1} a_{ij}$$), và vector trọng số $$b = (b_1, \dots, b_s)^T$$.

**Định lý 3.2 (Điều kiện bậc cho RK2).** Một phương pháp RK hiện 2 tầng có dạng

$$k_1 = f(t_n, y_n), \qquad k_2 = f(t_n + c_2 h, y_n + a_{21} h k_1), \qquad y_{n+1} = y_n + h(b_1 k_1 + b_2 k_2)$$

đạt sai số toàn cục bậc 2 ($$O(h^2)$$) khi và chỉ khi:

$$b_1 + b_2 = 1, \qquad b_2 c_2 = \frac{1}{2}, \qquad b_2 a_{21} = \frac{1}{2}.$$

*Chứng minh.* Khai triển Taylor nghiệm đúng đến $$O(h^2)$$:

$$y(t_n + h) = y(t_n) + h f + \frac{h^2}{2}(f_t + f_y f) + O(h^3).$$

Khai triển Taylor hai biến cho $$k_2 = f + c_2 h f_t + a_{21} h f_y f + O(h^2)$$ rồi thay vào $$y_n + h(b_1 k_1 + b_2 k_2)$$:

$$y_{n+1} = y_n + h(b_1 + b_2) f + h^2 \left(b_2 c_2 f_t + b_2 a_{21} f_y f\right) + O(h^3).$$

So sánh hệ số của $$f$$, $$f_t$$, và $$f_y f$$ cho đúng ba điều kiện trên. Vì có 4 ẩn nhưng chỉ 3 phương trình, ta có một họ một tham số các phương pháp RK2:
- **Heun ($$c_2 = 1$$):** $$b_1 = b_2 = 1/2, \; a_{21} = 1$$.
- **Điểm giữa ($$c_2 = 1/2$$):** $$b_1 = 0, \; b_2 = 1, \; a_{21} = 1/2$$.
- **Ralston ($$c_2 = 2/3$$):** $$b_1 = 1/4, \; b_2 = 3/4, \; a_{21} = 2/3$$ (tối ưu chặn sai số bậc 3).

**Định nghĩa 3.3 (Phương pháp Runge–Kutta cổ điển bậc 4 — RK4).** Với 4 tầng đánh giá mỗi bước:

$$k_1 = f(t_n, y_n),$$

$$k_2 = f\left(t_n + \frac{h}{2}, \; y_n + \frac{h}{2} k_1\right),$$

$$k_3 = f\left(t_n + \frac{h}{2}, \; y_n + \frac{h}{2} k_2\right),$$

$$k_4 = f\left(t_n + h, \; y_n + h k_3\right),$$

$$y_{n+1} = y_n + \frac{h}{6}\left(k_1 + 2 k_2 + 2 k_3 + k_4\right).$$

RK4 có sai số chặt cụt địa phương $$\tau_n = O(h^4)$$ và sai số toàn cục $$O(h^4)$$. Khi $$f(t, y) = f(t)$$ chỉ phụ thuộc $$t$$, ta có $$k_2 = k_3 = f(t_n + h/2)$$ và RK4 rút gọn chính xác về quy tắc Simpson 1/3!

**Mệnh đề 3.4 (Rào cản Butcher — Butcher Barriers).** Với mọi bậc $$p \le 4$$, tồn tại phương pháp RK hiện $$s = p$$ tầng đạt bậc $$p$$. Tuy nhiên từ $$p = 5$$ trở đi, số tầng tối thiểu bắt buộc lớn hơn $$p$$: bậc 5 cần ít nhất $$s = 6$$ tầng, bậc 6 cần ít nhất $$s = 7$$ tầng, bậc 8 cần ít nhất $$s = 11$$ tầng. Đây là lý do RK4 trở thành điểm cân bằng vàng kinh điển giữa đơn giản và hiệu quả.

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (So sánh Euler hiện và RK4 trên $$y' = y, \; y(0) = 1$$ tại $$t = 1$$).** Nghiệm đúng $$e \approx 2.7182818285$$:

| Bước $$h$$ | Sai số Euler hiện | Sai số RK4 | Tỷ số giảm sai số RK4 |
| :--- | :--- | :--- | :--- |
| $$0.5$$ | $$4.68 \times 10^{-1}$$ | $$9.36 \times 10^{-4}$$ | — |
| $$0.25$$ | $$2.77 \times 10^{-1}$$ | $$7.19 \times 10^{-5}$$ | $$13.0$$ (tiệm cận $$2^4 = 16$$) |
| $$0.1$$ | $$1.25 \times 10^{-1}$$ | $$2.08 \times 10^{-6}$$ | $$34.5$$ (gần $$(2.5)^4 = 39.1$$) |

Ở cùng ngân sách 40 lần đánh giá hàm $$f$$, Euler hiện ($$h = 0.025$$) chỉ đạt sai số cỡ $$3.3 \times 10^{-2}$$, còn RK4 ($$h = 0.1$$) đạt $$2.08 \times 10^{-6}$$—chính xác hơn hơn **15.000 lần**!

**Ví dụ 4.2 (Tính một bước RK4 cho $$y' = y$$).** Với $$y_0 = 1$$ và bước $$h$$:
- $$k_1 = 1$$
- $$k_2 = 1 + \frac{h}{2}$$
- $$k_3 = 1 + \frac{h}{2} + \frac{h^2}{4}$$
- $$k_4 = 1 + h + \frac{h^2}{2} + \frac{h^3}{4}$$

Thay vào công thức cập nhật:

$$y_1 = 1 + \frac{h}{6}\left(6 + 3h + h^2 + \frac{h^3}{4}\right) = 1 + h + \frac{h^2}{2} + \frac{h^3}{6} + \frac{h^4}{24}.$$

RK4 tái tạo chính xác từng hệ số của chuỗi Taylor hàm $$e^h$$ đến tận bậc 4!

## 5. Ứng dụng thực tế

- **Mô phỏng quỹ đạo vũ trụ và cơ học cổ điển:** Khi không có tính cứng (stiffness), RK4 (và các phiên bản thích nghi RK45/DOPRI5 ở Bài 08_03) là lựa chọn mặc định để tích phân hệ phương trình Newton cho vệ tinh, cánh tay robot và tên lửa.
- **Mô hình dịch tễ (SIR/SEIR) và sinh học hệ thống:** Các hệ ODE phi tuyến trơn gồm vài đến vài chục biến trạng thái nồng độ/quần thể được giải nhanh chóng bằng RK4 với độ chính xác 6–10 chữ số.
- **Tích phân thời gian trong phương pháp đường (Method of Lines cho PDE):** Khi rời rạc hóa không gian của phương trình sóng hay phương trình truyền tải (Chương 9), ta thu được một hệ ODE lớn $$u'(t) = L u(t)$$ và thường đẩy tiến thời gian bằng RK4.

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Thực hành tay phương pháp Heun).** Giải gần đúng $$y(0.2)$$ cho $$y' = t + y, \; y(0) = 1$$ trong một bước $$h = 0.2$$ bằng phương pháp Heun (RK2) và so sánh với nghiệm đúng $$y(t) = 2e^t - t - 1$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

$$k_1 = f(0, 1) = 1$$. Điểm dự báo Euler: $$y_0 + h k_1 = 1.2$$. Độ dốc thứ hai: $$k_2 = f(0.2, 1.2) = 1.4$$. Cập nhật Heun:

$$y_1 = 1 + \frac{0.2}{2}(1 + 1.4) = 1.24.$$

Nghiệm đúng $$y(0.2) = 2e^{0.2} - 1.2 \approx 1.242806$$; sai số là $$2.81 \times 10^{-3}$$ (nhỏ hơn nhiều so với Euler hiện $$y_1 = 1.20$$, sai số $$4.28 \times 10^{-2}$$).

</details>

**Bài tập 2 (Bậc 2 — Kiểm tra bảng Butcher của phương pháp Ralston).** Kiểm tra xem phương pháp Ralston ($$c_2 = 2/3, \; a_{21} = 2/3, \; b_1 = 1/4, \; b_2 = 3/4$$) có thỏa mãn đủ ba điều kiện bậc 2 của Định lý 3.2 hay không.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

- $$b_1 + b_2 = 1/4 + 3/4 = 1$$ (thỏa mãn).
- $$b_2 c_2 = (3/4)(2/3) = 1/2$$ (thỏa mãn).
- $$b_2 a_{21} = (3/4)(2/3) = 1/2$$ (thỏa mãn).
Vậy Ralston là một phương pháp RK2 hợp lệ.

</details>

**Bài tập 3 (Bậc 3 — RK4 trên bài toán thử tuyến tính $$y' = \lambda y$$).** Chứng minh rằng với bài toán $$y' = \lambda y$$, một bước RK4 cho $$y_{n+1} = R(h\lambda) y_n$$ với đa thức ổn định

$$R(z) = 1 + z + \frac{z^2}{2} + \frac{z^3}{6} + \frac{z^4}{24}.$$

Từ đó kiểm tra xem tại $$z = -2.5$$ và $$z = -3.0$$, phương pháp RK4 ổn định hay bùng nổ.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Đặt $$z = h\lambda$$. Tính tuần tự: $$k_1 = \lambda y_n$$, $$k_2 = \lambda(1 + z/2) y_n$$, $$k_3 = \lambda(1 + z/2 + z^2/4) y_n$$, $$k_4 = \lambda(1 + z + z^2/2 + z^3/4) y_n$$. Thay vào $$y_n + \frac{h}{6}(k_1 + 2k_2 + 2k_3 + k_4)$$ cho đúng $$R(z)$$.
- Tại $$z = -2.5$$: $$R(-2.5) = 1 - 2.5 + 3.125 - 2.6042 + 1.6276 \approx 0.6484$$, có $$\lvert R \rvert < 1$$ (ổn định).
- Tại $$z = -3.0$$: $$R(-3.0) = 1 - 3 + 4.5 - 4.5 + 3.375 = 1.375 > 1$$ (không ổn định; biên thực của RK4 nằm tại $$z \approx -2.785$$).

</details>

**Bài tập 4 (Bậc 4 — Tính chất bất biến khi đổi chiều thời gian?).** Phương pháp RK4 có đối xứng theo thời gian không (tức chạy một bước tiến $$+h$$ rồi chạy một bước lùi $$-h$$ có quay lại đúng $$y_0$$ không)? Hãy kiểm chứng trên $$y' = y$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Với $$y' = y$$, một bước tiến $$+h$$ nhân $$y_0$$ với $$R(h) = 1 + h + \frac{h^2}{2} + \frac{h^3}{6} + \frac{h^4}{24}$$, một bước lùi $$-h$$ nhân tiếp với $$R(-h)$$. Tích hai hệ số là

$$R(h) R(-h) = 1 - \frac{h^6}{72} + \frac{h^8}{576} \neq 1.$$

Do đó RK4 không đối xứng thời gian (dù sai lệch rất nhỏ, bậc $$O(h^6)$$).

</details>

**Bài tập 5 (Bậc 5 — Mô phỏng hệ Lotka–Volterra).** Cài đặt Euler hiện, Heun (RK2) và RK4 trong Python để giải hệ thú ăn thịt – con mồi Lotka–Volterra:

$$x' = 1.1 x - 0.4 x y, \qquad y' = 0.1 x y - 0.4 y, \qquad x(0) = 10, \; y(0) = 10$$

trên $$[0, 50]$$ với $$h = 0.1$$. Vẽ quỹ đạo pha $$(x(t), y(t))$$ của cả ba phương pháp (nghiệm đúng là đường cong kín tuần hoàn) và nhận xét phương pháp nào giữ được vòng tuần hoàn kín ổn định nhất.

## Tóm tắt

- Họ phương pháp Runge–Kutta đạt bậc hội tụ cao mà không cần tính đạo hàm riêng của $$f$$, chỉ cần nhiều tầng đánh giá $$f$$ trong mỗi bước $$[t_n, t_{n+1}]$$.
- RK2 (Heun, điểm giữa, Ralston) dùng 2 tầng đạt bậc toàn cục $$O(h^2)$$; RK4 cổ điển dùng 4 tầng đạt bậc toàn cục $$O(h^4)$$.
- Bảng Butcher mô tả gọn mọi phương pháp Runge–Kutta thông qua ma trận $$A$$ và các vector $$b, c$$.
- Theo rào cản Butcher, $$p = 4$$ là bậc cao nhất còn đạt được bằng đúng $$s = p$$ tầng đánh giá hàm.
