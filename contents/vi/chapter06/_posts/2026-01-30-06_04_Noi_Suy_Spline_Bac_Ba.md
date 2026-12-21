---
layout: post
title: "Nội suy Spline bậc ba (Cubic Spline)"
chapter: '06'
order: 4
lang: vi
categories:
- chapter06
lesson_type: required
excerpt: "Khắc phục hiện tượng Runge trên nút tùy ý bằng đa thức bậc ba từng khúc lớp C^2, hệ ba đường chéo giải trong O(n) và tính chất cực tiểu năng lượng uốn."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- phát biểu định nghĩa **Spline bậc ba** (trơn $$C^2$$ từng khúc) và đếm chính xác $$4n$$ ẩn cùng $$4n - 2$$ phương trình nội tại;
- phân biệt các điều kiện biên phổ biến (**Natural**, **Clamped**, và **Not-a-Knot** — mặc định của `scipy.interpolate.CubicSpline`);
- lập hệ tuyến tính **ba đường chéo chéo trội chặt** cho các đạo hàm bậc hai $$M_i = S''(x_i)$$ và giải trong $$O(n)$$ bằng thuật toán Thomas (Bài 3.5);
- nêu tính chất **cực tiểu hóa năng lượng uốn** $$\int_a^b (S''(x))^2 dx$$ của Natural Cubic Spline và sai số hội tụ $$O(h^4)$$.

</div>

## 1. Bài toán mở đầu

Trong thực tế, bạn thường không được phép chọn nút Chebyshev: bảng đo nhiệt độ theo giờ, quỹ đạo GPS theo giây hay biên dạng cánh máy bay cho trước một tập điểm cố định $$a = x_0 < x_1 < \dots < x_n = b$$. Nội suy đa thức toàn cục bậc $$n$$ sẽ bị dao động Runge (Bài 6.3), còn nối đoạn thẳng từng khúc ($$C^0$$) thì bị gãy góc tại mọi nút (đạo hàm nhảy bậc, gia tốc vô cực!).

Cách của thợ vẽ tàu thủy ngày xưa là uốn một thanh gỗ mỏng đàn hồi (**spline**) đi qua các chốt định vị: theo vật lý, thanh gỗ tự tìm hình dạng có **năng lượng uốn $$\int (y'')^2 dx$$ nhỏ nhất**. Kỳ diệu thay, lời giải toán học chính xác của bài toán biến phân đó chính là **Spline bậc ba tự nhiên** — mỗi đoạn là một đa thức bậc 3, ghép mượt tới tận đạo hàm bậc 2 ($$C^2$$), không bao giờ bị hiện tượng Runge và tính xong trong đúng $$O(n)$$ phép toán!

## 2. Trực giác và Khám phá

Trên mỗi khoảng con $$[x_i, x_{i+1}]$$ (độ dài $$h_i = x_{i+1} - x_i$$, với $$i = 0, \dots, n - 1$$), ta dùng một đa thức bậc ba $$S_i(x)$$. Có $$n$$ đoạn nên có tổng cộng $$4n$$ hệ số cần xác định. Ta áp đặt:

1. **Nội suy tại hai đầu mỗi đoạn:** $$S_i(x_i) = y_i$$ và $$S_i(x_{i+1}) = y_{i+1}$$ ($$2n$$ phương trình);
2. **Liên tục đạo hàm bậc 1 ($$C^1$$) tại $$n - 1$$ nút trong:** $$S'_{i-1}(x_i) = S'_i(x_i)$$ ($$n - 1$$ phương trình);
3. **Liên tục đạo hàm bậc 2 ($$C^2$$) tại $$n - 1$$ nút trong:** $$S''_{i-1}(x_i) = S''_i(x_i)$$ ($$n - 1$$ phương trình).

Tổng cộng đã có $$4n - 2$$ phương trình! Ta còn đúng **2 bậc tự do** để chọn 2 điều kiện biên tại $$a = x_0$$ và $$b = x_n$$:
- **Natural (Tự nhiên):** $$S''(x_0) = S''(x_n) = 0$$ (hai đầu thanh đàn hồi để thả tự do, không có mô-men uốn).
- **Clamped (Ngàm chặt):** Cho trước đạo hàm $$S'(x_0) = f'(a), \; S'(x_n) = f'(b)$$ (đạt độ chính xác $$O(h^4)$$ đều tới sát biên!).
- **Not-a-Knot (Mặc định trong SciPy/MATLAB):** Ép đạo hàm bậc 3 liên tục tại $$x_1$$ và $$x_{n-1}$$ (không cần biết $$f'$$ ở biên nhưng vẫn giữ sai số $$O(h^4)$$ tốt hơn Natural!).

## 3. Định nghĩa và Kết quả chính

### Hệ phương trình ba đường chéo theo đạo hàm bậc hai $$M_i = S''(x_i)$$
Đặt $$M_i = S''(x_i)$$ ($$i = 0, \dots, n$$). Vì $$S_i''(x)$$ tuyến tính trên $$[x_i, x_{i+1}]$$, tích phân hai lần và gắn điều kiện $$S_i(x_i) = y_i, S_i(x_{i+1}) = y_{i+1}$$ cho công thức tường minh:

$$S_i(x) = \frac{M_i}{6 h_i}(x_{i+1} - x)^3 + \frac{M_{i+1}}{6 h_i}(x - x_i)^3 + \left(\frac{y_i}{h_i} - \frac{M_i h_i}{6}\right)(x_{i+1} - x) + \left(\frac{y_{i+1}}{h_i} - \frac{M_{i+1} h_i}{6}\right)(x - x_i).$$

Điều kiện liên tục $$S'_{i-1}(x_i) = S'_i(x_i)$$ tại mỗi nút trong $$i = 1, \dots, n - 1$$ cho ra hệ **ba đường chéo**:

$$h_{i-1} M_{i-1} + 2(h_{i-1} + h_i) M_i + h_i M_{i+1} = 6 \left( \frac{y_{i+1} - y_i}{h_i} - \frac{y_i - y_{i-1}}{h_{i-1}} \right).$$

Nhìn vào hệ số trên hàng $$i$$: $$2(h_{i-1} + h_i) > h_{i-1} + h_i$$! Ma trận luôn **chéo trội chặt** (Định lý 3.6), nên có nghiệm duy nhất và giải ổn định tuyệt đối trong $$O(n)$$ bằng thuật toán Thomas!

### Định lý 6.6 (Tính chất Holladay — Cực tiểu hóa năng lượng uốn)
Trong tất cả các hàm $$g \in C^2([a, b])$$ nội suy bộ điểm $$(x_0, y_0), \dots, (x_n, y_n)$$, Spline bậc ba tự nhiên $$S$$ là hàm **duy nhất** cực tiểu hóa năng lượng uốn:

$$\int_a^b \bigl(S''(x)\bigr)^2 \, dx \le \int_a^b \bigl(g''(x)\bigr)^2 \, dx.$$

Hơn nữa, với $$f \in C^4([a, b])$$ và bước lưới đều $$h$$, Clamped và Not-a-Knot Cubic Spline đạt sai số hội tụ bậc bốn:

$$\max_{x \in [a, b]} \lvert f(x) - S(x) \rvert \le \frac{5}{384} h^4 \max_{x \in [a, b]} \lvert f^{(4)}(x) \rvert.$$

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 6.6: Tìm Natural Cubic Spline qua 3 điểm $$(0, 0), (1, 1), (2, 0)$$
Ở đây $$n = 2, \; h_0 = h_1 = 1$$. Điều kiện tự nhiên cho $$M_0 = M_2 = 0$$. Ta chỉ còn đúng **1 phương trình** cho $$M_1$$:

$$1 \cdot M_0 + 2(1 + 1) M_1 + 1 \cdot M_2 = 6 \left( \frac{0 - 1}{1} - \frac{1 - 0}{1} \right) \implies 4 M_1 = -12 \implies M_1 = -3.$$

Thay vào công thức $$S_i(x)$$:
- Trên $$[0, 1]$$: $$S_0(x) = -\frac{1}{2} x^3 + \frac{3}{2} x$$.
- Trên $$[1, 2]$$: $$S_1(x) = -\frac{1}{2}(2 - x)^3 + \frac{3}{2}(2 - x)$$.

Kiểm tra nhanh tại $$x = 1$$: $$S_0(1) = S_1(1) = 1$$, $$S_0'(1) = S_1'(1) = 0$$, $$S_0''(1) = S_1''(1) = -3$$, và $$S_0''(0) = S_1''(2) = 0$$!

### Ví dụ 6.7: So sánh Cubic Spline trên hàm Runge bằng Python

```python
import numpy as np
from scipy.interpolate import CubicSpline

f = lambda x: 1.0 / (1.0 + 25.0 * x**2)
x_eq = np.linspace(-1, 1, 15)  # 15 nút cách đều (n=14)
cs = CubicSpline(x_eq, f(x_eq), bc_type="not-a-knot")

xs = np.linspace(-1, 1, 2001)
print(f"CubicSpline (15 equispaced nodes) max error = {np.max(np.abs(f(xs) - cs(xs))):.4e}")
# ~1.67e-2 (vs 7.19 cho đa thức toàn cục!)
```

## 5. Ứng dụng

1. **Thiết kế CAD/CAM và quy hoạch quỹ đạo robot.** Chuyển động mượt $$C^2$$ đảm bảo gia tốc liên tục (tránh giật cơ khí — jerk hữu hạn) khi robot di chuyển qua các điểm mốc (waypoints).
2. **Xây dựng đường cong lãi suất (Yield Curve) trong tài chính định lượng.** Ngân hàng trung ương và quỹ đầu tư dùng Cubic Spline để nội suy lãi suất kỳ hạn từ các mốc trái phiếu rời rạc (1 năm, 2 năm, 5 năm, 10 năm, 30 năm).

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Tìm Natural Cubic Spline đi qua 3 điểm $$(0, 1), (1, 2), (2, 5)$$ và kiểm tra $$C^2$$ tại $$x = 1$$.
2. Cho $$n = 100$$ nút. Hệ phương trình cho $$M_1, \dots, M_{99}$$ của Natural Cubic Spline có kích thước bao nhiêu và giải trong xấp xỉ bao nhiêu phép toán bằng thuật toán Thomas?

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$4 M_1 = 6(3 - 1) = 12 \implies M_1 = 3$$, $$M_0 = M_2 = 0$$. Trên $$[0, 1]$$: $$S_0(x) = \frac{1}{2}x^3 + \frac{1}{2}x + 1$$; trên $$[1, 2]$$: $$S_1(x) = \frac{1}{2}(2-x)^3 + \frac{7}{2}x - 2$$ (tại $$x = 1$$: giá trị $$2$$, đạo hàm 1 bằng $$2$$, đạo hàm 2 bằng $$3$$).
2. Hệ ba đường chéo kích thước $$99 \times 99$$, giải trong $$\approx 8 \times 99 \approx 800$$ flops.

</details>

### Bậc 2: Hiểu khái niệm
3. Vì sao trên một đa thức bậc 3 $$f(x) = x^3$$ trên $$[0, 2]$$, Natural Cubic Spline **không** tái tạo chính xác $$f(x)$$, trong khi Not-a-Knot Cubic Spline lại tái tạo **chính xác tuyệt đối**?
4. Tại sao thay đổi tung độ $$y_k$$ tại một nút duy nhất trong Cubic Spline chỉ ảnh hưởng mạnh cục bộ quanh $$x_k$$ và tắt rất nhanh khi ra xa, trái ngược với nội suy đa thức toàn cục?

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

3. Natural ép $$S''(0) = S''(2) = 0$$, mâu thuẫn với $$f''(2) = 12 \ne 0$$! Ngược lại, Not-a-Knot ép đạo hàm bậc 3 liên tục nên tự động nhận ra toàn bộ hàm là một đa thức bậc 3 duy nhất.
4. Vì nghịch đảo của ma trận ba đường chéo chéo trội chặt có phần tử $$A^{-1}_{ij}$$ suy giảm theo hàm mũ theo khoảng cách $$\lvert i - j \rvert$$.

</details>

### Bậc 3: Phân tích và Chứng minh
5. Chứng minh Định lý 6.6 (Holladay): đặt $$e(x) = g(x) - S(x)$$, dùng tích phân từng phần chứng minh $$\int_a^b S''(x) e''(x) \, dx = 0$$, rồi khai triển $$\int_a^b (g'')^2 = \int_a^b (S'')^2 + \int_a^b (e'')^2$$.
6. Chứng minh nếu bước lưới đều $$h_i = h$$, hệ ba đường chéo cho Natural Cubic Spline có số điều kiện $$\kappa_\infty \le 3$$ (độc lập với $$n$$!).

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

5. Tích phân từng phần trên từng đoạn $$[x_i, x_{i+1}]$$: $$\int_{x_i}^{x_{i+1}} S'' e'' dx = [S'' e']_{x_i}^{x_{i+1}} - \int_{x_i}^{x_{i+1}} S''' e' dx$$. Tổng các số hạng biên triệt tiêu nhờ $$S''$$ và $$e'$$ liên tục tại nút trong và $$S''(a) = S''(b) = 0$$; còn $$S'''$$ là hằng số trên mỗi đoạn nên $$\int_{x_i}^{x_{i+1}} e' dx = e(x_{i+1}) - e(x_i) = 0 - 0 = 0$$!
6. Chuẩn hóa chia cho $$h$$: ma trận có đường chéo $$4$$ và hai đường chéo phụ $$1$$. Ta có $$\lVert A \rVert_\infty = 6$$ và vì $$A = 4I + B$$ với $$\lVert B \rVert_\infty = 2$$, $$\lVert A^{-1} \rVert_\infty \le \frac{1}{4 - 2} = \frac{1}{2}$$, suy ra $$\kappa_\infty(A) \le 6 \cdot \frac{1}{2} = 3$$!

</details>

### Bậc 4: So sánh và Tư duy phản biện
7. Khi dữ liệu đo có **nhiễu ngẫu nhiên lớn**, tại sao không nên dùng Cubic Spline nội suy mà nên dùng **Smoothing Spline** hoặc **B-Spline bình phương tối thiểu**?

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

7. Spline nội suy bị ép đi qua chính xác mọi điểm nhiễu nên sẽ uốn éo theo nhiễu. Smoothing Spline cực tiểu hóa $$\sum (y_i - S(x_i))^2 + \lambda \int (S''(x))^2 dx$$ để cân bằng giữa độ khớp dữ liệu và độ mượt.

</details>

### Bậc 5: Khám phá mở rộng
8. Viết script Python kiểm chứng bậc hội tụ $$O(h^4)$$ của `CubicSpline` (so sánh `natural` vs `not-a-knot` vs `clamped`) trên hàm $$f(x) = e^x \sin(2x)$$ trên $$[0, 2]$$ với $$n = 10, 20, 40, 80$$.

## Tóm tắt
- Spline bậc ba ghép các đa thức bậc 3 từng khúc trơn $$C^2$$, miễn nhiễm hoàn toàn với hiện tượng Runge trên mọi lưới nút tùy ý.
- Tìm các đạo hàm bậc hai $$M_i$$ dẫn đến hệ ba đường chéo chéo trội chặt giải trong $$O(n)$$ flops với $$\kappa_\infty \le 3$$.
- Natural Cubic Spline cực tiểu hóa năng lượng uốn $$\int (S'')^2 dx$$; Not-a-Knot và Clamped đạt sai số $$O(h^4)$$ đồng đều tới tận biên.
