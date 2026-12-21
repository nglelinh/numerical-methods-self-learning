---
layout: post
title: "Tìm nghiệm đa thức: lược đồ Horner, khử nghiệm và ma trận đồng hành"
chapter: '02'
order: 5
lang: vi
categories:
- chapter02
lesson_type: required
excerpt: "Tính đồng thời P(x) và P'(x) trong O(n) phép toán bằng lược đồ Horner, cạm bẫy khi khử nghiệm (deflation) và cách np.roots tìm nghiệm qua trị riêng ma trận đồng hành."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài này, người học có thể:

- cài đặt lược đồ Horner để tính đồng thời $$P(x_0)$$, $$P'(x_0)$$ và thương chia $$P(x)/(x - x_0)$$ trong đúng $$O(n)$$ phép toán;
- giải thích hiện tượng tích lũy sai số khi khử nghiệm (deflation) và quy tắc *khử theo thứ tự tăng dần của môđun* kết hợp *tinh chỉnh trên đa thức gốc*;
- xây dựng ma trận đồng hành (companion matrix) và giải thích cách `numpy.roots` quy bài toán tìm nghiệm đa thức về bài toán trị riêng.

</div>

## 1. Bài toán mở đầu

Cần tìm tất cả $$n$$ nghiệm (thực lẫn phức) của đa thức

$$
P(x) = a_n x^n + a_{n-1} x^{n-1} + \cdots + a_1 x + a_0 \qquad (a_n \neq 0).
$$

Định lý Abel–Ruffini khẳng định từ bậc $$n \geq 5$$ trở lên không tồn tại công thức nghiệm tổng quát bằng căn thức. Hơn nữa, ngay khi đánh giá $$P(x)$$ theo cách ngây thơ (tính từng lũy thừa $$x^2, x^3, \dots, x^n$$ riêng lẻ), ta vừa tốn $$O(n^2)$$ phép nhân, vừa dễ bị tràn số. Nếu gọi `np.roots(coeffs)` trong Python, thư viện thậm chí không dùng Newton hay chia đôi mà lại tạo một **ma trận cấp $$n \times n$$** rồi tính trị riêng của nó!

**Câu hỏi:** Tính $$P(x)$$ và $$P'(x)$$ thế nào cho nhanh và chính xác nhất, tại sao khử nghiệm tuần tự lại hay làm hỏng các nghiệm sau, và ma trận đồng hành liên quan gì đến nghiệm đa thức?

## 2. Trực giác và Khám phá

Viết lồng đa thức theo dạng Horner:

$$
P(x) = \bigl(\cdots((a_n x + a_{n-1})x + a_{n-2})x + \cdots + a_1\bigr)x + a_0.
$$

Cách viết này giảm số phép nhân từ $$\frac{n(n+1)}{2}$$ xuống đúng $$n$$ phép nhân và $$n$$ phép cộng. Điều thú vị hơn nằm ở các giá trị trung gian $$b_n, b_{n-1}, \dots, b_0$$ tạo ra trong quá trình tính:

$$
b_n = a_n, \qquad b_k = a_k + b_{k+1} x_0 \quad (k = n - 1, \dots, 0).
$$

Khi đó $$P(x) = (x - x_0) Q(x) + b_0$$ với đa thức thương $$Q(x) = b_n x^{n-1} + \cdots + b_1$$ và $$P(x_0) = b_0$$. Lấy đạo hàm hai vế tại $$x_0$$ cho ngay $$P'(x_0) = Q(x_0)$$! Như vậy chỉ cần chạy Horner thêm một lượt nữa trên các hệ số $$b_k$$ là thu được cả $$P(x_0)$$ lẫn $$P'(x_0)$$ để đưa thẳng vào bước Newton.

Nếu tìm được một nghiệm xấp xỉ $$\tilde{r}_1$$ rồi chia $$P(x)$$ cho $$(x - \tilde{r}_1)$$ (gọi là *khử nghiệm — deflation*) để tìm tiếp các nghiệm của $$Q(x)$$, sai số trong $$\tilde{r}_1$$ sẽ làm lệch các hệ số của $$Q(x)$$. Nếu khử các nghiệm có môđun lớn trước, sai số có thể phá hỏng hoàn toàn các nghiệm nhỏ còn lại. Quy tắc vàng trong thực hành là:
1. ưu tiên tìm và khử nghiệm có **môđun nhỏ nhất** trước;
2. sau khi tìm được xấp xỉ nghiệm trên đa thức đã khử $$Q(x)$$, luôn chạy lại **1–2 bước Newton trên đa thức gốc $$P(x)$$** (polishing) để xóa sạch sai số khử nghiệm.

## 3. Định nghĩa và Kết quả chính

<div class="textbook-theorem" markdown="1">
**Định lý 1 (Lược đồ Horner kép cho $$P(x_0)$$ và $$P'(x_0)$$ ).** Cho $$P(x) = \sum_{k=0}^n a_k x^k$$ và $$x_0 \in \mathbb{C}$$. Xác định đồng thời hai dãy $$b_k, c_k$$ bởi

$$
b_n = a_n, \quad c_n = a_n,
$$

$$
b_k = a_k + b_{k+1} x_0 \quad (k = n - 1, \dots, 0), \qquad c_k = b_k + c_{k+1} x_0 \quad (k = n - 1, \dots, 1).
$$

Khi đó $$P(x_0) = b_0$$ và $$P'(x_0) = c_1$$, với tổng cộng chỉ $$2n - 1$$ phép nhân và $$2n - 1$$ phép cộng.
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.** Nhân khai triển $$(x - x_0)\sum_{k=1}^n b_k x^{k-1} + b_0$$ ta thấy hệ số của $$x^n$$ là $$b_n = a_n$$, hệ số của $$x^k$$ ($$1 \leq k \leq n - 1$$) là $$b_k - b_{k+1} x_0 = a_k$$, và hệ số tự do là $$b_0 - b_1 x_0 = a_0$$. Do đó $$P(x) = (x - x_0) Q(x) + b_0$$ với $$Q(x) = \sum_{k=1}^n b_k x^{k-1}$$, suy ra $$P(x_0) = b_0$$ và $$P'(x_0) = Q(x_0)$$. Áp dụng chính định nghĩa dãy $$b$$ cho đa thức $$Q$$ ta thu được $$Q(x_0) = c_1$$.
</div>

<div class="textbook-definition" markdown="1">
**Định nghĩa 1 (Ma trận đồng hành — Companion matrix).** Cho đa thức đơn khởi (monic) $$P(x) = x^n + c_{n-1} x^{n-1} + \cdots + c_1 x + c_0$$. *Ma trận đồng hành* cấp $$n \times n$$ của $$P$$ là

$$
C(P) = \begin{pmatrix}
0 & 0 & \cdots & 0 & -c_0 \\
1 & 0 & \cdots & 0 & -c_1 \\
0 & 1 & \cdots & 0 & -c_2 \\
\vdots & \vdots & \ddots & \vdots & \vdots \\
0 & 0 & \cdots & 1 & -c_{n-1}
\end{pmatrix}.
$$
</div>

<div class="textbook-theorem" markdown="1">
**Định lý 2 (Đa thức đặc trưng của ma trận đồng hành).** Đa thức đặc trưng của ma trận đồng hành $$C(P)$$ đúng bằng $$P(\lambda)$$:

$$
\det\bigl(\lambda I_n - C(P)\bigr) = \lambda^n + c_{n-1}\lambda^{n-1} + \cdots + c_1 \lambda + c_0 = P(\lambda).
$$

Do đó tập nghiệm của $$P(x) = 0$$ (kể cả nghiệm phức và bội đại số) trùng khớp hoàn toàn với tập trị riêng của $$C(P)$$.
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.** Khai triển định thức $$\det(\lambda I_n - C(P))$$ theo hàng đầu tiên (chỉ có hai phần tử khác không là $$\lambda$$ ở vị trí $$(1, 1)$$ và $$c_0$$ ở vị trí $$(1, n)$$):

$$
\det(\lambda I_n - C(P)) = \lambda \det(\lambda I_{n-1} - C(P_1)) + (-1)^{n+1} c_0 \det(-L_{n-1}),
$$

trong đó $$P_1(x) = x^{n-1} + c_{n-1} x^{n-2} + \cdots + c_1$$ và $$-L_{n-1}$$ là ma trận tam giác trên có đường chéo chính gồm $$n - 1$$ phần tử $$-1$$, nên $$\det(-L_{n-1}) = (-1)^{n-1}$$. Vì $$(-1)^{n+1}(-1)^{n-1} = 1$$, quy nạp theo $$n$$ cho ngay $$\det(\lambda I_n - C(P)) = \lambda P_1(\lambda) + c_0 = P(\lambda)$$.
</div>

Đây chính là cách `numpy.roots` hoạt động: chuẩn hóa đa thức về dạng đơn khởi, dựng ma trận đồng hành $$C(P)$$, rồi gọi thuật toán QR tìm toàn bộ trị riêng (sẽ học ở Chương 5). Thuật toán này ổn định ngược về phía ma trận $$C(P)$$, tìm đồng thời cả nghiệm thực lẫn nghiệm phức mà không cần chọn điểm xuất phát hay khử nghiệm thủ công.

## 4. Ví dụ minh họa và Tính toán

<div class="textbook-example" markdown="1">
**Ví dụ 1 (Tính $$P(3)$$ và $$P'(3)$$ cho $$P(x) = 2x^3 - 6x^2 + 2x - 1$$ bằng Horner kép).** Khởi tạo $$b_3 = c_3 = 2$$:
- $$k = 2$$: $$b_2 = -6 + 2 \cdot 3 = 0$$, $$c_2 = 0 + 2 \cdot 3 = 6$$.
- $$k = 1$$: $$b_1 = 2 + 0 \cdot 3 = 2$$, $$c_1 = 2 + 6 \cdot 3 = 20$$.
- $$k = 0$$: $$b_0 = -1 + 2 \cdot 3 = 5$$.

Kết quả: $$P(3) = 5$$ và $$P'(3) = 20$$ (kiểm tra trực tiếp: $$2\cdot 27 - 6\cdot 9 + 6 - 1 = 5$$ và $$6\cdot 9 - 12\cdot 3 + 2 = 20$$). Đồng thời ta có ngay phép chia $$P(x) = (x - 3)(2x^2 + 2) + 5$$.
</div>

<div class="textbook-example" markdown="1">
**Ví dụ 2 (Cài đặt Horner kép kết hợp Newton bằng Python).**

```python
def horner_eval(coeffs, x):
    """coeffs = [a_n, a_{n-1}, ..., a_0]"""
    b = coeffs[0]
    c = coeffs[0]
    for a in coeffs[1:-1]:
        b = b * x + a
        c = c * x + b
    b = b * x + coeffs[-1]
    return b, c  # P(x), P'(x)
```

Chỉ 6 dòng mã nhưng vừa tối ưu số phép toán $$O(n)$$, vừa hoạt động nguyên vẹn với số phức `complex` để tìm cả nghiệm phức khi khởi tạo $$x_0 \in \mathbb{C} \setminus \mathbb{R}$$.
</div>

## 5. Ứng dụng

- **Thiết kế bộ lọc số và điều khiển tự động:** Kiểm tra tính ổn định của hệ thống tuyến tính rời rạc quy về tìm tất cả nghiệm của đa thức mẫu (cực của hàm truyền) và kiểm tra xem mọi cực có thỏa $$\lvert z_i \rvert < 1$$ hay không.
- **Đồ họa máy tính (ray tracing):** Tìm giao điểm tia sáng với mặt bậc bốn (như mặt xuyến torus) đòi hỏi giải hàng triệu phương trình đa thức bậc 4 mỗi giây, dùng lược đồ Horner và các biến thể Newton được tối ưu hóa SIMD.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản

**Bài 1.1.** Dùng lược đồ Horner kép tính $$P(-2)$$ và $$P'(-2)$$ cho $$P(x) = x^4 - 3x^3 + 2x - 5$$, và thực hiện một bước Newton từ $$x_0 = -2$$.

<details markdown="1">
<summary>Đáp án Bài 1.1</summary>

Hệ số `[1, -3, 0, 2, -5]`: $$b = [1, -5, 10, -18, 31] \implies P(-2) = 31$$; $$c = [1, -7, 24, -66] \implies P'(-2) = -66$$. Bước Newton: $$x_1 = -2 - \frac{31}{-66} \approx -1{,}5303$$.

</details>

### Bậc 2: Hiểu khái niệm

**Bài 2.1.** Tại sao nếu đa thức $$P(x)$$ có hệ số thực và bạn khởi tạo phương pháp Newton từ một số *thực* $$x_0 \in \mathbb{R}$$, dãy lặp sẽ không bao giờ tìm được nghiệm phức không thực của $$P$$?

<details markdown="1">
<summary>Đáp án Bài 2.1</summary>

Vì khi $$x_k \in \mathbb{R}$$ và mọi hệ số thực thì $$P(x_k), P'(x_k) \in \mathbb{R}$$, nên toàn bộ dãy $$(x_k)$$ bị nhốt chặt trên trục thực $$\mathbb{R}$$. Để tìm nghiệm phức bằng Newton hoặc Müller, cần chọn điểm khởi tạo có phần ảo khác không (chẳng hạn $$x_0 = 1 + i$$).

</details>

### Bậc 3: Phân tích và Chứng minh

**Bài 3.1 (Định lý Cauchy chặn bán kính nghiệm).** Cho $$P(x) = x^n + c_{n-1} x^{n-1} + \cdots + c_0$$. Chứng minh rằng mọi nghiệm phức $$z$$ của $$P(z) = 0$$ đều nằm trong đĩa tròn

$$
\lvert z \rvert \leq 1 + \max_{0 \leq k \leq n-1} \lvert c_k \rvert.
$$

<details markdown="1">
<summary>Đáp án Bài 3.1</summary>

Đặt $$M = \max_{0 \leq k \leq n-1} \lvert c_k \rvert$$. Nếu $$\lvert z \rvert \leq 1$$ thì bất đẳng thức hiển nhiên. Nếu $$\lvert z \rvert > 1$$, từ $$z^n = -\sum_{k=0}^{n-1} c_k z^k$$ suy ra

$$
\lvert z \rvert^n \leq M \sum_{k=0}^{n-1} \lvert z \rvert^k = M \frac{\lvert z \rvert^n - 1}{\lvert z \rvert - 1} < \frac{M \lvert z \rvert^n}{\lvert z \rvert - 1}.
$$

Chia hai vế cho $$\lvert z \rvert^n > 0$$ cho $$\lvert z \rvert - 1 < M \implies \lvert z \rvert < 1 + M$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện

**Bài 4.1.** So sánh độ phức tạp thời gian và bộ nhớ giữa tìm nghiệm bằng lược đồ Horner + khử nghiệm ($$O(n^2)$$ thời gian, $$O(n)$$ bộ nhớ) với phương pháp ma trận đồng hành `np.roots` ($$O(n^3)$$ thời gian, $$O(n^2)$$ bộ nhớ). Khi nào nên chọn cách nào?

<details markdown="1">
<summary>Đáp án Bài 4.1</summary>

Với bậc vừa phải ($$n \leq 200$$), `np.roots` qua ma trận đồng hành rất nhanh (vài mili-giây) và ổn định vượt trội, không cần chọn điểm đầu hay lo nghiệm phức/nghiệm chùm. Với bậc rất cao ($$n \gtrsim 1000$$), bộ nhớ $$O(n^2)$$ và chi phí $$O(n^3)$$ của QR dày trở nên quá lớn, người ta chuyển sang thuật toán ma trận đồng hành cấu trúc nhanh ($$O(n^2)$$) hoặc phương pháp đồng thời Aberth–Ehrlich.

</details>

### Bậc 5: Khám phá mở rộng

**Bài 5.1.** Thử dùng `np.roots` để tìm nghiệm của đa thức Wilkinson $$W_{20}(x) = \prod_{k=1}^{20} (x - k)$$ từ các hệ số đơn thức (dùng `np.poly(range(1, 21))`). Ghi nhận sai số lớn nhất ở các nghiệm gần $$14$$–$$17$$; so sánh với nghiệm tìm được nếu biểu diễn $$W_{20}$$ trong cơ sở Chebyshev (`np.polynomial.chebyshev.chebroots`).

## Tóm tắt

<div class="content-box summary-box textbook-block" markdown="1">

- Lược đồ Horner tính đồng thời $$P(x_0)$$, $$P'(x_0)$$ và đa thức thương $$Q(x)$$ trong đúng $$O(n)$$ phép toán.
- Khi khử nghiệm (deflation), luôn khử nghiệm môđun nhỏ trước và chạy lại 1–2 bước Newton trên đa thức gốc để tinh chỉnh.
- Ma trận đồng hành $$C(P)$$ có đa thức đặc trưng đúng bằng $$P(\lambda)$$, cho phép `np.roots` tìm toàn bộ nghiệm thực và phức qua bài toán trị riêng.

</div>
