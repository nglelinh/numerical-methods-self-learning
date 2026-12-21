---
layout: post
title: "Phân rã giá trị kỳ dị (SVD), giả nghịch đảo và xấp xỉ hạng thấp"
chapter: '04'
order: 5
lang: vi
categories:
- chapter04
lesson_type: required
excerpt: "Phân rã phổ quát A = U Sigma V^T, định lý Eckart–Young–Mirsky cho nén ảnh hạng k, giả nghịch đảo Moore–Penrose và giải bài toán thiếu hạng."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- phát biểu định lý phân rã giá trị kỳ dị $$A = U \Sigma V^T$$ cho mọi ma trận chữ nhật $$A \in \mathbb{R}^{m \times n}$$ và đọc trực tiếp hạng, chuẩn 2, chuẩn Frobenius và số điều kiện từ $$\Sigma$$;
- xây dựng **giả nghịch đảo Moore–Penrose** $$A^+ = V \Sigma^+ U^T$$ để tìm nghiệm bình phương tối thiểu chuẩn nhỏ nhất ngay cả khi $$A$$ thiếu hạng;
- vận dụng **định lý Eckart–Young–Mirsky** để tạo xấp xỉ hạng $$k$$ tối ưu $$A_k = \sum_{i=1}^k \sigma_i u_i v_i^T$$;
- phân biệt vai trò của SVD cắt ngưỡng (Truncated SVD) trong nén dữ liệu, PCA và lọc nhiễu bài toán ngược.

</div>

## 1. Bài toán mở đầu

Giả sử một hệ bình phương tối thiểu $$Ax \approx b$$ có ma trận $$A \in \mathbb{R}^{m \times n}$$ bị **thiếu hạng cột** (hoặc có một giá trị kỳ dị siêu nhỏ $$\sigma_n = 10^{-14}$$ do hai cột gần như phụ thuộc tuyến tính). Khi đó cả phương trình chuẩn lẫn phân rã QR không chọn trụ đều gặp khó khăn: tập nghiệm bình phương tối thiểu có vô số nghiệm (hoặc nghiệm duy nhất nhưng bùng nổ lên $$10^{14}$$ do chia cho $$\sigma_n$$!).

Ta cần một phép phân rã ma trận vừa tồn tại cho **mọi** ma trận chữ nhật, vừa vạch trần chính xác các hướng gây suy biến để cắt bỏ chúng một cách sạch sẽ, đồng thời cho ta phép nén tối ưu ma trận dữ liệu lớn (như ảnh số hay ma trận đánh giá người dùng). Đó chính là **phân rã giá trị kỳ dị (Singular Value Decomposition — SVD)**.

## 2. Trực giác và Khám phá

Về mặt hình học, bất kỳ phép biến đổi tuyến tính $$A : \mathbb{R}^n \to \mathbb{R}^m$$ nào cũng biến **mặt cầu đơn vị** trong $$\mathbb{R}^n$$ thành một **siêu ellipsoid** trong $$\mathbb{R}^m$$. SVD phân tách phép biến đổi đó thành đúng 3 bước sơ cấp:

1. **Quay ($$V^T$$):** Xoay hệ trục trong không gian đầu vào $$\mathbb{R}^n$$ khớp với các hướng trục chính $$v_1, \dots, v_n$$ (vector kỳ dị phải).
2. **Co giãn ($$\Sigma$$):** Nhân từng trục với hệ số không âm $$\sigma_1 \ge \sigma_2 \ge \dots \ge \sigma_r > 0$$ (các bán trục của siêu ellipsoid — giá trị kỳ dị).
3. **Quay ($$U$$):** Xoay sang các hướng trục chính $$u_1, \dots, u_m$$ (vector kỳ dị trái) trong không gian đầu ra $$\mathbb{R}^m$$.

Viết dưới dạng tổng các ma trận hạng 1:

$$A = \sum_{i=1}^{r} \sigma_i u_i v_i^T.$$

Nếu vài giá trị kỳ dị đầu $$\sigma_1, \dots, \sigma_k$$ chiếm hầu hết năng lượng ($$\sum_{i=1}^k \sigma_i^2 \approx \sum_{i=1}^r \sigma_i^2$$), việc giữ lại đúng $$k$$ số hạng đầu đã tái hiện gần như nguyên vẹn ma trận $$A$$!

## 3. Định nghĩa và Kết quả chính

### Định lý 4.7 (Sự tồn tại của SVD)
Với **mọi** ma trận $$A \in \mathbb{R}^{m \times n}$$, tồn tại ma trận trực giao $$U \in \mathbb{R}^{m \times m}$$, ma trận trực giao $$V \in \mathbb{R}^{n \times n}$$ và ma trận đường chéo chữ nhật $$\Sigma \in \mathbb{R}^{m \times n}$$ có các phần tử đường chéo $$\sigma_1 \ge \sigma_2 \ge \dots \ge \sigma_p \ge 0$$ ($$p = \min(m, n)$$) sao cho

$$A = U \Sigma V^T.$$

Các tính chất đọc trực tiếp từ SVD (với $$r = \operatorname{rank}(A)$$ là số giá trị kỳ dị dương):
- $$\lVert A \rVert_2 = \sigma_1$$ và $$\lVert A \rVert_F = \sqrt{\sigma_1^2 + \dots + \sigma_r^2}$$.
- Nếu $$A$$ vuông khả nghịch: $$\kappa_2(A) = \sigma_1 / \sigma_n$$.
- $$\{u_1, \dots, u_r\}$$ là cơ sở trực chuẩn của $$\operatorname{col}(A)$$, còn $$\{v_{r+1}, \dots, v_n\}$$ là cơ sở trực chuẩn của $$\ker(A)$$.

### Định nghĩa 4.3 (Giả nghịch đảo Moore–Penrose và Nghiệm bình phương tối thiểu chuẩn nhỏ nhất)
**Giả nghịch đảo Moore–Penrose** của $$A = U \Sigma V^T$$ là

$$A^+ = V \Sigma^+ U^T,$$

trong đó $$\Sigma^+ \in \mathbb{R}^{n \times m}$$ nhận được bằng cách chuyển vị $$\Sigma$$ và nghịch đảo mọi giá trị kỳ dị dương $$\sigma_i > 0 \mapsto 1/\sigma_i$$ (giữ nguyên các phần tử $$0$$). Vector

$$x^+ = A^+ b = \sum_{i=1}^{r} \frac{u_i^T b}{\sigma_i} v_i$$

là nghiệm **duy nhất có chuẩn Euclid $$\lVert x \rVert_2$$ nhỏ nhất** trong tập tất cả các nghiệm của $$\min_x \lVert Ax - b \rVert_2$$. Trong thực hành số, ta đặt ngưỡng cắt `rcond` để bỏ qua mọi $$\sigma_i \le \text{tol} \cdot \sigma_1$$ (Truncated SVD), tránh chia cho nhiễu làm tròn!

### Định lý 4.8 (Định lý Eckart–Young–Mirsky)
Với mọi $$1 \le k < r$$, ma trận hạng $$k$$ xác định bởi $$A_k = \sum_{i=1}^k \sigma_i u_i v_i^T$$ là **xấp xỉ hạng $$\le k$$ tốt nhất** của $$A$$ theo cả chuẩn 2 lẫn chuẩn Frobenius:

$$\min_{\operatorname{rank}(B) \le k} \lVert A - B \rVert_2 = \lVert A - A_k \rVert_2 = \sigma_{k+1}, \qquad \min_{\operatorname{rank}(B) \le k} \lVert A - B \rVert_F = \lVert A - A_k \rVert_F = \sqrt{\sum_{i=k+1}^{r} \sigma_i^2}.$$

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 4.8: SVD bằng tay cho ma trận thiếu hạng $$2 \times 2$$
Xét ma trận hạng 1: $$A = \begin{pmatrix} 3 & 0 \\ 4 & 0 \end{pmatrix}$$.
Ta có $$A^T A = \begin{pmatrix} 25 & 0 \\ 0 & 0 \end{pmatrix}$$ có trị riêng $$\lambda_1 = 25, \; \lambda_2 = 0$$ và vector riêng $$v_1 = (1, 0)^T, \; v_2 = (0, 1)^T$$.
Do đó $$\sigma_1 = 5, \; \sigma_2 = 0$$, và $$u_1 = \frac{1}{\sigma_1} A v_1 = (3/5, 4/5)^T$$; bổ sung vector trực giao $$u_2 = (-4/5, 3/5)^T$$.
Giả nghịch đảo Moore–Penrose:

$$A^+ = \frac{1}{5} v_1 u_1^T = \frac{1}{25} \begin{pmatrix} 3 & 4 \\ 0 & 0 \end{pmatrix}.$$

Với $$b = (5, 0)^T$$, nghiệm bình phương tối thiểu chuẩn nhỏ nhất là $$x^+ = A^+ b = (3/5, 0)^T$$ (thành phần $$x_2$$ tự do được gán bằng $$0$$ để cực tiểu hóa $$\lVert x \rVert_2$$).

### Ví dụ 4.9: Nén ảnh hạng $$k$$ và giải hệ thiếu hạng bằng Python

```python
import numpy as np

# Hệ thiếu hạng: cột 2 = 2 * cột 1
A = np.array([[1.0, 2.0], [2.0, 4.0], [3.0, 6.0]])
b = np.array([1.0, 2.0, 3.0])

U, s, Vt = np.linalg.svd(A, full_matrices=False)
# Cắt ngưỡng các giá trị kỳ dị nhỏ hơn 1e-12 * s[0]
tol = 1e-12 * s[0]
s_inv = np.where(s > tol, 1.0 / s, 0.0)
x_min_norm = Vt.T @ (s_inv * (U.T @ b))
print("s =", s)
print("x_min_norm =", x_min_norm)  # [0.2, 0.4] (thỏa x1 + 2*x2 = 1 với chuẩn nhỏ nhất)
```

## 5. Ứng dụng

1. **Phân tích thành phần chính (PCA) trong học máy.** Nếu $$X \in \mathbb{R}^{m \times n}$$ là ma trận dữ liệu đã trừ trung bình theo cột, các thành phần chính chính là các vector kỳ dị phải $$v_1, \dots, v_k$$ của $$X$$ — tính trực tiếp qua SVD mà không cần lập ma trận hiệp phương sai $$X^T X$$!
2. **Nén ảnh và hệ thống gợi ý (Recommender Systems).** Một ảnh xám $$1000 \times 1000$$ (1 triệu số) khi giữ lại $$k = 40$$ giá trị kỳ dị đầu chỉ cần lưu $$40 \times (1000 + 1000 + 1) \approx 80\,000$$ số (nén hơn 12 lần) mà mắt người khó phân biệt.
3. **Chỉnh hóa bài toán ngược (khử nhòe ảnh, chụp cắt lớp CT).** Cắt bỏ các giá trị kỳ dị nhỏ trong $$x = \sum_{i=1}^k \frac{u_i^T b}{\sigma_i} v_i$$ ngăn nhiễu đo trong $$b$$ bị khuếch đại bởi $$1/\sigma_i$$.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Một ma trận $$A \in \mathbb{R}^{4 \times 3}$$ có các giá trị kỳ dị $$\sigma_1 = 6, \; \sigma_2 = 3, \; \sigma_3 = 1$$. Tính $$\lVert A \rVert_2$$, $$\lVert A \rVert_F$$, $$\kappa_2(A)$$ và sai số xấp xỉ hạng 1 tốt nhất theo chuẩn 2 và chuẩn Frobenius.
2. Tìm giả nghịch đảo $$A^+$$ của vector cột $$a = (1, 2, 2)^T \in \mathbb{R}^{3 \times 1}$$.

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$\lVert A \rVert_2 = 6$$; $$\lVert A \rVert_F = \sqrt{36 + 9 + 1} = \sqrt{46}$$; $$\kappa_2(A) = 6$$; $$\lVert A - A_1 \rVert_2 = 3$$; $$\lVert A - A_1 \rVert_F = \sqrt{10}$$.
2. $$a^+ = \frac{a^T}{\lVert a \rVert_2^2} = \frac{1}{9}(1, 2, 2)$$.

</details>

### Bậc 2: Hiểu khái niệm
3. Tại sao `numpy.linalg.matrix_rank(A)` tính hạng của ma trận bằng **SVD kèm ngưỡng dung sai** chứ không dùng khử Gauss đếm số trụ khác 0?
4. Vì sao tỷ lệ năng lượng giữ lại khi cắt SVD ở hạng $$k$$ được đo bằng $$\frac{\sum_{i=1}^k \sigma_i^2}{\sum_{i=1}^r \sigma_i^2}$$ (bình phương $$\sigma_i$$, không phải tổng $$\sigma_i$$)?

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

3. Trong `float64`, ma trận thiếu hạng gần như không bao giờ có trụ đúng bằng $$0.0$$ mà ra trụ cỡ $$10^{-16}$$, hơn nữa trị riêng hay đường chéo $$U$$ có thể đánh lừa trên ma trận không chuẩn tắc (như ma trận Kahan). SVD đo khoảng cách chính xác nhất theo chuẩn 2 tới tập ma trận hạng thấp hơn.
4. Vì theo định lý Eckart–Young–Mirsky trong chuẩn Frobenius, $$\lVert A_k \rVert_F^2 = \sum_{i=1}^k \sigma_i^2$$ và $$\lVert A - A_k \rVert_F^2 = \sum_{i=k+1}^r \sigma_i^2$$ (cũng chính là phương sai giải thích được trong PCA).

</details>

### Bậc 3: Phân tích và Chứng minh
5. Chứng minh $$A^+ = V \Sigma^+ U^T$$ thỏa mãn bốn đồng nhất thức Penrose: $$A A^+ A = A$$, $$A^+ A A^+ = A^+$$, $$(A A^+)^T = A A^+$$, và $$(A^+ A)^T = A^+ A$$.
6. Chứng minh khoảng cách gần nhất (theo chuẩn 2) từ một ma trận khả nghịch $$A \in \mathbb{R}^{n \times n}$$ đến tập tất cả các ma trận suy biến đúng bằng $$\sigma_n(A) = 1 / \lVert A^{-1} \rVert_2$$.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

5. Thay trực tiếp $$A = U \Sigma V^T$$, $$A^+ = V \Sigma^+ U^T$$ và dùng $$U^T U = I, V^T V = I$$ cùng tính chất ma trận đường chéo $$\Sigma \Sigma^+ \Sigma = \Sigma$$ và $$\Sigma^+ \Sigma \Sigma^+ = \Sigma^+$$.
6. Một ma trận suy biến có hạng $$\le n - 1$$; áp dụng trực tiếp Định lý Eckart–Young–Mirsky (Định lý 4.8) với $$k = n - 1$$ cho $$\min_{\det(B)=0} \lVert A - B \rVert_2 = \sigma_n(A)$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
7. So sánh ba phương pháp giải bình phương tối thiểu $$\min \lVert Ax - b \rVert_2$$ (phương trình chuẩn + Cholesky, Householder QR, và SVD) theo 3 tiêu chí: tốc độ, ổn định số và khả năng xử lý thiếu hạng.

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

7. Phương trình chuẩn: nhanh nhất ($$mn^2 + n^3/3$$) nhưng bình phương $$\kappa(A)$$ và hỏng khi thiếu hạng. Householder QR: trung bình ($$2mn^2 - 2n^3/3$$), giữ nguyên $$\kappa(A)$$, cần thêm chọn trụ cột nếu thiếu hạng. SVD: đắt nhất nhưng ổn định nhất và xử lý thiếu hạng/cắt ngưỡng tự nhiên nhất.

</details>

### Bậc 5: Khám phá mở rộng
8. Tải một ảnh xám bất kỳ bằng Python (`scipy.datasets.ascent()` hoặc tạo ma trận ảnh tổng hợp), tính SVD và vẽ ảnh tái tạo ở các hạng $$k = 5, 20, 50, 100$$ kèm biểu đồ suy giảm của $$\sigma_k$$ trên thang log.

## Tóm tắt
- Mọi ma trận $$A \in \mathbb{R}^{m \times n}$$ đều có phân rã SVD $$A = U \Sigma V^T$$ với các giá trị kỳ dị $$\sigma_1 \ge \dots \ge \sigma_p \ge 0$$.
- Giả nghịch đảo $$A^+ = V \Sigma^+ U^T$$ cho nghiệm bình phương tối thiểu chuẩn nhỏ nhất và ổn định trên mọi bài toán thiếu hạng.
- Định lý Eckart–Young–Mirsky khẳng định $$A_k = \sum_{i=1}^k \sigma_i u_i v_i^T$$ là xấp xỉ hạng $$k$$ tối ưu nhất theo cả chuẩn 2 và chuẩn Frobenius.
