---
layout: post
title: "Bình phương tối thiểu tuyến tính và phương trình chuẩn"
chapter: '04'
order: 3
lang: vi
categories:
- chapter04
lesson_type: required
excerpt: "Giải hệ quá định Ax ≈ b bằng hình chiếu trực giao, phương trình chuẩn A^T A x = A^T b và lý do phương trình chuẩn bình phương số điều kiện."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- phát biểu bài toán bình phương tối thiểu tuyến tính $$\min_{x \in \mathbb{R}^n} \lVert Ax - b \rVert_2$$ cho hệ quá định ($$m > n$$) và giải thích ý nghĩa hình học của hình chiếu trực giao;
- dẫn ra **phương trình chuẩn** $$A^T A x = A^T b$$ bằng cả giải tích (đạo hàm) lẫn hình học (trực giao của phần dư);
- chứng minh $$\kappa_2(A^T A) = \kappa_2(A)^2$$ và minh họa sự sụp đổ chính xác của phương trình chuẩn trên **ma trận Läuchli**;
- phân biệt khi nào phương trình chuẩn dùng được ($$A$$ tốt điều kiện, $$m \gg n$$) và khi nào bắt buộc phải dùng QR hoặc SVD.

</div>

## 1. Bài toán mở đầu

Trong thực nghiệm vật lý hoặc khoa học dữ liệu, bạn đo được $$m = 500$$ cặp số liệu $$(t_i, y_i)$$ nhưng mô hình chỉ có $$n = 3$$ tham số cần khớp: $$y \approx c_0 + c_1 t + c_2 t^2$$. Hệ $$Ax = b$$ có 500 phương trình mà chỉ có 3 ẩn — gần như chắc chắn **vô nghiệm** do nhiễu đo!

Cách giải tự nhiên nhất là tìm $$x$$ cực tiểu hóa tổng bình phương sai lệch $$\lVert Ax - b \rVert_2^2$$. Giáo trình đại số tuyến tính sơ cấp lập tức dạy bạn nhân hai vế với $$A^T$$ để lập **phương trình chuẩn** $$A^T A x = A^T b$$ rồi giải bằng Cholesky. Nhưng thử áp dụng ngay công thức đó cho **ma trận Läuchli**:

$$A = \begin{pmatrix} 1 & 1 \\ 10^{-8} & 0 \\ 0 & 10^{-8} \end{pmatrix}.$$

Ma trận $$A$$ hoàn toàn đủ hạng cột (hạng 2, $$\kappa_2(A) \approx 1.41 \times 10^8$$). Thế nhưng trong `float64`, khi nhân $$A^T A$$:

$$A^T A = \begin{pmatrix} 1 + 10^{-16} & 1 \\ 1 & 1 + 10^{-16} \end{pmatrix} \xrightarrow{\text{float64}} \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}!$$

Số $$10^{-16} < \varepsilon_{\text{mach}}/2$$ bị làm tròn sạch về $$0$$, biến $$A^T A$$ thành ma trận **suy biến hạng 1**! Tại sao phép nhân $$A^T A$$ tưởng chừng vô hại lại phá hỏng hoàn toàn bài toán?

## 2. Trực giác và Khám phá

Tập hợp mọi vector dạng $$Ax$$ tạo thành một không gian con $$n$$ chiều $$\operatorname{col}(A) \subset \mathbb{R}^m$$. Vector $$b \in \mathbb{R}^m$$ thường nằm ngoài không gian con đó.

Điểm $$Ax^* \in \operatorname{col}(A)$$ gần $$b$$ nhất theo khoảng cách Euclid chính là **hình chiếu trực giao** của $$b$$ lên $$\operatorname{col}(A)$$. Điều đó đồng nghĩa với việc vector phần dư $$r = b - A x^*$$ phải **vuông góc với mọi cột của $$A$$**:

$$A^T (b - A x^*) = 0 \iff A^T A x^* = A^T b.$$

Nếu các cột của $$A$$ độc lập tuyến tính ($$A$$ đủ hạng cột $$n$$), thì $$A^T A$$ là ma trận **SPD** kích thước $$n \times n$$ nên nghiệm $$x^*$$ tồn tại và duy nhất.

Vấn đề số học nằm ở chỗ: nếu các cột của $$A$$ chỉ hơi gần phụ thuộc tuyến tính ($$\kappa_2(A) = 10^8$$), thì phép nhân $$A^T A$$ **bình phương số điều kiện** lên thành $$\kappa_2(A^T A) = 10^{16}$$ — quét sạch mọi chữ số có nghĩa của `float64` ngay trước khi bước giải hệ bắt đầu!

## 3. Định nghĩa và Kết quả chính

### Định lý 4.4 (Phương trình chuẩn cho Bình phương tối thiểu)
Cho $$A \in \mathbb{R}^{m \times n}$$ ($$m \ge n$$) và $$b \in \mathbb{R}^m$$. Vector $$x^* \in \mathbb{R}^n$$ cực tiểu hóa $$\lVert Ax - b \rVert_2$$ **khi và chỉ khi** $$x^*$$ là nghiệm của hệ phương trình chuẩn

$$A^T A x = A^T b.$$

Nếu $$\operatorname{rank}(A) = n$$, thì $$A^T A$$ là ma trận SPD và nghiệm duy nhất là $$x^* = (A^T A)^{-1} A^T b$$.

**Chứng minh.** Đặt $$r^* = b - A x^*$$. Với mọi $$x \in \mathbb{R}^n$$, viết $$b - Ax = r^* + A(x^* - x)$$. Nếu $$A^T r^* = 0$$ thì $$r^* \perp A(x^* - x)$$, theo định lý Pythagoras:

$$\lVert b - Ax \rVert_2^2 = \lVert r^* \rVert_2^2 + \lVert A(x^* - x) \rVert_2^2 \ge \lVert r^* \rVert_2^2,$$

dấu bằng xảy ra khi và chỉ khi $$A(x^* - x) = 0$$. Chiều ngược lại suy ra từ việc đặt đạo hàm $$\nabla_x \lVert Ax - b \rVert_2^2 = 2 A^T(Ax - b) = 0$$. $$\square$$

### Định lý 4.5 (Bình phương số điều kiện)
Với mọi ma trận $$A \in \mathbb{R}^{m \times n}$$ đủ hạng cột $$n$$, giá trị kỳ dị của $$A^T A$$ là $$\sigma_i(A)^2$$, do đó:

$$\kappa_2(A^T A) = \frac{\sigma_1(A)^2}{\sigma_n(A)^2} = \kappa_2(A)^2.$$

- **Chi phí phương trình chuẩn + Cholesky:** Tạo $$A^T A$$ (tận dụng tính đối xứng) tốn $$m n^2$$ flops, Cholesky tốn $$\frac{1}{3} n^3$$ flops, tổng $$\approx m n^2 + \frac{1}{3} n^3$$.
- **Đánh đổi:** Phương trình chuẩn nhanh gấp ~2 lần phân rã QR khi $$m \gg n$$, nên vẫn hữu ích khi bạn chắc chắn $$\kappa_2(A) \lesssim 10^4$$. Khi $$\kappa_2(A)$$ lớn hoặc chưa biết trước, **luôn dùng QR (Bài 4.4) hoặc SVD (Bài 4.5)**.

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 4.4: Khớp đường thẳng $$y = c_0 + c_1 t$$ qua 4 điểm
Cho 4 điểm dữ liệu $$(0, 1), (1, 2), (2, 2), (3, 4)$$. Ma trận thiết kế và vế phải:

$$A = \begin{pmatrix} 1 & 0 \\ 1 & 1 \\ 1 & 2 \\ 1 & 3 \end{pmatrix}, \qquad b = \begin{pmatrix} 1 \\ 2 \\ 2 \\ 4 \end{pmatrix}.$$

Lập phương trình chuẩn:

$$A^T A = \begin{pmatrix} 4 & 6 \\ 6 & 14 \end{pmatrix}, \qquad A^T b = \begin{pmatrix} 9 \\ 18 \end{pmatrix}.$$

Giải hệ $$2 \times 2$$: $$\det(A^T A) = 56 - 36 = 20$$, thu được

$$c_0 = \frac{14(9) - 6(18)}{20} = \frac{18}{20} = 0.9, \qquad c_1 = \frac{4(18) - 6(9)}{20} = \frac{18}{20} = 0.9.$$

Đường thẳng bình phương tối thiểu là $$y = 0.9 + 0.9 t$$ với phần dư $$r = (0.1, 0.2, -0.7, 0.4)^T$$. Kiểm tra trực giao: $$1 \cdot (0.1 + 0.2 - 0.7 + 0.4) = 0$$ và $$0(0.1) + 1(0.2) + 2(-0.7) + 3(0.4) = 0$$!

### Ví dụ 4.5: Kiểm chứng ma trận Läuchli bằng Python

```python
import numpy as np

eps = 1e-8
A = np.array([[1.0, 1.0], [eps, 0.0], [0.0, eps]])
print(f"cond(A)     = {np.linalg.cond(A):.2e}")          # 1.41e+08
print(f"cond(A^T A) = {np.linalg.cond(A.T @ A):.2e}")    # 5.96e+16 (suy biến!)
```

## 5. Ứng dụng

1. **Hồi quy tuyến tính và hồi quy đa thức trong thống kê.** Hàm `numpy.linalg.lstsq` giải bài toán khớp tham số $$\min \lVert X \beta - y \rVert_2$$ bằng SVD/QR thay vì lập $$X^T X$$ để tránh sụp đổ do đa cộng tuyến.
2. **Định vị GPS và hiệu chuẩn cảm biến.** Khi kết hợp tín hiệu từ nhiều vệ tinh hoặc nhiều trạm đo hơn số tọa độ cần tìm, bình phương tối thiểu lọc nhiễu đo và cực tiểu hóa phương sai sai số (theo định lý Gauss–Markov).

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Tìm đường thẳng bình phương tối thiểu $$y = c_0 + c_1 t$$ khớp 3 điểm $$(-1, 0), (0, 1), (1, 3)$$.
2. Tính $$\lVert r \rVert_2$$ của nghiệm tìm được ở Bài 1 và kiểm tra $$A^T r = 0$$.

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$A^T A = \operatorname{diag}(3, 2)$$, $$A^T b = (4, 3)^T \implies c_0 = 4/3, \; c_1 = 3/2$$.
2. $$r = (1/6, -1/3, 1/6)^T$$, $$\lVert r \rVert_2 = 1/\sqrt{6}$$, kiểm tra tổng bằng 0 và $$-1/6 + 0 + 1/6 = 0$$.

</details>

### Bậc 2: Hiểu khái niệm
3. Nếu một hệ bình phương tối thiểu khớp đa thức bậc $$10$$ trên $$[0, 1]$$ có $$\kappa_2(A) \approx 10^8$$, chuyện gì xảy ra khi bạn giải bằng phương trình chuẩn trong `float64` so với dùng QR?
4. Trong hồi quy tuyến tính có trọng số $$\min \sum_{i=1}^m w_i (a_i^T x - b_i)^2$$ với $$w_i > 0$$, phương trình chuẩn có dạng gì?

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

3. Phương trình chuẩn cho $$\kappa_2(A^T A) \approx 10^{16}$$, mất sạch cả 16 chữ số. Dùng QR trực tiếp trên $$A$$ giữ số điều kiện ở $$10^8$$, vẫn còn khoảng 8 chữ số chính xác.
4. Đặt $$W = \operatorname{diag}(w_1, \dots, w_m)$$; phương trình chuẩn có trọng số là $$A^T W A x = A^T W b$$.

</details>

### Bậc 3: Phân tích và Chứng minh
5. Chứng minh ma trận chiếu trực giao $$P = A (A^T A)^{-1} A^T$$ thỏa mãn $$P^2 = P$$, $$P^T = P$$ và $$\lVert P \rVert_2 = 1$$ (khi $$A \ne 0$$).
6. Với ma trận Läuchli $$A$$ ở Bài toán mở đầu, tính chính xác bằng tay hai trị riêng của $$A^T A$$ và suy ra $$\kappa_2(A) = \sqrt{1 + 2/\varepsilon^2} \approx \sqrt{2}/\varepsilon$$.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

5. $$P^2 = A(A^T A)^{-1}(A^T A)(A^T A)^{-1} A^T = P$$; $$P^T = P$$ trực tiếp từ đối xứng của $$(A^T A)^{-1}$$; mọi trị riêng của ma trận đối xứng lũy đẳng là $$0$$ hoặc $$1$$, nên $$\lVert P \rVert_2 = 1$$.
6. $$A^T A = \begin{pmatrix} 1+\varepsilon^2 & 1 \\ 1 & 1+\varepsilon^2 \end{pmatrix}$$ có hai trị riêng $$\lambda_1 = 2 + \varepsilon^2$$ và $$\lambda_2 = \varepsilon^2$$, suy ra $$\kappa_2(A) = \sqrt{\lambda_1/\lambda_2} = \sqrt{1 + 2/\varepsilon^2}$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
7. Thêm một số hạng phạt **Ridge (Tikhonov)** $$\min_x \lVert Ax - b \rVert_2^2 + \lambda \lVert x \rVert_2^2$$ ($$\lambda > 0$$) biến phương trình chuẩn thành $$(A^T A + \lambda I) x = A^T b$$. Hãy giải thích tác dụng của $$\lambda I$$ lên tính khả nghịch và số điều kiện.

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

7. Cộng $$\lambda I$$ dịch mọi trị riêng của $$A^T A$$ lên thêm $$\lambda > 0$$, khiến ma trận luôn SPD khả nghịch kể cả khi $$A$$ thiếu hạng cột, đồng thời kéo số điều kiện xuống $$\frac{\sigma_1^2 + \lambda}{\sigma_n^2 + \lambda}$$.

</details>

### Bậc 5: Khám phá mở rộng
8. Viết script Python thử nghiệm khớp đa thức bậc $$d = 1, 2, \dots, 12$$ cho hàm $$y = \cos(4t)$$ tại 50 điểm đều trên $$[0, 1]$$ bằng cả hai cách: `np.linalg.solve(A.T @ A, A.T @ b)` và `np.linalg.lstsq(A, b, rcond=None)`. So sánh sai số ở $$d = 10, 12$$.

## Tóm tắt
- Nghiệm bình phương tối thiểu $$\min \lVert Ax - b \rVert_2$$ đặc trưng bởi điều kiện phần dư trực giao với không gian cột: $$A^T A x = A^T b$$.
- Lập tường minh $$A^T A$$ **bình phương số điều kiện** ($$\kappa_2(A^T A) = \kappa_2(A)^2$$), có thể làm mất toàn bộ chữ số chính xác trên những bài toán vốn còn giải được.
- Chỉ dùng phương trình chuẩn khi $$A$$ tốt điều kiện và $$m \gg n$$; trong mọi trường hợp khác, dùng phân rã QR hoặc SVD.
