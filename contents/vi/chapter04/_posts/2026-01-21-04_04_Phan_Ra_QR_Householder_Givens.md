---
layout: post
title: "Phân rã QR: Gram–Schmidt cải tiến, Householder và Givens"
chapter: '04'
order: 4
lang: vi
categories:
- chapter04
lesson_type: required
excerpt: "Giải bình phương tối thiểu không bình phương số điều kiện bằng biến đổi trực giao: sự mất trực giao của CGS, MGS, phản xạ Householder và phép quay Givens."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- giải thích cách phân rã $$A = Q R$$ (với $$Q^T Q = I$$) giải bình phương tối thiểu thành hệ tam giác $$R x = Q^T b$$ mà không cần lập $$A^T A$$;
- phân biệt **Gram–Schmidt cổ điển (CGS)** với **Gram–Schmidt cải tiến (MGS)** và hiểu vì sao CGS mất tính trực giao nghiêm trọng trong `float64`;
- xây dựng phép **phản xạ Householder** $$H = I - 2 v v^T / (v^T v)$$ với quy tắc chọn dấu chống triệt tiêu và thực hiện phân rã QR ổn định ngược tuyệt đối;
- dùng **phép quay Givens** để triệt tiêu chọn lọc từng phần tử cho ma trận dải hoặc ma trận thưa.

</div>

## 1. Bài toán mở đầu

Ở Bài 4.3, ta thấy lập phương trình chuẩn $$A^T A$$ trên ma trận Läuchli với $$\varepsilon = 10^{-8}$$ làm hỏng hoàn toàn bài toán trong `float64`. Nếu thay vào đó ta tìm một ma trận có các cột trực chuẩn $$Q$$ sao cho $$A = Q R$$, thì vì phép nhân trực giao bảo toàn chuẩn Euclid ($$\lVert Q^T v \rVert_2 = \lVert v \rVert_2$$):

$$\lVert Ax - b \rVert_2 = \lVert Q^T (Q R x - b) \rVert_2 = \lVert R x - Q^T b \rVert_2.$$

Số điều kiện của $$R$$ bằng đúng $$\kappa_2(A)$$ — không hề bị bình phương! Nhưng nếu bạn dùng trực giao hóa **Gram–Schmidt cổ điển (CGS)** từ sách đại số tuyến tính để tính $$Q$$ trên ma trận điều kiện xấu $$\kappa_2(A) = 10^8$$, độ lệch trực giao $$\lVert Q^T Q - I \rVert_2$$ vọt lên tới **1.0** (mất sạch tính trực giao!). Làm thế nào để tính phân rã QR sao cho $$\lVert Q^T Q - I \rVert_2 \approx 10^{-16}$$ bất kể $$\kappa_2(A)$$ lớn đến đâu?

## 2. Trực giác và Khám phá

Có hai triết lý hoàn toàn khác nhau để tạo ra $$A = Q R$$:

1. **Trực giao hóa cột (Gram–Schmidt):** Lấy từng cột $$a_j$$ của $$A$$, trừ đi các hình chiếu của nó lên các vector trực chuẩn đã có $$q_1, \dots, q_{j-1}$$.
   - **CGS (Cổ điển):** Tính cùng lúc mọi tích vô hướng $$r_{ij} = q_i^T a_j$$ rồi trừ một lượt. Khi $$a_j$$ gần nằm trong không gian các cột trước, sai số làm tròn của các thành phần không được khử sạch.
   - **MGS (Cải tiến):** Trừ hình chiếu lên $$q_1$$ trước, cập nhật $$v \leftarrow v - (q_1^T v) q_1$$, rồi mới chiếu phần dư **đã cập nhật** lên $$q_2$$, cứ thế tiếp tục. Về đại số giống hệt CGS, nhưng về số học MGS giảm sai số mất trực giao từ $$O(\kappa^2 u)$$ xuống $$O(\kappa u)$$!
2. **Triệt tiêu bằng biến đổi trực giao (Householder & Givens):** Thay vì biến đổi cột bằng phép trừ tam giác, ta nhân bên trái $$A$$ bởi một chuỗi các ma trận trực giao $$Q_k$$ ($$\kappa_2(Q_k) = 1$$) để đưa từng cột của $$A$$ về dạng tam giác trên $$R$$ — giống hệt khử Gauss nhưng dùng **phản xạ gương** thay cho phép trừ hàng! Kết quả luôn đạt trực giao tới tận mức máy $$\lVert Q^T Q - I \rVert_2 = O(u)$$, bất chấp $$\kappa_2(A)$$!

## 3. Định nghĩa và Kết quả chính

### Định nghĩa 4.2 (Phân rã QR đầy đủ và QR rút gọn)
Với $$A \in \mathbb{R}^{m \times n}$$ ($$m \ge n$$):
- **QR đầy đủ:** $$A = Q R$$ với $$Q \in \mathbb{R}^{m \times m}$$ trực giao ($$Q^T Q = I_m$$) và $$R = \begin{pmatrix} \hat{R} \\ 0 \end{pmatrix} \in \mathbb{R}^{m \times n}$$.
- **QR rút gọn (thin/economy):** $$A = \hat{Q} \hat{R}$$ với $$\hat{Q} \in \mathbb{R}^{m \times n}$$ ($$\hat{Q}^T \hat{Q} = I_n$$) và $$\hat{R} \in \mathbb{R}^{n \times n}$$ tam giác trên.

Nghiệm bình phương tối thiểu của $$\min \lVert Ax - b \rVert_2$$ giải ngay bằng thế ngược trên hệ tam giác $$n \times n$$:

$$\hat{R} x = \hat{Q}^T b.$$

### Định lý 4.6 (Phản xạ Householder)
Với mọi vector khác 0 $$x \in \mathbb{R}^k$$, đặt

$$v = x + \operatorname{sign}(x_1) \lVert x \rVert_2 \, e_1, \qquad H = I - 2 \frac{v v^T}{v^T v}$$

(quy ước $$\operatorname{sign}(0) = 1$$). Khi đó:
1. $$H$$ đối xứng và trực giao ($$H^T = H, \; H^2 = I$$);
2. $$H x = -\operatorname{sign}(x_1) \lVert x \rVert_2 \, e_1$$ (triệt tiêu toàn bộ $$k - 1$$ phần tử dưới phần tử đầu tiên!);
3. Việc chọn cùng dấu $$+\operatorname{sign}(x_1)$$ tránh triệt tiêu số học khi $$x$$ gần song song với $$e_1$$.

**Chi phí Householder QR:** $$2 m n^2 - \frac{2}{3} n^3$$ flops (khi $$m = n$$ là $$\frac{4}{3}n^3$$, gấp đôi LU nhưng không bao giờ cần chọn trụ và giữ $$\lVert Q^T Q - I \rVert_2 = O(u)$$).

### Phép quay Givens
Ma trận quay phẳng $$G(i, j, \theta)$$ chỉ khác $$I$$ ở bốn giao điểm hàng/cột $$i, j$$ với khối $$\begin{pmatrix} c & s \\ -s & c \end{pmatrix}$$ ($$c^2 + s^2 = 1$$). Chọn $$c = \frac{a}{\sqrt{a^2 + b^2}}, \; s = \frac{b}{\sqrt{a^2 + b^2}}$$ sẽ biến $$\begin{pmatrix} a \\ b \end{pmatrix} \mapsto \begin{pmatrix} r \\ 0 \end{pmatrix}$$, triệt tiêu **đúng một phần tử** $$b$$ mà không phá vỡ các phần tử 0 ở chỗ khác — lý tưởng cho ma trận dải và Hessenberg (Chương 5).

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 4.6: Phản xạ Householder cho vector $$x = (3, 4)^T$$
Ta có $$\lVert x \rVert_2 = 5$$ và $$\operatorname{sign}(x_1) = +1$$. Do đó:

$$v = \begin{pmatrix} 3 \\ 4 \end{pmatrix} + 5 \begin{pmatrix} 1 \\ 0 \end{pmatrix} = \begin{pmatrix} 8 \\ 4 \end{pmatrix}, \qquad v^T v = 80.$$

Không cần lập ma trận $$H$$ tường minh khi áp dụng lên bất kỳ vector $$y$$ nào — chỉ cần tính tích vô hướng:

$$H y = y - \frac{2 (v^T y)}{v^T v} v.$$

Kiểm tra với $$y = x = (3, 4)^T$$: $$v^T x = 24 + 16 = 40$$, suy ra

$$H x = \begin{pmatrix} 3 \\ 4 \end{pmatrix} - \frac{2(40)}{80} \begin{pmatrix} 8 \\ 4 \end{pmatrix} = \begin{pmatrix} -5 \\ 0 \end{pmatrix}!$$

### Ví dụ 4.7: Giải bình phương tối thiểu bằng Householder QR trong Python

```python
import numpy as np

eps = 1e-8
A = np.array([[1.0, 1.0], [eps, 0.0], [0.0, eps]])
b = np.array([2.0, eps, eps])  # nghiệm đúng x = [1, 1]

Q, R = np.linalg.qr(A, mode="reduced")
x_qr = np.linalg.solve(R, Q.T @ b)
print("Q^T Q - I norm:", np.linalg.norm(Q.T @ Q - np.eye(2)))  # ~1e-16
print("x_qr =", x_qr)                                           # [1. 1.]
```

## 5. Ứng dụng

1. **Hồi quy tuyến tính chuẩn trong thống kê (R `lm()`, MATLAB `\`).** Cả MATLAB và ngôn ngữ R đều dùng Householder QR (có chọn trụ cột) để giải bình phương tối thiểu mặc định.
2. **Cập nhật QR trực tuyến (Streaming / Lọc Kalman căn bậc hai).** Khi một dòng dữ liệu mới được thêm vào ma trận $$A$$, chỉ cần áp dụng $$n$$ phép quay Givens ($$O(n^2)$$) để cập nhật thừa số $$R$$ mà không cần phân rã lại từ đầu.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Tìm vector Householder $$v$$ và ma trận $$H$$ biến $$x = (1, 2, 2)^T$$ thành $$\pm 3 e_1$$.
2. Tìm cặp $$(c, s)$$ của phép quay Givens triệt tiêu phần tử thứ hai của vector $$(3, -4)^T$$.

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$\lVert x \rVert_2 = 3$$, $$v = (4, 2, 2)^T$$ (hoặc rút gọn $$(2, 1, 1)^T$$), $$H x = (-3, 0, 0)^T$$.
2. $$r = 5$$, $$c = 3/5 = 0.6$$, $$s = -4/5 = -0.8$$; kiểm tra $$c(3) + s(-4) = 5$$ và $$-s(3) + c(-4) = 0$$.

</details>

### Bậc 2: Hiểu khái niệm
3. Tại sao khi cài đặt Householder QR, ta **không bao giờ** lập tường minh ma trận $$H_k = I - \beta v v^T$$ rồi nhân ma trận–ma trận $$H_k A$$?
4. So sánh độ mất trực giao $$\lVert Q^T Q - I \rVert_2$$ của ba thuật toán: CGS, MGS và Householder QR trên ma trận có số điều kiện $$\kappa_2(A)$$ lớn.

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

3. Lập và nhân tường minh $$H_k A$$ tốn $$O(m^2 n)$$ mỗi bước (tổng $$O(m^2 n^2)$$), trong khi tính $$A - \beta v (v^T A)$$ chỉ là phép nhân vector–ma trận + cập nhật hạng 1, tốn $$O(mn)$$ mỗi bước!
4. CGS: $$O(\kappa^2 u)$$; MGS: $$O(\kappa u)$$; Householder QR: $$O(u)$$ (độc lập hoàn toàn với $$\kappa$$).

</details>

### Bậc 3: Phân tích và Chứng minh
5. Chứng minh $$\det(H) = -1$$ cho mọi phép phản xạ Householder $$H = I - 2 \frac{v v^T}{v^T v}$$ ($$v \ne 0$$).
6. Chứng minh nếu $$A \in \mathbb{R}^{m \times n}$$ có phân rã QR rút gọn $$A = \hat{Q} \hat{R}$$, thì thừa số Cholesky của $$A^T A$$ chính là $$\hat{R}^T$$ (sai khác dấu từng hàng để đường chéo dương).

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

5. $$H v = -v$$ (trị riêng $$-1$$ bội 1) và với mọi $$w \perp v$$ thì $$H w = w$$ (trị riêng $$+1$$ bội $$n - 1$$). Do đó $$\det(H) = (-1)(+1)^{n-1} = -1$$.
6. $$A^T A = \hat{R}^T \hat{Q}^T \hat{Q} \hat{R} = \hat{R}^T \hat{R}$$; theo tính duy nhất của Cholesky (Định lý 3.5), $$L = \hat{R}^T$$ sau khi chuẩn hóa đường chéo dương.

</details>

### Bậc 4: So sánh và Tư duy phản biện
7. Khi nào bạn chọn phép quay Givens thay vì phản xạ Householder để tính phân rã QR?

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

7. Dùng Householder cho ma trận dày ($$2mn^2 - \frac{2}{3}n^3$$ flops, nhanh hơn 1.5 lần so với Givens dày $$3mn^2 - n^3$$). Dùng Givens khi ma trận đã gần tam giác (ví dụ ma trận Hessenberg trên hoặc ma trận ba đường chéo) vì chỉ cần $$O(n)$$ phép quay thay vì $$O(n^2)$$.

</details>

### Bậc 5: Khám phá mở rộng
8. Cài đặt CGS, MGS và Householder QR trong Python rồi chạy trên ma trận Hilbert $$H_{10}$$. In bảng $$\lVert Q^T Q - I \rVert_2$$ của cả ba phương pháp.

## Tóm tắt
- Phân rã $$A = \hat{Q}\hat{R}$$ biến bình phương tối thiểu thành hệ tam giác $$\hat{R} x = \hat{Q}^T b$$ mà giữ nguyên số điều kiện $$\kappa_2(A)$$.
- Gram–Schmidt cải tiến (MGS) tốt hơn nhiều so với CGS, nhưng **phản xạ Householder** mới đạt trực giao tới mức máy $$O(u)$$ bất chấp $$\kappa_2(A)$$.
- Phép quay Givens là công cụ chuyên dụng để triệt tiêu chọn lọc từng phần tử trên ma trận dải, Hessenberg hoặc cập nhật trực tuyến.
