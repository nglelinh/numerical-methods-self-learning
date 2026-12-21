---
layout: post
title: "Phân rã Cholesky cho ma trận đối xứng xác định dương"
chapter: '03'
order: 4
lang: vi
categories:
- chapter03
lesson_type: required
excerpt: "Phân rã A = L L^T tốn đúng một nửa số phép toán và bộ nhớ của LU, không cần chọn trụ mà vẫn ổn định tuyệt đối, và kiểm tra tính xác định dương."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- nhận diện ma trận đối xứng xác định dương (SPD) và liệt kê các tính chất cơ bản (đường chéo dương, trị riêng dương, định thức con chính dương);
- xây dựng công thức phân rã Cholesky $$A = L L^T$$ và thực hiện tính tay trên ma trận $$3 \times 3$$;
- chứng minh chi phí của Cholesky là $$\frac{1}{3} n^3 + O(n^2)$$ phép toán (bằng đúng một nửa phân rã LU) và giải thích vì sao Cholesky ổn định số mà **không cần chọn trụ**;
- dùng sự thành công hay thất bại của Cholesky làm phép kiểm tra nhanh nhất tính xác định dương của một ma trận đối xứng.

</div>

## 1. Bài toán mở đầu

Trong cơ học kết cấu, ma trận độ cứng $$K$$ luôn đối xứng và năng lượng biến dạng $$\frac{1}{2} u^T K u > 0$$ với mọi chuyển vị $$u \ne 0$$. Trong thống kê và học máy, ma trận hiệp phương sai $$\Sigma$$ hay ma trận nhân (kernel matrix) trong Gaussian Process cũng mang đúng cấu trúc đó: **đối xứng xác định dương** (Symmetric Positive Definite — viết tắt **SPD**).

Nếu bạn ném một ma trận SPD kích thước $$n = 5000$$ vào phân rã $$PA = LU$$ thông thường, bạn đang lãng phí gần một nửa thời gian tính toán và một nửa bộ nhớ RAM — bởi LU bỏ qua tính đối xứng của $$A$$ và phải kiểm tra đổi hàng ở mọi cột. Liệu có thể tận dụng cấu trúc SPD để cắt đôi chi phí xuống $$\frac{1}{3} n^3$$, bỏ hẳn chọn trụ mà vẫn giữ nguyên độ ổn định số học? Câu trả lời chính là **phân rã Cholesky** $$A = L L^T$$.

## 2. Trực giác và Khám phá

Với số thực dương $$a > 0$$, ta luôn lấy được căn bậc hai duy nhất $$l = \sqrt{a} > 0$$ sao cho $$a = l^2$$. Phân rã Cholesky là phép "lấy căn bậc hai tam giác" cho ma trận SPD: tìm ma trận tam giác dưới $$L$$ có các phần tử đường chéo dương sao cho

$$A = L L^T.$$

Vì $$L$$ chỉ có $$\frac{n(n+1)}{2}$$ phần tử khác 0 (nửa dưới tam giác), ta đồng nhất từng phần tử ở phần tam giác dưới của $$L L^T$$ với $$A$$ theo từng cột $$j = 1, \dots, n$$:

- Trên đường chéo: $$a_{jj} = \sum_{k=1}^{j} l_{jk}^2 \implies l_{jj} = \sqrt{a_{jj} - \sum_{k=1}^{j-1} l_{jk}^2}.$$
- Dưới đường chéo ($$i > j$$): $$a_{ij} = \sum_{k=1}^{j} l_{ik} l_{jk} \implies l_{ij} = \frac{1}{l_{jj}} \left( a_{ij} - \sum_{k=1}^{j-1} l_{ik} l_{jk} \right).$$

Nhìn ngay vào biểu thức dưới dấu căn: tổng các bình phương $$\sum_{k=1}^j l_{jk}^2 = a_{jj}$$ cho thấy **mọi phần tử của $$L$$ đều bị chặn tự động**:

$$\lvert l_{jk} \rvert \le \sqrt{a_{jj}} \le \max_i \sqrt{a_{ii}}!$$

Không có bất kỳ phần tử nào của $$L$$ có thể phình to vô kiểm soát như trong khử Gauss không chọn trụ. Chính bất đẳng thức đơn giản này đảm bảo Cholesky **ổn định ngược tuyệt đối mà không cần đổi hàng**!

## 3. Định nghĩa và Kết quả chính

### Định nghĩa 3.4 (Ma trận đối xứng xác định dương — SPD)
Ma trận $$A \in \mathbb{R}^{n \times n}$$ được gọi là **đối xứng xác định dương (SPD)** nếu:

1. $$A^T = A$$ (đối xứng);
2. $$x^T A x > 0$$ với mọi vector $$x \in \mathbb{R}^n, \; x \ne 0$$.

Các tính chất hệ quả trực tiếp của ma trận SPD:
- Mọi trị riêng của $$A$$ đều thực và dương ($$\lambda_i > 0$$).
- Mọi phần tử trên đường chéo đều dương ($$a_{ii} = e_i^T A e_i > 0$$), và phần tử lớn nhất về trị tuyệt đối của $$A$$ luôn nằm trên đường chéo chính.
- Mọi ma trận con chính dẫn đầu $$A_{1:k, 1:k}$$ đều là SPD (do đó khả nghịch).

### Định lý 3.5 (Định lý phân rã Cholesky)
Ma trận đối xứng $$A \in \mathbb{R}^{n \times n}$$ là xác định dương **khi và chỉ khi** tồn tại duy nhất một ma trận tam giác dưới $$L \in \mathbb{R}^{n \times n}$$ có các phần tử đường chéo dương ($$l_{ii} > 0$$) sao cho

$$A = L L^T.$$

**Chứng minh (ý chính bằng quy nạp theo $$n$$).**
- Chiều đảo ($$\Leftarrow$$): Nếu $$A = L L^T$$ với $$l_{ii} > 0$$ thì $$L$$ khả nghịch, nên với mọi $$x \ne 0$$ ta có $$L^T x \ne 0$$ và $$x^T A x = \lVert L^T x \rVert_2^2 > 0$$.
- Chiều thuận ($$\Rightarrow$$): Viết khối $$A = \begin{pmatrix} a_{11} & v^T \\ v & B \end{pmatrix}$$. Vì $$A$$ là SPD nên $$a_{11} > 0$$, đặt $$l_{11} = \sqrt{a_{11}}$$ và $$w = v / l_{11}$$. Khi đó
  $$A = \begin{pmatrix} l_{11} & 0 \\ w & I \end{pmatrix} \begin{pmatrix} 1 & 0 \\ 0 & S \end{pmatrix} \begin{pmatrix} l_{11} & w^T \\ 0 & I \end{pmatrix},$$
  trong đó $$S = B - w w^T = B - \frac{1}{a_{11}} v v^T$$ là **phần bù Schur** (Schur complement). Với mọi $$y \ne 0$$, chọn $$x = (-v^T y / a_{11}, y^T)^T \ne 0$$ ta kiểm tra ngay được $$y^T S y = x^T A x > 0$$, nên $$S$$ là ma trận SPD kích thước $$(n-1) \times (n-1)$$. Áp dụng giả thiết quy nạp $$S = L_2 L_2^T$$ hoàn tất chứng minh. $$\square$$

### Độ phức tạp và Kiểm tra SPD
- **Chi phí tính toán:** $$\frac{1}{3} n^3 + O(n^2)$$ phép toán (cộng $$n$$ phép lấy căn bậc hai) — **nhanh gấp đôi** phân rã $$PA = LU$$.
- **Bộ nhớ:** Chỉ cần lưu nửa tam giác dưới của $$A$$ (tiết kiệm 50% RAM).
- **Kiểm tra SPD thực hành:** Muốn kiểm tra xem một ma trận đối xứng $$A$$ có xác định dương hay không, **đừng tính tất cả trị riêng** (tốn $$O(n^3)$$ với hằng số lớn gấp ~10 lần). Hãy chạy Cholesky: nếu thuật toán hoàn tất mà mọi đại lượng dưới dấu căn đều dương thì $$A$$ là SPD; nếu gặp số $$\le 0$$ dưới dấu căn thì $$A$$ không SPD!

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 3.7: Tính tay phân rã Cholesky cho ma trận $$3 \times 3$$
Xét ma trận đối xứng

$$A = \begin{pmatrix} 4 & 2 & -2 \\ 2 & 10 & 2 \\ -2 & 2 & 6 \end{pmatrix}, \qquad b = \begin{pmatrix} 4 \\ 14 \\ 6 \end{pmatrix}.$$

Tính từng cột của $$L$$:
- **Cột 1:**
  $$l_{11} = \sqrt{4} = 2, \qquad l_{21} = \frac{2}{2} = 1, \qquad l_{31} = \frac{-2}{2} = -1.$$
- **Cột 2:**
  $$l_{22} = \sqrt{10 - 1^2} = \sqrt{9} = 3, \qquad l_{32} = \frac{2 - (-1)(1)}{3} = \frac{3}{3} = 1.$$
- **Cột 3:**
  $$l_{33} = \sqrt{6 - (-1)^2 - 1^2} = \sqrt{4} = 2.$$

Vậy

$$L = \begin{pmatrix} 2 & 0 & 0 \\ 1 & 3 & 0 \\ -1 & 1 & 2 \end{pmatrix}.$$

Giải $$Ax = b$$ qua hai bước thế tam giác:
1. Thế xuôi $$Ly = b$$: $$y_1 = 4/2 = 2$$; $$y_2 = (14 - 2)/3 = 4$$; $$y_3 = (6 - (-2) - 4)/2 = 2$$.
2. Thế ngược $$L^T x = y$$: $$x_3 = 2/2 = 1$$; $$x_2 = (4 - 1)/3 = 1$$; $$x_1 = (2 - 1 + 1)/2 = 1$$.

Nghiệm là $$x = (1, 1, 1)^T$$.

### Ví dụ 3.8: Cholesky trong Python (`scipy.linalg`)

```python
import numpy as np
from scipy.linalg import cho_factor, cho_solve

A = np.array([[4.0, 2.0, -2.0],
              [2.0, 10.0, 2.0],
              [-2.0, 2.0, 6.0]])
b = np.array([4.0, 14.0, 6.0])

c, lower = cho_factor(A, lower=True)
x = cho_solve((c, lower), b)
print("L =\n", np.tril(c))
print("x =", x)  # [1. 1. 1.]
```

## 5. Ứng dụng

1. **Sinh mẫu phân phối chuẩn nhiều chiều (Monte Carlo & Tài chính).** Nếu $$z \sim \mathcal{N}(0, I)$$ là vector chuẩn độc lập và $$\Sigma = L L^T$$, thì $$x = \mu + L z$$ tuân theo đúng phân phối $$\mathcal{N}(\mu, \Sigma)$$ vì $$\operatorname{Cov}(Lz) = L I L^T = \Sigma$$. Đây là bước cốt lõi khi mô phỏng danh mục tài sản có tương quan.
2. **Hồi quy Gaussian Process và lọc Kalman.** Tính log-hợp lý của Gaussian Process cần cả $$\Sigma^{-1} y$$ lẫn $$\log \det(\Sigma)$$; từ phân rã Cholesky $$\Sigma = L L^T$$, ta có ngay công thức chống tràn số $$\log \det(\Sigma) = 2 \sum_{i=1}^n \log l_{ii}$$.
3. **Phương pháp phần tử hữu hạn (FEM) cho PDE elliptic.** Ma trận độ cứng lắp ghép cho phương trình Poisson hoặc đàn hồi tuyến tính là ma trận SPD thưa; Cholesky thưa (Sparse Cholesky kết hợp sắp thứ tự đỉnh giảm điền đầy) là bộ giải trực tiếp tiêu chuẩn.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Tìm phân rã Cholesky $$A = L L^T$$ của $$A = \begin{pmatrix} 9 & 3 & -6 \\ 3 & 5 & 4 \\ -6 & 4 & 21 \end{pmatrix}$$.
2. Dùng Cholesky kiểm tra xem $$B = \begin{pmatrix} 4 & 6 \\ 6 & 8 \end{pmatrix}$$ có xác định dương hay không.
3. Biết phân rã Cholesky của $$A$$ có đường chéo $$l_{11} = 2, \; l_{22} = 3, \; l_{33} = 5$$. Tính $$\det(A)$$.

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$L = \begin{pmatrix} 3 & 0 & 0 \\ 1 & 2 & 0 \\ -2 & 3 & \sqrt{8} \end{pmatrix}$$ (kiểm tra lại: $$l_{33}^2 = 21 - 4 - 9 = 8 \implies l_{33} = 2\sqrt{2}$$).
2. $$l_{11} = 2, \; l_{21} = 3 \implies l_{22}^2 = 8 - 9 = -1 < 0$$. Vậy $$B$$ **không** xác định dương.
3. $$\det(A) = (\det L)^2 = (2 \cdot 3 \cdot 5)^2 = 900$$.

</details>

### Bậc 2: Hiểu khái niệm
4. Vì sao trong phân rã $$A = L D L^T$$ (với $$L$$ tam giác dưới đơn vị và $$D$$ là ma trận đường chéo) ta hoàn toàn **không cần lấy căn bậc hai**, và khi nào $$L D L^T$$ hữu dụng hơn Cholesky?
5. Nếu $$A$$ là ma trận SPD và ta dùng phân rã $$A = L L^T$$, chứng minh $$\lVert L \rVert_2 = \sqrt{\lVert A \rVert_2}$$ và $$\kappa_2(L) = \sqrt{\kappa_2(A)}$$.

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

4. $$A = L D L^T$$ tránh phép $$\sqrt{\cdot}$$ và hoạt động được cả cho ma trận đối xứng **bất định** (có trị riêng âm, miễn không gặp trụ 0 hoặc dùng chọn trụ khối Bunch–Kaufman), trong khi Cholesky chỉ áp dụng cho SPD.
5. $$\lVert L \rVert_2^2 = \lVert L L^T \rVert_2 = \lVert A \rVert_2$$ và tương tự $$\lVert L^{-1} \rVert_2^2 = \lVert A^{-1} \rVert_2$$, suy ra $$\kappa_2(L) = \sqrt{\kappa_2(A)}$$.

</details>

### Bậc 3: Phân tích và Chứng minh
6. Chứng minh phần tử lớn nhất về trị tuyệt đối của một ma trận SPD $$A$$ bắt buộc phải nằm trên đường chéo chính.
7. Chứng minh công thức $$\lVert L \rVert_F^2 = \operatorname{tr}(A)$$, trong đó $$\lVert L \rVert_F = \left(\sum_{i,j} l_{ij}^2\right)^{1/2}$$ là chuẩn Frobenius. Từ đó giải thích lại vì sao các phần tử của $$L$$ không thể bùng nổ.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

6. Nếu $$i \ne j$$, xét vector $$x = e_i \pm e_j$$: $$x^T A x = a_{ii} + a_{jj} \pm 2 a_{ij} > 0 \implies \lvert a_{ij} \rvert < \frac{a_{ii} + a_{jj}}{2} \le \max(a_{ii}, a_{jj})$$.
7. $$\lVert L \rVert_F^2 = \operatorname{tr}(L L^T) = \operatorname{tr}(A) = \sum_{i=1}^n a_{ii}$$. Do đó $$\max_{i,j} \lvert l_{ij} \rvert \le \sqrt{\max_i a_{ii}}$$, hệ số tăng trưởng luôn bị chặn chặt.

</details>

### Bậc 4: So sánh và Tư duy phản biện
8. Một ma trận hiệp phương sai thực nghiệm $$\hat{\Sigma}$$ có kích thước $$500 \times 500$$ lý thuyết là nửa xác định dương, nhưng do sai số làm tròn có một trị riêng nhỏ bằng $$-10^{-15}$$. Chuyện gì xảy ra khi gọi `cho_factor` và cách xử lý thực hành trong Gaussian Process là gì?

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

8. `cho_factor` sẽ báo lỗi `LinAlgError` (ma trận không xác định dương) khi gặp số âm dưới dấu căn. Thực hành chuẩn là thêm một lượng nhiễu đường chéo nhỏ (**jitter / nugget**) $$\hat{\Sigma} + \epsilon I$$ (ví dụ $$\epsilon = 10^{-8}$$ hoặc $$10^{-6}$$) để dịch toàn bộ trị riêng lên dương và cải thiện số điều kiện.

</details>

### Bậc 5: Khám phá mở rộng
9. Viết hàm Python tự cài đặt `cholesky(A)` theo công thức cột ở Mục 2, kiểm tra độ chính xác $$\lVert A - L L^T \rVert_\infty$$ trên ma trận SPD ngẫu nhiên $$A = B^T B + I$$ kích thước $$n = 200$$ và so sánh thời gian chạy giữa `cho_factor` và `lu_factor` ở $$n = 2000$$.

## Tóm tắt
- Ma trận đối xứng $$A$$ là SPD khi và chỉ khi có phân rã Cholesky duy nhất $$A = L L^T$$ với đường chéo $$L$$ dương.
- Cholesky tốn $$\frac{1}{3} n^3$$ phép toán và nửa bộ nhớ so với phân rã LU, đồng thời tự động ổn định ngược mà không cần chọn trụ vì $$\lvert l_{ij} \rvert \le \sqrt{a_{ii}}$$.
- Trong thực hành, gọi Cholesky là cách nhanh nhất để vừa giải hệ SPD, vừa tính $$\log\det(A) = 2\sum \log l_{ii}$$, vừa kiểm tra tính xác định dương.
