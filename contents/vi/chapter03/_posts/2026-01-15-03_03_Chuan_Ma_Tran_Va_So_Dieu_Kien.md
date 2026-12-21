---
layout: post
title: "Chuẩn vector, chuẩn ma trận và số điều kiện của hệ tuyến tính"
chapter: '03'
order: 3
lang: vi
categories:
- chapter03
lesson_type: required
excerpt: "Tại sao phần dư r = b - A x_hat nhỏ không đảm bảo nghiệm đúng, bất đẳng thức nhiễu theo số điều kiện kappa(A) và ma trận Hilbert."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- tính nhanh chuẩn vector $$\lVert x \rVert_1, \lVert x \rVert_2, \lVert x \rVert_\infty$$ và chuẩn ma trận cảm sinh $$\lVert A \rVert_1, \lVert A \rVert_\infty, \lVert A \rVert_2$$;
- phát biểu và chứng minh bất đẳng thức nhạy cảm $$\frac{\lVert \Delta x \rVert}{\lVert x \rVert} \le \kappa(A) \frac{\lVert \Delta b \rVert}{\lVert b \rVert}$$ theo số điều kiện $$\kappa(A) = \lVert A \rVert \lVert A^{-1} \rVert$$;
- giải thích tại sao **phần dư nhỏ** ($$\lVert b - A\hat{x} \rVert \approx 0$$) không đồng nghĩa với **sai số nghiệm nhỏ** khi $$\kappa(A)$$ lớn;
- ước lượng số chữ số thập phân mất đi ($$\approx \log_{10} \kappa(A)$$) trên hệ điều kiện xấu như ma trận Hilbert.

</div>

## 1. Bài toán mở đầu

Xét hai hệ phương trình $$2 \times 2$$ chỉ khác nhau đúng $$0.0001$$ ($$0.005\%$$) ở một thành phần vế phải:

$$\begin{pmatrix} 1 & 1 \\ 1 & 1.0001 \end{pmatrix} \begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} 2 \\ 2.0001 \end{pmatrix} \quad \text{và} \quad \begin{pmatrix} 1 & 1 \\ 1 & 1.0001 \end{pmatrix} \begin{pmatrix} \tilde{x}_1 \\ \tilde{x}_2 \end{pmatrix} = \begin{pmatrix} 2 \\ 2.0002 \end{pmatrix}.$$

Hệ đầu có nghiệm $$x = (1, 1)^T$$; hệ sau có nghiệm $$\tilde{x} = (0, 2)^T$$! Một nhiễu tương đối vỏn vẹn $$5 \times 10^{-5}$$ ở $$b$$ đã khuếch đại thành sai số tương đối **100%** ở $$x$$ (hệ số khuếch đại $$20\,000$$ lần).

Tréo ngoe hơn: nếu bạn thử thay $$\tilde{x} = (0, 2)^T$$ vào hệ đầu tiên và kiểm tra **phần dư** (residual), bạn thấy $$r = b - A\tilde{x} = (0, -0.0001)^T$$ — cực kỳ nhỏ — dù $$\tilde{x}$$ sai hoàn toàn! Phải dùng đại lượng nào để đo trước độ nhạy vốn có của ma trận $$A$$?

## 2. Trực giác và Khám phá

Về mặt hình học, mỗi phương trình trong hệ $$2 \times 2$$ là một đường thẳng. Hai đường thẳng $$x_1 + x_2 = 2$$ và $$x_1 + 1.0001 x_2 = 2.0001$$ gần như **song song** với nhau. Khi bạn dịch nhẹ một đường thẳng đi $$0.0001$$ đơn vị, giao điểm của hai đường gần song song trượt đi một đoạn khổng lồ dọc theo hướng chung của chúng.

Để đo độ "gần suy biến" này một cách chính xác cho mọi kích thước $$n$$, ta không dùng $$\det(A)$$! Ma trận $$10^{-5} I_{100}$$ có định thức $$10^{-500}$$ nhưng hoàn toàn hoàn hảo về mặt số học (mỗi ẩn chỉ là $$10^5 b_i$$). Ngược lại, ma trận tam giác trên với đường chéo toàn $$1$$ có thể có định thức đúng bằng $$1$$ nhưng vẫn cực kỳ xấu điều kiện. Đại lượng đúng phải là tỉ số giữa độ giãn lớn nhất và độ co nhỏ nhất của $$A$$ — chính là **số điều kiện** $$\kappa(A)$$.

## 3. Định nghĩa và Kết quả chính

### Định nghĩa 3.2 (Chuẩn vector và Chuẩn ma trận cảm sinh)
Với $$x \in \mathbb{R}^n$$ và $$A \in \mathbb{R}^{n \times n}$$, các chuẩn phổ biến nhất là:

$$\lVert x \rVert_1 = \sum_{i=1}^n \lvert x_i \rvert, \qquad \lVert x \rVert_2 = \left(\sum_{i=1}^n x_i^2\right)^{1/2}, \qquad \lVert x \rVert_\infty = \max_{1 \le i \le n} \lvert x_i \rvert.$$

**Chuẩn ma trận cảm sinh** (operator norm) ứng với chuẩn vector $$\lVert \cdot \rVert_p$$ được định nghĩa là $$\lVert A \rVert_p = \max_{x \ne 0} \frac{\lVert Ax \rVert_p}{\lVert x \rVert_p}$$, với các công thức tường minh:

- $$\lVert A \rVert_1 = \max_{1 \le j \le n} \sum_{i=1}^n \lvert a_{ij} \rvert$$ (tổng trị tuyệt đối **cột** lớn nhất);
- $$\lVert A \rVert_\infty = \max_{1 \le i \le n} \sum_{j=1}^n \lvert a_{ij} \rvert$$ (tổng trị tuyệt đối **hàng** lớn nhất);
- $$\lVert A \rVert_2 = \sigma_{\max}(A) = \sqrt{\rho(A^T A)}$$ (giá trị kỳ dị lớn nhất).

Mọi chuẩn ma trận cảm sinh đều thỏa tính chất tương thích $$\lVert Ax \rVert \le \lVert A \rVert \lVert x \rVert$$ và $$\lVert AB \rVert \le \lVert A \rVert \lVert B \rVert$$.

### Định nghĩa 3.3 (Số điều kiện ma trận)
Với ma trận khả nghịch $$A \in \mathbb{R}^{n \times n}$$, **số điều kiện** (condition number) theo chuẩn $$\lVert \cdot \rVert$$ là

$$\kappa(A) = \lVert A \rVert \lVert A^{-1} \rVert.$$

Vì $$1 = \lVert I \rVert = \lVert A A^{-1} \rVert \le \lVert A \rVert \lVert A^{-1} \rVert$$, ta luôn có $$\kappa(A) \ge 1$$. Trong chuẩn 2, $$\kappa_2(A) = \sigma_{\max}(A) / \sigma_{\min}(A)$$, và mọi ma trận trực giao $$Q$$ đều có $$\kappa_2(Q) = 1$$ (tốt điều kiện nhất có thể).

### Định lý 3.4 (Chặn nhiễu nghiệm theo số điều kiện)
Giả sử $$Ax = b$$ ($$b \ne 0$$) và $$A(x + \Delta x) = b + \Delta b$$. Khi đó:

$$\frac{1}{\kappa(A)} \frac{\lVert \Delta b \rVert}{\lVert b \rVert} \le \frac{\lVert \Delta x \rVert}{\lVert x \rVert} \le \kappa(A) \frac{\lVert \Delta b \rVert}{\lVert b \rVert}.$$

Tổng quát hơn, nếu có nghiệm xấp xỉ $$\hat{x}$$ với phần dư $$r = b - A\hat{x}$$, thì sai số tương đối thỏa mãn

$$\frac{\lVert x - \hat{x} \rVert}{\lVert x \rVert} \le \kappa(A) \frac{\lVert r \rVert}{\lVert b \rVert}.$$

**Chứng minh.** Từ $$A \Delta x = \Delta b$$ suy ra $$\Delta x = A^{-1} \Delta b$$, nên $$\lVert \Delta x \rVert \le \lVert A^{-1} \rVert \lVert \Delta b \rVert$$. Mặt khác $$\lVert b \rVert = \lVert Ax \rVert \le \lVert A \rVert \lVert x \rVert \implies \frac{1}{\lVert x \rVert} \le \frac{\lVert A \rVert}{\lVert b \rVert}$$. Nhân hai bất đẳng thức thu được vế phải. Vế trái chứng minh tương tự từ $$\lVert \Delta b \rVert \le \lVert A \rVert \lVert \Delta x \rVert$$ và $$\lVert x \rVert \le \lVert A^{-1} \rVert \lVert b \rVert$$. $$\square$$

**Quy tắc kinh nghiệm mất chữ số:** Trong số học `float64` ($$u \approx 1.1 \times 10^{-16}$$, khoảng 16 chữ số thập phân), khử Gauss ổn định ngược tạo ra sai số tương đương nhiễu tương đối cỡ $$u$$, nên sai số nghiệm cỡ $$\kappa(A) \cdot u$$. Nói gọn lại: nếu $$\kappa(A) \approx 10^k$$, bạn nên kỳ vọng **mất tối đa khoảng $$k$$ chữ số thập phân** độ chính xác; khi $$\kappa(A) \ge 10^{16}$$, nghiệm `float64` có thể không còn chữ số nào đáng tin.

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 3.5: Tính $$\kappa_\infty(A)$$ cho hệ ở Bài toán mở đầu
Với $$A = \begin{pmatrix} 1 & 1 \\ 1 & 1.0001 \end{pmatrix}$$, ta có $$\det(A) = 10^{-4}$$ và

$$A^{-1} = 10^4 \begin{pmatrix} 1.0001 & -1 \\ -1 & 1 \end{pmatrix}.$$

Do đó $$\lVert A \rVert_\infty = 1 + 1.0001 = 2.0001$$ và $$\lVert A^{-1} \rVert_\infty = 10^4 (1.0001 + 1) = 20001$$, suy ra

$$\kappa_\infty(A) = 2.0001 \times 20001 \approx 40\,004.$$

Với $$\frac{\lVert \Delta b \rVert_\infty}{\lVert b \rVert_\infty} = \frac{10^{-4}}{2.0001} \approx 5 \times 10^{-5}$$, Định lý 3.4 chặn trên sai số tương đối là $$40\,004 \times 5 \times 10^{-5} \approx 2.0$$, hoàn toàn giải thích bước nhảy 100% thực tế từ $$(1, 1)^T$$ sang $$(0, 2)^T$$.

### Ví dụ 3.6: Ma trận Hilbert — bài kiểm tra khắc nghiệt nhất
**Ma trận Hilbert** $$H_n$$ có phần tử $$(H_n)_{ij} = \frac{1}{i + j - 1}$$ ($$1 \le i, j \le n$$), xuất hiện tự nhiên khi xấp xỉ bình phương tối thiểu theo cơ sở đơn thức $$1, x, x^2, \dots, x^{n-1}$$ trên $$[0, 1]$$. Số điều kiện của $$H_n$$ tăng theo hàm mũ của $$n$$:

| Kích thước $$n$$ | $$\kappa_2(H_n)$$ | $$\kappa_\infty(H_n)$$ | Số chữ số `float64` còn tin cậy |
|---:|---:|---:|---:|
| 2 | $$1.93 \times 10^{1}$$ | $$2.70 \times 10^{1}$$ | $$\approx 15$$ |
| 4 | $$1.55 \times 10^{4}$$ | $$2.84 \times 10^{4}$$ | $$\approx 12$$ |
| 6 | $$1.50 \times 10^{7}$$ | $$2.91 \times 10^{7}$$ | $$\approx 9$$ |
| 8 | $$1.53 \times 10^{10}$$ | $$3.39 \times 10^{10}$$ | $$\approx 6$$ |
| 10 | $$1.60 \times 10^{13}$$ | $$3.54 \times 10^{13}$$ | $$\approx 3$$ |
| 12 | $$1.64 \times 10^{16}$$ | $$3.99 \times 10^{16}$$ | $$0$$ (hỏng hoàn toàn!) |

Chỉ mới ở kích thước $$n = 12$$, ma trận Hilbert đã làm cạn sạch cả 16 chữ số của `float64` — ngay cả khi bạn dùng chọn trụ toàn phần! Khắc phục bài toán điều kiện xấu đòi hỏi đổi bài toán (ví dụ chuyển từ cơ sở đơn thức sang đa thức trực giao Legendre/Chebyshev ở Chương 6), chứ không thể chỉ đổi thuật toán giải.

## 5. Ứng dụng

1. **Đa cộng tuyến trong hồi quy tuyến tính.** Khi hai biến giải thích trong ma trận thiết kế $$X$$ tương quan rất mạnh, ma trận chuẩn $$X^T X$$ có số điều kiện $$\kappa_2(X^T X) = \kappa_2(X)^2$$ (bình phương độ xấu!), làm hệ số hồi quy ước lượng nhảy loạn xạ khi thêm bớt vài mẫu dữ liệu. Đây là lý do Chương 4 ưu tiên giải bình phương tối thiểu bằng phân rã QR hoặc SVD thay vì lập phương trình chuẩn $$X^T X$$.
2. **Ước lượng số điều kiện trong $$O(n^2)$$ (Hager–Higham).** Tính $$\kappa(A)$$ trực tiếp qua $$A^{-1}$$ tốn $$O(n^3)$$, nhưng sau khi đã có phân rã $$PA = LU$$, các thư viện như LAPACK (`dgecon`) ước lượng $$\lVert A^{-1} \rVert_1$$ chỉ trong vài bước giải tam giác $$O(n^2)$$ để cảnh báo người dùng khi ma trận gần suy biến.
3. **Làm mịn lặp (Iterative Refinement).** Nếu $$\kappa(A) \approx 10^8$$ trong `float64`, ta có thể tính phần dư $$r = b - A\hat{x}$$ ở độ chính xác cao hơn (hoặc `float128`), giải $$A \delta = r$$ bằng chính phân rã LU cũ rồi cập nhật $$\hat{x} \leftarrow \hat{x} + \delta$$ để phục hồi thêm nhiều chữ số chính xác.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Cho $$A = \begin{pmatrix} 1 & -2 & 3 \\ 0 & 4 & -1 \\ -5 & 2 & 1 \end{pmatrix}$$. Tính $$\lVert A \rVert_1$$ và $$\lVert A \rVert_\infty$$.
2. Tính $$\kappa_1(A)$$ và $$\kappa_\infty(A)$$ cho ma trận đường chéo $$D = \operatorname{diag}(100, 0.5, 0.01)$$.
3. Một hệ tuyến tính có $$\kappa_2(A) = 10^9$$ và nghiệm số $$\hat{x}$$ có phần dư tương đối $$\lVert r \rVert_2 / \lVert b \rVert_2 = 10^{-14}$$. Chặn trên cho sai số tương đối $$\lVert x - \hat{x} \rVert_2 / \lVert x \rVert_2$$ là bao nhiêu?

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. Tổng cột: $$(6, 8, 5) \implies \lVert A \rVert_1 = 8$$. Tổng hàng: $$(6, 5, 8) \implies \lVert A \rVert_\infty = 8$$.
2. $$\lVert D \rVert_1 = \lVert D \rVert_\infty = 100$$, $$\lVert D^{-1} \rVert_1 = \lVert D^{-1} \rVert_\infty = 100 \implies \kappa_1(D) = \kappa_\infty(D) = 10^4$$.
3. $$\frac{\lVert x - \hat{x} \rVert_2}{\lVert x \rVert_2} \le 10^9 \times 10^{-14} = 10^{-5}$$ (tối đa còn khoảng 5 chữ số đúng).

</details>

### Bậc 2: Hiểu khái niệm
4. Cho ví dụ một ma trận $$A \in \mathbb{R}^{n \times n}$$ có $$\det(A) = 1$$ nhưng $$\kappa_\infty(A) \ge 10^8$$.
5. Giải thích vì sao nhân cả ma trận $$A$$ với hằng số $$\alpha \ne 0$$ không làm thay đổi số điều kiện $$\kappa(\alpha A) = \kappa(A)$$.

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

4. $$A = \operatorname{diag}(10^4, 10^{-4})$$ có $$\det(A) = 1$$ nhưng $$\kappa_\infty(A) = 10^4 \cdot 10^4 = 10^8$$.
5. $$\kappa(\alpha A) = \lVert \alpha A \rVert \lVert (\alpha A)^{-1} \rVert = \lvert \alpha \rvert \lVert A \rVert \cdot \lvert \alpha \rvert^{-1} \lVert A^{-1} \rVert = \kappa(A)$$.

</details>

### Bậc 3: Phân tích và Chứng minh
6. Chứng minh đẳng thức $$\lVert A \rVert_\infty = \max_{1 \le i \le n} \sum_{j=1}^n \lvert a_{ij} \rvert$$ bằng cách chứng minh bất đẳng thức $$\le$$ rồi chỉ ra một vector $$x$$ có $$\lVert x \rVert_\infty = 1$$ đạt dấu bằng.
7. Giả sử ma trận hệ số bị nhiễu từ $$A$$ thành $$A + \Delta A$$ (với $$\lVert A^{-1} \rVert \lVert \Delta A \rVert < 1$$) trong khi $$b$$ giữ nguyên. Chứng minh:
   $$\frac{\lVert \Delta x \rVert}{\lVert x + \Delta x \rVert} \le \kappa(A) \frac{\lVert \Delta A \rVert}{\lVert A \rVert}.$$

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

6. Với mọi $$x$$ có $$\lVert x \rVert_\infty = 1$$: $$\lvert (Ax)_i \rvert \le \sum_j \lvert a_{ij} \rvert \lvert x_j \rvert \le \sum_j \lvert a_{ij} \rvert \implies \lVert Ax \rVert_\infty \le \max_i \sum_j \lvert a_{ij} \rvert$$. Chọn hàng $$i^*$$ đạt cực đại và đặt $$x_j = \operatorname{sign}(a_{i^* j})$$ (hoặc $$1$$ nếu $$0$$), ta có $$\lVert x \rVert_\infty = 1$$ và $$(Ax)_{i^*} = \sum_j \lvert a_{i^* j} \rvert$$.
7. Từ $$(A + \Delta A)(x + \Delta x) = Ax$$ suy ra $$A \Delta x = -\Delta A (x + \Delta x) \implies \Delta x = -A^{-1} \Delta A (x + \Delta x)$$. Lấy chuẩn hai vế: $$\lVert \Delta x \rVert \le \lVert A^{-1} \rVert \lVert \Delta A \rVert \lVert x + \Delta x \rVert = \kappa(A) \frac{\lVert \Delta A \rVert}{\lVert A \rVert} \lVert x + \Delta x \rVert$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
8. Một kỹ sư giải hệ $$Ax = b$$ bằng `numpy.linalg.solve` và báo cáo: *"Phần dư $$\lVert b - A\hat{x} \rVert_\infty = 2 \times 10^{-15}$$, chứng tỏ nghiệm $$\hat{x}$$ chính xác tới 14 chữ số."* Hãy phản bác kết luận này một cách chặt chẽ và nêu điều kiện cần kiểm tra thêm.

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

8. Phần dư nhỏ chỉ chứng tỏ **ổn định ngược** ($$\hat{x}$$ là nghiệm đúng của một hệ gần $$Ax = b$$), không chứng tỏ **sai số xuôi** nhỏ. Nếu $$\kappa_\infty(A) = 10^{12}$$ và $$\lVert b \rVert_\infty = 1$$, sai số tương đối $$\lVert x - \hat{x} \rVert_\infty / \lVert x \rVert_\infty$$ vẫn có thể lớn tới $$2 \times 10^{-3}$$ (chỉ đúng 2–3 chữ số). Cần kiểm tra thêm ước lượng $$\kappa(A)$$ (`np.linalg.cond(A)`).

</details>

### Bậc 5: Khám phá mở rộng
9. Viết script Python tạo hệ $$H_n x = b$$ với nghiệm đúng $$x = (1, 1, \dots, 1)^T$$ ($$b = H_n \mathbf{1}$$) cho $$n = 2, 4, \dots, 14$$. Giải bằng `np.linalg.solve(H_n, b)` và in ra bảng gồm: $$n$$, $$\kappa_2(H_n)$$, phần dư tương đối $$\lVert b - H_n \hat{x} \rVert_2 / \lVert b \rVert_2$$ và sai số tương đối thật $$\lVert \hat{x} - \mathbf{1} \rVert_2 / \lVert \mathbf{1} \rVert_2$$.

## Tóm tắt
- Chuẩn ma trận cảm sinh đo độ giãn cực đại của ánh xạ tuyến tính: $$\lVert A \rVert_1$$ là tổng trị tuyệt đối cột lớn nhất, $$\lVert A \rVert_\infty$$ là tổng hàng lớn nhất, và $$\lVert A \rVert_2 = \sigma_{\max}(A)$$.
- Số điều kiện $$\kappa(A) = \lVert A \rVert \lVert A^{-1} \rVert \ge 1$$ quyết định độ nhạy của nghiệm $$x$$ trước nhiễu ở $$A$$ hoặc $$b$$; khi $$\kappa(A) \approx 10^k$$, ta có thể mất tới $$k$$ chữ số chính xác.
- Phần dư nhỏ không đảm bảo sai số nghiệm nhỏ; đừng bao giờ dùng $$\det(A)$$ để phán đoán điều kiện ma trận.
