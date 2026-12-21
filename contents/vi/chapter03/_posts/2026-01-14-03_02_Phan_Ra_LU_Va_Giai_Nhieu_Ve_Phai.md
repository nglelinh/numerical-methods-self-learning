---
layout: post
title: "Phân rã LU, phân rã PA = LU và giải nhiều vế phải"
chapter: '03'
order: 2
lang: vi
categories:
- chapter03
lesson_type: required
excerpt: "Ghi lại toàn bộ quá trình khử Gauss vào hai ma trận tam giác L và U, tiết kiệm chi phí từ O(kn^3) xuống O(n^3 + kn^2) khi giải nhiều vế phải."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- diễn giải khử Gauss như một phép phân rã ma trận $$A = LU$$ (không đổi hàng) hoặc $$PA = LU$$ (có chọn trụ từng phần);
- lưu trữ gọn cả $$L$$ và $$U$$ ngay trên vùng nhớ của ma trận $$A$$ và giải $$Ax = b$$ qua hai bước thế tam giác $$Ly = Pb$$ và $$Ux = y$$ trong $$O(n^2)$$ phép toán;
- tính số phép toán tiết kiệm được khi giải $$k$$ hệ tuyến tính có cùng ma trận hệ số $$A$$ nhưng khác vế phải $$b^{(1)}, \dots, b^{(k)}$$;
- sử dụng `scipy.linalg.lu_factor` và `scipy.linalg.lu_solve` đúng cách trong Python.

</div>

## 1. Bài toán mở đầu

Trong mô phỏng động lực học kết cấu hoặc phương trình nhiệt ẩn theo thời gian, bạn cần giải hàng nghìn hệ phương trình tuyến tính liên tiếp có **cùng một ma trận hệ số** $$A$$ (kích thước $$n = 2000$$) nhưng vế phải $$b^{(1)}, b^{(2)}, \dots, b^{(1000)}$$ thay đổi ở mỗi bước thời gian.

Nếu mỗi bước bạn gọi lại khử Gauss từ đầu trên ma trận mở rộng $$[A \mid b^{(t)}]$$, tổng chi phí là $$1000 \times \frac{2}{3}(2000)^3 \approx 5.3 \times 10^{12}$$ phép toán. Trong khi đó, toàn bộ công việc nặng nhọc $$\frac{2}{3}n^3$$ của khử Gauss thực chất **chỉ phụ thuộc vào $$A$$**, hoàn toàn không phụ thuộc vào $$b$$! Làm thế nào để "đóng gói" kết quả khử Gauss của $$A$$ một lần duy nhất, rồi mỗi vế phải mới $$b^{(t)}$$ chỉ tốn $$2n^2$$ phép toán (giảm thời gian chạy hơn 300 lần)?

## 2. Trực giác và Khám phá

Mỗi bước khử cột $$k$$ trong khử Gauss tương đương với việc nhân bên trái $$A$$ bởi một **ma trận khử Gauss sơ cấp** $$M_k = I - m_k e_k^T$$, trong đó $$m_k = (0, \dots, 0, m_{k+1,k}, \dots, m_{n,k})^T$$ chứa các hệ số nhân ở cột $$k$$. Sau $$n - 1$$ bước (khi không cần đổi hàng):

$$M_{n-1} \cdots M_2 M_1 A = U.$$

Điều kỳ diệu nằm ở phép nghịch đảo $$L = M_1^{-1} M_2^{-1} \cdots M_{n-1}^{-1}$$:

1. Nghịch đảo của từng $$M_k$$ chỉ đơn giản là **đổi dấu** các hệ số nhân: $$M_k^{-1} = I + m_k e_k^T$$.
2. Khi nhân các $$M_k^{-1}$$ theo đúng thứ tự từ $$1$$ đến $$n - 1$$, các cột hệ số nhân **không hề trộn lẫn vào nhau**, mà xếp gọn gàng vào đúng vị trí dưới đường chéo chính của ma trận tam giác dưới đơn vị $$L$$!

Nói cách khác, phân rã $$A = LU$$ **chính là khử Gauss** — không phải một thuật toán mới, mà là cách ghi nhớ các hệ số nhân $$m_{ik}$$ vào $$L$$ thay vì vứt đi.

## 3. Định nghĩa và Kết quả chính

### Định nghĩa 3.1 (Phân rã $$LU$$ và $$PA = LU$$)
- Một **phân rã $$LU$$** của ma trận $$A \in \mathbb{R}^{n \times n}$$ là biểu diễn $$A = LU$$, với $$L$$ là ma trận tam giác dưới đơn vị ($$l_{ii} = 1$$) và $$U$$ là ma trận tam giác trên.
- Một **phân rã $$PA = LU$$** có thêm ma trận hoán vị $$P$$ (nhận được bằng cách thực hiện cùng các phép đổi hàng của chọn trụ từng phần trên ma trận đơn vị $$I$$), sao cho $$PA = LU$$ và $$\lvert l_{ij} \rvert \le 1$$ với mọi $$i > j$$.

### Định lý 3.3 (Điều kiện tồn tại duy nhất của $$A = LU$$ và sự tồn tại phổ quát của $$PA = LU$$)
1. Nếu mọi định thức con chính dẫn đầu $$A_{1:k, 1:k}$$ ($$k = 1, \dots, n - 1$$) đều khác 0, thì $$A$$ có phân rã $$A = LU$$ (với $$l_{ii} = 1$$) duy nhất.
2. Với **mọi** ma trận vuông $$A \in \mathbb{R}^{n \times n}$$ (kể cả khi một số định thức con chính bằng 0, ví dụ $$\begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$$), luôn tồn tại ma trận hoán vị $$P$$, ma trận tam giác dưới đơn vị $$L$$ (với $$\lvert l_{ij} \rvert \le 1$$) và ma trận tam giác trên $$U$$ sao cho $$PA = LU$$.

### Thuật toán 3.2 (Giải $$Ax = b$$ khi đã có $$PA = LU$$)
Vì $$PA = LU$$ nên $$Ax = b \iff PAx = Pb \iff LUx = Pb$$. Ta giải qua hai bước:

1. **Thế xuôi** ($$n^2 - n$$ phép toán): giải $$Ly = Pb$$ từ $$y_1$$ xuống $$y_n$:
   $$y_i = (Pb)_i - \sum_{j=1}^{i-1} l_{ij} y_j.$$
2. **Thế ngược** ($$n^2$$ phép toán): giải $$Ux = y$$ từ $$x_n$$ lên $$x_1$:
   $$x_i = \frac{1}{u_{ii}} \left( y_i - \sum_{j=i+1}^{n} u_{ij} x_j \right).$$

**Chi phí giải $$k$$ vế phải:** Phân rã $$PA = LU$$ một lần ($$\frac{2}{3}n^3$$), sau đó giải $$k$$ lần hai hệ tam giác ($$2kn^2$$), tổng cộng $$\frac{2}{3}n^3 + 2kn^2$$ thay vì $$\frac{2}{3}kn^3$$.

**Lưu ý lưu trữ tại chỗ (in-place):** Vì $$L$$ luôn có đường chéo toàn $$1$$, ta lưu phần tam giác trên $$U$$ vào phần tam giác trên (gồm cả đường chéo) của $$A$$, và lưu phần dưới đường chéo của $$L$$ vào phần dưới đường chéo của $$A$$. Còn $$P$$ chỉ cần một mảng số nguyên độ dài $$n$$ lưu hoán vị chỉ số hàng ($$O(n)$$ bộ nhớ thay vì $$O(n^2)$$).

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 3.3: Phân rã $$PA = LU$$ cho ma trận ở Ví dụ 3.1
Xét lại $$A = \begin{pmatrix} 2 & 1 & 1 \\ 4 & -6 & 0 \\ -2 & 7 & 2 \end{pmatrix}$$ và $$b = (5, -2, 9)^T$$.

- **Không chọn trụ ($$A = LU$$):**
  - Bước 1: $$m_{21} = 2, \; m_{31} = -1 \implies R_2 = (0, -8, -2), \; R_3 = (0, 8, 3)$.
  - Bước 2: $$m_{32} = -1 \implies R_3 = (0, 0, 1)$.
  Thu được:
  $$L_0 = \begin{pmatrix} 1 & 0 & 0 \\ 2 & 1 & 0 \\ -1 & -1 & 1 \end{pmatrix}, \qquad U_0 = \begin{pmatrix} 2 & 1 & 1 \\ 0 & -8 & -2 \\ 0 & 0 & 1 \end{pmatrix}.$$
  Lưu ý $$l_{21} = 2 > 1$$ do không chọn trụ.

- **Có chọn trụ từng phần ($$PA = LU$$):** Từ Ví dụ 3.1, ta đổi hàng 1 và hàng 2 ở bước 1 ($$m_{21} = 0.5, \; m_{31} = -0.5$$), không đổi hàng ở bước 2 ($$m_{32} = 1$$). Do đó:
  $$P = \begin{pmatrix} 0 & 1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & 1 \end{pmatrix}, \qquad L = \begin{pmatrix} 1 & 0 & 0 \\ 0.5 & 1 & 0 \\ -0.5 & 1 & 1 \end{pmatrix}, \qquad U = \begin{pmatrix} 4 & -6 & 0 \\ 0 & 4 & 1 \\ 0 & 0 & 1 \end{pmatrix}.$$
  Kiểm tra giải hệ: $$Pb = (-2, 5, 9)^T$$.
  - Thế xuôi $$Ly = Pb$$: $$y_1 = -2$$, $$y_2 = 5 - 0.5(-2) = 6$$, $$y_3 = 9 - (-0.5)(-2) - 1(6) = 2$$.
  - Thế ngược $$Ux = y$$: $$x_3 = 2$$, $$x_2 = (6 - 2)/4 = 1$$, $$x_1 = (-2 + 6)/4 = 1$$.

### Ví dụ 3.4: Tái sử dụng phân rã LU bằng `scipy.linalg`

```python
import numpy as np
from scipy.linalg import lu_factor, lu_solve

A = np.array([[2.0, 1.0, 1.0],
              [4.0, -6.0, 0.0],
              [-2.0, 7.0, 2.0]])

# Phân rã một lần duy nhất: O(2n^3/3)
lu_piv = lu_factor(A)

# Giải nhiều vế phải: mỗi lần chỉ O(2n^2)
for b in ([5.0, -2.0, 9.0], [1.0, 0.0, 1.0]):
    x = lu_solve(lu_piv, b)
    print(f"b={b} -> x={x}")
```

## 5. Ứng dụng

1. **Bước thời gian ẩn trong PDE và ODE cứng.** Với phương trình nhiệt $$\frac{u^{m+1} - u^m}{\Delta t} = D u^{m+1}$$, ma trận $$(I - \Delta t \, D)$$ không đổi suốt hàng nghìn bước thời gian. Phân rã $$PA = LU$$ một lần ở $$t = 0$$ biến mỗi bước thời gian thành hai phép thế tam giác siêu nhanh.
2. **Tính ma trận nghịch đảo có kiểm soát.** Khi thực sự cần cột của $$A^{-1}$$ (ví dụ ma trận hiệp phương sai trong thống kê), ta phân rã $$PA = LU$$ một lần rồi giải $$n$$ hệ $$Ax^{(j)} = e_j$$ — tổng chi phí $$\frac{2}{3}n^3 + 2n^3$$ (tối ưu còn $$2n^3$$ khi khai thác tính thưa của $$e_j$$).
3. **Lặp nghịch đảo tìm trị riêng (Inverse Iteration).** Trong Chương 5, tìm vector riêng ứng với trị riêng gần $$\mu$$ đòi hỏi giải lặp $$(A - \mu I) v^{(k+1)} = v^{(k)}$$; phân rã LU của $$A - \mu I$$ chỉ cần làm một lần trước vòng lặp.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Tìm phân rã $$A = LU$$ (không đổi hàng) của $$A = \begin{pmatrix} 3 & 1 & 2 \\ 6 & 3 & 4 \\ 3 & 1 & 5 \end{pmatrix}$$.
2. Cho sẵn $$L = \begin{pmatrix} 1 & 0 & 0 \\ 2 & 1 & 0 \\ -1 & 3 & 1 \end{pmatrix}$$, $$U = \begin{pmatrix} 2 & -1 & 1 \\ 0 & 3 & 2 \\ 0 & 0 & 4 \end{pmatrix}$$ và $$b = (4, 11, 13)^T$$. Giải $$LUx = b$$ bằng thế xuôi và thế ngược.
3. Tính $$\det(A)$$ từ phân rã $$PA = LU$$ ở Ví dụ 3.3.

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$L = \begin{pmatrix} 1 & 0 & 0 \\ 2 & 1 & 0 \\ 1 & 0 & 1 \end{pmatrix}$$, $$U = \begin{pmatrix} 3 & 1 & 2 \\ 0 & 1 & 0 \\ 0 & 0 & 3 \end{pmatrix}$$.
2. $$y = (4, 3, 8)^T \implies x_3 = 2, \; x_2 = -1/3, \; x_1 = 5/6$$.
3. Có 1 lần đổi hàng nên $$\det(P) = -1$$; $$\det(A) = (-1) \cdot (4 \cdot 4 \cdot 1) = -16$$.

</details>

### Bậc 2: Hiểu khái niệm
4. Chứng minh ma trận $$A = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$$ không có bất kỳ phân rã $$A = LU$$ nào, dù $$\det(A) = -1 \ne 0$$.
5. Khi thực hiện đổi hàng ở bước $$k$$ trong phân rã $$PA = LU$$, vì sao ta phải đổi luôn cả các phần tử đã lưu của $$L$$ ở các cột $$1, \dots, k - 1$$?

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

4. Nếu $$A = \begin{pmatrix} 1 & 0 \\ l & 1 \end{pmatrix} \begin{pmatrix} u_{11} & u_{12} \\ 0 & u_{22} \end{pmatrix}$$, thì $$u_{11} = a_{11} = 0$$, kéo theo $$a_{21} = l u_{11} = 0 \ne 1$$, vô lý.
5. Vì các hệ số nhân ở các cột trước gắn với phép biến đổi của chính hàng đó; nếu không hoán vị phần $$L$$ đã tính thì tích $$LU$$ sẽ không khớp với $$PA$$.

</details>

### Bậc 3: Phân tích và Chứng minh
6. Chứng minh rằng nếu $$A$$ khả nghịch và có phân rã $$A = L_1 U_1 = L_2 U_2$$ với $$L_1, L_2$$ tam giác dưới đơn vị và $$U_1, U_2$$ tam giác trên, thì $$L_1 = L_2$$ và $$U_1 = U_2$$.
7. Với $$M_k = I - m_k e_k^T$$ (trong đó $$m_k$$ có các thành phần từ $$1$$ đến $$k$$ bằng 0), chứng minh trực tiếp $$M_k^{-1} = I + m_k e_k^T$$ và $$M_1^{-1} M_2^{-1} = I + m_1 e_1^T + m_2 e_2^T$$.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

6. $$L_2^{-1} L_1 = U_2 U_1^{-1}$$. Vế trái là ma trận tam giác dưới đơn vị, vế phải là ma trận tam giác trên $$\implies$$ cả hai phải bằng $$I \implies L_1 = L_2, \; U_1 = U_2$$.
7. Vì $$e_k^T m_k = 0$$ nên $$(I - m_k e_k^T)(I + m_k e_k^T) = I - m_k (e_k^T m_k) e_k^T = I$$. Tương tự $$e_1^T m_2 = 0$$ nên $$(I + m_1 e_1^T)(I + m_2 e_2^T) = I + m_1 e_1^T + m_2 e_2^T$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
8. Cần giải $$k = 500$$ hệ tuyến tính kích thước $$n = 1000$$ có cùng ma trận $$A$$. Tính tỉ số số phép toán giữa việc gọi khử Gauss 500 lần so với phân rã $$PA = LU$$ một lần rồi giải 500 lần thế tam giác.

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

8. Gọi 500 lần: $$500 \times \frac{2}{3} \cdot 10^9 \approx 3.33 \times 10^{11}$$ flops. Phân rã 1 lần + 500 lần thế: $$\frac{2}{3} \cdot 10^9 + 500 \times 2 \cdot 10^6 \approx 1.67 \times 10^9$$ flops — nhanh hơn **200 lần**.

</details>

### Bậc 5: Khám phá mở rộng
9. Viết benchmark bằng `time.perf_counter()` trong Python so sánh `np.linalg.solve(A, b)` lặp 200 lần với `lu_factor` + `lu_solve` trên ma trận ngẫu nhiên $$n = 800$$, và kiểm tra độ lệch tối đa $$\max_j \lVert x_j^{\text{LU}} - x_j^{\text{solve}} \rVert_\infty$$.

## Tóm tắt
- Phân rã $$PA = LU$$ đóng gói toàn bộ quá trình khử Gauss có chọn trụ từng phần vào ma trận hoán vị $$P$$, tam giác dưới đơn vị $$L$$ ($$\lvert l_{ij} \rvert \le 1$$) và tam giác trên $$U$$.
- Chi phí phân rã là $$\frac{2}{3}n^3$$, còn mỗi lần giải $$Ax = b$$ mới chỉ tốn $$2n^2$$ phép toán thế xuôi và thế ngược.
- Mọi ma trận vuông đều có phân rã $$PA = LU$$, và khi giải nhiều vế phải có cùng $$A$$, luôn dùng `lu_factor` + `lu_solve` thay vì gọi `solve` lặp lại.
