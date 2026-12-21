---
layout: post
title: "Phương pháp Gradient liên hợp (CG) và tiền điều kiện"
chapter: '04'
order: 2
lang: vi
categories:
- chapter04
lesson_type: required
excerpt: "Biến hệ SPD Ax = b thành bài toán cực tiểu toàn phương, hướng liên hợp A-trực giao, tốc độ hội tụ theo căn bậc hai của kappa(A) và tiền điều kiện PCG."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- chuyển đổi hệ tuyến tính SPD $$Ax = b$$ sang bài toán tối ưu hàm toàn phương lồi $$\phi(x) = \frac{1}{2} x^T A x - b^T x$$;
- giải thích tại sao Gradient Descent bị zích-zắc khi $$\kappa_2(A)$$ lớn và cách **Gradient liên hợp (CG)** chọn các hướng $$A$$-liên hợp để hội tụ trong tối đa $$n$$ bước (số học chính xác);
- sử dụng chặn sai số theo chuẩn năng lượng $$\lVert e_k \rVert_A \le 2 \left(\frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1}\right)^k \lVert e_0 \rVert_A$$ để ước lượng số bước lặp;
- hiểu nguyên lý **Tiền điều kiện (PCG)** nhằm nén phổ trị riêng và tăng tốc CG trên ma trận thưa thực tế.

</div>

## 1. Bài toán mở đầu

Giả sử bạn cần giải hệ SPD thưa $$Ax = b$$ kích thước $$n = 500\,000$$ với số điều kiện $$\kappa_2(A) = 10^4$$. Phương pháp hạ gradient thông thường (Steepest Descent) trên hàm $$\phi(x) = \frac{1}{2} x^T A x - b^T x$$ co sai số theo hệ số $$\frac{\kappa - 1}{\kappa + 1} \approx 0.9998$$ mỗi bước — cần tới khoảng **70\,000 bước lặp** để giảm sai số xuống $$10^{-6}$$!

Bằng đúng một thay đổi nhỏ trong cách chọn hướng tìm kiếm — chỉ cần thêm **một số vô hướng** $$\beta_k$$ và giữ lại hướng bước trước $$p_{k-1}$$ — phương pháp **Gradient liên hợp (Conjugate Gradient — CG)** của Hestenes và Stiefel (1952) thay $$\kappa$$ bằng **$$\sqrt{\kappa}$$**! Với $$\kappa = 10^4$$, $$\sqrt{\kappa} = 100$$, số bước lặp rơi thẳng từ 70\,000 xuống chỉ còn khoảng **700 bước**! Điều kỳ diệu hình học nào đứng sau phép đổi $$\kappa \to \sqrt{\kappa}$$ đó?

## 2. Trực giác và Khám phá

Với ma trận SPD $$A$$, hàm toàn phương

$$\phi(x) = \frac{1}{2} x^T A x - b^T x$$

là hàm lồi chặt có gradient $$\nabla \phi(x) = Ax - b = -r(x)$$. Do đó cực tiểu duy nhất của $$\phi$$ chính là nghiệm của $$Ax = b$$.

Các đường đồng mức của $$\phi(x)$$ là những siêu ellipsoid có tỉ số trục lớn nhất trên trục nhỏ nhất bằng $$\sqrt{\kappa_2(A)}$$. Khi $$\kappa_2(A)$$ lớn, thung lũng của $$\phi$$ hẹp và dài ngoằng: hướng dốc nhất $$-r_k$$ vuông góc với đường đồng mức nên cứ nảy qua nảy lại hai bên vách hẹp (zích-zắc).

Ý tưởng của CG: thay vì đi theo $$-r_k$$, ta chọn một họ hướng tìm kiếm $$p_0, p_1, \dots, p_{n-1}$$ **$$A$$-liên hợp** với nhau:

$$p_i^T A p_j = 0 \qquad (i \ne j).$$

Trong phép đổi biến tọa độ $$y = A^{1/2} x$$, siêu ellipsoid biến thành **hình cầu tròn trịa**, và các hướng $$A$$-liên hợp trở thành **các trục trực giao**! Cực tiểu hóa theo từng trục trực giao một lần duy nhất sẽ chạm đúng tâm cầu sau tối đa $$n$$ bước — và thậm chí nhanh hơn rất nhiều nếu các trị riêng của $$A$$ gom thành cụm!

## 3. Định nghĩa và Kết quả chính

### Thuật toán 4.1 (Gradient liên hợp — CG)
Cho ma trận SPD $$A \in \mathbb{R}^{n \times n}$$, $$b \in \mathbb{R}^n$$ và điểm đầu $$x_0$$:

1. Đặt $$r_0 = b - A x_0$$, $$p_0 = r_0$$.
2. Với $$k = 0, 1, 2, \dots$$ cho tới khi $$\lVert r_k \rVert_2 \le \varepsilon \lVert b \rVert_2$$:
   $$\alpha_k = \frac{r_k^T r_k}{p_k^T A p_k}, \qquad x_{k+1} = x_k + \alpha_k p_k, \qquad r_{k+1} = r_k - \alpha_k A p_k,$$
   $$\beta_k = \frac{r_{k+1}^T r_{k+1}}{r_k^T r_k}, \qquad p_{k+1} = r_{k+1} + \beta_k p_k.$$

**Chi phí mỗi bước:** Đúng **1 phép nhân ma trận–vector** $$A p_k$$, 2 tích vô hướng và 3 phép cộng vector (`axpy`), bộ nhớ chỉ cần 4 vector độ dài $$n$$!

### Định lý 4.3 (Tính tối ưu trên không gian con Krylov và Chặn sai số CG)
Trong số học chính xác, ở bước thứ $$k$$, nghiệm $$x_k$$ của CG cực tiểu hóa sai số theo **chuẩn năng lượng** $$\lVert e \rVert_A = \sqrt{e^T A e}$$ trên toàn bộ không gian affine $$x_0 + \mathcal{K}_k(A, r_0)$$, với $$\mathcal{K}_k(A, r_0) = \operatorname{span}\{r_0, A r_0, \dots, A^{k-1} r_0\}$$. Hệ quả:

1. CG hội tụ chính xác sau tối đa $$n$$ bước (và sau tối đa $$m$$ bước nếu $$A$$ chỉ có $$m$$ trị riêng phân biệt).
2. Với mọi $$k \ge 1$$ và $$\kappa = \kappa_2(A)$$:
   $$\lVert x_k - x^* \rVert_A \le 2 \left( \frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1} \right)^k \lVert x_0 - x^* \rVert_A.$$

### Tiền điều kiện (Preconditioned Conjugate Gradient — PCG)
Nếu $$\kappa_2(A)$$ quá lớn, ta chọn một ma trận SPD $$M \approx A$$ sao cho hệ $$M z = r$$ giải cực nhanh (ví dụ: đường chéo Jacobi $$M = \operatorname{diag}(A)$$, Cholesky không đầy đủ IC(0), hoặc một chu trình Multigrid). Áp dụng CG cho hệ biến đổi $$M^{-1/2} A M^{-1/2} \tilde{x} = M^{-1/2} b$$ (mà không bao giờ phải tính $$M^{-1/2}$$ tường minh — chỉ cần giải $$M z_k = r_k$$ mỗi bước!) đưa số điều kiện từ $$\kappa(A)$$ xuống $$\kappa(M^{-1} A) \ll \kappa(A)$$.

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 4.2: Tính tay 2 bước CG trên hệ $$2 \times 2$$
Giải $$A x = b$$ với $$A = \begin{pmatrix} 4 & 1 \\ 1 & 3 \end{pmatrix}$$, $$b = \begin{pmatrix} 1 \\ 2 \end{pmatrix}$$, xuất phát từ $$x_0 = (0, 0)^T$$:

- **Khởi tạo:** $$r_0 = b = (1, 2)^T$$, $$p_0 = (1, 2)^T$$.
- **Bước $$k = 0$$:** $$A p_0 = (6, 7)^T$$, $$r_0^T r_0 = 5$$, $$p_0^T A p_0 = 6 + 14 = 20$$.
  $$\alpha_0 = \frac{5}{20} = \frac{1}{4}, \qquad x_1 = \begin{pmatrix} 0.25 \\ 0.50 \end{pmatrix}, \qquad r_1 = \begin{pmatrix} 1 \\ 2 \end{pmatrix} - \frac{1}{4}\begin{pmatrix} 6 \\ 7 \end{pmatrix} = \begin{pmatrix} -0.5 \\ 0.25 \end{pmatrix}.$$
  Lưu ý $$r_1^T r_0 = -0.5 + 0.5 = 0$$ (các phần dư trực giao nhau!).
  $$\beta_0 = \frac{r_1^T r_1}{r_0^T r_0} = \frac{5/16}{5} = \frac{1}{16}, \qquad p_1 = r_1 + \frac{1}{16} p_0 = \begin{pmatrix} -7/16 \\ 6/16 \end{pmatrix}.$$
- **Bước $$k = 1$$:** Kiểm tra tính $$A$$-liên hợp: $$p_0^T A p_1 = (6, 7) \cdot (-7/16, 6/16)^T = 0$$!
  Tính tiếp $$\alpha_1 = \frac{5/16}{p_1^T A p_1} = \frac{16}{11} \cdot \frac{5}{11} \dots$$ (cụ thể $$A p_1 = (-22/16, 11/16)^T$$, $$p_1^T A p_1 = 220/256$$, $$\alpha_1 = 4/11$$):
  $$x_2 = \begin{pmatrix} 1/4 \\ 1/2 \end{pmatrix} + \frac{4}{11} \begin{pmatrix} -7/16 \\ 6/16 \end{pmatrix} = \begin{pmatrix} 1/11 \\ 7/11 \end{pmatrix}.$$

Kiểm tra: $$4(1/11) + 7/11 = 1$$ và $$1/11 + 3(7/11) = 2$$ — **chính xác tuyệt đối sau đúng $$n = 2$$ bước**!

### Ví dụ 4.3: Gọi PCG cho ma trận thưa bằng `scipy.sparse.linalg.cg`

```python
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import cg

n = 1000
A = diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(n, n), format="csr")
b = np.ones(n)
x, info = cg(A, b, rtol=1e-10)
print(f"info={info}, rel_res={np.linalg.norm(b - A @ x) / np.linalg.norm(b):.2e}")
```

## 5. Ứng dụng

1. **Mô phỏng phần tử hữu hạn (FEM) 3D quy mô hàng triệu ẩn.** Kết hợp PCG với tiền điều kiện Multigrid đại số (AMG) hoặc Cholesky không đầy đủ là tiêu chuẩn vàng trong mô phỏng cơ học chất rắn, điện từ trường và địa vật lý.
2. **Học sâu bậc hai (Hessian-Free Optimization & TRPO).** Các thuật toán tối ưu như Trust Region Policy Optimization cần giải $$H s = -g$$ với ma trận Hessian $$H$$ kích thước hàng triệu mà không bao giờ được phép lưu $$H$$ vào RAM; CG chỉ cần tích Hessian–vector $$H p$$ tính bằng đạo hàm tự động.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Với $$\kappa_2(A) = 100$$, dùng Định lý 4.3 ước lượng số bước CG cần thiết để giảm chuẩn năng lượng sai số đi $$10^{-6}$$ (giải $$2 \left(\frac{9}{11}\right)^k \le 10^{-6}$$).
2. Kiểm tra trực tiếp từ Định lý 4.3: nếu một ma trận SPD kích thước $$1000 \times 1000$$ chỉ có **3 trị riêng phân biệt** (mỗi trị riêng lặp lại nhiều lần), CG cần tối đa bao nhiêu bước để hội tụ chính xác?

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$(9/11)^k \le 5 \times 10^{-7} \implies k \ge \frac{\ln(5 \times 10^{-7})}{\ln(9/11)} \approx 72.4 \implies k = 73$$ bước.
2. Tối đa **3 bước** (bất chấp $$n = 1000$$!).

</details>

### Bậc 2: Hiểu khái niệm
3. Điều gì có thể xảy ra nếu bạn chạy thuật toán CG chuẩn trên một ma trận **đối xứng bất định** (có cả trị riêng âm và dương) hoặc ma trận **không đối xứng**?
4. Trong số học `float64`, vì sao CG trên ma trận $$n = 500$$ thường cần nhiều hơn (hoặc đôi khi ít hơn) $$n$$ bước để đạt sai số $$10^{-12}$$?

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

3. Với ma trận bất định, $$p_k^T A p_k$$ có thể bằng 0 hoặc âm, làm $$\alpha_k$$ chia cho 0 hoặc đi ngược lên cực đại; khi đó phải dùng **MINRES** (đối xứng bất định) hoặc **GMRES / BiCGSTAB** (không đối xứng).
4. Sai số làm tròn phá vỡ tính trực giao của các phần dư $$r_k$$ sau một số bước (mất tính kết thúc hữu hạn sau $$n$$ bước), nên trong thực tế CG luôn được xem là một **phương pháp lặp** chứ không phải phương pháp trực tiếp.

</details>

### Bậc 3: Phân tích và Chứng minh
5. Chứng minh rằng chọn $$\alpha_k = \frac{r_k^T p_k}{p_k^T A p_k}$$ là bước đi tối ưu 1 chiều cực tiểu hóa $$\phi(x_k + \alpha p_k)$$ dọc theo hướng $$p_k$$.
6. Chứng minh bằng định nghĩa chuẩn năng lượng rằng cực tiểu hóa $$\phi(x) = \frac{1}{2} x^T A x - b^T x$$ tương đương tuyệt đối với cực tiểu hóa $$\lVert x - x^* \rVert_A^2$$.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

5. $$\frac{d}{d\alpha} \phi(x_k + \alpha p_k) = p_k^T (A(x_k + \alpha p_k) - b) = -p_k^T r_k + \alpha p_k^T A p_k = 0 \implies \alpha_k = \frac{r_k^T p_k}{p_k^T A p_k}$$.
6. $$\frac{1}{2} \lVert x - x^* \rVert_A^2 = \frac{1}{2}(x - x^*)^T A (x - x^*) = \frac{1}{2} x^T A x - x^T A x^* + \frac{1}{2} (x^*)^T A x^* = \phi(x) + \text{hằng số}$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
7. Một hệ SPD 2D kích thước $$n = 10^6$$ (lưới $$1000 \times 1000$$) có $$\kappa_2(A) \approx 4 \times 10^5$$. Hãy so sánh chi phí tổng thể giữa Cholesky dày ($$\frac{1}{3}n^3$$), Steepest Descent ($$O(\kappa)$$), và CG không tiền điều kiện ($$O(\sqrt{\kappa})$$).

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

7. Cholesky dày: $$\approx 3 \times 10^{17}$$ flops (bất khả thi). Steepest Descent: $$\sim 10^6$$ bước $$\times 5n$$ flops $$\approx 5 \times 10^{12}$$ flops. CG không tiền điều kiện: $$\sim 10^3$$ bước $$\times 5n$$ flops $$\approx 5 \times 10^9$$ flops (chỉ mất vài giây!).

</details>

### Bậc 5: Khám phá mở rộng
8. Tự viết hàm `cg(A, b)` trong Python và so sánh đường cong giảm phần dư $$\lVert r_k \rVert_2$$ của Steepest Descent, CG và Jacobi-PCG trên ma trận SPD đường chéo trội có $$\kappa_2(A) = 10^4$$.

## Tóm tắt
- Gradient liên hợp (CG) giải hệ SPD $$Ax = b$$ bằng cách cực tiểu hóa chuẩn năng lượng $$\lVert x - x^* \rVert_A$$ trên không gian con Krylov $$\mathcal{K}_k(A, r_0)$$, mỗi bước chỉ tốn 1 phép nhân $$A p_k$$.
- Sai số giảm theo hệ số $$\frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1}$$ thay vì $$\frac{\kappa - 1}{\kappa + 1}$$, nhanh hơn Steepest Descent theo bậc $$\sqrt{\kappa}$$.
- Tiền điều kiện (PCG) biến bài toán có $$\kappa(A)$$ lớn thành bài toán có $$\kappa(M^{-1} A) \approx 1$$, là chìa khóa cho mọi mô phỏng SPD quy mô lớn.
