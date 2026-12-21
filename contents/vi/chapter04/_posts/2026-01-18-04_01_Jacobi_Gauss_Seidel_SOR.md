---
layout: post
title: "Jacobi, Gauss–Seidel, SOR và bán kính phổ"
chapter: '04'
order: 1
lang: vi
categories:
- chapter04
lesson_type: required
excerpt: "Phân tách ma trận A = M - N, điều kiện cần và đủ rho(T) < 1, tốc độ hội tụ gấp đôi của Gauss–Seidel và tham số tối ưu của SOR."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- xây dựng công thức lặp Jacobi, Gauss–Seidel và SOR (Successive Over-Relaxation) từ phân tách $$A = D + L + U$$;
- phát biểu và vận dụng định lý hội tụ $$\rho(T) < 1$$ (bán kính phổ của ma trận lặp) cùng điều kiện đủ chéo trội chặt và SPD;
- so sánh trực tiếp số bước lặp giữa Jacobi, Gauss–Seidel và SOR qua hệ số co $$\rho(T)$$;
- nhận biết khi nào phương pháp lặp cố định (stationary) vượt trội hơn khử Gauss trực tiếp trên ma trận thưa quy mô lớn.

</div>

## 1. Bài toán mở đầu

Khi rời rạc hóa phương trình Laplace 3D trên lưới $$100 \times 100 \times 100$$, ta thu được hệ tuyến tính $$Ax = b$$ kích thước $$n = 10^6$$ với chỉ tối đa 7 phần tử khác 0 trên mỗi hàng. Ngay cả khi dùng phân rã LU thưa có sắp thứ tự đỉnh, hiện tượng điền đầy (fill-in) trong 3D vẫn tạo ra hàng trăm triệu phần tử khác 0 và làm cạn bộ nhớ.

Ngược lại, nhân ma trận thưa $$A$$ với một vector $$x$$ chỉ tốn $$7n \approx 7 \times 10^6$$ phép toán và giữ nguyên cấu trúc thưa 100%. Nếu ta bắt đầu từ một dự đoán thô $$x^{(0)}$$ và cập nhật dần nghiệm bằng các phép nhân ma trận–vector rẻ tiền — kiểu $$x^{(k+1)} = T x^{(k)} + c$$ — khi nào dãy này hội tụ về $$x^* = A^{-1} b$$, và làm sao tăng tốc nó nhanh gấp hàng chục lần?

## 2. Trực giác và Khám phá

Tách ma trận $$A$$ thành ba phần: $$A = D + L + U$$, trong đó $$D$$ là đường chéo chính, $$L$$ là phần tam giác dưới chặt và $$U$$ là phần tam giác trên chặt.

- **Jacobi:** Giải từng phương trình thứ $$i$$ theo ẩn $$x_i$$ bằng cách giữ toàn bộ các ẩn khác ở bước cũ $$k$$:
  $$x_i^{(k+1)} = \frac{1}{a_{ii}} \left( b_i - \sum_{j \ne i} a_{ij} x_j^{(k)} \right).$$
  Ưu điểm lớn của Jacobi là mọi thành phần $$x_1^{(k+1)}, \dots, x_n^{(k+1)}$$ độc lập nhau, nên song song hóa cực tốt trên GPU.
- **Gauss–Seidel:** Ngay khi vừa tính xong $$x_1^{(k+1)}, \dots, x_{i-1}^{(k+1)}$$, ta dùng **ngay giá trị mới** đó để tính $$x_i^{(k+1)}$$:
  $$x_i^{(k+1)} = \frac{1}{a_{ii}} \left( b_i - \sum_{j < i} a_{ij} x_j^{(k+1)} - \sum_{j > i} a_{ij} x_j^{(k)} \right).$$
  Trên nhiều bài toán sai phân hữu hạn, Gauss–Seidel hội tụ nhanh gấp đôi Jacobi ($$\rho(T_{\text{GS}}) = \rho(T_J)^2$$).
- **SOR (Quá giãn liên tiếp):** Lấy tổ hợp có trọng số giữa nghiệm cũ $$x_i^{(k)}$$ và bước Gauss–Seidel $$x_i^{\text{GS}}$$ với tham số giãn $$\omega \in (0, 2)$$:
  $$x_i^{(k+1)} = (1 - \omega) x_i^{(k)} + \omega \, x_i^{\text{GS}}.$$
  Chọn $$\omega > 1$$ phù hợp "đẩy quá đà" theo hướng bước đi hiện tại và có thể giảm số bước lặp đi một bậc độ lớn.

## 3. Định nghĩa và Kết quả chính

### Định nghĩa 4.1 (Phân tách ma trận và Ma trận lặp)
Viết $$A = M - N$$ với $$M$$ khả nghịch (và dễ giải hệ $$M z = r$$). Phương pháp lặp dừng có dạng:

$$M x^{(k+1)} = N x^{(k)} + b \iff x^{(k+1)} = T x^{(k)} + c, \qquad T = M^{-1} N, \quad c = M^{-1} b.$$

Ba lựa chọn kinh điển:
- **Jacobi:** $$M = D$$, $$T_J = -D^{-1}(L + U)$$.
- **Gauss–Seidel:** $$M = D + L$$, $$T_{\text{GS}} = -(D + L)^{-1} U$$.
- **SOR:** $$M = \frac{1}{\omega} D + L$$, $$T_\omega = (D + \omega L)^{-1} \bigl((1 - \omega) D - \omega U\bigr)$$.

### Định lý 4.1 (Điều kiện cần và đủ để hội tụ)
Dãy lặp $$x^{(k+1)} = T x^{(k)} + c$$ hội tụ về nghiệm đúng $$x^* = A^{-1} b$$ với **mọi** điểm xuất phát $$x^{(0)} \in \mathbb{R}^n$$ **khi và chỉ khi** bán kính phổ của $$T$$ thỏa mãn

$$\rho(T) = \max_{1 \le i \le n} \lvert \lambda_i(T) \rvert < 1.$$

Hơn nữa, với mọi chuẩn ma trận cảm sinh, sai số $$e^{(k)} = x^{(k)} - x^*$$ thỏa $$e^{(k)} = T^k e^{(0)}$$, nên tốc độ hội tụ tiệm cận được đo bởi $$\rho(T)$$: để giảm sai số đi $$10^{-m}$$ cần xấp xỉ $$k \approx \frac{m}{-\log_{10} \rho(T)}$$ bước lặp.

### Định lý 4.2 (Các điều kiện đủ thực hành)
1. **Chéo trội chặt:** Nếu $$A$$ chéo trội chặt theo hàng, thì cả Jacobi lẫn Gauss–Seidel đều hội tụ với mọi $$x^{(0)}$$.
2. **Định lý Ostrowski–Reich (Ma trận SPD):** Nếu $$A$$ là ma trận SPD, thì Gauss–Seidel hội tụ với mọi $$x^{(0)}$$, và SOR hội tụ với mọi $$x^{(0)}$$ **khi và chỉ khi** $$0 < \omega < 2$$.
3. **Tham số SOR tối ưu (ma trận có tính chất A / ba đường chéo SPD):**
   $$\omega_{\text{opt}} = \frac{2}{1 + \sqrt{1 - \rho(T_J)^2}}, \qquad \rho(T_{\omega_{\text{opt}}}) = \omega_{\text{opt}} - 1.$$

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 4.1: So sánh Jacobi, Gauss–Seidel và SOR trên hệ $$3 \times 3$$
Xét hệ SPD chéo trội chặt:

$$A = \begin{pmatrix} 4 & -1 & 0 \\ -1 & 4 & -1 \\ 0 & -1 & 4 \end{pmatrix}, \qquad b = \begin{pmatrix} 2 \\ 6 \\ 2 \end{pmatrix}, \qquad x^* = \begin{pmatrix} 1 \\ 2 \\ 1 \end{pmatrix}.$$

Các bán kính phổ tính chính xác bằng Python:
- $$\rho(T_J) = \frac{\sqrt{2}}{4} \approx 0.353553$$,
- $$\rho(T_{\text{GS}}) = \rho(T_J)^2 = 0.125000$$ (gấp đôi tốc độ hội tụ của Jacobi!),
- $$\omega_{\text{opt}} = \frac{2}{1 + \sqrt{1 - 1/8}} \approx 1.033370 \implies \rho(T_{\text{SOR}}) \approx 0.033370$$ (nhanh gấp hơn 3 lần Gauss–Seidel!).

Xuất phát từ $$x^{(0)} = (0, 0, 0)^T$$, 3 bước đầu của Jacobi và Gauss–Seidel cho sai số $$\lVert x^{(k)} - x^* \rVert_\infty$$:

| Bước $$k$$ | Jacobi $$x^{(k)}$$ | Sai số Jacobi | Gauss–Seidel $$x^{(k)}$$ | Sai số GS |
|---:|---|---:|---|---:|
| 1 | $$(0.5000, 1.5000, 0.5000)$$ | 0.500000 | $$(0.5000, 1.6250, 0.90625)$$ | 0.500000 |
| 2 | $$(0.8750, 1.7500, 0.8750)$$ | 0.250000 | $$(0.90625, 1.9531, 0.98828)$$ | 0.093750 |
| 3 | $$(0.9375, 1.9375, 0.9375)$$ | 0.062500 | $$(0.98828, 1.9941, 0.99854)$$ | 0.011719 |

Chỉ sau 3 bước, sai số Gauss–Seidel đã nhỏ hơn Jacobi hơn 5 lần.

## 5. Ứng dụng

1. **Bộ làm mịn (Smoother) trong phương pháp Đa lưới (Multigrid).** Mặc dù Jacobi có trọng số và Gauss–Seidel hội tụ chậm trên các thành phần tần số thấp của lưới PDE lớn, chúng khử các thành phần sai số dao động tần số cao cực nhanh chỉ sau 2–3 bước — đóng vai trò bộ làm mịn cốt lõi của Multigrid $$O(n)$$.
2. **Mô phỏng vật lý thời gian thực và đồ họa game.** Giải ràng buộc va chạm và mô phỏng vải/chất lỏng trong engine game thường chạy 5–20 bước Gauss–Seidel hoặc Projected Gauss–Seidel trên mỗi khung hình vì bộ nhớ nhỏ và dễ kiểm soát thời gian cố định.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Thực hiện 2 bước lặp Jacobi và 2 bước Gauss–Seidel từ $$x^{(0)} = (0, 0)^T$$ cho hệ $$3x_1 - x_2 = 5, \; -x_1 + 3x_2 = 5$$.
2. Tính $$\rho(T_J)$$ và $$\rho(T_{\text{GS}})$$ cho ma trận ở Bài 1.
3. Tính $$\omega_{\text{opt}}$$ cho hệ có $$\rho(T_J) = 0.8$$ và so sánh số bước giảm sai số $$10^{-6}$$ giữa Jacobi, Gauss–Seidel và SOR.

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. Nghiệm đúng $$(2.5, 2.5)$$. Jacobi: $$(5/3, 5/3) \to (20/9, 20/9)$$. GS: $$(5/3, 20/9) \to (65/27, 200/81)$$.
2. $$T_J = \begin{pmatrix} 0 & 1/3 \\ 1/3 & 0 \end{pmatrix} \implies \rho(T_J) = 1/3$$; $$T_{\text{GS}} = \begin{pmatrix} 0 & 1/3 \\ 0 & 1/9 \end{pmatrix} \implies \rho(T_{\text{GS}}) = 1/9$$.
3. $$\omega_{\text{opt}} = \frac{2}{1 + 0.6} = 1.25$$, $$\rho_{\text{SOR}} = 0.25$$. Số bước giảm $$10^{-6}$$: Jacobi $$\approx 62$$, GS ($$\rho = 0.64$$) $$\approx 31$$, SOR $$\approx 10$$.

</details>

### Bậc 2: Hiểu khái niệm
4. Tại sao Jacobi dễ chạy song song trên GPU hơn Gauss–Seidel, và người ta dùng kỹ thuật **tô màu đỏ–đen (red–black ordering)** như thế nào để song song hóa Gauss–Seidel trên lưới 2D?
5. Điều kiện $$\lVert T \rVert < 1$$ có phải là điều kiện *cần* để lặp hội tụ không? Cho phản ví dụ.

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

4. Jacobi chỉ đọc vector bước cũ $$x^{(k)}$$, còn Gauss–Seidel có phụ thuộc tuần tự $$x_i^{(k+1)}$$ vào $$x_{i-1}^{(k+1)}$$. Trên lưới 2D kiểu bàn cờ, mọi nút đỏ chỉ nối với nút đen, nên có thể cập nhật song song toàn bộ nút đỏ rồi đến toàn bộ nút đen.
5. Không (chỉ là điều kiện đủ, vì $$\rho(T) \le \lVert T \rVert$$). Ví dụ $$T = \begin{pmatrix} 0 & 10 \\ 0 & 0 \end{pmatrix}$$ có $$\lVert T \rVert_\infty = 10 > 1$$ nhưng $$\rho(T) = 0$$ và $$T^2 = 0$$ (hội tụ chính xác sau 2 bước!).

</details>

### Bậc 3: Phân tích và Chứng minh
6. Chứng minh rằng với ma trận SOR, $$\det(T_\omega) = (1 - \omega)^n$$, từ đó suy ra điều kiện **cần** để SOR hội tụ là $$0 < \omega < 2$$ (định lý Kahan).
7. Chứng minh nếu $$A$$ chéo trội chặt theo hàng thì $$\lVert T_J \rVert_\infty < 1$$, suy ra Jacobi hội tụ với mọi $$x^{(0)}$$.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

6. $$\det(D + \omega L) = \det(D)$$ và $$\det((1 - \omega)D - \omega U) = (1 - \omega)^n \det(D)$$, nên $$\prod \lambda_i(T_\omega) = \det(T_\omega) = (1 - \omega)^n$$. Để $$\rho(T_\omega) < 1$$ bắt buộc $$\lvert 1 - \omega \rvert^n < 1 \iff 0 < \omega < 2$$.
7. Hàng $$i$$ của $$T_J$$ có tổng trị tuyệt đối $$\sum_{j \ne i} \lvert a_{ij} \rvert / \lvert a_{ii} \rvert < 1$$ theo giả thiết chéo trội chặt, nên $$\lVert T_J \rVert_\infty < 1 \implies \rho(T_J) < 1$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
8. Với bài toán Poisson 2D trên lưới $$m \times m$$ ($$n = m^2$$ ẩn), biết $$\rho(T_J) = \cos(\pi / (m + 1)) \approx 1 - \frac{\pi^2}{2m^2}$$. Ước lượng sự phụ thuộc theo $$m$$ của số bước lặp giữa Jacobi và SOR tối ưu.

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

8. Jacobi có $$1 - \rho_J = O(1/m^2)$$ nên cần $$O(m^2) = O(n)$$ bước lặp. SOR tối ưu có $$\rho_{\text{SOR}} \approx 1 - \frac{2\pi}{m}$$ nên chỉ cần $$O(m) = O(\sqrt{n})$$ bước lặp — giảm bậc độ phức tạp từ $$O(n^2)$$ xuống $$O(n^{1.5})$$!

</details>

### Bậc 5: Khám phá mở rộng
9. Viết script Python giải bài toán Poisson 2D trên lưới $$30 \times 30$$ bằng Jacobi, Gauss–Seidel và SOR với $$\omega \in [1.0, 1.95]$$; vẽ đồ thị số bước lặp theo $$\omega$$ để quan sát điểm cực tiểu sắc nét tại $$\omega_{\text{opt}}$$.

## Tóm tắt
- Phương pháp lặp dừng $$x^{(k+1)} = T x^{(k)} + c$$ hội tụ với mọi $$x^{(0)}$$ khi và chỉ khi bán kính phổ $$\rho(T) < 1$$.
- Chéo trội chặt đảm bảo Jacobi và Gauss–Seidel hội tụ; SPD đảm bảo Gauss–Seidel và SOR ($$0 < \omega < 2$$) hội tụ.
- Chọn đúng $$\omega_{\text{opt}}$$ trong SOR có thể cắt giảm số bước lặp từ $$O(m^2)$$ xuống $$O(m)$$ trên lưới 2D.
