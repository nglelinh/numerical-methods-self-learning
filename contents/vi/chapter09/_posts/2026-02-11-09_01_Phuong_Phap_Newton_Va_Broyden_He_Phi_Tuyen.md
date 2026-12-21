---
layout: post
title: "Phương pháp Newton và Broyden cho hệ phương trình phi tuyến"
chapter: '09'
order: 1
lang: vi
categories:
- chapter09
lesson_type: required
excerpt: "Tổng quát hóa Newton–Raphson sang nhiều chiều bằng ma trận Jacobian, giải hệ tuyến tính bước nhảy thay vì nghịch đảo ma trận, hội tụ bậc hai và cập nhật hạng một Broyden."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Thiết lập ma trận Jacobian $$J_F(x)$$ và viết vòng lặp Newton nhiều chiều cho hệ phương trình phi tuyến $$F(x) = 0$$.
- Thực hiện từng bước Newton bằng cách giải hệ tuyến tính $$J_F(x_k) s_k = -F(x_k)$$ (bằng phân tích LU) thay vì tính nghịch đảo $$J_F^{-1}$$.
- Phát biểu điều kiện hội tụ bậc hai địa phương của Newton nhiều chiều và các chiến lược mở rộng miền hội tụ (tìm kiếm đường — line search).
- Áp dụng **phương pháp Broyden** (cập nhật quasi-Newton hạng một) để giảm chi phí từ $$O(n^3)$$ xuống $$O(n^2)$$ mỗi bước lặp khi Jacobian tốn kém.

</div>

## 1. Bài toán mở đầu

Tìm giao điểm của đường tròn bán kính 2 và đường cong mũ:

$$F(x, y) = \begin{pmatrix} x^2 + y^2 - 4 \\ e^x + y - 1 \end{pmatrix} = \begin{pmatrix} 0 \\ 0 \end{pmatrix}.$$

Khác với phương trình một ẩn ở Chương 2, ở đây không có khái niệm "đoạn đổi dấu" để dùng phương pháp chia đôi (bisection): một mặt cong trong $$\mathbb{R}^n$$ cắt nhau theo những hình học phức tạp. Ta cần một phương pháp có thể sử dụng thông tin đạo hàm cục bộ để phóng thẳng vào giao điểm.

Xuất phát từ ước lượng thô $$(x_0, y_0) = (1.0, -1.7)$$, phương pháp Newton nhiều chiều chỉ cần đúng **4 bước lặp** để đạt độ chính xác máy tuyệt đối ($$\lVert F \rVert = 0.00$$):

- $$k = 1$$: $$(1.0042555693, -1.7298496651)$$, $$\lVert F \rVert_2 = 1.12 \times 10^{-1}$$
- $$k = 2$$: $$(1.0041687462, -1.7296372978)$$, $$\lVert F \rVert_2 = 9.09 \times 10^{-4}$$
- $$k = 3$$: $$(1.0041687385, -1.7296372870)$$, $$\lVert F \rVert_2 = 5.36 \times 10^{-8}$$
- $$k = 4$$: $$(1.0041687385, -1.7296372870)$$, $$\lVert F \rVert_2 = 0.00$$

Hãy quan sát số chữ số đúng tăng gấp đôi sau mỗi bước: từ $$10^{-1}$$ nhảy sang $$10^{-4}$$, rồi $$10^{-8}$$, rồi $$10^{-16}$$—chính là dấu ấn hội tụ bậc hai (quadratic convergence).

## 2. Trực giác và khám phá

Trong một chiều, Newton thay đồ thị cong $$f(x)$$ bằng đường tiếp tuyến tại $$x_k$$ rồi tìm giao điểm của tiếp tuyến với trục hoành. Trong $$n$$ chiều, ta thay hàm vector $$F: \mathbb{R}^n \to \mathbb{R}^n$$ bằng **xấp xỉ tuyến tính tiếp diện** từ khai triển Taylor bậc một:

$$F(x_k + s) \approx F(x_k) + J_F(x_k) s,$$

trong đó $$J_F(x_k)$$ là ma trận Jacobian kích thước $$n \times n$$ chứa toàn bộ các đạo hàm riêng $$\frac{\partial F_i}{\partial x_j}$$. Đặt vế phải bằng $$0$$ cho ta một hệ tuyến tính cho vector bước nhảy $$s_k$$:

$$J_F(x_k) s_k = -F(x_k), \qquad x_{k+1} = x_k + s_k.$$

Nhưng ở chiều cao ($$n = 1000$$), mỗi bước Newton đòi hỏi tính $$n^2$$ đạo hàm riêng của Jacobian và giải hệ tuyến tính tốn $$O(n^3)$$ phép tính. Charles Broyden (1965) tổng quát hóa phương pháp dây cung (secant method) sang $$n$$ chiều: thay vì tính lại toàn bộ Jacobian ở mỗi bước, ta chỉ dùng thông tin biến thiên mới nhất $$s_k = x_{k+1} - x_k$$ và $$y_k = F(x_{k+1}) - F(x_k)$$ để cập nhật ma trận xấp xỉ $$B_k \approx J_F(x_k)$$ bằng một **ma trận hạng một** sao cho thỏa mãn phương trình dây cung $$B_{k+1} s_k = y_k$$ và thay đổi ít nhất theo chuẩn Frobenius!

## 3. Định nghĩa hình thức và kết quả chính

**Định nghĩa 3.1 (Phương pháp Newton nhiều chiều).** Cho $$F: \mathbb{R}^n \to \mathbb{R}^n$$ khả vi liên tục với ma trận Jacobian $$\left(J_F(x)\right)_{ij} = \frac{\partial F_i}{\partial x_j}(x)$$. Từ điểm khởi tạo $$x_0$$, tại mỗi bước $$k = 0, 1, 2, \dots$$:
1. Đánh giá vector phần dư $$F(x_k)$$ và ma trận Jacobian $$J_F(x_k)$$.
2. Giải hệ tuyến tính $$J_F(x_k) s_k = -F(x_k)$$ tìm bước nhảy $$s_k$$ (tuyệt đối **không** tính ma trận nghịch đảo $$J_F(x_k)^{-1}$$).
3. Cập nhật $$x_{k+1} = x_k + s_k$$ và dừng khi $$\lVert s_k \rVert \le \text{tol}$$ và $$\lVert F(x_{k+1}) \rVert \le \text{tol}$$.

**Định lý 3.2 (Hội tụ bậc hai địa phương của Newton nhiều chiều).** Giả sử $$F(x^*) = 0$$, $$J_F(x^*)$$ khả nghịch (không suy biến), và $$J_F$$ thỏa mãn điều kiện Lipschitz trong lân cận của $$x^*$$. Khi đó tồn tại bán kính $$\delta > 0$$ và hằng số $$C > 0$$ sao cho với mọi $$x_0$$ thỏa $$\lVert x_0 - x^* \rVert < \delta$$, dãy Newton hội tụ về $$x^*$$ với tốc độ **bậc hai**:

$$\lVert x_{k+1} - x^* \rVert \le C \lVert x_k - x^* \rVert^2.$$

*Hạn chế và cách khắc phục:* Định lý 3.2 chỉ đảm bảo hội tụ **địa phương**. Nếu $$x_0$$ ở xa nghiệm, bước Newton đầy đủ $$x_k + s_k$$ có thể vượt lố và làm tăng $$\lVert F(x) \rVert_2^2$$. Trong thực tế, các bộ giải dùng **Damped Newton** $$x_{k+1} = x_k + \alpha_k s_k$$ với hệ số bước $$\alpha_k \in (0, 1]$$ tìm bằng tìm kiếm đường lùi (backtracking line search) để bảo đảm hàm mục tiêu $$\phi(x) = \frac{1}{2}\lVert F(x) \rVert_2^2$$ giảm đơn điệu (vì $$s_k$$ luôn là hướng giảm của $$\phi$$: $$\nabla \phi(x_k)^T s_k = F(x_k)^T J_F(x_k) (-J_F(x_k)^{-1} F(x_k)) = -\lVert F(x_k) \rVert_2^2 < 0$$).

**Định nghĩa 3.3 (Phương pháp Broyden — Quasi-Newton hạng một).** Khởi tạo $$B_0 = J_F(x_0)$$ (hoặc $$B_0 = I$$). Tại mỗi bước $$k$$:
1. Giải $$B_k s_k = -F(x_k)$$ và cập nhật $$x_{k+1} = x_k + s_k$$.
2. Đặt $$y_k = F(x_{k+1}) - F(x_k)$$ và cập nhật xấp xỉ Jacobian theo công thức hạng một:
   $$B_{k+1} = B_k + \frac{(y_k - B_k s_k) s_k^T}{s_k^T s_k}.$$

Áp dụng công thức **Sherman–Morrison** (cập nhật nghịch đảo của một ma trận khi cộng hạng một), ta có thể cập nhật trực tiếp ma trận $$H_k = B_k^{-1}$$ với chi phí chỉ $$O(n^2)$$ phép tính (thay vì giải hệ $$O(n^3)$$):

$$H_{k+1} = H_k + \frac{(s_k - H_k y_k) s_k^T H_k}{s_k^T H_k y_k}.$$

Phương pháp Broyden đạt tốc độ hội tụ **siêu tuyến tính** (superlinear): chậm hơn bậc hai của Newton một chút về số bước lặp, nhưng rẻ hơn nhiều lần về tổng thời gian tính toán khi $$n$$ lớn.

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Một bước Newton tay cho hệ mở đầu).** Với $$F(x, y) = (x^2 + y^2 - 4, \; e^x + y - 1)^T$$, ma trận Jacobian là:

$$J_F(x, y) = \begin{pmatrix} 2x & 2y \\ e^x & 1 \end{pmatrix}.$$

Tại $$(x_0, y_0) = (1.0, -1.7)$$:
- $$F(x_0, y_0) = (1 + 2.89 - 4, \; 2.7182818 - 1.7 - 1)^T = (-0.11, \; 0.0182818)^T$$.
- $$J_F(x_0, y_0) = \begin{pmatrix} 2.0 & -3.4 \\ 2.7182818 & 1.0 \end{pmatrix}$$, định thức $$\det = 2.0 + 9.242158 = 11.242158$$.
- Giải $$J_F s_0 = -F(x_0, y_0)$$ cho $$s_0 \approx (0.0042556, \; -0.0298497)^T$$.
- Cập nhật $$(x_1, y_1) = (1.0042556, \; -1.7298497)$$, đưa $$\lVert F \rVert_2$$ giảm nhanh sang $$1.12 \times 10^{-1}$$ rồi $$9.09 \times 10^{-4}$$, $$5.36 \times 10^{-8}$$, và $$0.00$$ ở bước 4.

**Ví dụ 4.2 (Kiểm chứng tính tối ưu Frobenius của công thức Broyden).** Dễ dàng kiểm tra điều kiện dây cung:

$$B_{k+1} s_k = B_k s_k + \frac{(y_k - B_k s_k)(s_k^T s_k)}{s_k^T s_k} = y_k.$$

Đồng thời, với mọi vector $$v \perp s_k$$ (tức $$s_k^T v = 0$$), ta có $$B_{k+1} v = B_k v$$—nghĩa là Broyden giữ nguyên hoàn toàn hành vi của $$B_k$$ trên mọi phương trực giao với bước vừa đi $$s_k$$ vì ta không có thông tin mới nào trên các phương đó!

## 5. Ứng dụng thực tế

- **Bước giải ẩn trong ODE cứng và PDE phi tuyến:** Mỗi bước thời gian của BDF hoặc phần tử hữu hạn phi tuyến (đàn hồi dẻo, dòng chảy Navier–Stokes) đòi hỏi giải một hệ $$F(u) = 0$$ gồm hàng nghìn đến hàng triệu ẩn bằng **Newton–Krylov** (kết hợp Newton ngoài với GMRES ở Chương 4 để không cần lưu toàn bộ Jacobian).
- **Cân bằng mạch điện DC/AC và lưới điện (Power Flow Analysis):** Bài toán tìm điện áp nút và góc pha trong lưới điện quốc gia là hệ phương trình phi tuyến chuẩn được giải hằng ngày bằng Newton–Raphson thưa.
- **Động học ngược của cánh tay robot (Inverse Kinematics):** Tìm các góc khớp $$(\theta_1, \dots, \theta_6)$$ để đầu kẹp robot chạm đúng vị trí mục tiêu trong không gian 3D bằng Damped Newton / Levenberg–Marquardt.

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Lập Jacobian và thực hiện một bước Newton).** Cho hệ $$F_1(x, y) = x^2 - y - 1 = 0, \; F_2(x, y) = x - y^2 + 1 = 0$$. Lập ma trận Jacobian $$J_F(x, y)$$ và tính $$(x_1, y_1)$$ từ $$(x_0, y_0) = (1, 1)$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

$$J_F(x, y) = \begin{pmatrix} 2x & -1 \\ 1 & -2y \end{pmatrix}$$. Tại $$(1, 1)$$: $$F(1, 1) = (-1, 1)^T$$ và $$J_F(1, 1) = \begin{pmatrix} 2 & -1 \\ 1 & -2 \end{pmatrix}$$. Giải $$2 s_1 - s_2 = 1, \; s_1 - 2 s_2 = -1$$ được $$s_1 = 1, s_2 = 1$$. Vậy $$(x_1, y_1) = (2, 2)$$.

</details>

**Bài tập 2 (Bậc 2 — Kiểm tra hướng giảm của bước Newton).** Với hàm mục tiêu $$\phi(x) = \frac{1}{2}\lVert F(x) \rVert_2^2$$, chứng minh rằng $$\nabla \phi(x) = J_F(x)^T F(x)$$ và đạo hàm theo hướng của $$\phi$$ dọc theo bước Newton $$s = -J_F(x)^{-1} F(x)$$ luôn âm ($$-\lVert F(x) \rVert_2^2 < 0$$ khi $$F(x) \neq 0$$).

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Theo quy tắc dây chuyền, $$\frac{\partial \phi}{\partial x_j} = \sum_i F_i \frac{\partial F_i}{\partial x_j} = (J_F^T F)_j$$. Do đó

$$\nabla \phi(x)^T s = F^T J_F (-J_F^{-1} F) = -F^T F = -\lVert F(x) \rVert_2^2 < 0.$$

Điều này đảm bảo luôn tồn tại $$\alpha > 0$$ đủ nhỏ sao cho $$\phi(x + \alpha s) < \phi(x)$$.

</details>

**Bài tập 3 (Bậc 3 — Một bước cập nhật Broyden).** Cho $$B_0 = I_2$$, $$s_0 = (1, 0)^T$$, và $$y_0 = (2, 1)^T$$. Tính ma trận cập nhật Broyden $$B_1$$ và kiểm tra trực tiếp hai đẳng thức $$B_1 s_0 = y_0$$ và $$B_1 (0, 1)^T = B_0 (0, 1)^T$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

$$y_0 - B_0 s_0 = (2, 1)^T - (1, 0)^T = (1, 1)^T$$ và $$s_0^T s_0 = 1$$. Do đó

$$B_1 = \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix} + \begin{pmatrix} 1 \\ 1 \end{pmatrix} \begin{pmatrix} 1 & 0 \end{pmatrix} = \begin{pmatrix} 2 & 0 \\ 1 & 1 \end{pmatrix}.$$

Kiểm tra: $$B_1 (1, 0)^T = (2, 1)^T = y_0$$ và $$B_1 (0, 1)^T = (0, 1)^T = B_0 (0, 1)^T$$.

</details>

**Bài tập 4 (Bậc 4 — Khi Jacobian suy biến tại nghiệm).** Xét hệ $$F(x, y) = (x^2 + y^2 - 1, \; (x-1)^2 + y^2 - 1)^T$$ (hai đường tròn cắt nhau) so với $$G(x, y) = (x^2 + y^2 - 1, \; (x-2)^2 + y^2 - 1)^T$$ (hai đường tròn tiếp xúc tại $$(1, 0)$$). Tính định thức Jacobian của $$G$$ tại $$(1, 0)$$ và dự đoán tốc độ hội tụ của Newton trên $$G$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

$$J_G(x, y) = \begin{pmatrix} 2x & 2y \\ 2(x-2) & 2y \end{pmatrix}$$. Tại $$(1, 0)$$, $$J_G(1, 0) = \begin{pmatrix} 2 & 0 \\ -2 & 0 \end{pmatrix}$$ có cột 2 bằng $$0$$ nên suy biến ($$\det = 0$$). Giống như nghiệm bội ở Chương 2, tốc độ hội tụ của Newton tụt từ bậc hai xuống còn **tuyến tính** với hệ số $$1/2$$.

</details>

**Bài tập 5 (Bậc 5 — So sánh Newton và Broyden trong Python).** Cài đặt cả Newton (dùng `np.linalg.solve`) và Broyden (cập nhật $$H_k$$ bằng Sherman–Morrison) để giải hệ mở đầu từ $$(1.0, -1.7)$$ đến dung sai $$10^{-12}$$. In ra bảng $$\lVert F(x_k) \rVert_2$$ theo số bước lặp $$k$$ để thấy rõ sự khác biệt giữa hội tụ bậc hai của Newton và siêu tuyến tính của Broyden.

## Tóm tắt

- Phương pháp Newton nhiều chiều tuyến tính hóa $$F(x) = 0$$ bằng ma trận Jacobian và giải hệ tuyến tính $$J_F(x_k) s_k = -F(x_k)$$ ở mỗi bước.
- Khi $$J_F(x^*)$$ khả nghịch và $$x_0$$ đủ gần nghiệm, Newton hội tụ bậc hai (số chữ số đúng tăng gấp đôi mỗi bước); kết hợp line search giúp mở rộng miền hội tụ toàn cục.
- Phương pháp Broyden cập nhật xấp xỉ Jacobian (hoặc nghịch đảo của nó qua Sherman–Morrison) bằng hạng một trong $$O(n^2)$$ phép tính, đạt hội tụ siêu tuyến tính mà không cần tính lại Jacobian.
