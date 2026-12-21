---
layout: post
title: "Nhập môn phương pháp phần tử hữu hạn (FEM) 1D"
chapter: '09'
order: 5
lang: vi
categories:
- chapter09
lesson_type: required
excerpt: "Dạng yếu (tích phân từng phần), phép chiếu Galerkin trong không gian hàm mũ tuyến tính từng khúc, lắp ráp ma trận độ cứng và vector tải, và bất đẳng thức tối ưu Céa."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Chuyển một bài toán biên bậc hai từ **dạng mạnh** (phương trình vi phân) sang **dạng yếu** (biến phân) bằng tích phân từng phần và phân biệt điều kiện biên thiết yếu (Dirichlet) với điều kiện biên tự nhiên (Neumann).
- Xây dựng cơ sở **hàm mũ tuyến tính từng khúc** (piecewise linear hat functions $$\phi_j$$) trên một lưới không đều tùy ý.
- Tính ma trận độ cứng phần tử $$K^{(e)}$$, vector tải $$F^{(e)}$$ (dùng cầu phương Gauss từ Chương 7) và lắp ráp thành hệ tuyến tính thưa SPD toàn cục $$K c = F$$.
- Phát biểu tính trực giao Galerkin và **bổ đề Céa** giải thích vì sao nghiệm FEM là phép xấp xỉ tốt nhất theo chuẩn năng lượng.

</div>

## 1. Bài toán mở đầu

Phương pháp sai phân hữu hạn (FDM) ở các bài trước hoạt động rất đẹp trên đoạn thẳng lưới đều hoặc hình vuông chữ nhật. Nhưng hãy nghĩ đến một cánh tuabin máy bay cong phức tạp, một cầu thép gồm nhiều vật liệu có độ dẫn nhiệt nhảy bậc giữa thép và bê tông ($$k(x)$$ không khả vi!), hay một lưới cần chia siêu mịn quanh vết nứt và thưa ở vùng xa. Trên những miền và vật liệu như vậy, việc viết công thức sai phân đạo hàm bậc hai trở nên vô cùng khó khăn hoặc mất hoàn toàn tính đối xứng.

**Phương pháp Phần tử Hữu hạn (Finite Element Method, FEM)** ra đời để giải quyết triệt để vấn đề này. Thay vì đòi hỏi nghiệm $$u$$ có đạo hàm bậc hai tồn tại tại từng điểm, FEM chuyển sang **dạng yếu** (tích phân từng phần để hạ bậc đạo hàm xuống chỉ còn bậc một!), chia miền thành các "phần tử" tùy ý, và tìm nghiệm xấp xỉ tuyến tính từng khúc tốt nhất theo năng lượng.

## 2. Trực giác và khám phá

Xét bài toán dẫn nhiệt không đồng nhất 1D:

$$-\frac{d}{dx}\left(a(x) u'(x)\right) = f(x), \qquad x \in (0, 1), \qquad u(0) = 0, \quad u(1) = 0,$$

trong đó $$a(x) \ge a_0 > 0$$ là độ dẫn nhiệt (có thể nhảy bậc giữa hai vật liệu!). Ta nhân hai vế với một **hàm thử** (test function) $$v(x)$$ tùy ý triệt tiêu ở hai biên ($$v(0) = v(1) = 0$$), lấy tích phân trên $$[0, 1]$$, rồi **tích phân từng phần**:

$$\int_0^1 a(x) u'(x) v'(x) \, dx = \int_0^1 f(x) v(x) \, dx.$$

Một phép màu kép vừa xảy ra:
1. Đạo hàm bậc hai $$u''$$ và đạo hàm của $$a(x)$$ biến mất hoàn toàn! Chỉ cần $$u'$$ và $$v'$$ bình phương khả tích—tức các hàm **tuyến tính từng khúc** (hàm gấp khúc dạng mái lều, dù có góc nhọn tại nút!) đều hoàn toàn hợp lệ!
2. Dạng song tuyến tính $$B(u, v) = \int_0^1 a(x) u'(x) v'(x)\, dx$$ là **đối xứng và xác định dương** (tương ứng với năng lượng biến dạng của hệ).

Chọn không gian con hữu hạn chiều $$V_h = \operatorname{span}\{\phi_1, \dots, \phi_{N-1}\}$$ gồm các **hàm mũ** (hat functions) mỗi hàm chỉ khác $$0$$ trên đúng 2 phần tử kề nút $$x_j$$. Tìm $$u_h = \sum_{j=1}^{N-1} c_j \phi_j$$ thỏa mãn dạng yếu với mọi $$v = \phi_i$$ cho hệ tuyến tính đối xứng xác định dương $$K c = F$$!

## 3. Định nghĩa hình thức và kết quả chính

**Định nghĩa 3.1 (Dạng yếu và phương pháp Galerkin).** Đặt dạng song tuyến tính và phiếm hàm tuyến tính:

$$B(u, v) = \int_0^1 \left[a(x) u'(x) v'(x) + q(x) u(x) v(x)\right] dx, \qquad L(v) = \int_0^1 f(x) v(x)\, dx.$$

- **Dạng yếu liên tục:** Tìm $$u \in H_0^1(0, 1)$$ sao cho $$B(u, v) = L(v)$$ với mọi $$v \in H_0^1(0, 1)$$.
- **Xấp xỉ Galerkin (FEM):** Cho không gian hữu hạn chiều $$V_h \subset H_0^1(0, 1)$$ với cơ sở $$\{\phi_1, \dots, \phi_m\}$$. Tìm $$u_h = \sum_{j=1}^m c_j \phi_j \in V_h$$ sao cho

$$B(u_h, \phi_i) = L(\phi_i), \qquad i = 1, \dots, m.$$

Điều này tương đương với hệ tuyến tính $$K c = F$$, trong đó:
- **Ma trận độ cứng (stiffness matrix):** $$K_{ij} = B(\phi_j, \phi_i)$$.
- **Vector tải (load vector):** $$F_i = L(\phi_i)$$.

**Định nghĩa 3.2 (Cơ sở hàm mũ tuyến tính từng khúc trên lưới bất kỳ).** Trên lưới $$0 = x_0 < x_1 < \dots < x_N = 1$$ với độ rộng phần tử $$h_e = x_e - x_{e-1}$$ (không nhất thiết bằng nhau!), hàm mũ $$\phi_j(x)$$ ($$1 \le j \le N-1$$) bằng $$1$$ tại $$x_j$$, bằng $$0$$ tại mọi nút $$x_k$$ ($$k \neq j$$), và tuyến tính trên mỗi phần tử $$[x_{e-1}, x_e]$$:

$$\phi_j(x) = \begin{cases} \frac{x - x_{j-1}}{h_j} & x \in [x_{j-1}, x_j], \\ \frac{x_{j+1} - x}{h_{j+1}} & x \in [x_j, x_{j+1}], \\ 0 & \text{nơi khác.} \end{cases}$$

Vì $$\phi_i$$ và $$\phi_j$$ chỉ có miền giá giao nhau khi $$\lvert i - j \rvert \le 1$$, ma trận độ cứng $$K$$ tự động là **ba đường chéo, đối xứng và xác định dương**!

**Định lý 3.3 (Trực giao Galerkin và Bổ đề Céa).** Gọi $$u$$ là nghiệm đúng của dạng yếu và $$u_h \in V_h$$ là nghiệm FEM. Khi đó:
1. **Tính trực giao Galerkin:**
   $$B(u - u_h, v_h) = 0 \qquad \forall v_h \in V_h.$$
2. **Bổ đề Céa (Tính tối ưu theo chuẩn năng lượng):** Với chuẩn năng lượng $$\lVert w \rVert_E = \sqrt{B(w, w)}$$:
   $$\lVert u - u_h \rVert_E = \min_{v_h \in V_h} \lVert u - v_h \rVert_E.$$

*Chứng minh.* Lấy hiệu $$B(u, v_h) = L(v_h)$$ và $$B(u_h, v_h) = L(v_h)$$ cho ngay $$B(u - u_h, v_h) = 0$$. Với mọi $$v_h \in V_h$$, viết $$u - v_h = (u - u_h) + (u_h - v_h)$$; vì $$u_h - v_h \in V_h$$ trực giao với $$u - u_h$$ theo tích vô hướng $$B$$, định lý Pythagore cho:

$$\lVert u - v_h \rVert_E^2 = \lVert u - u_h \rVert_E^2 + \lVert u_h - v_h \rVert_E^2 \ge \lVert u - u_h \rVert_E^2.$$

Kết hợp bổ đề Céa với sai số nội suy tuyến tính từng khúc (Chương 6), khi $$u \in H^2(0, 1)$$ và $$h = \max_e h_e$$ ta thu được hội tụ bậc tối ưu:

$$\lVert u - u_h \rVert_E = O(h), \qquad \lVert u - u_h \rVert_{L^2} = O(h^2).$$

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Lắp ráp phần tử cho $$-u'' = f(x), \; u(0) = u(1) = 0$$ trên lưới không đều).** Trên mỗi phần tử $$e = [x_{e-1}, x_e]$$ có chiều dài $$h_e$$, chỉ có 2 hàm mũ địa phương khác 0 với đạo hàm hằng $$\pm 1/h_e$$. Do đó **ma trận độ cứng phần tử** kích thước $$2 \times 2$$ là:

$$K^{(e)} = \int_{x_{e-1}}^{x_e} \begin{pmatrix} -1/h_e \\ 1/h_e \end{pmatrix} \begin{pmatrix} -1/h_e & 1/h_e \end{pmatrix} dx = \frac{1}{h_e} \begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix}.$$

Còn **vector tải phần tử** là $$F^{(e)}_1 = \int_{x_{e-1}}^{x_e} f(x) \frac{x_e - x}{h_e}\, dx$$ và $$F^{(e)}_2 = \int_{x_{e-1}}^{x_e} f(x) \frac{x - x_{e-1}}{h_e}\, dx$$ (tính dễ dàng bằng cầu phương Gauss–Legendre 2 điểm ở Bài 07_05!).

Cộng dồn các $$K^{(e)}$$ vào vị trí toàn cục tương ứng rồi bỏ hàng/cột biên $$0$$ và $$N$$ (áp điều kiện Dirichlet $$c_0 = c_N = 0$$), ta thu được ma trận độ cứng toàn cục:
- Đường chéo chính: $$K_{jj} = \frac{1}{h_j} + \frac{1}{h_{j+1}}$$.
- Đường chéo phụ: $$K_{j, j+1} = K_{j+1, j} = -\frac{1}{h_{j+1}}$$.

Đặc biệt, trên lưới đều $$h_e = h$$, chia hai vế cho $$h$$ cho đúng hệ ba đường chéo $$\frac{1}{h^2}\operatorname{tridiag}(-1, 2, -1)$$ giống FDM, nhưng vế phải $$F_j / h$$ là trung bình có trọng số của $$f$$ chứ không chỉ là giá trị điểm $$f(x_j)$$—nên FEM hoạt động tốt ngay cả khi $$f(x)$$ có hàm xung Dirac (tải trọng tập trung tại một điểm)!

**Ví dụ 4.2 (Điều kiện biên tự nhiên Neumann).** Nếu tại biên phải $$x = 1$$ ta đặt điều kiện $$a(1) u'(1) = g$$ (không cố định $$u(1)$$), ta không ép $$v(1) = 0$$. Khi tích phân từng phần:

$$-\int_0^1 (a u')' v \, dx = \int_0^1 a u' v' \, dx - a(1) u'(1) v(1) = \int_0^1 a u' v' \, dx - g v(1).$$

Số hạng $$g v(1)$$ tự động chuyển sang vế phải cộng thẳng vào thành phần cuối cùng của vector tải $$F_N$$—hoàn toàn không cần nút ảo như FDM!

## 5. Ứng dụng thực tế

- **Kỹ thuật cơ khí, hàng không và xây dựng (ANSYS, Abaqus, COMSOL, FEniCS):** Toàn bộ phần mềm mô phỏng ứng suất kết cấu, va chạm ô tô, truyền nhiệt động cơ và khí động học trên hình học 3D phức tạp đều xây dựng trên FEM với lưới tam giác / tứ diện không cấu trúc.
- **Kết nối tổng thể cả khóa học:** Một chương trình FEM hoàn chỉnh hội tụ gần như mọi chương ta đã học: nội suy đa thức trên từng phần tử (Chương 6), cầu phương Gauss để tính tích phân ma trận phần tử (Chương 7), phân tích ma trận thưa / Gradient liên hợp (Chương 3–4), Newton nhiều chiều cho vật liệu phi tuyến (Bài 09_01), và Crank–Nicolson/BDF cho bài toán phụ thuộc thời gian (Chương 8 và Bài 09_03).

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Tính tay ma trận độ cứng lưới không đều).** Lập ma trận độ cứng toàn cục $$K$$ kích thước $$2 \times 2$$ cho bài toán $$-u'' = 1, \; u(0) = u(1) = 0$$ trên lưới không đều $$x_0 = 0, \; x_1 = 0.25, \; x_2 = 0.75, \; x_3 = 1$$, tính vector tải $$F$$ và giải tìm $$u_h(0.25), u_h(0.75)$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Độ dài các phần tử: $$h_1 = 0.25, \; h_2 = 0.5, \; h_3 = 0.25$$.
- $$K_{11} = \frac{1}{0.25} + \frac{1}{0.5} = 6$$, $$K_{22} = \frac{1}{0.5} + \frac{1}{0.25} = 6$$, $$K_{12} = K_{21} = -\frac{1}{0.5} = -2$$.
- Với $$f(x) \equiv 1$$, $$F_1 = \frac{h_1 + h_2}{2} = 0.375$$ và $$F_2 = \frac{h_2 + h_3}{2} = 0.375$$.
- Giải $$6 c_1 - 2 c_2 = 0.375, \; -2 c_1 + 6 c_2 = 0.375$$ cho $$c_1 = c_2 = 0.375 / 4 = 0.09375$$ (trùng khớp **chính xác tuyệt đối** với nghiệm đúng $$u(x) = \frac{1}{2} x(1 - x)$$ tại cả hai nút: $$\frac{1}{2}(0.25)(0.75) = 0.09375$$!).

</details>

**Bài tập 2 (Bậc 2 — Ma trận khối lượng phần tử).** Khi bài toán có thêm số hạng phản ứng $$+q u$$ (với $$q$$ hằng số), hãy tính **ma trận khối lượng phần tử** (element mass matrix) $$M^{(e)}_{ab} = \int_{x_{e-1}}^{x_e} \psi_a(x) \psi_b(x)\, dx$$ cho hai hàm mũ địa phương tuyến tính trên phần tử dài $$h_e$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Đổi biến $$\xi = (x - x_{e-1})/h_e \in [0, 1]$$ với $$\psi_1(\xi) = 1 - \xi$$ và $$\psi_2(\xi) = \xi$$:
- $$\int_0^1 (1-\xi)^2 d\xi = \int_0^1 \xi^2 d\xi = 1/3$$.
- $$\int_0^1 \xi(1-\xi) d\xi = 1/6$$.
Do đó:

$$M^{(e)} = \frac{h_e}{6} \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}.$$

</details>

**Bài tập 3 (Bậc 3 — Xử lý hệ số dẫn nhiệt nhảy bậc).** Xét $$-(a(x) u')' = 1$$ trên $$[0, 1]$$ với $$u(0) = u(1) = 0$$, trong đó $$a(x) = 1$$ trên $$[0, 0.5)$$ và $$a(x) = 10$$ trên $$(0.5, 1]$$. Giải thích tại sao ta nên đặt một nút lưới ngay tại $$x = 0.5$$ và viết ma trận độ cứng phần tử $$K^{(e)}$$ trên mỗi phần tử.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Khi đặt một nút ngay tại mặt phân cách vật liệu $$x = 0.5$$, trên mỗi phần tử $$a(x)$$ là hằng số $$a_e$$, nên $$K^{(e)} = \frac{a_e}{h_e} \begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix}$$. Ngoài ra, nghiệm đúng có độ dốc $$u'$$ bị gãy khúc tại $$x = 0.5$$ (để giữ thông lượng $$a u'$$ liên tục), mà hàm mũ tuyến tính từng khúc cũng gãy khúc đúng tại nút $$x = 0.5$$ nên bắt gọn được nghiệm chính xác!

</details>

**Bài tập 4 (Bậc 4 — Tính khớp chính xác tại nút cho $$-u'' = f$$).** Giải thích (hoặc chứng minh ngắn) tại sao trong Bài tập 1, nghiệm FEM 1D cho bài toán $$-u'' = f$$ lại trùng khớp **chính xác tuyệt đối** với nghiệm đúng $$u(x_j)$$ tại mọi nút lưới $$x_j$$ (tính siêu hội tụ nút).

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Hàm Green $$G(x, x_j)$$ của toán tử $$-d^2/dx^2$$ với biên Dirichlet bằng $$0$$ là một hàm tuyến tính từng khúc gãy đúng tại $$x_j$$, tức $$G(\cdot, x_j) \in V_h$$! Áp dụng tính trực giao Galerkin $$B(u - u_h, v_h) = 0$$ với $$v_h(x) = G(x, x_j)$$ cho:

$$(u - u_h)(x_j) = \int_0^1 (u - u_h)'(x) G_x(x, x_j)\, dx = B(u - u_h, G(\cdot, x_j)) = 0.$$

Vậy $$u_h(x_j) = u(x_j)$$ chính xác tuyệt đối tại mọi nút!

</details>

**Bài tập 5 (Bậc 5 — Tự viết bộ giải FEM 1D hoàn chỉnh bằng Python).** Viết chương trình Python khoảng 40 dòng giải $$-(a(x) u')' + q(x) u = f(x)$$ trên $$[0, 1]$$ với lưới không đều tùy ý, dùng cầu phương Gauss–Legendre 2 điểm trên mỗi phần tử để lắp ráp ma trận độ cứng thưa $$K$$ và vector tải $$F$$, giải bằng `scipy.sparse.linalg.spsolve`, và kiểm chứng bậc hội tụ $$O(h^2)$$ trong chuẩn $$L^2$$ và $$O(h)$$ trong chuẩn năng lượng $$H^1$$.

## Tóm tắt

- FEM chuyển bài toán biên sang **dạng yếu** bằng tích phân từng phần, hạ bậc đạo hàm xuống bậc một và xử lý tự nhiên hệ số vật liệu gián đoạn cũng như biên Neumann.
- Cơ sở hàm mũ tuyến tính từng khúc trên lưới bất kỳ tạo ra ma trận độ cứng $$K$$ thưa, đối xứng và xác định dương.
- Nhờ tính trực giao Galerkin và **bổ đề Céa**, nghiệm FEM là phép xấp xỉ tốt nhất trong không gian $$V_h$$ theo chuẩn năng lượng, đạt $$O(h)$$ trong chuẩn năng lượng và $$O(h^2)$$ trong chuẩn $$L^2$$.
- Quy trình lắp ráp từng phần tử kết hợp cầu phương Gauss mở rộng liền mạch sang miền 2D/3D hình học phức tạp.
