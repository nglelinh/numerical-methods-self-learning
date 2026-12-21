---
layout: post
title: "Phương trình sóng, điều kiện CFL và phương trình Laplace 2D"
chapter: '09'
order: 4
lang: vi
categories:
- chapter09
lesson_type: required
excerpt: "Lược đồ hiện bậc hai cho phương trình sóng 1D, ý nghĩa hình học của điều kiện Courant–Friedrichs–Lewy (CFL), mẫu 5 điểm cho phương trình Poisson/Laplace 2D và giải hệ thưa lớn."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Thiết lập lược đồ sai phân trung tâm hiện bậc hai cho phương trình sóng 1D (PDE hyperbolic) và tính bước khởi tạo $$u_j^1$$ giữ nguyên bậc $$O(\Delta t^2)$$.
- Phát biểu và giải thích ý nghĩa vật lý – hình học của **điều kiện CFL** ($$c \frac{\Delta t}{\Delta x} \le 1$$): miền phụ thuộc số phải chứa miền phụ thuộc vật lý.
- Rời rạc hóa phương trình **Laplace / Poisson 2D** (PDE elliptic) bằng **mẫu 5 điểm** (5-point stencil), đánh số nút thành hệ tuyến tính thưa ba đường chéo khối.
- Nhận diện vì sao hệ 2D lớn ($$N \times N$$ lưới có $$N^2$$ ẩn) cần các phương pháp lặp thưa như CG hoặc đa lưới (Multigrid) thay vì LU dày đặc.

</div>

## 1. Bài toán mở đầu

Hai hiện tượng vật lý tưởng chừng quen thuộc—sự rung động của dây đàn guitar và phân bố điện thế tĩnh trên một bản mạch chữ nhật—đại diện cho hai thế giới hoàn toàn khác nhau của PDE:

1. **Phương trình sóng 1D (hyperbolic):** $$u_{tt} = c^2 u_{xx}$$, nơi thông tin (sóng) lan truyền với **vận tốc hữu hạn $$c$$** mà không bị tắt dần.
2. **Phương trình Laplace / Poisson 2D (elliptic):** $$-(u_{xx} + u_{yy}) = f(x, y)$$, nơi trạng thái cân bằng tại mọi điểm bên trong phụ thuộc **tức thời** vào toàn bộ giá trị trên đường biên.

Ở bài toán sóng, ta gặp giới hạn bước thời gian nổi tiếng nhất trong tính toán khoa học—**điều kiện CFL** (Courant–Friedrichs–Lewy, 1928). Còn ở bài toán Laplace 2D, việc giải một lưới $$1000 \times 1000$$ tạo ra hệ tuyến tính $$10^6$$ ẩn—nơi toàn bộ kiến thức về ma trận thưa và phương pháp Gradient liên hợp (Chương 4) phát huy tối đa sức mạnh!

## 2. Trực giác và khám phá

Với phương trình sóng $$u_{tt} = c^2 u_{xx}$$, theo công thức d'Alembert, nghiệm tại điểm $$(x, t)$$ chỉ phụ thuộc vào dữ liệu ban đầu trên đoạn $$[x - ct, x + ct]$$ (gọi là **miền phụ thuộc vật lý** — domain of dependence). Trong lược đồ sai phân hiện, mỗi bước thời gian $$\Delta t$$ thông tin trên lưới chỉ nhảy sang hai nút kề cách một khoảng $$\Delta x$$, tức vận tốc lan truyền thông tin trên lưới là $$\Delta x / \Delta t$$.

Nếu $$\Delta x / \Delta t < c$$ (tức $$c \frac{\Delta t}{\Delta x} > 1$$), sóng vật lý chạy nhanh hơn tốc độ lưới kịp truyền thông tin! Khi đó lược đồ số đang cố tính $$u(x, t)$$ mà hoàn toàn "mù" trước phần dữ liệu vật lý thật sự quyết định nó—và hậu quả tất yếu là lược đồ **mất ổn định** và bùng nổ. Đó chính là trực giác bất hủ của điều kiện CFL!

Với phương trình Laplace 2D $$u_{xx} + u_{yy} = 0$$, thay cả hai đạo hàm bậc hai bằng sai phân trung tâm tạo ra **mẫu 5 điểm**: giá trị $$u_{i, j}$$ tại mỗi nút trong bằng đúng **trung bình cộng** của bốn nút kề trên, dưới, trái, phải! Tính chất giá trị trung bình này là phiên bản rời rạc của tính chất hàm điều hòa trong giải tích phức.

## 3. Định nghĩa hình thức và kết quả chính

**Định nghĩa 3.1 (Lược đồ sai phân trung tâm cho phương trình sóng 1D).** Cho $$u_{tt} = c^2 u_{xx}$$ trên $$[0, L]$$ với $$u(x, 0) = f(x)$$, $$u_t(x, 0) = g(x)$$ và biên $$u(0, t) = u(L, t) = 0$$. Đặt số Courant $$\nu = c \frac{\Delta t}{\Delta x}$$. Thay cả $$u_{tt}$$ và $$u_{xx}$$ bằng sai phân trung tâm bậc hai:

$$u_j^{n+1} = 2(1 - \nu^2) u_j^n + \nu^2\left(u_{j-1}^n + u_{j+1}^n\right) - u_j^{n-1}.$$

*Khởi tạo bước $$n = 1$$ bậc hai:* Vì lược đồ cần hai tầng quá khứ $$n$$ và $$n-1$$, ta dùng khai triển Taylor tại $$t = 0$$ kết hợp $$u_{tt}(x, 0) = c^2 f''(x)$$:

$$u_j^1 = u_j^0 + \Delta t \, g(x_j) + \frac{\nu^2}{2}\left(u_{j-1}^0 - 2 u_j^0 + u_{j+1}^0\right).$$

**Định lý 3.2 (Điều kiện ổn định CFL cho phương trình sóng 1D).** Lược đồ sai phân trung tâm cho phương trình sóng 1D có sai số chặt cụt $$O(\Delta t^2 + \Delta x^2)$$ và ổn định theo Von Neumann khi và chỉ khi thỏa mãn **điều kiện CFL**:

$$\nu = c \frac{\Delta t}{\Delta x} \le 1.$$

Lưu ý sự khác biệt lớn với phương trình nhiệt: ở đây $$\Delta t \le \Delta x / c$$ tỷ lệ **bậc nhất** với $$\Delta x$$ (không phải $$(\Delta x)^2$$), nên lược đồ hiện cho phương trình sóng rất hiệu quả và thường không cần chuyển sang phương pháp ẩn! Hơn nữa, ngay tại biên $$\nu = 1$$ ($$\Delta t = \Delta x / c$$), lược đồ trở thành $$u_j^{n+1} = u_{j-1}^n + u_{j+1}^n - u_j^{n-1}$$—trùng khớp **chính xác tuyệt đối** với công thức d'Alembert!

**Định nghĩa 3.3 (Mẫu 5 điểm cho phương trình Poisson / Laplace 2D).** Trên hình vuông đơn vị $$(0, 1)^2$$ với lưới đều $$h = 1/(N+1)$$, ký hiệu $$u_{i, j} \approx u(i h, j h)$$ với $$1 \le i, j \le N$$. Rời rạc hóa $$-(u_{xx} + u_{yy}) = f(x, y)$$ bằng sai phân trung tâm bậc hai:

$$\frac{4 u_{i, j} - u_{i-1, j} - u_{i+1, j} - u_{i, j-1} - u_{i, j+1}}{h^2} = f_{i, j}.$$

Sắp xếp các nút trong theo thứ tự từng hàng (lexicographic ordering) tạo thành hệ tuyến tính $$A u = b$$ kích thước $$N^2 \times N^2$$, trong đó $$A$$ có cấu trúc **ba đường chéo khối** (block tridiagonal) viết gọn bằng tích Kronecker:

$$A = \frac{1}{h^2}\left(I_N \otimes T_N + T_N \otimes I_N\right), \qquad T_N = \operatorname{tridiag}(-1, 2, -1).$$

**Định lý 3.4 (Tính chất ma trận Poisson 2D và sai số).** Ma trận $$A$$ của mẫu 5 điểm là **thưa** (tối đa 5 phần tử khác 0 mỗi hàng), **đối xứng xác định dương (SPD)**, có sai số hội tụ $$O(h^2)$$, và có số điều kiện:

$$\kappa_2(A) = \frac{1 + \cos(\pi h)}{1 - \cos(\pi h)} \approx \frac{4}{\pi^2 h^2} = O(N^2).$$

Vì $$\kappa_2(A) = O(N^2)$$ tăng nhanh khi lưới mịn:
- Phép khử Gauss / Cholesky dày đặc tốn $$O(N^6)$$ phép tính và $$O(N^4)$$ bộ nhớ (bất khả thi ở $$N = 1000$$!).
- Jacobi / Gauss–Seidel tốn $$O(N^2)$$ vòng lặp (tổng $$O(N^4)$$ phép tính).
- **Gradient liên hợp (CG — Chương 4)** tốn $$O(\sqrt{\kappa_2}) = O(N)$$ vòng lặp, tổng chi phí chỉ $$O(N^3)$$; kết hợp tiền điều kiện tốt hoặc **Multigrid** giảm chi phí xuống mức tối ưu tuyệt đối $$O(N^2)$$ (tuyến tính theo số ẩn)!

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Lập hệ mẫu 5 điểm trên lưới $$2 \times 2$$ nút trong, $$h = 1/3$$).** Xét bài toán Laplace $$u_{xx} + u_{yy} = 0$$ trên $$[0, 1]^2$$ với cạnh trên $$u(x, 1) = 100$$ và ba cạnh còn lại bằng $$0$$. Đánh số 4 nút trong: $$u_1 = u_{1,1}$$, $$u_2 = u_{2,1}$$, $$u_3 = u_{1,2}$$, $$u_4 = u_{2,2}$$. Các phương trình $$4 u_{i,j} - u_{\text{trái}} - u_{\text{phải}} - u_{\text{dưới}} - u_{\text{trên}} = 0$$ cho hệ:

$$\begin{pmatrix} 4 & -1 & -1 & 0 \\ -1 & 4 & 0 & -1 \\ -1 & 0 & 4 & -1 \\ 0 & -1 & -1 & 4 \end{pmatrix} \begin{pmatrix} u_1 \\ u_2 \\ u_3 \\ u_4 \end{pmatrix} = \begin{pmatrix} 0 \\ 0 \\ 100 \\ 100 \end{pmatrix}.$$

Do tính đối xứng trái–phải ($$u_1 = u_2$$ và $$u_3 = u_4$$), hệ rút gọn còn $$3 u_1 - u_3 = 0$$ và $$-u_1 + 3 u_3 = 100$$, cho nghiệm ngay lập tức $$u_1 = u_2 = 12.5$$ và $$u_3 = u_4 = 37.5$$.

**Ví dụ 4.2 (Số Courant cho sóng địa chấn).** Một sóng địa chấn truyền với vận tốc $$c = 3000\text{ m/s}$$ trên lưới không gian $$\Delta x = 15\text{ m}$$. Điều kiện CFL buộc bước thời gian tối đa là:

$$\Delta t_{\max} = \frac{\Delta x}{c} = \frac{15}{3000} = 0.005\text{ s}.$$

Chọn $$\Delta t = 0.004\text{ s}$$ ($$\nu = 0.8 \le 1$$) đảm bảo mô phỏng ổn định.

## 5. Ứng dụng thực tế

- **Mô phỏng địa chấn thăm dò dầu khí và điện từ trường (FDTD):** Thuật toán Yee FDTD giải hệ phương trình Maxwell truyền sóng ánh sáng/radar chính là mở rộng 3D của lược đồ sóng hiện chịu điều kiện CFL $$\Delta t \le \frac{1}{c\sqrt{\Delta x^{-2} + \Delta y^{-2} + \Delta z^{-2}}}$$.
- **Xử lý ảnh (Poisson Image Editing / Seamless Cloning):** Ghép mượt một vật thể từ ảnh này sang ảnh khác trong Photoshop giải chính xác phương trình Poisson 2D trên miền pixel bằng mẫu 5 điểm và CG/FFT!
- **Tính trường áp suất trong mô phỏng chất lưu (CFD):** Mỗi bước chiếu (projection step) của phương trình Navier–Stokes không nén đòi hỏi giải một phương trình Poisson áp suất 2D/3D khổng lồ bằng CG tiền điều kiện hoặc Multigrid.

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Kiểm tra điều kiện CFL).** Một dây đàn có vận tốc truyền sóng $$c = 250\text{ m/s}$$ được chia thành $$N = 100$$ đoạn trên chiều dài $$L = 1\text{ m}$$. Tìm bước thời gian lớn nhất $$\Delta t_{\max}$$ để lược đồ sóng hiện ổn định.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

$$\Delta x = 1/100 = 0.01\text{ m}$$. Điều kiện CFL: $$\Delta t \le \frac{\Delta x}{c} = \frac{0.01}{250} = 4 \times 10^{-5}\text{ s}$$.

</details>

**Bài tập 2 (Bậc 2 — Tính chất giá trị trung bình rời rạc).** Từ phương trình mẫu 5 điểm của Laplace $$4u_{i,j} = u_{i-1,j} + u_{i+1,j} + u_{i,j-1} + u_{i,j+1}$$, chứng minh rằng nghiệm không hằng không thể đạt cực đại chặt hay cực tiểu chặt tại bất kỳ nút trong nào (nguyên lý cực đại rời rạc).

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Vì $$u_{i,j} = \frac{1}{4}(u_{i-1,j} + u_{i+1,j} + u_{i,j-1} + u_{i,j+1})$$, nếu $$u_{i,j} \ge$$ cả 4 nút kề thì bắt buộc cả 4 nút kề đều phải bằng $$u_{i,j}$$. Lan truyền ra toàn bộ lưới liên thông dẫn đến $$u$$ là hằng số, mâu thuẫn với giả thiết không hằng.

</details>

**Bài tập 3 (Bậc 3 — Phân tích Von Neumann cho phương trình sóng).** Thay $$u_j^n = G^n e^{i j \theta}$$ vào lược đồ sóng $$u_j^{n+1} - 2u_j^n + u_j^{n-1} = \nu^2(u_{j-1}^n - 2u_j^n + u_{j+1}^n)$$ để lập phương trình bậc hai cho $$G$$, rồi chứng minh $$\lvert G \rvert = 1$$ với mọi $$\theta$$ khi và chỉ khi $$\nu \le 1$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Phương trình đặc trưng là $$G^2 - 2\left(1 - 2\nu^2 \sin^2(\theta/2)\right) G + 1 = 0$$. Tích hai nghiệm bằng $$1$$. Để không có nghiệm nào vượt quá $$1$$ về môđun, hai nghiệm phải là liên hợp phức có môđun đúng bằng $$1$$, tức biệt thức $$\Delta' \le 0$$:

$$\left\lvert 1 - 2\nu^2 \sin^2(\theta/2) \right\rvert \le 1 \iff \nu^2 \sin^2(\theta/2) \le 1.$$

Điều này đúng với mọi $$\theta$$ (xấu nhất tại $$\theta = \pi$$) khi và chỉ khi $$\nu \le 1$$.

</details>

**Bài tập 4 (Bậc 4 — Ước lượng chi phí giải Poisson 2D với $$N = 500$$).** Trên lưới $$500 \times 500$$ nút trong ($$n = 250{,}000$$ ẩn), hãy ước lượng sơ bộ số phần tử khác 0 của ma trận mẫu 5 điểm $$A$$ so với kích thước một ma trận dày đặc $$n \times n$$, và ước lượng số vòng lặp CG cần thiết biết $$\kappa_2(A) \approx 4 N^2 / \pi^2$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

- Ma trận dày đặc $$n \times n$$ có $$6.25 \times 10^{10}$$ phần tử (~500 GB RAM ở `float64` — bất khả thi!).
- Ma trận thưa mẫu 5 điểm chỉ có xấp xỉ $$5 n = 1.25 \times 10^6$$ phần tử khác 0 (~15 MB ở định dạng CSR).
- Với $$\sqrt{\kappa_2(A)} \approx \frac{2}{\pi} N \approx 318$$, CG không tiền điều kiện cần vài trăm đến khoảng 1.000 vòng lặp, mỗi vòng chỉ tốn vài triệu phép tính (chạy dưới 1 giây!).

</details>

**Bài tập 5 (Bậc 5 — Giải phương trình Poisson 2D bằng `scipy.sparse.linalg.cg`).** Viết mã Python dựng ma trận Poisson 2D thưa bằng `scipy.sparse.kronsum` cho $$N = 50, 100, 200$$ để giải $$-(u_{xx} + u_{yy}) = 2\pi^2 \sin(\pi x)\sin(\pi y)$$ với biên $$0$$ (nghiệm đúng $$\sin(\pi x)\sin(\pi y)$$). Giải bằng `scipy.sparse.linalg.cg`, kiểm chứng sai số giảm 4 lần mỗi khi tăng đôi $$N$$ và ghi nhận số vòng lặp CG tăng tuyến tính theo $$N$$.

## Tóm tắt

- Lược đồ sai phân trung tâm cho phương trình sóng 1D đạt bậc $$O(\Delta t^2 + \Delta x^2)$$ và ổn định khi thỏa mãn điều kiện **CFL** $$\nu = c \frac{\Delta t}{\Delta x} \le 1$$.
- Ý nghĩa cốt lõi của CFL: miền phụ thuộc số của lưới phải bao trùm miền phụ thuộc vật lý của sóng.
- Mẫu 5 điểm biến phương trình Laplace/Poisson 2D thành hệ tuyến tính thưa SPD kích thước $$N^2 \times N^2$$ với sai số $$O(h^2)$$ và $$\kappa_2(A) = O(N^2)$$.
- Với lưới 2D/3D lớn, luôn lưu ma trận ở dạng thưa và dùng các bộ giải lặp Krylov (CG) hoặc Multigrid thay vì phân tích dày đặc.
