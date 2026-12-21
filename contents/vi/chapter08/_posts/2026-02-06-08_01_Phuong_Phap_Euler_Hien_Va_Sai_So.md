---
layout: post
title: "Phương pháp Euler hiện, sai số chặt cụt địa phương và toàn cục"
chapter: '08'
order: 1
lang: vi
categories:
- chapter08
lesson_type: required
excerpt: "Bài toán giá trị đầu (IVP), điều kiện Lipschitz, lược đồ Euler hiện, sự khác biệt giữa sai số chặt cụt địa phương O(h^2) và sai số toàn cục O(h), và bất đẳng thức Gronwall rời rạc."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Phát biểu bài toán giá trị đầu (IVP) cho phương trình vi phân thường và điều kiện tồn tại duy nhất Picard–Lindelöf (điều kiện Lipschitz).
- Cài đặt và thực hiện tay phương pháp Euler hiện cho cả phương trình vô hướng lẫn hệ phương trình bậc một.
- Phân biệt rõ **sai số chặt cụt địa phương** (local truncation error) với **sai số toàn cục** (global error) và giải thích vì sao tích lũy qua $$N = T/h$$ bước làm mất đi một bậc $$h$$.
- Chứng minh chặn sai số toàn cục $$O(h)$$ của phương pháp Euler hiện bằng bổ đề quy nạp (Gronwall rời rạc).

</div>

## 1. Bài toán mở đầu

Phần lớn các định luật vật lý, sinh học và kinh tế—từ quỹ đạo vệ tinh, động học phản ứng hóa học đến mô hình dịch tễ SIR—đều được viết dưới dạng **bài toán giá trị đầu** (Initial-Value Problem, IVP):

$$y'(t) = f(t, y(t)), \qquad t \in [t_0, T], \qquad y(t_0) = y_0.$$

Trong giải tích, ta chỉ giải được nghiệm đóng cho một lớp rất hẹp các phương trình tuyến tính hoặc tách biến. Ngay cả một hệ đơn giản như bài toán ba vật thể hay phương trình Lorenz hỗn loạn đều buộc phải giải bằng phương pháp số.

Ý tưởng tự nhiên nhất, do Leonhard Euler đề xuất năm 1768, là thay đường cong nghiệm bằng một đường gấp khúc tiếp tuyến trên lưới thời gian $$t_n = t_0 + n h$$:

$$y_{n+1} = y_n + h f(t_n, y_n).$$

Thử nghiệm ngay trên bài toán chuẩn $$y' = y, \; y(0) = 1$$ tại $$t = 1$$ (nghiệm đúng $$y(1) = e \approx 2.7182818285$$):
- Với $$h = 0.5$$ (2 bước): $$y_2 = (1.5)^2 = 2.250000$$, sai số $$4.68 \times 10^{-1}$$.
- Với $$h = 0.25$$ (4 bước): $$y_4 = (1.25)^4 = 2.441406$$, sai số $$2.77 \times 10^{-1}$$.
- Với $$h = 0.1$$ (10 bước): $$y_{10} = (1.1)^{10} = 2.593742$$, sai số $$1.25 \times 10^{-1}$$.

Tại sao dù mỗi bước chỉ mắc sai số cỡ $$O(h^2)$$, kết quả cuối cùng tại $$t = 1$$ lại chỉ giảm sai số chậm chạp theo $$O(h)$$ (giảm bước 2 lần thì sai số mới giảm khoảng 2 lần)? Bài học này giải phẫu cơ chế tích lũy sai số đó.

## 2. Trực giác và khám phá

Hãy hình dung bạn đang đi theo một dòng chảy có trường vận tốc $$f(t, y)$$. Ở mỗi bước thời gian $$h$$, phương pháp Euler giả sử vận tốc không đổi suốt khoảng $$[t_n, t_{n+1}]$$. Nếu chỉ đi một bước từ vị trí đúng $$y(t_n)$$, đường thẳng tiếp tuyến lệch khỏi đường cong thật một khoảng cỡ $$\frac{1}{2} h^2 y''(t_n) = O(h^2)$$.

Nhưng ở bước tiếp theo, bạn không còn đứng trên đường cong nghiệm gốc nữa—bạn đang đứng trên một **đường cong nghiệm khác** đi qua điểm bị lệch $$y_{n+1}$$! Sai số cũ không chỉ cộng dồn qua $$N = (T - t_0)/h$$ bước (biến $$N \cdot O(h^2)$$ thành $$O(h)$$), mà còn có thể bị **khuếch đại theo hàm mũ** nếu các đường cong nghiệm xung quanh phân kỳ nhau (hằng số Lipschitz $$L > 0$$).

## 3. Định nghĩa hình thức và kết quả chính

**Định nghĩa 3.1 (Điều kiện Lipschitz và tính đặt đúng).** Hàm $$f(t, y)$$ thỏa mãn điều kiện Lipschitz theo biến $$y$$ với hằng số $$L > 0$$ trên miền $$D = [t_0, T] \times \mathbb{R}^d$$ nếu

$$\lVert f(t, u) - f(t, v) \rVert \le L \lVert u - v \rVert \qquad \forall (t, u), (t, v) \in D.$$

Theo **Định lý Picard–Lindelöf**, nếu $$f$$ liên tục trên $$D$$ và thỏa mãn điều kiện Lipschitz theo $$y$$, bài toán giá trị đầu có **nghiệm duy nhất** trên $$[t_0, T]$$ và nghiệm phụ thuộc liên tục vào giá trị đầu $$y_0$$. (Khi $$f$$ khả vi liên tục, ta có thể lấy $$L = \sup_D \lVert \partial f / \partial y \rVert$$.)

**Định nghĩa 3.2 (Sai số chặt cụt địa phương và sai số toàn cục).** Đối với một phương pháp một bước dạng $$y_{n+1} = y_n + h \Phi(t_n, y_n; h)$$:
- **Sai số toàn cục (global error)** tại bước $$n$$ là
  $$e_n = y(t_n) - y_n.$$
- **Sai số chặt cụt địa phương (local truncation error, LTE)** là phần dư khi thay nghiệm đúng vào phương pháp rồi chia cho $$h$$:
  $$\tau_{n+1}(h) = \frac{y(t_{n+1}) - y(t_n)}{h} - \Phi(t_n, y(t_n); h).$$
  (Một số giáo trình định nghĩa sai số địa phương một bước là $$d_{n+1} = h \tau_{n+1}(h) = O(h^{p+1})$$; khi đó $$\tau_{n+1}(h) = O(h^p)$$ cho biết trực tiếp **bậc hội tụ toàn cục** $$p$$.)

Một phương pháp gọi là **tương thích** (consistent) nếu $$\max_n \lvert \tau_n(h) \rvert \to 0$$ khi $$h \to 0$$, và có **bậc $$p$$** nếu $$\tau_n(h) = O(h^p)$$. Với Euler hiện ($$\Phi = f$$):

$$\tau_{n+1}(h) = \frac{y(t_n + h) - y(t_n)}{h} - y'(t_n) = \frac{h}{2} y''(\xi_n) = O(h),$$

nên Euler hiện là phương pháp **bậc 1**.

**Định lý 3.3 (Hội tụ của phương pháp Euler hiện).** Giả sử $$f$$ thỏa mãn điều kiện Lipschitz với hằng số $$L$$ và nghiệm đúng $$y \in C^2[t_0, T]$$ với $$M = \max_{t \in [t_0, T]} \lVert y''(t) \rVert$$. Khi đó, với mọi $$n = 0, 1, \dots, N$$ ($$t_n = t_0 + n h \le T$$):

$$\lVert y(t_n) - y_n \rVert \le \frac{h M}{2 L} \left( e^{L(t_n - t_0)} - 1 \right) = O(h).$$

*Chứng minh.* Từ khai triển Taylor $$y(t_{n+1}) = y(t_n) + h f(t_n, y(t_n)) + \frac{h^2}{2} y''(\xi_n)$$ trừ đi $$y_{n+1} = y_n + h f(t_n, y_n)$$, ta được:

$$e_{n+1} = e_n + h\left[f(t_n, y(t_n)) - f(t_n, y_n)\right] + \frac{h^2}{2} y''(\xi_n).$$

Lấy chuẩn hai vế và áp dụng điều kiện Lipschitz:

$$\lVert e_{n+1} \rVert \le (1 + h L) \lVert e_n \rVert + \frac{h^2 M}{2}.$$

Áp dụng quy nạp từ $$\lVert e_0 \rVert = 0$$ và tổng cấp số nhân:

$$\lVert e_n \rVert \le \frac{h^2 M}{2} \sum_{j=0}^{n-1} (1 + h L)^j = \frac{h^2 M}{2} \frac{(1 + h L)^n - 1}{h L} \le \frac{h M}{2 L}\left(e^{n h L} - 1\right),$$

vì $$1 + x \le e^x$$ với mọi $$x \ge 0$$.

**Quy tắc chuyển phương trình bậc cao về hệ bậc một:** Mọi ODE bậc $$m$$ dạng $$u^{(m)} = g(t, u, u', \dots, u^{(m-1)})$$ đều viết lại thành hệ bậc một với vector trạng thái $$y = (u, u', \dots, u^{(m-1)})^T \in \mathbb{R}^m$$. Do đó mọi thuật toán cho $$y' = f(t, y)$$ tự động áp dụng cho phương trình bậc cao.

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Kiểm chứng bảng sai số Euler hiện cho $$y' = y, \; y(0) = 1$$ tại $$t = 1$$).** Nghiệm đúng $$y(1) = e \approx 2.7182818285$$. Với công thức $$y_N = (1 + h)^N$$:

| Bước $$h$$ | Số bước $$N$$ | Xấp xỉ $$y_N$$ | Sai số toàn cục $$\lvert e - y_N \rvert$$ | Tỷ số sai số / $$h$$ |
| :--- | :--- | :--- | :--- | :--- |
| $$0.5$$ | 2 | $$2.250000$$ | $$4.68 \times 10^{-1}$$ | $$0.937$$ |
| $$0.25$$ | 4 | $$2.441406$$ | $$2.77 \times 10^{-1}$$ | $$1.108$$ |
| $$0.1$$ | 10 | $$2.593742$$ | $$1.25 \times 10^{-1}$$ | $$1.245$$ |
| $$0.01$$ | 100 | $$2.704814$$ | $$1.35 \times 10^{-2}$$ | $$1.347$$ |

Tỷ số $$\lvert e - y_N \rvert / h$$ hội tụ về $$\frac{e}{2} \approx 1.359$$, xác nhận chính xác bậc hội tụ $$O(h)$$. Để đạt sai số $$10^{-6}$$ bằng Euler hiện, ta cần tới $$N \approx 1.36 \times 10^6$$ bước—quá chậm cho tính toán khoa học!

**Ví dụ 4.2 (Chuyển con lắc đơn về hệ bậc một).** Phương trình con lắc $$\theta'' + \frac{g}{\ell} \sin \theta = 0$$ với $$\theta(0) = \theta_0, \theta'(0) = 0$$ được viết với $$y = (y_1, y_2)^T = (\theta, \theta')^T$$:

$$y' = \begin{pmatrix} y_2 \\ -\frac{g}{\ell} \sin y_1 \end{pmatrix}, \qquad y(0) = \begin{pmatrix} \theta_0 \\ 0 \end{pmatrix}.$$

Khi chạy Euler hiện trên hệ này, năng lượng cơ học không bảo toàn mà tăng dần theo thời gian (quỹ đạo xoắn ốc ra ngoài)—đây là động lực trực tiếp cho các phương pháp bậc cao (RK4) và tích phân bảo toàn năng lượng (symplectic) ở các bài sau.

## 5. Ứng dụng thực tế

- **Mô phỏng thời gian thực trong trò chơi điện tử và robot:** Ở tần số cập nhật cao (60–1000 Hz), phương pháp Euler hiện hoặc Euler bán ẩn (semi-implicit / symplectic Euler) được dùng để cập nhật vận tốc và vị trí của hàng nghìn vật thể mỗi khung hình nhờ chi phí chỉ 1 lần đánh giá lực mỗi bước.
- **Thuật toán hạ gradient (Gradient Descent) dưới góc nhìn ODE:** Bước lặp tối ưu hóa $$x_{k+1} = x_k - \eta \nabla F(x_k)$$ chính là phương pháp Euler hiện với bước $$h = \eta$$ giải phương trình dòng gradient (gradient flow) $$\dot{x} = -\nabla F(x)$$. Nhìn theo lăng kính ODE giúp hiểu ngay điều kiện ổn định của tốc độ học $$\eta$$!
- **Mạng nơ-ron Residual (ResNet) và Neural ODE:** Lớp truyền thẳng $$h_{k+1} = h_k + f(h_k, \theta_k)$$ của ResNet có cấu trúc giống hệt một bước Euler hiện với $$h = 1$$, mở ra hướng nghiên cứu Neural ODE hiện đại.

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Thực hành tay Euler hiện).** Áp dụng phương pháp Euler hiện với $$h = 0.2$$ để tính gần đúng $$y(0.6)$$ cho bài toán $$y' = t - y, \; y(0) = 1$$. So sánh với nghiệm đúng $$y(t) = t - 1 + 2e^{-t}$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

- $$n=0$$: $$y_0 = 1$$, $$f(0, 1) = -1 \implies y_1 = 1 + 0.2(-1) = 0.8$$.
- $$n=1$$: $$f(0.2, 0.8) = -0.6 \implies y_2 = 0.8 + 0.2(-0.6) = 0.68$$.
- $$n=2$$: $$f(0.4, 0.68) = -0.28 \implies y_3 = 0.68 + 0.2(-0.28) = 0.624$$.
Nghiệm đúng $$y(0.6) = -0.4 + 2e^{-0.6} \approx 0.697623$$; sai số tuyệt đối là $$7.36 \times 10^{-2}$$.

</details>

**Bài tập 2 (Bậc 2 — Áp dụng Định lý 3.3).** Cho $$y' = -2y + 1, \; y(0) = 0$$ trên $$[0, 1]$$ (nghiệm đúng $$y(t) = \frac{1}{2}(1 - e^{-2t})$$). Xác định hằng số Lipschitz $$L$$, cận trên $$M = \max_{[0,1]} \lvert y''(t) \rvert$$, và dùng Định lý 3.3 tìm bước $$h$$ đủ nhỏ để bảo đảm sai số tại $$t = 1$$ nhỏ hơn $$10^{-2}$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Ta có $$L = \lvert \partial f / \partial y \rvert = 2$$ và $$y''(t) = -2 e^{-2t}$$, nên $$M = 2$$ trên $$[0, 1]$$. Theo Định lý 3.3:

$$\lvert y(1) - y_N \rvert \le \frac{h (2)}{2(2)} (e^2 - 1) = \frac{h}{2}(e^2 - 1) \approx 3.1945 \, h.$$

Để chặn trên $$\le 10^{-2}$$, chỉ cần chọn $$h \le 0.00313$$ (chú ý đây là chặn bi quan vì với $$f_y = -2 < 0$$ sai số thực tế bị tắt dần chứ không tăng theo $$e^{2t}$$).

</details>

**Bài tập 3 (Bậc 3 — Độ nhạy nghiệm khi $$L$$ lớn).** Xét bài toán $$y' = \lambda y, \; y(0) = 1$$ với $$\lambda = -10$$. Tìm điều kiện của bước $$h > 0$$ để nghiệm số Euler hiện $$y_n = (1 + h\lambda)^n$$ tiến về $$0$$ khi $$n \to \infty$$ như nghiệm đúng $$e^{-10t}$$. Điều gì xảy ra khi $$h = 0.25$$?

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Ta cần $$\lvert 1 + h\lambda \rvert < 1 \iff \lvert 1 - 10h \rvert < 1 \iff 0 < h < 0.2$$. Khi $$h = 0.25$$, $$1 - 10(0.25) = -1.5$$, nên $$y_n = (-1.5)^n$$ dao động đổi dấu và bùng nổ ra vô cùng—minh họa sớm cho khái niệm **ổn định tuyệt đối** ở Bài 08_05.

</details>

**Bài tập 4 (Bậc 4 — Phương trình Euler cho dao động điều hòa).** Áp dụng Euler hiện cho hệ dao động điều hòa $$u' = v, \; v' = -u$$ với bước $$h$$. Chứng minh rằng "năng lượng" rời rạc $$E_n = u_n^2 + v_n^2$$ thỏa mãn $$E_{n+1} = (1 + h^2) E_n$$, tức luôn tăng theo hàm mũ bất kể $$h > 0$$ nhỏ đến đâu.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Ta có $$u_{n+1} = u_n + h v_n$$ và $$v_{n+1} = v_n - h u_n$$. Bình phương và cộng lại:

$$u_{n+1}^2 + v_{n+1}^2 = (u_n^2 + 2h u_n v_n + h^2 v_n^2) + (v_n^2 - 2h u_n v_n + h^2 u_n^2) = (1 + h^2)(u_n^2 + v_n^2).$$

Do $$1 + h^2 > 1$$ với mọi $$h > 0$$, năng lượng luôn phình to và quỹ đạo xoắn ra ngoài vô hạn.

</details>

**Bài tập 5 (Bậc 5 — Thí nghiệm hội tụ và chi phí).** Viết mã Python giải bài toán logistic $$y' = y(1 - y), \; y(0) = 0.1$$ trên $$[0, 5]$$ bằng Euler hiện với $$h = 0.5, 0.25, 0.125, 0.0625, 0.03125$$. Vẽ đồ thị log-log của sai số tại $$t = 5$$ theo $$h$$, kiểm chứng độ dốc bằng $$1$$, và so sánh quỹ đạo pha của dao động điều hòa giữa Euler hiện và Euler bán ẩn (cập nhật $$v_{n+1}$$ trước rồi dùng $$v_{n+1}$$ cập nhật $$u_{n+1}$$).

## Tóm tắt

- Điều kiện Lipschitz đảm bảo bài toán giá trị đầu $$y' = f(t, y)$$ có nghiệm duy nhất và đặt đúng trên $$[t_0, T]$$.
- Phương pháp Euler hiện $$y_{n+1} = y_n + h f(t_n, y_n)$$ có sai số chặt cụt địa phương $$\tau_n = O(h)$$ (sai số một bước $$O(h^2)$$) và sai số toàn cục $$O(h)$$.
- Chứng minh hội tụ dựa trên bất đẳng thức sai số $$\lVert e_{n+1} \rVert \le (1 + hL)\lVert e_n \rVert + C h^2$$ (Gronwall rời rạc).
- Euler hiện đơn giản nhưng hội tụ quá chậm cho bài toán cần độ chính xác cao và không bảo toàn năng lượng cho hệ dao động.
