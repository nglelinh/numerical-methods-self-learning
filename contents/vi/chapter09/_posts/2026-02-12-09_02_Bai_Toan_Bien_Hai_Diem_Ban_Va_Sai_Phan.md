---
layout: post
title: "Bài toán biên hai điểm: phương pháp bắn và sai phân hữu hạn"
chapter: '09'
order: 2
lang: vi
categories:
- chapter09
lesson_type: required
excerpt: "Phân biệt bài toán giá trị biên (BVP) với IVP, phương pháp bắn (shooting method) đưa BVP về bài toán tìm nghiệm, và phương pháp sai phân hữu hạn chuyển BVP thành hệ ba đường chéo."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Nhận diện sự khác biệt căn bản về cấu trúc và tính duy nhất nghiệm giữa bài toán giá trị đầu (IVP) và bài toán giá trị biên hai điểm (BVP).
- Cài đặt **phương pháp bắn** (shooting method) bằng cách kết hợp bộ giải IVP (RK4) với bộ tìm nghiệm (dây cung/Newton) để chỉnh độ dốc ban đầu sao cho trúng điều kiện biên phải.
- Rời rạc hóa BVP tuyến tính và phi tuyến bậc hai bằng **phương pháp sai phân hữu hạn** (FDM), lập hệ phương trình ba đường chéo và giải trong $$O(N)$$ bằng thuật toán Thomas.
- Biết khi nào phương pháp bắn mất ổn định (chế độ tăng trưởng mũ) và vì sao sai phân hữu hạn ổn định vượt trội trên bài toán biên.

</div>

## 1. Bài toán mở đầu

Một thanh kim loại dài $$L = 1$$ m được giữ nhiệt độ cố định ở hai đầu: đầu trái $$u(0) = 0$$ và đầu phải $$u(1) = 1$$, đồng thời bên trong thanh có nguồn sinh nhiệt phân bố theo $$f(x)$$. Ở trạng thái cân bằng nhiệt, phân bố nhiệt độ $$u(x)$$ thỏa mãn **bài toán giá trị biên hai điểm** (Two-Point Boundary-Value Problem, BVP):

$$-u''(x) + q(x) u(x) = f(x), \qquad x \in (0, 1), \qquad u(0) = \alpha, \quad u(1) = \beta.$$

Tại sao ta không thể chạy ngay RK4 từ $$x = 0$$ sang $$x = 1$$ như ở Chương 8? Bởi vì để khởi động một ODE bậc hai ở $$x = 0$$, ta cần biết cả $$u(0)$$ lẫn độ dốc ban đầu $$u'(0)$$. Ở đây ta biết $$u(0) = \alpha$$, nhưng lại **không biết $$u'(0)$$**—thay vào đó, điều kiện thứ hai lại nằm tận đầu kia $$u(1) = \beta$$!

Có hai trường phái kinh điển để giải bài toán này: **phương pháp bắn** (đoán độ dốc $$s = u'(0)$$, bắn sang $$x = 1$$ xem trúng $$\beta$$ chưa rồi chỉnh góc bắn) và **phương pháp sai phân hữu hạn** (giải đồng thời tất cả các nút bên trong bằng một hệ phương trình đại số).

## 2. Trực giác và khám phá

**Phương pháp bắn** giống hệt việc chỉnh góc nòng pháo: chọn một góc bắn thử $$s = u'(0)$$, giải bài toán IVP từ $$x = 0$$ đến $$x = 1$$ để xem điểm rơi $$u(1; s)$$, rồi định nghĩa hàm sai lệch $$\phi(s) = u(1; s) - \beta$$. Tìm $$s^*$$ sao cho $$\phi(s^*) = 0$$ chính là bài toán tìm nghiệm 1D ở Chương 2! Thậm chí nếu BVP là tuyến tính, $$\phi(s)$$ là hàm bậc nhất theo $$s$$ nên chỉ cần bắn đúng **2 phát** rồi nội suy tuyến tính là trúng đích tuyệt đối!

Tuy nhiên, phương pháp bắn có một điểm yếu chí mạng: nếu phương trình có nghiệm thuần nhất tăng nhanh theo hàm mũ (ví dụ $$u'' - 100 u = 0$$ có nghiệm $$e^{10x}$$), một sai số nhỏ $$10^{-10}$$ trong góc bắn $$s$$ sẽ bị khuếch đại lên $$10^{-10} e^{10} \approx 2.2 \times 10^{-6}$$ ở $$x = 1$$—thậm chí tràn số nếu hệ số là $$400$$ ($$e^{20} \approx 5 \times 10^8$$).

**Phương pháp sai phân hữu hạn (FDM)** tránh hoàn toàn việc tích phân một chiều từ trái sang phải: thay đạo hàm $$u''(x_i)$$ tại mọi nút trong $$x_i = i h$$ bằng sai phân trung tâm $$\frac{u_{i-1} - 2u_i + u_{i+1}}{h^2}$$. Toàn bộ bài toán biến thành một **hệ tuyến tính ba đường chéo** (hoặc hệ phi tuyến ba đường chéo giải bằng Newton), trong đó thông tin từ cả hai biên truyền vào trong một cách hoàn toàn đối xứng và ổn định!

## 3. Định nghĩa hình thức và kết quả chính

**Định nghĩa 3.1 (Phương pháp bắn cho BVP bậc hai).** Xét BVP $$u'' = f(x, u, u')$$ với $$u(a) = \alpha, \; u(b) = \beta$$. Với tham số độ dốc $$s \in \mathbb{R}$$, gọi $$u(x; s)$$ là nghiệm của IVP:

$$u'' = f(x, u, u'), \qquad u(a; s) = \alpha, \qquad u'(a; s) = s.$$

Ta giải phương trình phi tuyến $$\phi(s) = u(b; s) - \beta = 0$$ bằng phương pháp dây cung (secant):

$$s_{k+1} = s_k - \phi(s_k) \frac{s_k - s_{k-1}}{\phi(s_k) - \phi(s_{k-1})}.$$

- **Trường hợp BVP tuyến tính** $$u'' = p(x) u' + q(x) u + r(x)$$: giải 2 IVP là $$u_1$$ (với $$u_1(a)=\alpha, u_1'(a)=0$$) và $$u_2$$ (bài toán thuần nhất $$r \equiv 0$$ với $$u_2(a)=0, u_2'(a)=1$$). Nghiệm đúng là tổ hợp tuyến tính $$u(x) = u_1(x) + \frac{\beta - u_1(b)}{u_2(b)} u_2(x)$$ (miễn $$u_2(b) \neq 0$$).

**Định nghĩa 3.2 (Phương pháp sai phân hữu hạn — FDM).** Chia đoạn $$[a, b]$$ bởi $$N+1$$ nút đều $$x_i = a + i h$$ ($$i = 0, 1, \dots, N$$, $$h = (b-a)/N$$), với $$u_0 = \alpha$$ và $$u_N = \beta$$ đã biết. Đối với BVP tuyến tính

$$-u''(x) + p(x) u'(x) + q(x) u(x) = f(x),$$

thay sai phân trung tâm bậc hai tại mỗi nút trong $$i = 1, \dots, N-1$$:

$$-\frac{u_{i-1} - 2u_i + u_{i+1}}{h^2} + p_i \frac{u_{i+1} - u_{i-1}}{2h} + q_i u_i = f_i.$$

Gom hệ số theo $$u_{i-1}, u_i, u_{i+1}$$ thu được hệ tuyến tính ba đường chéo $$A u = b$$ kích thước $$(N-1) \times (N-1)$$:

$$\left(-\frac{1}{h^2} - \frac{p_i}{2h}\right) u_{i-1} + \left(\frac{2}{h^2} + q_i\right) u_i + \left(-\frac{1}{h^2} + \frac{p_i}{2h}\right) u_{i+1} = f_i,$$

với điều kiện biên $$u_0 = \alpha$$ và $$u_N = \beta$$ được chuyển sang vế phải $$b_1$$ và $$b_{N-1}$$.

**Định lý 3.3 (Tính khả nghịch và hội tụ $$O(h^2)$$ của FDM).** Nếu $$q(x) \ge 0$$ trên $$[a, b]$$ và bước lưới $$h$$ đủ nhỏ sao cho $$\frac{h}{2} \max \lvert p(x) \rvert < 1$$, thì ma trận ba đường chéo $$A$$ là **chéo trội chặt** (và đối xứng xác định dương khi $$p \equiv 0$$). Do đó hệ $$A u = b$$ giải được duy nhất bằng thuật toán Thomas trong $$O(N)$$ phép tính mà không cần chọn trục, và khi $$u \in C^4[a, b]$$ sai số thỏa mãn:

$$\max_{1 \le i \le N-1} \lvert u(x_i) - u_i \rvert = O(h^2).$$

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Lập hệ FDM cho $$-u'' = \pi^2 \sin(\pi x), \; u(0) = 0, \; u(1) = 0$$ với $$N = 4$$).** Nghiệm đúng là $$u(x) = \sin(\pi x)$$. Với $$h = 1/4$$, các nút trong là $$x_1 = 1/4, \; x_2 = 1/2, \; x_3 = 3/4$$ và hệ phương trình là:

$$\frac{1}{(1/4)^2} \begin{pmatrix} 2 & -1 & 0 \\ -1 & 2 & -1 \\ 0 & -1 & 2 \end{pmatrix} \begin{pmatrix} u_1 \\ u_2 \\ u_3 \end{pmatrix} = \pi^2 \begin{pmatrix} \sqrt{2}/2 \\ 1 \\ \sqrt{2}/2 \end{pmatrix}.$$

Giải hệ ba đường chéo đối xứng ($$u_1 = u_3$$):
- Từ phương trình 1: $$2 u_1 - u_2 = \frac{\pi^2 \sqrt{2}}{32}$$.
- Từ phương trình 2: $$-2 u_1 + 2 u_2 = \frac{\pi^2}{16}$$.
- Cộng hai phương trình: $$u_2 = \frac{\pi^2}{16}\left(1 + \frac{\sqrt{2}}{2}\right) \approx 1.05302$$ (nghiệm đúng $$u(0.5) = 1.00000$$, sai số $$5.30 \times 10^{-2}$$). Khi tăng $$N = 8$$ ($$h = 1/8$$), sai số giảm 4 lần xuống còn $$1.29 \times 10^{-2}$$, khớp chính xác bậc $$O(h^2)$$.

**Ví dụ 4.2 (Xử lý điều kiện biên Neumann $$u'(0) = \gamma$$).** Nếu biên trái cho đạo hàm $$u'(0) = \gamma$$ thay vì giá trị $$u(0)$$, dùng sai phân tiến bậc 1 $$(u_1 - u_0)/h = \gamma$$ sẽ làm tụt bậc hội tụ toàn cục xuống $$O(h)$$. Để giữ bậc $$O(h^2)$$, ta đưa vào một **nút ảo** (ghost node) $$u_{-1}$$ thỏa mãn $$\frac{u_1 - u_{-1}}{2h} = \gamma \implies u_{-1} = u_1 - 2h\gamma$$, rồi thay vào phương trình sai phân tại $$i = 0$$!

## 5. Ứng dụng thực tế

- **Cơ học kết cấu (Độ võng dầm Euler–Bernoulli):** Tính độ võng của cầu hoặc cánh máy bay chịu tải trọng phân bố với điều kiện ngàm hai đầu là bài toán biên bậc 2/bậc 4 giải bằng FDM hoặc FEM.
- **Lượng tử hóa năng lượng (Bài toán trị riêng Sturm–Liouville / Schrödinger 1D):** Rời rạc hóa phương trình Schrödinger $$-u'' + V(x) u = E u$$ trên lưới sai phân đưa về bài toán trị riêng ma trận đối xứng ba đường chéo (Chương 5), cho trực tiếp các mức năng lượng lượng tử $$E_n$$!
- **Tối ưu hóa điều khiển (Nguyên lý cực đại Pontryagin):** Điều kiện cần tối ưu cho hệ trạng thái $$x(t)$$ và đồng trạng thái $$\lambda(t)$$ là một BVP hai điểm (biết $$x(0)$$ ở đầu và $$\lambda(T)$$ ở cuối), thường giải bằng **multiple shooting** (bắn nhiều đoạn ghép nối để tránh bùng nổ mũ).

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Phương pháp bắn tuyến tính).** Giải BVP $$u'' = 2, \; u(0) = 1, \; u(1) = 4$$ bằng phương pháp bắn tuyến tính (dùng $$u_1$$ và $$u_2$$).

<details markdown="1">
<summary>Lời giải gợi ý</summary>

- IVP 1: $$u_1'' = 2, \; u_1(0) = 1, \; u_1'(0) = 0 \implies u_1(x) = x^2 + 1$$, nên $$u_1(1) = 2$$.
- IVP 2 (thuần nhất): $$u_2'' = 0, \; u_2(0) = 0, \; u_2'(0) = 1 \implies u_2(x) = x$$, nên $$u_2(1) = 1$$.
- Tổ hợp: $$u(x) = u_1(x) + \frac{4 - 2}{1} u_2(x) = x^2 + 2x + 1$$.

</details>

**Bài tập 2 (Bậc 2 — Hệ FDM với điều kiện biên khác không).** Viết ma trận $$A$$ và vector vế phải $$b$$ cho BVP $$-u'' + u = 0, \; u(0) = 1, \; u(1) = 2$$ với $$N = 3$$ ($$h = 1/3$$, hai nút trong $$u_1, u_2$$).

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Tại mỗi nút trong: $$-9 u_{i-1} + (18 + 1) u_i - 9 u_{i+1} = 0$$. Chuyển $$u_0 = 1$$ và $$u_3 = 2$$ sang vế phải:

$$\begin{pmatrix} 19 & -9 \\ -9 & 19 \end{pmatrix} \begin{pmatrix} u_1 \\ u_2 \end{pmatrix} = \begin{pmatrix} 9 \\ 18 \end{pmatrix}.$$

</details>

**Bài tập 3 (Bậc 3 — Độ nhảy điều kiện Péclet lưới).** Trong phương trình đối lưu – khuếch tán $$- \epsilon u'' + u' = 0$$ với $$\epsilon > 0$$ rất nhỏ, hãy áp dụng Định lý 3.3 để tìm điều kiện trên bước lưới $$h$$ sao cho ma trận sai phân trung tâm vẫn chéo trội (gọi là điều kiện số Péclet lưới $$Pe_h = h/(2\epsilon) < 1$$). Điều gì xảy ra nếu $$h > 2\epsilon$$?

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Chia hai vế cho $$\epsilon$$ ta có $$p = 1/\epsilon, \; q = 0$$. Điều kiện chéo trội $$\frac{h}{2}\lvert p \rvert < 1$$ tương đương $$\frac{h}{2\epsilon} < 1 \iff h < 2\epsilon$$. Nếu $$h > 2\epsilon$$, hệ số ngoài đường chéo đổi dấu và nghiệm sai phân trung tâm xuất hiện dao động răng cưa phi vật lý (khi đó phải chia mịn lưới ở lớp biên hoặc dùng sai phân ngược dòng — upwind).

</details>

**Bài tập 4 (Bậc 4 — Tính nút ảo cho biên Neumann).** Cho BVP $$-u'' + u = x$$ trên $$[0, 1]$$ với biên Neumann trái $$u'(0) = 1$$ và biên Dirichlet phải $$u(1) = 0$$. Dùng nút ảo $$u_{-1} = u_1 - 2h$$ để viết phương trình sai phân bậc hai tại nút $$i = 0$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Phương trình tại $$i = 0$$ là $$\frac{-u_{-1} + 2u_0 - u_1}{h^2} + u_0 = 0$$. Thay $$u_{-1} = u_1 - 2h$$:

$$\left(\frac{2}{h^2} + 1\right) u_0 - \frac{2}{h^2} u_1 = -\frac{2}{h}.$$

</details>

**Bài tập 5 (Bậc 5 — So sánh bắn đơn và FDM trên bài toán cứng $$u'' - 400 u = -400$$).** Viết mã Python giải $$u'' - 400 u = -400, \; u(0) = 0, \; u(1) = 0$$ bằng (a) phương pháp bắn dùng `solve_ivp` và (b) phương pháp sai phân hữu hạn ba đường chéo (`scipy.linalg.solve_banded`) với $$N = 100$$. So sánh độ chính xác và giải thích vì sao bắn đơn gặp khó khăn khi $$e^{20} \approx 4.85 \times 10^8$$.

## Tóm tắt

- Bài toán giá trị biên (BVP) áp đặt điều kiện tại cả hai đầu mút, nên không thể tiến bước trực tiếp như IVP.
- Phương pháp bắn quy BVP về bài toán tìm nghiệm 1D cho độ dốc ban đầu $$u'(a)$$, đơn giản và tận dụng ngay bộ giải IVP, nhưng dễ mất ổn định khi hệ có chế độ tăng trưởng mũ.
- Phương pháp sai phân hữu hạn (FDM) rời rạc hóa đồng thời mọi nút trong thành hệ ba đường chéo giải trong $$O(N)$$, đạt bậc $$O(h^2)$$ và ổn định đối xứng từ cả hai biên.
- Với điều kiện biên Neumann, sử dụng nút ảo (ghost node) giúp bảo toàn độ chính xác $$O(h^2)$$.
