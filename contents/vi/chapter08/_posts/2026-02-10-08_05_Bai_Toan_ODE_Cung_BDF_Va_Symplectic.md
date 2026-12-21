---
layout: post
title: "Bài toán ODE cứng (Stiff), Euler ẩn, BDF và tích phân bảo toàn năng lượng"
chapter: '08'
order: 5
lang: vi
categories:
- chapter08
lesson_type: required
excerpt: "Miền ổn định tuyệt đối, hiện tượng ODE cứng khiến phương pháp hiện bị khóa bước nhỏ, Euler ẩn, quy tắc hình thang, họ BDF và tích phân bảo toàn năng lượng (Störmer–Verlet) cho hệ Hamilton."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Định nghĩa và vẽ **miền ổn định tuyệt đối** (region of absolute stability) từ bài toán thử Dahlquist $$y' = \lambda y$$.
- Nhận diện một bài toán ODE **cứng** (stiff) dựa trên phổ trị riêng của ma trận Jacobian và giải thích vì sao RK4 bị ép dùng bước siêu nhỏ dù nghiệm rất mượt.
- Áp dụng **Euler ẩn** (A-ổn định, L-ổn định), **quy tắc hình thang** (A-ổn định) và họ **BDF** (Backward Differentiation Formulas) kết hợp bước Newton cho hệ phi tuyến cứng.
- Phân biệt bài toán tiêu tán cứng với bài toán bảo toàn năng lượng (hệ Hamilton) và sử dụng **tích phân Störmer–Verlet** (symplectic) để giữ năng lượng bị chặn qua hàng triệu chu kỳ.

</div>

## 1. Bài toán mở đầu

Xét bài toán tuyến tính cực kỳ hiền lành:

$$y'(t) = -1000\left(y(t) - \cos t\right) - \sin t, \qquad y(0) = 1, \qquad t \in [0, 1].$$

Nghiệm đúng là $$y(t) = \cos t$$—một hàm cực kỳ trơn và chậm rãi! Thế nhưng nếu bạn dùng RK4 (bậc 4!) với bước $$h = 0.005$$ (200 bước trên $$[0, 1]$$), kết quả không những sai mà còn **nổ tung ra vô cực** ($$10^{40}$$)! Để RK4 không nổ, bạn bị ép phải thu bước xuống dưới $$h \approx 0.00278$$ (hơn 360 bước) chỉ để vẽ một đường $$\cos t$$ đơn giản.

Trong khi đó, phương pháp **Euler ẩn** (bậc 1!) với bước lớn gấp 20 lần ($$h = 0.05$$) vẫn hoàn toàn ổn định và bám sát $$\cos t$$. Đây chính là bản chất của **bài toán ODE cứng** (stiff ODE): kích thước bước của mọi phương pháp hiện bị trói chặt bởi **tính ổn định**, chứ không phải bởi độ chính xác!

## 2. Trực giác và khám phá

Sự cứng xuất hiện khi hệ phương trình chứa nhiều thang thời gian chênh lệch nhau nhiều bậc độ lớn—ví dụ một phản ứng hóa học có gốc tự do phân rã trong $$10^{-6}$$ giây nhưng sản phẩm chính tiến hóa trong $$10$$ giây. Sau micro-giây đầu tiên, thành phần nhanh $$e^{-1000 t}$$ đã tắt hẳn về $$0$$, chỉ còn lại đường nghiệm mượt $$\cos t$$. Thế nhưng thành phần nhanh đó vẫn ẩn mình trong trị riêng $$\lambda = -1000$$ của Jacobian. Mọi nhiễu làm tròn nhỏ nhất đều kích thích chế độ tắt nhanh này; nếu bước $$h$$ nằm ngoài miền ổn định tuyệt đối của phương pháp hiện, nhiễu đó bị nhân lên qua mỗi bước thay vì bị dập tắt.

Các **phương pháp ẩn** (Euler ẩn, quy tắc hình thang, BDF, Radau) có miền ổn định tuyệt đối bao trọn toàn bộ nửa mặt phẳng phức bên trái $$\operatorname{Re}(z) < 0$$ (gọi là **A-ổn định**). Do đó chúng dập tắt mọi chế độ tắt nhanh với **bất kỳ bước $$h > 0$$ nào**, cho phép chọn bước chỉ dựa vào độ mượt của nghiệm chậm.

Ở thái cực ngược lại, đối với các hệ cơ học không ma sát (quỹ đạo hành tinh, dao động phân tử), trị riêng nằm trên **trục ảo** $$\lambda = \pm i \omega$$ và năng lượng phải được bảo toàn mãi mãi. Phương pháp ẩn như Euler ẩn lại dập tắt nhân tạo năng lượng làm hành tinh rơi vào Mặt Trời, còn Euler hiện làm hành tinh văng ra ngoài. Lúc đó ta cần **tích phân symplectic** như Störmer–Verlet.

## 3. Định nghĩa hình thức và kết quả chính

**Định nghĩa 3.1 (Bài toán thử Dahlquist và miền ổn định tuyệt đối).** Áp dụng một phương pháp số với bước $$h$$ cho bài toán thử $$y' = \lambda y$$ ($$\lambda \in \mathbb{C}$$) và đặt $$z = h\lambda$$. Với phương pháp một bước, ta thu được $$y_{n+1} = R(z) y_n$$, trong đó $$R(z)$$ là **hàm ổn định**. **Miền ổn định tuyệt đối** là tập

$$\mathcal{S} = \{ z \in \mathbb{C} : \lvert R(z) \rvert \le 1 \}.$$

- **Euler hiện:** $$R(z) = 1 + z$$, miền ổn định là hình tròn tâm $$-1$$ bán kính $$1$$ (trên trục thực âm: $$-2 \le h\lambda \le 0$$).
- **RK4:** $$R(z) = 1 + z + \frac{z^2}{2} + \frac{z^3}{6} + \frac{z^4}{24}$$, cắt trục thực âm tại $$z \approx -2.785$$.
- **Euler ẩn ($$y_{n+1} = y_n + h f(t_{n+1}, y_{n+1})$$):**
  $$R(z) = \frac{1}{1 - z},$$
  miền ổn định là phần ngoài hình tròn tâm $$+1$$ bán kính $$1$$, **chứa trọn nửa mặt phẳng trái** $$\operatorname{Re}(z) \le 0$$.
- **Quy tắc hình thang ($$y_{n+1} = y_n + \frac{h}{2}[f(t_n, y_n) + f(t_{n+1}, y_{n+1})]$$):**
  $$R(z) = \frac{1 + z/2}{1 - z/2},$$
  miền ổn định là **chính xác nửa mặt phẳng trái** $$\operatorname{Re}(z) \le 0$$.

**Định nghĩa 3.2 (A-ổn định và L-ổn định).**
- Một phương pháp là **A-ổn định** (A-stable) nếu miền ổn định tuyệt đối $$\mathcal{S}$$ chứa toàn bộ nửa mặt phẳng trái $$\{z \in \mathbb{C} : \operatorname{Re}(z) \le 0\}$$.
- Một phương pháp A-ổn định là **L-ổn định** nếu thêm điều kiện $$\lim_{\operatorname{Re}(z) \to -\infty} R(z) = 0$$.

Euler ẩn là **L-ổn định** (dập tắt lập tức các chế độ cực cứng $$\lambda \to -\infty$$), trong khi quy tắc hình thang chỉ A-ổn định vì $$\lim_{z \to -\infty} R(z) = -1$$ (có thể gây dao động răng cưa đổi dấu cho chế độ cực cứng).

**Định lý 3.3 (Rào cản thứ hai của Dahlquist và họ BDF).** Không tồn tại phương pháp đa bước tuyến tính A-ổn định nào có bậc $$p > 2$$ (và quy tắc hình thang có hằng số sai số nhỏ nhất trong số các LMM bậc 2 A-ổn định).

Để đạt bậc cao cho bài toán cứng, Gear đề xuất họ **BDF (Backward Differentiation Formulas)**—tuy không A-ổn định hoàn toàn với $$p = 3, 4, 5, 6$$, nhưng miền ổn định của chúng bao trùm toàn bộ trục thực âm và một góc nêm rộng quanh nó (gọi là $$A(\alpha)$$-ổn định):
- **BDF1 (Euler ẩn):** $$y_{n+1} - y_n = h f_{n+1}$$.
- **BDF2 (bậc 2, A-ổn định & L-ổn định):**
  $$3 y_{n+1} - 4 y_n + y_{n-1} = 2 h f_{n+1}.$$
- **BDF3 (bậc 3):**
  $$11 y_{n+1} - 18 y_n + 9 y_{n-1} - 2 y_{n-2} = 6 h f_{n+1}.$$
(Lưu ý: từ BDF7 trở lên mất tính ổn định không nên chỉ dùng BDF1 đến BDF6.)

**Mệnh đề 3.4 (Tích phân Störmer–Verlet / Leapfrog cho hệ Hamilton).** Với hệ cơ học bảo toàn dạng $$q' = p, \; p' = -\nabla V(q)$$, lược đồ **Velocity Verlet** bậc 2 là:

$$p_{n+1/2} = p_n - \frac{h}{2} \nabla V(q_n),$$

$$q_{n+1} = q_n + h p_{n+1/2},$$

$$p_{n+1} = p_{n+1/2} - \frac{h}{2} \nabla V(q_{n+1}).$$

Phương pháp này **đối xứng thời gian** và **bảo toàn thể tích không gian pha (symplectic)**. Dù không giữ năng lượng $$H(q, p) = \frac{1}{2}\lVert p \rVert^2 + V(q)$$ bằng hằng số tuyệt đối, năng lượng sai lệch chỉ dao động nhỏ cỡ $$O(h^2)$$ quanh giá trị ban đầu **không hề trôi dạt** qua hàng triệu chu kỳ.

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Giải bài toán mở đầu cứng $$y' = -1000(y - \cos t) - \sin t$$ bằng Euler ẩn).** Với bước $$h = 0.05$$ ($$h\lambda = -50$$, lớn hơn biên ổn định của RK4 gần 18 lần!), công thức Euler ẩn là

$$y_{n+1} = y_n + h\left[-1000(y_{n+1} - \cos t_{n+1}) - \sin t_{n+1}\right].$$

Giải phương trình tuyến tính theo $$y_{n+1}$$:

$$y_{n+1} = \frac{y_n + 1000 h \cos t_{n+1} - h \sin t_{n+1}}{1 + 1000 h}.$$

Tại $$n = 0$$ ($$t_1 = 0.05$$): $$y_1 = \frac{1 + 50\cos(0.05) - 0.05\sin(0.05)}{51} \approx 0.99870$$, cực kỳ sát $$\cos(0.05) \approx 0.99875$$!

**Ví dụ 4.2 (Giải bước ẩn phi tuyến bằng Newton).** Với hệ phi tuyến cứng $$y' = f(t, y)$$, ở mỗi bước Euler ẩn ta phải giải phương trình phi tuyến

$$G(u) = u - y_n - h f(t_{n+1}, u) = 0.$$

Phép lặp Newton (Bài 09_01) có ma trận Jacobian $$I - h J_f(t_{n+1}, u)$$ (thường giữ cố định và phân tích LU một lần dùng cho nhiều bước—gọi là **Modified Newton**). Vì đoán ban đầu $$u^{(0)} = y_n$$ đã gần nghiệm, chỉ cần 1–2 bước lặp Newton là hội tụ.

## 5. Ứng dụng thực tế

- **Mô phỏng mạch điện tử (SPICE) và động học hóa học (phản ứng Robertson):** Tụ điện và điện trở tạo hằng số thời gian chênh nhau $$10^8$$ lần; các bộ giải BDF (`scipy.integrate.solve_ivp(..., method='BDF')`, `ode15s` trong MATLAB) và Radau IIA (`method='Radau'`) là công cụ bắt buộc.
- **Động lực học phân tử (Molecular Dynamics — GROMACS, LAMMPS) và mô phỏng thiên văn:** Khi mô phỏng hàng triệu nguyên tử hoặc quỹ đạo Hệ Mặt Trời trong hàng tỷ năm, tích phân **Velocity Verlet** bảo toàn năng lượng và mômen động lượng tốt hơn hẳn RK4 dù chỉ có bậc 2 và tốn 1 lần tính lực mỗi bước.
- **Lựa chọn bộ giải trong thực tế:** Không cứng $$\to$$ `RK45` (Dormand–Prince); cứng trung bình đến rất cứng $$\to$$ `BDF` hoặc `Radau`; hệ Hamilton bảo toàn dài hạn $$\to$$ `Velocity Verlet` hoặc các tích phân symplectic bậc cao.

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Kiểm tra giới hạn ổn định).** Hệ ODE tuyến tính $$y' = A y$$ có hai trị riêng $$\lambda_1 = -1$$ và $$\lambda_2 = -500$$. Tìm bước $$h$$ lớn nhất để (a) Euler hiện và (b) RK4 ổn định tuyệt đối. Nếu ta chỉ quan tâm đến diễn biến trên $$[0, 10]$$, tỷ số cứng (stiffness ratio) bằng bao nhiêu?

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Tỷ số cứng là $$\lvert \lambda_2 / \lambda_1 \rvert = 500$$.
- Euler hiện cần $$\lvert 1 + h\lambda_2 \rvert \le 1 \implies h \le 2/500 = 0.004$$.
- RK4 cần $$500 h \le 2.785 \implies h \le 0.00557$$.

</details>

**Bài tập 2 (Bậc 2 — So sánh Euler ẩn và quy tắc hình thang khi $$z \to -\infty$$).** Cho $$y' = -1000 y, \; y(0) = 1$$ với bước lớn $$h = 0.1$$ ($$z = -100$$). Tính $$y_1, y_2, y_3$$ bằng (a) Euler ẩn và (b) quy tắc hình thang. Nhận xét hiện tượng xảy ra với quy tắc hình thang.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

- Euler ẩn: $$R(-100) = 1/101 \approx 0.0099$$, nên $$y_1 = 0.0099, y_2 = 9.8 \times 10^{-5}, y_3 = 9.7 \times 10^{-7}$$—tắt nhanh về $$0$$ đúng bản chất vật lý.
- Quy tắc hình thang: $$R(-100) = \frac{1 - 50}{1 + 50} = -\frac{49}{51} \approx -0.9608$$, nên $$y_1 = -0.961, y_2 = +0.923, y_3 = -0.887$$—tuy bị chặn (A-ổn định) nhưng dao động đổi dấu chậm chạp do không L-ổn định!

</details>

**Bài tập 3 (Bậc 3 — Chứng minh BDF2 đạt bậc 2 và L-ổn định).** Dùng khai triển Taylor quanh $$t_{n+1}$$ cho $$y_n = y(t_{n+1} - h)$$ và $$y_{n-1} = y(t_{n+1} - 2h)$$ để chứng minh công thức BDF2 $$3y_{n+1} - 4y_n + y_{n-1} = 2h f_{n+1}$$ có sai số chặt cụt $$O(h^2)$$, và tìm giới hạn nghiệm của phương trình đặc trưng khi $$z = h\lambda \to -\infty$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Thay $$y_n = y_{n+1} - h y' + \frac{h^2}{2} y'' - \frac{h^3}{6} y''' + \dots$$ và $$y_{n-1} = y_{n+1} - 2h y' + 2h^2 y'' - \frac{4h^3}{3} y''' + \dots$$ vào $$3y_{n+1} - 4y_n + y_{n-1}$$:
- Hệ số $$y_{n+1}$$: $$3 - 4 + 1 = 0$$.
- Hệ số $$h y'$$: $$0 + 4 - 2 = 2$$ (khớp $$2h f_{n+1}$$).
- Hệ số $$h^2 y''$$: $$-2 + 2 = 0$$.
- Hệ số $$h^3 y'''$$: $$\frac{4}{6} - \frac{4}{3} = -\frac{2}{3}$$, nên sau khi chia $$2h$$ ta có $$\tau_n = O(h^2)$$.
Khi $$z \to -\infty$$, phương trình đặc trưng $$(3 - 2z) r^2 - 4r + 1 = 0$$ chia cho $$z$$ cho $$-2 r^2 = 0 \implies r \to 0$$, chứng tỏ BDF2 là L-ổn định.

</details>

**Bài tập 4 (Bậc 4 — Bảo toàn năng lượng gần đúng của Velocity Verlet).** Áp dụng Velocity Verlet cho dao động điều hòa $$q' = p, \; p' = -q$$ với bước $$h < 2$$. Chứng minh rằng ma trận truyền bước $$M(h)$$ có định thức $$\det M(h) = 1$$ (bảo toàn diện tích pha) và trị riêng nằm trên đường tròn đơn vị.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Từ $$p_{n+1/2} = p_n - \frac{h}{2} q_n$$, $$q_{n+1} = (1 - \frac{h^2}{2}) q_n + h p_n$$, $$p_{n+1} = -h(1 - \frac{h^2}{4}) q_n + (1 - \frac{h^2}{2}) p_n$$, ta có ma trận

$$M(h) = \begin{pmatrix} 1 - \frac{h^2}{2} & h \\ -h\left(1 - \frac{h^2}{4}\right) & 1 - \frac{h^2}{2} \end{pmatrix}.$$

Kiểm tra trực tiếp: $$\det M(h) = (1 - \frac{h^2}{2})^2 + h^2(1 - \frac{h^2}{4}) = 1$$. Với $$0 < h < 2$$, $$\lvert \operatorname{tr} M(h) \rvert = \lvert 2 - h^2 \rvert < 2$$, nên hai trị riêng là liên hợp phức có môđun đúng bằng $$1$$—quỹ đạo không bao giờ xoắn vào hay xoắn ra!

</details>

**Bài tập 5 (Bậc 5 — Thí nghiệm bài toán hóa học cứng Robertson).** Dùng `scipy.integrate.solve_ivp` giải hệ Robertson cứng nổi tiếng trên $$[0, 10^5]$$:

$$y_1' = -0.04 y_1 + 10^4 y_2 y_3, \quad y_2' = 0.04 y_1 - 10^4 y_2 y_3 - 3 \times 10^7 y_2^2, \quad y_3' = 3 \times 10^7 y_2^2,$$

với $$y(0) = (1, 0, 0)^T$$. So sánh số lần đánh giá hàm và thời gian chạy giữa `method='RK45'` và `method='BDF'` (hoặc `'Radau'`).

## Tóm tắt

- Bài toán ODE cứng có các thang thời gian chênh lệch lớn; bước của phương pháp hiện bị khóa chặt bởi giới hạn miền ổn định tuyệt đối $$\mathcal{S}$$.
- Phương pháp ẩn (Euler ẩn, quy tắc hình thang, BDF1–BDF6, Radau) mở rộng miền ổn định sang nửa mặt phẳng trái (A-ổn định / L-ổn định), giải phóng bước $$h$$ chỉ còn phụ thuộc độ chính xác.
- Chi phí mỗi bước phương pháp ẩn là giải hệ phi tuyến bằng Newton (hoặc Modified Newton), nhưng đổi lại giảm số bước hàng nghìn lần trên bài toán cứng.
- Đối với hệ Hamilton bảo toàn năng lượng dài hạn, tích phân symplectic (Velocity Verlet) giữ năng lượng không trôi dạt và bảo toàn diện tích không gian pha.
