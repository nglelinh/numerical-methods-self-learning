---
layout: post
title: "Kiểm soát bước thích nghi: RKF45 và Dormand–Prince"
chapter: '08'
order: 3
lang: vi
categories:
- chapter08
lesson_type: required
excerpt: "Cặp Runge–Kutta lồng nhau ước lượng sai số địa phương với chi phí gần như miễn phí, công thức điều chỉnh bước tự động, thuộc tính FSAL và cơ chế của ode45 / solve_ivp."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Giải thích cơ chế của cặp **Runge–Kutta lồng nhau** (embedded RK pairs) như RKF45 (Fehlberg) và DOPRI5 (Dormand–Prince).
- Áp dụng công thức điều chỉnh kích thước bước tự động $$h_{\text{new}}$$ theo chuẩn sai số hỗn hợp `atol + rtol * |y|`.
- Hiểu kỹ thuật **local extrapolation** (tiến bước bằng nghiệm bậc cao hơn) và thuộc tính **FSAL** (First Same As Last) giúp tiết kiệm một lần đánh giá hàm mỗi bước.
- Cấu hình đúng `rtol`, `atol`, và `max_step` khi dùng `scipy.integrate.solve_ivp` hoặc MATLAB `ode45`.

</div>

## 1. Bài toán mở đầu

Hãy hình dung một sao chổi bay theo quỹ đạo elip cực dẹt quanh Mặt Trời. Khi ở xa Mặt Trời (điểm viễn nhật), sao chổi chuyển động chậm và quỹ đạo gần như thẳng—bước thời gian $$h = 10$$ ngày vẫn dư sức chính xác. Nhưng khi lao sát Mặt Trời (điểm cận nhật), lực hấp dẫn tăng vọt hàng nghìn lần và quỹ đạo bẻ ngoặt đột ngột—bước $$h$$ phải co xuống còn vài phút nếu không sao chổi sẽ văng sai hướng hoàn toàn.

Nếu chạy RK4 bước cố định, bạn buộc phải dùng bước "vài phút" cho suốt chu kỳ 75 năm của sao chổi—tốn hàng triệu bước vô ích ở ngoài rìa hệ Mặt Trời! Làm sao bộ giải ODE có thể tự động **giãn bước** khi nghiệm mượt và **co bước** khi nghiệm đổi hướng gắt, mà không cần người dùng đoán trước bước $$h$$?

## 2. Trực giác và khám phá

Cách ngây thơ để đo sai số địa phương của RK4 là chạy một bước lớn $$h$$ rồi chạy lại hai bước nửa $$h/2$$ và so sánh (step doubling). Nhưng cách đó tốn thêm tới 11 lần đánh giá hàm $$f$$ mỗi bước—quá đắt.

Erwin Fehlberg (1969), rồi sau đó John Dormand và Peter Prince (1980), nghĩ ra một thiết kế tài tình gọi là **cặp Runge–Kutta lồng nhau** (embedded RK pair): dùng **chung đúng một tập các độ dốc $$k_1, k_2, \dots, k_s$$** nhưng kết hợp chúng bằng **hai bộ trọng số khác nhau** $$b$$ (cho nghiệm bậc $$p$$) và $$\hat{b}$$ (cho nghiệm bậc $$p+1$$):

$$y_{n+1} = y_n + h \sum_{i=1}^s b_i k_i, \qquad \hat{y}_{n+1} = y_n + h \sum_{i=1}^s \hat{b}_i k_i.$$

Hiệu $$E = \lVert \hat{y}_{n+1} - y_{n+1} \rVert = h \left\lVert \sum_{i=1}^s (\hat{b}_i - b_i) k_i \right\rVert$$ là một ước lượng trực tiếp cho sai số địa phương một bước $$O(h^{p+1})$$ với **chi phí thêm bằng 0 lần gọi hàm $$f$$**!

## 3. Định nghĩa hình thức và kết quả chính

**Định nghĩa 3.1 (Cặp Runge–Kutta lồng nhau $$p(q)$$ và phép ngoại suy địa phương).** Một cặp lồng nhau bậc $$p(q)$$ (thường $$q = p - 1$$ hoặc $$q = p + 1$$) có bảng Butcher mở rộng gồm ma trận $$A$$, vector $$c$$, và hai hàng trọng số $$b^T, \hat{b}^T$$:
- **RKF45 (Fehlberg 4(5)):** Dùng 6 tầng $$k_1, \dots, k_6$$ để tạo nghiệm bậc 4 và nghiệm bậc 5; hệ số tối ưu cho sai số của nghiệm bậc 4.
- **DOPRI5 (Dormand–Prince 5(4)):** Dùng 7 tầng nhưng sở hữu thuộc tính **FSAL (First Same As Last)**: độ dốc cuối cùng $$k_7 = f(t_n + h, \hat{y}_{n+1})$$ chính là độ dốc đầu tiên $$k_1$$ của bước tiếp theo! Vì thế mỗi bước được chấp nhận thực chất chỉ tốn **6 lần đánh giá hàm**, trong khi hệ số được tối ưu riêng để nghiệm bậc 5 $$\hat{y}_{n+1}$$ có sai số cực nhỏ. Ta dùng chính $$\hat{y}_{n+1}$$ (bậc 5) để tiến bước—gọi là **local extrapolation**.

**Định lý 3.2 (Quy tắc điều chỉnh kích thước bước thích nghi).** Giả sử sai số địa phương một bước của nghiệm bậc $$p$$ tuân theo quy luật tiệm cận

$$\text{err}(h) \approx C h^{p+1}.$$

Cho dung sai mục tiêu $$\text{tol}$$ (hoặc chuẩn vô hướng hóa theo từng thành phần của vector nghiệm $$y \in \mathbb{R}^d$$):

$$\text{sc}_i = \text{atol} + \text{rtol} \cdot \max\left(\lvert y_{n, i} \rvert, \lvert \hat{y}_{n+1, i} \rvert\right), \qquad \text{err}_{\text{scaled}} = \sqrt{\frac{1}{d} \sum_{i=1}^{d} \left(\frac{\hat{y}_{n+1, i} - y_{n+1, i}}{\text{sc}_i}\right)^2}.$$

Ta chấp nhận bước khi $$\text{err}_{\text{scaled}} \le 1$$ và bác bỏ (tính lại với bước nhỏ hơn) khi $$\text{err}_{\text{scaled}} > 1$$. Trong cả hai trường hợp, bước tối ưu mới được đề xuất theo tỷ lệ:

$$h_{\text{new}} = h \cdot \min\left(s_{\max}, \; \max\left(s_{\min}, \; \rho \left(\frac{1}{\text{err}_{\text{scaled}}}\right)^{\frac{1}{p+1}}\right)\right),$$

trong đó:
- $$\rho \in [0.8, 0.9]$$ là **hệ số an toàn** (safety factor) tránh dao động chấp nhận/bác bỏ liên tục;
- $$s_{\min} \approx 0.1$$ và $$s_{\max} \approx 5.0$$ chặn bước không thay đổi quá đột ngột.

*Giải thích công thức.* Muốn sai số mới $$\text{err}(h_{\text{new}}) \approx C h_{\text{new}}^{p+1}$$ bằng đúng mục tiêu $$1$$, ta chia phương trình $$\text{err}(h_{\text{new}}) / \text{err}(h) = (h_{\text{new}}/h)^{p+1} = 1/\text{err}_{\text{scaled}}$$, lấy căn bậc $$p+1$$ rồi nhân thêm hệ số an toàn $$\rho$$. Với cặp 5(4) ($$p = 4$$), số mũ là $$1/5 = 0.2$$.

**Lưu ý về dung sai `rtol` và `atol`:**
- `rtol` (relative tolerance, mặc định $$10^{-3}$$ trong MATLAB/SciPy) khống chế số chữ số có nghĩa đúng khi $$\lvert y_i \rvert$$ lớn.
- `atol` (absolute tolerance, mặc định $$10^{-6}$$) đóng vai trò "sàn an toàn" khi nghiệm đi qua $$0$$ (nếu không có `atol`, khi $$y_i \to 0$$ sai số tương đối sẽ nổ tung làm bước $$h \to 0$$).

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Cặp Bogacki–Shampine RK23 đơn giản).** Để thấy rõ cấu trúc FSAL, hãy xem cặp 3(2) (chính là `RK23` trong `scipy.integrate.solve_ivp` và `ode23` trong MATLAB):
- $$k_1 = f(t_n, y_n)$$ (tái sử dụng từ $$k_4$$ của bước trước!)
- $$k_2 = f(t_n + \frac{1}{2} h, y_n + \frac{1}{2} h k_1)$$
- $$k_3 = f(t_n + \frac{3}{4} h, y_n + \frac{3}{4} h k_2)$$
- Nghiệm bậc 3 tiến bước: $$\hat{y}_{n+1} = y_n + h\left(\frac{2}{9} k_1 + \frac{1}{3} k_2 + \frac{4}{9} k_3\right)$$
- $$k_4 = f(t_n + h, \hat{y}_{n+1})$$
- Nghiệm bậc 2 lồng nhau: $$y_{n+1} = y_n + h\left(\frac{7}{24} k_1 + \frac{1}{4} k_2 + \frac{1}{3} k_3 + \frac{1}{8} k_4\right)$$

Ước lượng sai số địa phương là $$\hat{y}_{n+1} - y_{n+1} = h\left(-\frac{5}{72} k_1 + \frac{1}{12} k_2 + \frac{1}{9} k_3 - \frac{1}{8} k_4\right)$$. Nếu bước được chấp nhận, $$k_4$$ lập tức trở thành $$k_1$$ của bước kế tiếp nên chi phí chỉ có **3 lần gọi hàm mỗi bước**.

**Ví dụ 4.2 (Tính bước mới theo công thức điều chỉnh).** Trong một bước DOPRI5 ($$p = 4$$, $$\rho = 0.9$$) với $$h = 0.1$$, giả sử ta đo được $$\text{err}_{\text{scaled}} = 32$$. Vì $$\text{err}_{\text{scaled}} > 1$$, bước bị bác bỏ và bước thử lại là:

$$h_{\text{new}} = 0.1 \times 0.9 \times (1/32)^{1/5} = 0.1 \times 0.9 \times 0.5 = 0.045.$$

Ngược lại, nếu $$\text{err}_{\text{scaled}} = 0.01 \le 1$$, bước được chấp nhận và bước tiếp theo được nới rộng lên:

$$h_{\text{new}} = 0.1 \times 0.9 \times (100)^{1/5} \approx 0.1 \times 0.9 \times 2.512 \approx 0.226.$$

## 5. Ứng dụng thực tế

- **Chuẩn công nghiệp `ode45` (MATLAB) và `solve_ivp(..., method='RK45')` (SciPy):** Cả hai đều cài đặt chính xác cặp **Dormand–Prince 5(4)** làm bộ giải mặc định cho mọi bài toán ODE không cứng, kết hợp nội suy dày (dense output) bậc 4 để xuất nghiệm tại các mốc thời gian tùy ý mà không làm nhỏ bước tích phân.
- **Định vị sự kiện (Event Detection):** Khi mô phỏng vật rơi chạm đất hoặc vệ tinh cắt mặt phẳng xích đạo, bộ giải thích nghi kết hợp dense output với phương pháp Brent (Chương 2) để tìm chính xác thời điểm $$g(t, y(t)) = 0$$ đến độ chính xác máy.
- **Cảnh báo thực hành về `max_step`:** Nếu bài toán có xung lực ngoài rất ngắn (ví dụ một cú kích điện kéo dài $$10^{-3}$$ giây trên đoạn $$[0, 10]$$), bộ giải thích nghi có thể giãn bước lớn tới mức **nhảy qua** toàn bộ xung lực. Khi đó luôn phải đặt `max_step` nhỏ hơn bề rộng xung hoặc tách đoạn tích phân tại mốc xung.

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Điều chỉnh bước thích nghi).** Một cặp RK32 ($$p = 2$$, số mũ $$1/(p+1) = 1/3$$, hệ số an toàn $$\rho = 0.9$$) chạy bước $$h = 0.2$$ và đo được $$\text{err}_{\text{scaled}} = 8$$. Bước có được chấp nhận không? Tính $$h_{\text{new}}$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Vì $$\text{err}_{\text{scaled}} = 8 > 1$$, bước bị **bác bỏ**. Bước mới:

$$h_{\text{new}} = 0.2 \times 0.9 \times (1/8)^{1/3} = 0.2 \times 0.9 \times 0.5 = 0.09.$$

</details>

**Bài tập 2 (Bậc 2 — Kiểm tra tính tương thích của sai số ước lượng RK23).** Trong Ví dụ 4.1, kiểm tra rằng tổng các hệ số trong biểu thức ước lượng sai số $$-\frac{5}{72} + \frac{1}{12} + \frac{1}{9} - \frac{1}{8}$$ bằng đúng $$0$$, và giải thích tại sao điều này bắt buộc phải đúng.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Quy đồng mẫu 72: $$\frac{-5 + 6 + 8 - 9}{72} = \frac{0}{72} = 0$$. Điều này bắt buộc đúng vì cả hai phương pháp lồng nhau đều phải thỏa điều kiện tương thích $$\sum b_i = 1$$ và $$\sum \hat{b}_i = 1$$, do đó $$\sum (\hat{b}_i - b_i) = 0$$ (nếu $$f \equiv c$$ là hằng số, cả hai đều tích phân chính xác và ước lượng sai số phải bằng 0).

</details>

**Bài tập 3 (Bậc 3 — Kiến trúc bước thích nghi vs. sai số toàn cục).** Giải thích tại sao kiểm soát sai số **địa phương** nhỏ hơn $$\text{tol}$$ ở từng bước không tự động đảm bảo sai số **toàn cục** tại thời điểm cuối $$T$$ nhỏ hơn $$\text{tol}$$, đặc biệt khi nghiệm tăng theo hàm mũ.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Sai số địa phương tại mỗi bước có thể cộng dồn theo số bước $$N$$ và bị khuếch đại bởi hệ số mũ $$e^{L(T - t_0)}$$ của hệ phương trình (nếu các quỹ đạo lân cận phân kỳ, như trong hệ hỗn loạn Lorenz). Do đó sai số toàn cục thường lớn hơn `rtol` từ 10 đến 100 lần (hoặc lớn hơn nữa trên hệ bất ổn). Để kiểm tra độ tin cậy toàn cục, người ta thường chạy lại bài toán với `rtol` giảm 10 lần và so sánh hai nghiệm.

</details>

**Bài tập 4 (Bậc 4 — Cặp Euler–Heun 1(2)).** Ghép phương pháp Euler hiện $$y_{n+1} = y_n + h k_1$$ với phương pháp Heun $$\hat{y}_{n+1} = y_n + \frac{h}{2}(k_1 + k_2)$$ thành một cặp lồng nhau 2(1). Viết biểu thức ước lượng sai số địa phương và cho biết số lần đánh giá hàm $$f$$ mỗi bước nếu áp dụng thuộc tính FSAL hay không.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Ước lượng sai số địa phương: $$E = \lvert \hat{y}_{n+1} - y_{n+1} \rvert = \frac{h}{2} \lvert k_2 - k_1 \rvert$$. Cặp này **không** có thuộc tính FSAL vì $$k_2 = f(t_n + h, y_n + h k_1)$$ được tính tại điểm Euler nháp chứ không phải tại nghiệm Heun $$\hat{y}_{n+1}$$, nên mỗi bước tốn đủ 2 lần gọi hàm $$f$$.

</details>

**Bài tập 5 (Bậc 5 — Mô phỏng quỹ đạo Kepler thích nghi).** Viết mã Python dùng `scipy.integrate.solve_ivp(..., method='RK45')` giải bài toán hai vật thể Kepler với độ lệch tâm lớn $$e = 0.9$$:

$$x'' = -\frac{x}{(x^2 + y^2)^{3/2}}, \qquad y'' = -\frac{y}{(x^2 + y^2)^{3/2}}, \qquad x(0) = 1 - e, \; y(0) = 0, \; x'(0) = 0, \; y'(0) = \sqrt{\frac{1+e}{1-e}}.$$

Vẽ kích thước bước $$h_n = t_{n+1} - t_n$$ theo thời gian $$t$$ để quan sát bộ giải tự động co bước sát điểm cận nhật và giãn bước ở điểm viễn nhật.

## Tóm tắt

- Cặp Runge–Kutta lồng nhau tái sử dụng chung các độ dốc $$k_i$$ để tạo hai nghiệm khác bậc, cho ước lượng sai số địa phương gần như miễn phí.
- Công thức cập nhật bước $$h_{\text{new}} = \rho h (\text{err}_{\text{scaled}})^{-1/(p+1)}$$ điều chỉnh lưới tự động theo chuẩn hỗn hợp `atol + rtol * |y|`.
- Thuộc tính FSAL (First Same As Last) trong Dormand–Prince 5(4) (DOPRI5) và Bogacki–Shampine 3(2) giúp tái sử dụng đánh giá hàm cuối của bước trước làm đánh giá đầu của bước sau.
- Luôn dùng `rtol` và `atol` hợp lý và đặt `max_step` khi bài toán có xung lực ngoài ngắn.
