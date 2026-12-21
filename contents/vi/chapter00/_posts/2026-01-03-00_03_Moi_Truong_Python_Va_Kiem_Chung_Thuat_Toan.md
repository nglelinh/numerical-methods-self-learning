---
layout: post
title: "Môi trường thực hành Python/NumPy và tư duy kiểm chứng thuật toán"
chapter: '00'
order: 3
lang: vi
categories:
- chapter00
lesson_type: required
excerpt: "Cách kiểm tra bậc hội tụ thực nghiệm, đo phần dư, tránh so sánh bằng tuyệt đối với số thực và viết mã NumPy gọn sạch cho toàn bộ khoá học."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài này, người học có thể:

- thiết lập quy trình kiểm chứng một thuật toán số: bài thử nghiệm có nghiệm đúng (manufactured solution), đồ thị sai số theo bước lưới (log-log) và ước lượng bậc hội tụ thực nghiệm;
- phân biệt sai số nghiệm (forward error) với phần dư (residual) và hiểu khi nào phần dư nhỏ vẫn chưa bảo đảm nghiệm đúng;
- áp dụng các thói quen lập trình số an toàn trong Python/NumPy (vectơ hoá, dung sai kết hợp tuyệt đối–tương đối, kiểm soát số vòng lặp tối đa).

</div>

## 1. Bài toán mở đầu

Giả sử bạn vừa tự cài đặt một hàm giải phương trình vi phân bậc 4 (RK4) bằng 25 dòng Python. Chương trình chạy không báo lỗi, vẽ ra một đường cong trơn trông rất hợp lý. Nhưng có một lỗi đánh máy nhỏ: thay vì chia cho `6.0` ở công thức tổ hợp hệ số, bạn gõ nhầm thành `6.1` hoặc quên nhân `0.5` ở bước trung gian. Đường cong vẫn trơn, vẫn gần giống nghiệm thật nếu chỉ nhìn bằng mắt thường.

**Câu hỏi:** Làm sao phát hiện chắc chắn lỗi cài đặt nhỏ như vậy trong vòng vài giây mà không cần đoán bằng mắt?

## 2. Trực giác và Khám phá

Trong lập trình phần mềm thông thường, kiểm thử đơn vị (unit test) kiểm tra đẳng thức chính xác `assert f(2) == 4`. Với lập trình số, điều đó hầu như luôn sai: `0.1 + 0.2 == 0.3` trả về `False` trong chuẩn IEEE 754. Thay vào đó, người làm phương pháp số kiểm chứng chương trình bằng ba công cụ định lượng:

1. **Nghiệm chế tạo (Method of Manufactured Solutions):** Chọn trước một nghiệm giải tích đơn giản (ví dụ $$u(x) = \sin(\pi x)$$ hoặc $$x^* = (1, \dots, 1)^T$$), thế ngược vào phương trình để sinh ra vế phải, rồi cho thuật toán giải lại. Khi đó ta biết chính xác nghiệm đúng để đo sai số.
2. **Đo bậc hội tụ thực nghiệm (Experimental Order of Convergence — EOC):** Nếu lý thuyết khẳng định thuật toán hội tụ bậc $$p$$ ($$E(h) \approx C h^p$$), hãy chạy với dãy bước $$h, h/2, h/4, h/8$$. Nếu tỉ số $$\log_2\!\bigl(E(h)/E(h/2)\bigr)$$ rơi xuống $$1{,}0$$ hoặc $$2{,}0$$ thay vì $$4{,}0$$, chắc chắn mã nguồn có lỗi ở đâu đó.
3. **Phân biệt phần dư và sai số nghiệm:** Khi không biết nghiệm đúng $$x^*$$, ta chỉ đo được *phần dư* $$r = b - A\tilde{x}$$ (với hệ tuyến tính) hay $$\lvert f(\tilde{x}) \rvert$$ (với phương trình $$f(x) = 0$$). Phần dư nhỏ là điều kiện cần tốt, nhưng với bài toán điều kiện xấu thì phần dư cỡ $$10^{-12}$$ vẫn có thể đi kèm sai số nghiệm cỡ $$10^{-2}$$.

## 3. Định nghĩa và Kết quả chính

<div class="textbook-definition" markdown="1">
**Định nghĩa 1 (Bậc hội tụ thực nghiệm — EOC).** Giả sử thuật toán chạy với hai bước lưới $$h_1 > h_2 > 0$$ cho sai số tương ứng $$E_1, E_2 > 0$$. *Bậc hội tụ thực nghiệm* được tính bởi

$$
p_{\text{emp}} = \frac{\ln(E_1 / E_2)}{\ln(h_1 / h_2)}.
$$

Đặc biệt, khi giảm bước đi một nửa ($$h_2 = h_1 / 2$$), ta có $$p_{\text{emp}} = \log_2(E_1 / E_2)$$.
</div>

Nếu vẽ $$\ln E(h)$$ theo $$\ln h$$ (đồ thị log-log), quan hệ $$E(h) \approx C h^p$$ trở thành một đường thẳng có hệ số góc đúng bằng $$p$$:

$$
\ln E(h) \approx \ln C + p \ln h.
$$

<div class="textbook-definition" markdown="1">
**Định nghĩa 2 (Tiêu chuẩn dừng kết hợp).** Khi kiểm tra sự hội tụ của dãy lặp $$(x_k)$$ hoặc so sánh hai đại lượng số $$a, b$$, ta dùng *tiêu chuẩn dung sai kết hợp*:

$$
\lvert a - b \rvert \leq \text{atol} + \text{rtol} \cdot \lvert b \rvert,
$$

trong đó $$\text{atol} > 0$$ là dung sai tuyệt đối (xử lý trường hợp $$b \approx 0$$) và $$\text{rtol} > 0$$ là dung sai tương đối (xử lý trường hợp $$\lvert b \rvert$$ lớn). Trong NumPy, đây chính là hành vi của hàm `np.isclose(a, b, rtol=..., atol=...)`.
</div>

<div class="textbook-theorem" markdown="1">
**Định lý 1 (Liên hệ giữa phần dư và sai số nghiệm).** Với phương trình $$f(x) = 0$$ có nghiệm đơn $$x^*$$ (tức $$f'(x^*) \neq 0$$) và xấp xỉ $$\tilde{x}$$ đủ gần $$x^*$$, phần dư $$r = f(\tilde{x})$$ liên hệ với sai số nghiệm $$e = \tilde{x} - x^*$$ theo

$$
\lvert \tilde{x} - x^* \rvert \approx \frac{\lvert f(\tilde{x}) \rvert}{\lvert f'(x^*) \rvert}.
$$

Do đó, nếu $$\lvert f'(x^*) \rvert$$ rất nhỏ (đồ thị $$f$$ nằm rất thoải quanh nghiệm), phần dư nhỏ không bảo đảm $$\tilde{x}$$ gần $$x^*$$.
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.** Theo định lý giá trị trung bình, tồn tại $$\xi$$ nằm giữa $$\tilde{x}$$ và $$x^*$$ sao cho

$$
f(\tilde{x}) = f(\tilde{x}) - f(x^*) = f'(\xi)(\tilde{x} - x^*).
$$

Vì $$f'$$ liên tục tại $$x^*$$ và $$f'(x^*) \neq 0$$, khi $$\tilde{x} \to x^*$$ ta có $$f'(\xi) \to f'(x^*)$$, suy ra $$\lvert \tilde{x} - x^* \rvert = \lvert f(\tilde{x}) \rvert / \lvert f'(\xi) \rvert \approx \lvert f(\tilde{x}) \rvert / \lvert f'(x^*) \rvert$$.
</div>

## 4. Ví dụ minh họa và Tính toán

<div class="textbook-example" markdown="1">
**Ví dụ 1 (Kiểm tra EOC của quy tắc hình thang bằng Python/NumPy).** Trở lại bảng sai số của tích phân $$\int_0^1 e^{-x^2}\,dx$$ ở Bài 0.1 với $$h_k = 4^{-k}$$ ($$k = 1, 2, 3, 4$$):

- Từ $$n = 4$$ sang $$n = 16$$: $$p_{\text{emp}} = \frac{\ln(3{,}840 \times 10^{-3} / 2{,}395 \times 10^{-4})}{\ln(4)} \approx 2{,}001$$.
- Từ $$n = 16$$ sang $$n = 64$$: $$p_{\text{emp}} = \frac{\ln(2{,}395 \times 10^{-4} / 1{,}497 \times 10^{-5})}{\ln(4)} \approx 2{,}000$$.

Đoạn mã NumPy gọn để chạy kiểm chứng (không dùng vòng lặp `for` cho phép cộng):

```python
import numpy as np

def trapz_uniform(f, a, b, n):
    x = np.linspace(a, b, n + 1)
    y = f(x)
    h = (b - a) / n
    return h * (0.5 * y[0] + np.sum(y[1:-1]) + 0.5 * y[-1])

ref = 0.7468241328124270
ns = [4, 16, 64, 256]
errs = [abs(trapz_uniform(lambda t: np.exp(-t**2), 0.0, 1.0, n) - ref) for n in ns]
for i in range(1, len(ns)):
    p = np.log(errs[i-1] / errs[i]) / np.log(ns[i] / ns[i-1])
    print(f"n={ns[i]:3d}, err={errs[i]:.3e}, EOC={p:.3f}")
```

Nếu vô tình quên nhân `0.5` ở hai đầu mút `y[0]` và `y[-1]`, giá trị `EOC` lập tức tụt từ `2.000` xuống `1.000`, tố cáo lỗi cài đặt ngay tức khắc.
</div>

<div class="textbook-example" markdown="1">
**Ví dụ 2 (Phần dư rất nhỏ nhưng nghiệm lệch xa).** Xét phương trình $$f(x) = (x - 1)^4 = 0$$ có nghiệm bội $$x^* = 1$$. Tại $$\tilde{x} = 1{,}01$$, sai số nghiệm là $$10^{-2}$$ (chỉ đúng 2 chữ số), nhưng phần dư là

$$
\lvert f(1{,}01) \rvert = (10^{-2})^4 = 10^{-8}.
$$

Nếu chương trình chỉ kiểm tra điều kiện dừng `abs(f(x)) < 1e-8`, vòng lặp sẽ dừng sớm trong khi nghiệm vẫn còn sai tới $$1\%$$.
</div>

## 5. Ứng dụng

- **Kiểm thử phần mềm khoa học (SciPy, PETSc, FEniCS):** Mọi bộ giải PDE và ODE công nghiệp đều có bộ test tự động kiểm tra hệ số góc `EOC` trên lưới tinh dần; một commit mới chỉ được hợp nhất nếu giữ đúng bậc hội tụ lý thuyết.
- **Tối ưu hoá và học máy:** Khi cài đặt hàm mất mát và gradient thủ công (custom autograd), kỹ thuật *gradient checking* so sánh đạo hàm giải tích với sai phân trung tâm ở $$h \approx 10^{-5}$$ (mức tối ưu $$\varepsilon^{1/3}$$ từ Bài 0.1) bằng tiêu chuẩn `atol + rtol * abs(...)`.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản

**Bài 1.1.** Một thuật toán cho sai số $$E(0{,}1) = 4{,}8 \times 10^{-3}$$ và $$E(0{,}05) = 6{,}0 \times 10^{-4}$$. Tính bậc hội tụ thực nghiệm $$p_{\text{emp}}$$.

<details markdown="1">
<summary>Đáp án Bài 1.1</summary>

$$p_{\text{emp}} = \log_2\!\left(\frac{4{,}8 \times 10^{-3}}{6{,}0 \times 10^{-4}}\right) = \log_2(8) = 3$$.

</details>

### Bậc 2: Hiểu khái niệm

**Bài 2.1.** Tại sao khi kiểm tra điều kiện dừng của một vòng lặp số, ta luôn cần đặt thêm tham số `max_iter` bên cạnh `tol`?

<details markdown="1">
<summary>Đáp án Bài 2.1</summary>

Nếu bài toán phân kỳ, dao động tuần hoàn (cycle) hoặc chọn `tol` nhỏ hơn mức sàn sai số làm tròn (chẳng hạn `1e-18` trên `float64`), điều kiện sai số sẽ không bao giờ thỏa mãn. Tham số `max_iter` ngăn vòng lặp vô hạn và buộc hàm báo hiệu rõ ràng trạng thái không hội tụ.

</details>

### Bậc 3: Phân tích và Chứng minh

**Bài 3.1.** Giả sử $$E(h) = C h^p + D h^{p+1}$$ với $$C \neq 0$$. Chứng minh rằng

$$
\lim_{h \to 0^+} \frac{\ln\bigl(E(h) / E(h/2)\bigr)}{\ln 2} = p.
$$

<details markdown="1">
<summary>Đáp án Bài 3.1</summary>

Ta có

$$
\frac{E(h)}{E(h/2)} = \frac{C h^p (1 + (D/C) h)}{C (h/2)^p (1 + (D/C)(h/2))} = 2^p \cdot \frac{1 + (D/C)h}{1 + (D/2C)h} \xrightarrow{h \to 0^+} 2^p.
$$

Lấy logarit cơ số 2 hai vế ta thu được giới hạn đúng bằng $$p$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện

**Bài 4.1.** So sánh hai cách đo thời gian và bộ nhớ khi viết một vòng lặp tính tổng tích vô hướng của hai vectơ độ dài $$N = 10^6$$ bằng Python thuần (`for`) và bằng NumPy (`np.dot`). Ngoài tốc độ, liệu thứ tự cộng trong `np.dot` (BLAS) có luôn cho kết quả giống hệt từng bit với vòng lặp `for` tuần tự không?

<details markdown="1">
<summary>Đáp án Bài 4.1</summary>

`np.dot` nhanh hơn hàng chục đến hàng trăm lần vì thực thi mã C/Fortran được vectơ hoá SIMD trong BLAS và không tốn chi phí thông dịch từng phần tử Python. Tuy nhiên, kết quả **không nhất thiết giống hệt từng bit**: phép cộng dấu phẩy động không có tính kết hợp ($$(a + b) + c \neq a + (b + c)$$), và BLAS dùng cộng theo khối (pairwise/SIMD summation) thường còn chính xác hơn cộng tuần tự.

</details>

### Bậc 5: Khám phá mở rộng

**Bài 5.1.** Hãy cố tình đưa một lỗi nhỏ (ví dụ quên hệ số `0.5` ở một đầu mút) vào hàm `trapz_uniform` và vẽ đồ thị log-log của sai số theo $$h$$ cho $$n = 2^2, 2^3, \dots, 2^{14}$$. Quan sát xem đồ thị có bao nhiêu đoạn thẳng và ở giá trị $$n$$ nào sai số làm tròn bắt đầu làm phẳng đường cong.

## Tóm tắt

<div class="content-box summary-box textbook-block" markdown="1">

- Không dùng so sánh bằng tuyệt đối `==` cho số dấu phẩy động; luôn dùng tiêu chuẩn kết hợp $$\lvert a - b \rvert \leq \text{atol} + \text{rtol}\cdot\lvert b \rvert$$ và giới hạn `max_iter`.
- Công cụ hiệu quả nhất để bắt lỗi cài đặt thuật toán số là **nghiệm chế tạo** kết hợp đo **bậc hội tụ thực nghiệm (EOC)** trên lưới tinh dần.
- Phần dư nhỏ chỉ tương đương sai số nghiệm nhỏ khi bài toán có điều kiện tốt; gần nghiệm bội hoặc ma trận suy biến, phần dư có thể đánh lừa người lập trình.

</div>
