---
layout: post
title: "Toán giải tích và toán tính toán: khi nào nghiệm đóng không còn đủ"
chapter: '00'
order: 1
lang: vi
categories:
- chapter00
lesson_type: required
excerpt: "Vì sao công thức nghiệm đóng hiếm khi dùng được trong thực tế tính toán, và hai nguồn sai số chi phối mọi thuật toán số."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài này, người học có thể:

- chỉ ra những lớp bài toán giải tích không có nghiệm đóng sơ cấp hoặc có công thức đúng về mặt đại số nhưng hỏng khi tính trên máy;
- phân biệt sai số tuyệt đối, sai số tương đối, sai số chặt cụt và sai số làm tròn;
- trình bày ý tưởng xấp xỉ rời rạc hoá qua ví dụ tích phân Gaussian và kiểm tra tốc độ hội tụ bằng số liệu cụ thể.

</div>

## 1. Bài toán mở đầu

Mở Python và giải phương trình bậc hai quen thuộc

$$
x^2 - 10^8 x + 1 = 0
$$

bằng công thức nghiệm lớp 9:

$$
x_2 = \frac{b - \sqrt{b^2 - 4}}{2}, \qquad b = 10^8.
$$

Kết quả máy trả về (chuẩn dấu phẩy động 64-bit `float64`) là $$x_2 \approx 7{,}4505806 \times 10^{-9}$$. Trong khi đó, thay ngược vào phương trình hoặc dùng định lý Viète $$x_1 x_2 = 1$$ với $$x_1 \approx 10^8$$, nghiệm đúng phải xấp xỉ $$1{,}0000000 \times 10^{-8}$$. Công thức hoàn toàn đúng trên giấy lại cho sai số tương đối lên tới $$25{,}5\%$$.

Một tình huống khác còn phổ biến hơn: tính tích phân $$\int_0^1 e^{-x^2}\,dx$$ để tìm xác suất của phân phối chuẩn. Định lý Liouville chứng minh rằng $$e^{-x^2}$$ không có nguyên hàm biểu diễn được bằng các hàm sơ cấp, nên công thức Newton–Leibniz vô tác dụng.

**Câu hỏi:** Nếu công thức giải tích hoặc không tồn tại, hoặc thất bại trên máy tính hữu hạn, làm thế nào để vừa thu được con số gần đúng có độ tin cậy kiểm soát được, vừa biết chắc nó sai lệch tối đa bao nhiêu?

## 2. Trực giác và Khám phá

Toán giải tích làm việc trên tập số thực $$\mathbb{R}$$ với độ chính xác vô hạn và các phép qua giới hạn ($$h \to 0$$, $$n \to \infty$$). Máy tính số chỉ lưu được một tập hữu hạn các số dấu phẩy động (khoảng 15–17 chữ số thập phân ở chuẩn `float64`) và chỉ thực hiện được hữu hạn phép cộng, trừ, nhân, chia.

Khi chuyển một bài toán liên tục sang máy tính, hai hiện tượng ngược chiều nhau lập tức xuất hiện:

1. **Rời rạc hoá (discretization):** Ta thay giới hạn vô hạn bằng bước hữu hạn $$h > 0$$ hoặc tổng $$n$$ số hạng. Phần bỏ lại gọi là *sai số chặt cụt* (truncation error). Bước $$h$$ càng nhỏ, sai số chặt cụt càng giảm.
2. **Số học hữu hạn (finite precision):** Mỗi phép tính trung gian đều bị làm tròn về số dấu phẩy động gần nhất. Phần lệch này gọi là *sai số làm tròn* (roundoff error). Khi trừ hai số gần bằng nhau như $$10^8 - \sqrt{10^{16} - 4}$$, các chữ số có nghĩa ở đầu triệt tiêu lẫn nhau, chỉ còn lại phần nhiễu làm tròn ở đuôi.

Nhìn lại ví dụ phương trình bậc hai ở đầu bài: chỉ cần nhân lượng liên hợp để tránh phép trừ hai số gần nhau,

$$
x_2 = \frac{b - \sqrt{b^2 - 4}}{2} \cdot \frac{b + \sqrt{b^2 - 4}}{b + \sqrt{b^2 - 4}} = \frac{2}{b + \sqrt{b^2 - 4}},
$$

thì hai biểu thức vốn *tương đương tuyệt đối* trong đại số lại cho hai kết quả cách xa nhau tới 16 bậc độ lớn về độ chính xác: công thức sau trả về $$1{,}000000000000000 \times 10^{-8}$$, đúng trọn 16 chữ số có nghĩa. Phương pháp số bắt đầu từ chính nhận thức đó: hai công thức bằng nhau trên giấy không hề tương đương nhau trên máy.

## 3. Định nghĩa và Kết quả chính

<div class="textbook-definition" markdown="1">
**Định nghĩa 1 (Sai số tuyệt đối và sai số tương đối).** Cho $$x \in \mathbb{R}$$ là giá trị đúng và $$\tilde{x} \in \mathbb{R}$$ là giá trị xấp xỉ. *Sai số tuyệt đối* là

$$
E_{\text{abs}}(\tilde{x}) = \lvert x - \tilde{x} \rvert.
$$

Nếu $$x \neq 0$$, *sai số tương đối* là

$$
E_{\text{rel}}(\tilde{x}) = \frac{\lvert x - \tilde{x} \rvert}{\lvert x \rvert}.
$$

Ta nói $$\tilde{x}$$ xấp xỉ $$x$$ chính xác tới $$t$$ chữ số có nghĩa nếu $$E_{\text{rel}}(\tilde{x}) \leq 5 \times 10^{-t}$$.
</div>

Sai số tuyệt đối phụ thuộc vào đơn vị đo (lệch $$0{,}01$$ mét trên chiều dài $$1000$$ mét là rất nhỏ, nhưng trên đường kính $$0{,}02$$ mét lại là sai $$50\%$$). Vì vậy, trong phân tích số, sai số tương đối hầu như luôn là thước đo chính, trừ khi giá trị đúng $$x = 0$$ hoặc rất gần $$0$$.

<div class="textbook-definition" markdown="1">
**Định nghĩa 2 (Bậc hội tụ theo ký hiệu Big-O).** Cho dãy xấp xỉ $$A(h)$$ phụ thuộc vào bước lưới $$h > 0$$ hội tụ về giá trị đúng $$A$$ khi $$h \to 0$$. Ta viết

$$
A(h) - A = O(h^p) \quad (h \to 0)
$$

nếu tồn tại các hằng số dương $$C$$ và $$h_0$$ sao cho $$\lvert A(h) - A \rvert \leq C h^p$$ với mọi $$0 < h \leq h_0$$. Số $$p > 0$$ gọi là *bậc chính xác* (hay *bậc hội tụ*) của phép xấp xỉ.
</div>

Khi $$A(h) - A = O(h^p)$$, nếu giảm bước $$h$$ đi một nửa thì sai số giảm đi khoảng $$2^p$$ lần. Với $$p = 1$$ (bậc nhất), giảm $$h$$ đi $$10$$ lần chỉ thêm được $$1$$ chữ số đúng; với $$p = 2$$ (bậc hai), giảm $$h$$ đi $$10$$ lần thêm được $$2$$ chữ số đúng; với $$p = 4$$ (như công thức Simpson hay Runge–Kutta bậc 4), giảm $$h$$ đi $$10$$ lần thêm tới $$4$$ chữ số đúng.

<div class="textbook-theorem" markdown="1">
**Định lý 1 (Cơ chế đánh đổi giữa sai số chặt cụt và sai số làm tròn).** Giả sử một phép xấp xỉ theo bước $$h > 0$$ có sai số tổng thỏa mãn mô hình

$$
E(h) \leq C_1 h^p + \frac{C_2 \varepsilon}{h^q},
$$

trong đó $$C_1, C_2, p, q > 0$$ là các hằng số của bài toán và $$\varepsilon > 0$$ là mức nhiễu làm tròn. Khi đó hàm chặn phải đạt cực tiểu duy nhất tại

$$
h_{\text{opt}} = \left(\frac{q C_2 \varepsilon}{p C_1}\right)^{\frac{1}{p+q}},
$$

với sai số tối ưu cỡ $$O\!\left(\varepsilon^{\frac{p}{p+q}}\right)$$.
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.** Đặt $$\phi(h) = C_1 h^p + C_2 \varepsilon h^{-q}$$ trên $$(0, +\infty)$$. Đạo hàm bậc nhất và bậc hai là

$$
\phi'(h) = p C_1 h^{p-1} - q C_2 \varepsilon h^{-q-1}, \qquad \phi''(h) = p(p-1) C_1 h^{p-2} + q(q+1) C_2 \varepsilon h^{-q-2}.
$$

Phương trình $$\phi'(h) = 0$$ cho nghiệm dương duy nhất $$h_{\text{opt}} = \left(\frac{q C_2 \varepsilon}{p C_1}\right)^{1/(p+q)}$$. Tại $$h < h_{\text{opt}}$$ ta có $$\phi'(h) < 0$$ và tại $$h > h_{\text{opt}}$$ ta có $$\phi'(h) > 0$$, nên $$h_{\text{opt}}$$ là điểm cực tiểu toàn cục duy nhất. Thay $$h_{\text{opt}}$$ vào $$\phi(h)$$ thu được $$\phi(h_{\text{opt}}) = \text{const} \cdot \varepsilon^{p/(p+q)}$$.
</div>

Hệ quả trực tiếp của Định lý 1: không bao giờ có chuyện "cứ chọn bước $$h$$ càng nhỏ càng tốt". Nếu $$p = q = 1$$ (như sai phân tiến tính đạo hàm) và $$\varepsilon \approx 10^{-16}$$, bước tối ưu chỉ nằm quanh $$h_{\text{opt}} \approx \sqrt{\varepsilon} \approx 10^{-8}$$, và sai số nhỏ nhất có thể đạt được chỉ cỡ $$10^{-8}$$ chứ không thể chạm tới $$10^{-16}$$.

## 4. Ví dụ minh họa và Tính toán

<div class="textbook-example" markdown="1">
**Ví dụ 1 (Tính tích phân không có nguyên hàm sơ cấp bằng quy tắc hình thang).** Xấp xỉ

$$
I = \int_0^1 e^{-x^2}\,dx \approx 0{,}746824132812
$$

bằng quy tắc hình thang ghép với $$n$$ đoạn đều có bước $$h = 1/n$$:

$$
T_n = h\left(\frac{1}{2}f(0) + \sum_{k=1}^{n-1} f(kh) + \frac{1}{2}f(1)\right), \qquad f(x) = e^{-x^2}.
$$

Tính lần lượt với $$n = 4, 16, 64, 256$$ (mỗi lần tăng $$n$$ gấp $$4$$ lần, tức giảm $$h$$ đi $$4$$ lần):

| $$n$$ | $$h$$ | Giá trị $$T_n$$ | Sai số $$\lvert T_n - I \rvert$$ | Tỉ số giảm sai số |
| --- | --- | --- | --- | --- |
| 4 | $$0{,}25$$ | $$0{,}742984097800$$ | $$3{,}840 \times 10^{-3}$$ | — |
| 16 | $$0{,}0625$$ | $$0{,}746584596788$$ | $$2{,}395 \times 10^{-4}$$ | $$16{,}03$$ |
| 64 | $$0{,}015625$$ | $$0{,}746809163638$$ | $$1{,}497 \times 10^{-5}$$ | $$16{,}00$$ |
| 256 | $$0{,}00390625$$ | $$0{,}746823197246$$ | $$9{,}356 \times 10^{-7}$$ | $$16{,}00$$ |

Mỗi khi $$h$$ giảm $$4$$ lần, sai số giảm đúng $$16 = 4^2$$ lần, khớp hoàn toàn với bậc hội tụ $$O(h^2)$$ của quy tắc hình thang.
</div>

<div class="textbook-example" markdown="1">
**Ví dụ 2 (Đánh đổi sai số khi tính đạo hàm của $$\sin x$$ tại $$x_0 = 1$$).** Dùng sai phân tiến $$D(h) = \frac{\sin(1 + h) - \sin(1)}{h}$$ để xấp xỉ $$\cos(1) \approx 0{,}540302305868140$$ trên `float64`:

| $$h$$ | $$D(h)$$ | Sai số $$\lvert D(h) - \cos(1) \rvert$$ | Nguồn sai số chi phối |
| --- | --- | --- | --- |
| $$10^{-1}$$ | $$0{,}497363752535389$$ | $$4{,}294 \times 10^{-2}$$ | Chặt cụt $$O(h)$$ |
| $$10^{-4}$$ | $$0{,}540260231418621$$ | $$4{,}207 \times 10^{-5}$$ | Chặt cụt $$O(h)$$ |
| $$10^{-8}$$ | $$0{,}540302302898255$$ | $$2{,}970 \times 10^{-9}$$ | Vùng tối ưu $$h \approx \sqrt{\varepsilon}$$ |
| $$10^{-12}$$ | $$0{,}540345546085064$$ | $$4{,}324 \times 10^{-5}$$ | Làm tròn $$O(\varepsilon/h)$$ |
| $$10^{-15}$$ | $$0{,}555111512312578$$ | $$1{,}481 \times 10^{-2}$$ | Làm tròn phá hỏng kết quả |

Bảng số liệu minh họa nguyên vẹn Định lý 1: từ $$h = 10^{-1}$$ xuống $$10^{-8}$$, sai số giảm tuyến tính theo $$h$$; vượt qua ngưỡng $$10^{-8}$$, sai số quay đầu tăng vọt vì phép trừ $$\sin(1 + h) - \sin(1)$$ triệt tiêu dần các chữ số có nghĩa.
</div>

## 5. Ứng dụng

Trong kỹ thuật và khoa học dữ liệu, phương pháp số xuất hiện ở mọi bài toán không thể giải tay:

- **Dự báo thời tiết và khí động lực học:** Hệ phương trình Navier–Stokes trên lưới hàng chục triệu điểm được rời rạc hoá theo không gian và thời gian; mỗi bước thời gian phải giải một hệ phương trình tuyến tính thưa khổng lồ.
- **Huấn luyện mạng nơ-ron:** Tính gradient bằng lan truyền ngược (backpropagation) dùng quy tắc dây chuyền chính xác thay vì sai phân hữu hạn chính vì sai phân hữu hạn vừa tốn $$O(d)$$ lần gọi hàm cho $$d$$ tham số, vừa bị chặn độ chính xác ở mức $$\sqrt{\varepsilon}$$ như Ví dụ 2.
- **Định giá tài chính:** Tính kỳ vọng theo phân phối chuẩn hoặc giải phương trình đạo hàm riêng Black–Scholes đều dựa vào cầu phương số, mô phỏng Monte Carlo hoặc sơ đồ sai phân hữu hạn.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản

**Bài 1.1.** Tính sai số tuyệt đối và sai số tương đối khi xấp xỉ $$\pi \approx 3{,}1415926535$$ bởi:
(a) $$\frac{22}{7}$$; (b) $$\frac{355}{113}$$. Mỗi xấp xỉ đúng tới mấy chữ số có nghĩa?

<details markdown="1">
<summary>Đáp án Bài 1.1</summary>

(a) $$\frac{22}{7} \approx 3{,}14285714$$: $$E_{\text{abs}} \approx 1{,}264 \times 10^{-3}$$, $$E_{\text{rel}} \approx 4{,}025 \times 10^{-4} \leq 5 \times 10^{-4}$$, đúng tới $$3$$ chữ số có nghĩa (với định nghĩa chặt $$5 \times 10^{-t}$$ là $$t = 3$$, thậm chí gần đạt $$4$$).

(b) $$\frac{355}{113} \approx 3{,}14159292$$: $$E_{\text{abs}} \approx 2{,}668 \times 10^{-7}$$, $$E_{\text{rel}} \approx 8{,}49 \times 10^{-8} \leq 5 \times 10^{-7}$$, đúng tới $$7$$ chữ số có nghĩa.

</details>

**Bài 1.2.** Cho $$f(x) = \sqrt{x + 1} - \sqrt{x}$$ với $$x = 10^{10}$$. Viết lại biểu thức để tránh trừ hai số gần nhau và ước lượng giá trị của $$f(10^{10})$$ tới 6 chữ số có nghĩa.

<details markdown="1">
<summary>Đáp án Bài 1.2</summary>

Nhân lượng liên hợp: $$f(x) = \frac{1}{\sqrt{x + 1} + \sqrt{x}}$$. Với $$x = 10^{10}$$, $$\sqrt{x} = 10^5$$ và $$\sqrt{x + 1} \approx 10^5 + 5 \times 10^{-6}$$, nên

$$
f(10^{10}) \approx \frac{1}{2 \times 10^5} = 5{,}00000 \times 10^{-6}.
$$

</details>

### Bậc 2: Hiểu khái niệm

**Bài 2.1.** Giải thích vì sao phép tính $$1 - \cos x$$ dễ mất chữ số có nghĩa khi $$x \approx 0$$, và đề xuất một công thức lượng giác tương đương không gặp hiện tượng này.

<details markdown="1">
<summary>Đáp án Bài 2.1</summary>

Khi $$x \to 0$$, $$\cos x \to 1$$ nên phép trừ $$1 - \cos x$$ triệt tiêu phần lớn chữ số đầu. Dùng đồng nhất thức $$1 - \cos x = 2 \sin^2(x/2)$$: khi $$x$$ nhỏ, $$\sin(x/2) \approx x/2$$ không chứa phép trừ nào nên giữ nguyên toàn bộ độ chính xác tương đối.

</details>

### Bậc 3: Phân tích và Chứng minh

**Bài 3.1.** Với sai phân trung tâm $$D_c(h) = \frac{f(x_0 + h) - f(x_0 - h)}{2h}$$ của hàm $$f \in C^3$$, chứng minh sai số chặt cụt là $$O(h^2)$$. Từ Định lý 1, suy ra bước $$h_{\text{opt}}$$ tối ưu và sai số nhỏ nhất cỡ bao nhiêu theo $$\varepsilon$$.

<details markdown="1">
<summary>Đáp án Bài 3.1</summary>

Khai triển Taylor quanh $$x_0$$:

$$
f(x_0 \pm h) = f(x_0) \pm h f'(x_0) + \frac{h^2}{2} f''(x_0) \pm \frac{h^3}{6} f'''(\xi_{\pm}).
$$

Trừ hai vế và chia cho $$2h$$ cho $$\lvert D_c(h) - f'(x_0) \rvert \leq \frac{M_3}{6} h^2$$, tức $$p = 2$$. Sai số làm tròn do trừ hai giá trị hàm chia cho $$2h$$ có dạng $$\frac{C_2 \varepsilon}{h}$$, tức $$q = 1$$. Áp dụng Định lý 1: $$h_{\text{opt}} \propto \varepsilon^{1/3}$$ (cỡ $$10^{-5}$$ trên `float64`) và sai số tối ưu cỡ $$O(\varepsilon^{2/3}) \approx 10^{-11}$$, tốt hơn hẳn mức $$10^{-8}$$ của sai phân tiến.

</details>

### Bậc 4: So sánh và Tư duy phản biện

**Bài 4.1.** Một sinh viên nhận xét: *"Dùng kiểu dữ liệu `float128` là giải quyết được mọi vấn đề sai số làm tròn, không cần thiết kế lại công thức."* Hãy phản biện nhận xét này bằng hai lý do định lượng (về mặt toán học và hiệu năng).

<details markdown="1">
<summary>Đáp án Bài 4.1</summary>

1. *Về toán học:* Tăng độ chính xác chỉ đẩy ngưỡng thất bại lùi lại chứ không loại bỏ nó. Với phương trình $$x^2 - 2bx + 1 = 0$$, công thức ngây thơ vẫn hỏng hoàn toàn khi $$b \approx 10^{17}$$ trên `float128`, trong khi công thức nhân liên hợp chính xác với mọi $$b$$ không bị tràn số. Với các bài toán có số điều kiện $$\kappa \gg 10^{34}$$, ngay cả `float128` vẫn mất sạch chữ số có nghĩa.
2. *Về hiệu năng:* `float128` thường được mô phỏng bằng phần mềm (không có đơn vị phần cứng chuyên dụng trên CPU/GPU phổ thông), chậm hơn `float64` từ 10 đến 50 lần và tiêu tốn gấp đôi băng thông bộ nhớ.

</details>

### Bậc 5: Khám phá mở rộng

**Bài 5.1.** Hãy viết một đoạn mã Python ngắn tính tổng điều hòa $$S_N = \sum_{k=1}^N \frac{1}{k}$$ bằng chuẩn `float32` theo hai chiều: từ $$k = 1$$ đến $$N$$ và từ $$k = N$$ ngược về $$1$$, với $$N = 10^7$$. So sánh hai kết quả với giá trị tính bằng `float64`. Tại sao tổng xuôi lại dừng tăng sớm hơn rất nhiều so với tổng ngược?

## Tóm tắt

<div class="content-box summary-box textbook-block" markdown="1">

- Nghiệm đóng sơ cấp thường không tồn tại hoặc không ổn định khi tính bằng số học hữu hạn; hai biểu thức tương đương về đại số có thể cho sai số khác nhau hàng chục bậc độ lớn trên máy.
- Sai số tổng của một phép tính số gồm **sai số chặt cụt** (do rời rạc hoá bài toán liên tục, cỡ $$O(h^p)$$) và **sai số làm tròn** (do độ chính xác hữu hạn của máy, cỡ $$O(\varepsilon / h^q)$$).
- Giảm bước $$h$$ quá mức sẽ làm sai số làm tròn bùng nổ; bước tối ưu nằm tại điểm cân bằng $$h_{\text{opt}} \propto \varepsilon^{1/(p+q)}$$.

</div>
