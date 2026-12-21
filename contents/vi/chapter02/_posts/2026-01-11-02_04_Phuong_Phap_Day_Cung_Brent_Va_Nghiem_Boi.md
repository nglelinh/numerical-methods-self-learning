---
layout: post
title: "Phương pháp dây cung, phương pháp Brent và nghiệm bội"
chapter: '02'
order: 4
lang: vi
categories:
- chapter02
lesson_type: required
excerpt: "Loại bỏ đạo hàm bằng dây cung (bậc hội tụ tỷ lệ vàng 1.618), bộ giải chuẩn công nghiệp Brent và cách khôi phục hội tụ bậc hai cho nghiệm bội."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài này, người học có thể:

- thiết lập phương pháp dây cung (secant), chứng minh bậc hội tụ siêu tuyến tính bằng tỷ lệ vàng $$\phi = \frac{1 + \sqrt{5}}{2} \approx 1{,}618$$ và so sánh hiệu suất tính toán với Newton;
- giải thích cơ chế lai ghép của phương pháp Brent (chia đôi + dây cung + nội suy bậc hai ngược);
- giải thích vì sao Newton tụt về hội tụ tuyến tính tại nghiệm bội $$m \geq 2$$ và khôi phục hội tụ bậc hai bằng Newton cải tiến hoặc hàm phụ $$u(x) = f(x)/f'(x)$$.

</div>

## 1. Bài toán mở đầu

Trong nhiều bài toán thực tế, $$f(x)$$ là đầu ra của một chương trình mô phỏng vật lý (hộp đen) không có công thức đạo hàm giải tích $$f'(x)$$, hoặc mỗi lần tính $$f'(x)$$ đắt ngang tính $$f(x)$$. Lúc này phương pháp Newton không dùng trực tiếp được.

Ở một thái cực khác, ngay cả khi biết rõ $$f'(x)$$, thử chạy Newton cho phương trình $$g(x) = (x - 1)^2 e^x = 0$$ (có nghiệm bội hai $$x^* = 1$$) từ $$x_0 = 1{,}5$$:

$$
e_1 = 0{,}300 \to e_2 = 0{,}170 \to e_3 = 0{,}091 \to e_4 = 0{,}048 \to e_5 = 0{,}024 \to e_6 = 0{,}012.
$$

Sai số chỉ giảm một nửa mỗi bước — chậm y hệt phương pháp chia đôi!

**Câu hỏi:** Làm sao giữ được tốc độ siêu tuyến tính mà không cần tính $$f'(x)$$, làm sao kết hợp nó với chia đôi thành bộ giải chuẩn công nghiệp, và xử lý nghiệm bội như thế nào?

## 2. Trực giác và Khám phá

Để loại bỏ $$f'(x_k)$$ khỏi công thức Newton, ta thay đạo hàm bằng hệ số góc của *đường dây cung* đi qua hai điểm lặp gần nhất $$(x_{k-1}, f(x_{k-1}))$$ và $$(x_k, f(x_k))$$:

$$
f'(x_k) \approx \frac{f(x_k) - f(x_{k-1})}{x_k - x_{k-1}} \implies x_{k+1} = x_k - f(x_k)\frac{x_k - x_{k-1}}{f(x_k) - f(x_{k-1})}.
$$

Mỗi bước dây cung chỉ cần **đúng 1 lần tính $$f$$** (so với 1 lần tính $$f$$ và 1 lần tính $$f'$$ ở Newton). Nếu tính chi phí theo số lần gọi hàm, hai bước dây cung tốn bằng một bước Newton, mà hai bước dây cung nâng bậc hội tụ lên $$\phi^2 = \phi + 1 \approx 2{,}618 > 2$$ — nghĩa là khi $$f'$$ đắt ngang $$f$$, dây cung thực tế còn **nhanh hơn cả Newton**!

Tuy nhiên, giống Newton, dây cung không giữ khoảng kẹp nghiệm nên vẫn có thể phân kỳ. **Phương pháp Brent (1973)** (chính là `scipy.optimize.brentq` và `fzero` trong MATLAB) giải quyết triệt để bài toán này: nó duy trì một khoảng kẹp $$[a, b]$$ với $$f(a) f(b) < 0$$, ưu tiên dùng nội suy bậc hai ngược (dùng 3 điểm gần nhất) hoặc dây cung để tăng tốc siêu tuyến tính, và tự động rơi về một bước chia đôi bất cứ khi nào bước nội suy nhảy ra ngoài khoảng kẹp hoặc thu hẹp quá chậm.

## 3. Định nghĩa và Kết quả chính

<div class="textbook-theorem" markdown="1">
**Định lý 1 (Bậc hội tụ tỷ lệ vàng của phương pháp dây cung).** Nếu $$f \in C^2$$ có nghiệm đơn $$x^*$$ và $$x_0, x_1$$ đủ gần $$x^*$$, dãy lặp dây cung hội tụ về $$x^*$$ với quan hệ sai số

$$
e_{k+1} \approx \left\lvert \frac{f''(x^*)}{2 f'(x^*)} \right\rvert e_k e_{k-1},
$$

và bậc hội tụ đúng bằng tỷ lệ vàng $$\phi = \frac{1 + \sqrt{5}}{2} \approx 1{,}618034$$.
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh (tìm bậc $$\phi$$).** Giả sử $$e_{k+1} \approx C e_k e_{k-1}$$ và tồn tại bậc hội tụ $$q > 1$$ sao cho $$e_{k+1} \approx \lambda e_k^q$$ (do đó $$e_k \approx \lambda e_{k-1}^q \implies e_{k-1} \approx \lambda^{-1/q} e_k^{1/q}$$). Thay vào hệ thức sai số:

$$
\lambda e_k^q \approx C e_k \cdot \lambda^{-1/q} e_k^{1/q} = (C \lambda^{-1/q}) e_k^{1 + 1/q}.
$$

Cân bằng số mũ của $$e_k$$ ta thu được phương trình đặc trưng

$$
q = 1 + \frac{1}{q} \iff q^2 - q - 1 = 0 \implies q = \frac{1 + \sqrt{5}}{2} \approx 1{,}618.
$$
</div>

<div class="textbook-theorem" markdown="1">
**Định lý 2 (Hội tụ của Newton tại nghiệm bội $$m$$ và hai cách khôi phục bậc hai).** Giả sử $$x^*$$ là nghiệm bội $$m \geq 2$$ của $$f$$, tức $$f(x) = (x - x^*)^m h(x)$$ với $$h(x^*) \neq 0$$ và $$h \in C^2$$. Khi đó:
1. Newton tiêu chuẩn chỉ hội tụ **tuyến tính** với hằng số tiệm cận $$\lambda = \frac{m - 1}{m}$$.
2. **Cách 1 (biết trước bội $$m$$):** Công thức Newton cải tiến $$x_{k+1} = x_k - m \frac{f(x_k)}{f'(x_k)}$$ khôi phục hội tụ **bậc hai**.
3. **Cách 2 (không cần biết $$m$$):** Áp dụng Newton lên hàm phụ $$u(x) = \frac{f(x)}{f'(x)}$$ (hàm $$u$$ biến mọi nghiệm bội $$m$$ của $$f$$ thành nghiệm *đơn* của $$u$$):

$$
x_{k+1} = x_k - \frac{u(x_k)}{u'(x_k)} = x_k - \frac{f(x_k) f'(x_k)}{[f'(x_k)]^2 - f(x_k) f''(x_k)}
$$

khôi phục hội tụ **bậc hai** mà không cần biết trước $$m$$.
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.** Từ $$f(x) = (x - x^*)^m h(x)$$ suy ra $$f'(x) = (x - x^*)^{m-1}\bigl(m h(x) + (x - x^*) h'(x)\bigr)$$, nên

$$
u(x) = \frac{f(x)}{f'(x)} = \frac{(x - x^*) h(x)}{m h(x) + (x - x^*) h'(x)}.
$$

Khi $$x \to x^*$$, $$u(x^*) = 0$$ và $$u'(x^*) = \frac{1}{m} \neq 0$$, nên $$x^*$$ là nghiệm đơn của $$u(x) = 0$$ (suy ra Cách 2 hội tụ bậc hai theo Định lý 1 Bài 2.3). Mặt khác, với hàm lặp Newton $$g(x) = x - u(x)$$, ta có $$g'(x^*) = 1 - u'(x^*) = 1 - \frac{1}{m} = \frac{m - 1}{m} \in (0, 1)$$ (suy ra hội tụ tuyến tính với $$\lambda = \frac{m - 1}{m}$$). Cuối cùng, với $$g_m(x) = x - m u(x)$$, ta có $$g_m'(x^*) = 1 - m \cdot \frac{1}{m} = 0$$, khôi phục hội tụ bậc hai.
</div>

## 4. Ví dụ minh họa và Tính toán

<div class="textbook-example" markdown="1">
**Ví dụ 1 (Phương pháp dây cung cho $$x^3 - x - 2 = 0$$ từ $$x_0 = 1, x_1 = 2$$).**

| Bước $$k$$ | $$x_k$$ | Sai số $$\lvert x_k - x^* \rvert$$ |
| --- | --- | --- |
| 2 | $$1{,}333333333333$$ | $$1{,}880 \times 10^{-1}$$ |
| 3 | $$1{,}462686567164$$ | $$5{,}869 \times 10^{-2}$$ |
| 4 | $$1{,}531169432141$$ | $$9{,}790 \times 10^{-3}$$ |
| 5 | $$1{,}520926420515$$ | $$4{,}533 \times 10^{-4}$$ |
| 6 | $$1{,}521376316670$$ | $$3{,}390 \times 10^{-6}$$ |
| 7 | $$1{,}521379707985$$ | $$1{,}180 \times 10^{-9}$$ |
| 8 | $$1{,}521379706805$$ | $$3{,}109 \times 10^{-15}$$ |

Không cần tính bất kỳ đạo hàm nào, chỉ sau 7 lần gọi hàm `f` (từ $$k = 2$$ đến $$k = 8$$), sai số đã chạm mức $$3{,}1 \times 10^{-15}$$.
</div>

<div class="textbook-example" markdown="1">
**Ví dụ 2 (Cẩn trọng khi viết công thức dây cung).** Hai dạng sau tương đương đại số:

$$
x_{k+1} = x_k - f(x_k)\frac{x_k - x_{k-1}}{f(x_k) - f(x_{k-1})} \qquad \text{và} \qquad x_{k+1} = \frac{x_{k-1} f(x_k) - x_k f(x_{k-1})}{f(x_k) - f(x_{k-1})}.
$$

Trong thực hành, **luôn dùng dạng thứ nhất**! Dạng thứ hai trừ hai số gần nhau ở cả tử lẫn mẫu khi $$x_k \to x_{k-1}$$, gây triệt tiêu số học làm mất chữ số có nghĩa, còn dạng thứ nhất cộng số hạng hiệu chỉnh nhỏ vào $$x_k$$ nên ổn định hơn nhiều.
</div>

## 5. Ứng dụng

- **Bộ giải mặc định `scipy.optimize.brentq` và `fzero` (MATLAB):** Bất cứ khi nào bạn có một khoảng kẹp nghiệm `[a, b]` trong bài toán 1D (hiệu chuẩn tham số vật lý, tìm điểm hòa vốn tài chính, tìm mức cắt ngưỡng xác suất), phương pháp Brent là lựa chọn số 1 vì vừa đạt tốc độ siêu tuyến tính của dây cung/nội suy bậc hai, vừa có bảo hiểm hội tụ tuyệt đối của chia đôi.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản

**Bài 1.1.** Thực hiện 3 bước phương pháp dây cung cho $$f(x) = x^2 - 2 = 0$$ với $$x_0 = 1,\; x_1 = 2$$.

<details markdown="1">
<summary>Đáp án Bài 1.1</summary>

$$x_2 = 2 - 2\cdot\frac{2 - 1}{2 - (-1)} = \frac{4}{3} \approx 1{,}33333$$; $$x_3 = \frac{4}{3} - (-\frac{2}{9})\cdot\frac{-2/3}{-20/9} = \frac{7}{5} = 1{,}4$$; $$x_4 = \frac{41}{29} \approx 1{,}41379$$ (lệch $$4{,}2 \times 10^{-4}$$ so với $$\sqrt{2}$$).

</details>

### Bậc 2: Hiểu khái niệm

**Bài 2.1.** Tại sao phương pháp *vị trí sai* (Regula Falsi — giữ kẹp nghiệm bằng dây cung nhưng luôn giữ lại đầu mút trái dấu) lại có thể hội tụ chậm hơn cả chia đôi khi đồ thị $$f$$ lồi hẳn trên $$[a, b]$$?

<details markdown="1">
<summary>Đáp án Bài 2.1</summary>

Khi $$f$$ lồi, một đầu mút bị "đóng băng" cố định mãi ở chỗ cũ trong khi đầu kia tiến chậm dần về nghiệm; kết quả là phương pháp tụt xuống hội tụ tuyến tính rất chậm (đôi khi tệ hơn chia đôi). Phương pháp Illinois và phương pháp Brent khắc phục bằng cách chia đôi giá trị hàm ở đầu mút bị kẹt hoặc xen kẽ bước chia đôi.

</details>

### Bậc 3: Phân tích và Chứng minh

**Bài 3.1.** Với nghiệm bội $$m = 3$$, tốc độ hội tụ của Newton tiêu chuẩn là $$\lambda = 2/3$$. Hỏi cần bao nhiêu bước lặp Newton tiêu chuẩn để giảm sai số đi $$10^6$$ lần, so với bao nhiêu bước nếu dùng Newton cải tiến $$x_{k+1} = x_k - 3 f(x_k)/f'(x_k)$$?

<details markdown="1">
<summary>Đáp án Bài 3.1</summary>

Newton tiêu chuẩn cần $$k \geq \frac{\ln(10^6)}{\ln(3/2)} \approx 34$$ bước. Newton cải tiến hội tụ bậc hai nên chỉ cần khoảng $$4$$–$$5$$ bước để giảm sai số từ $$10^{-1}$$ xuống $$10^{-7}$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện

**Bài 4.1.** Giả sử nghiệm $$x^*$$ là nghiệm bội hai $$f(x) = (x - 1)^2 = 0$$. Ở chuẩn `float64` ($$u \approx 10^{-16}$$), ngay cả khi dùng công thức Newton cải tiến $$x_{k+1} = x_k - 2 f(x_k)/f'(x_k)$$, liệu ta có đạt được sai số nghiệm $$10^{-16}$$ không? Giải thích.

<details markdown="1">
<summary>Đáp án Bài 4.1</summary>

Rất khó đạt $$10^{-16}$$ nếu $$f(x)$$ tính theo dạng khai triển $$x^2 - 2x + 1$$: quanh $$x = 1$$, nhiễu làm tròn cỡ $$u \approx 10^{-16}$$ khiến $$(x - 1)^2 \approx u \implies \lvert x - 1 \rvert \approx \sqrt{u} \approx 10^{-8}$$! Đây là giới hạn *số điều kiện* cố hữu của nghiệm bội $$m$$: nhiễu $$\varepsilon$$ ở hệ số làm nghiệm bội $$m$$ lệch cỡ $$\varepsilon^{1/m}$$.

</details>

### Bậc 5: Khám phá mở rộng

**Bài 5.1.** So sánh số lần gọi hàm `f` của `bisection`, `secant`, `newton`, và `scipy.optimize.brentq` trên ba bài toán: (a) $$x^3 - x - 2 = 0$$ trên $$[1, 2]$$; (b) $$e^{-x} - x = 0$$ trên $$[0, 1]$$; (c) $$(x - 1)^3 = 0$$ trên $$[0, 2]$$ với dung sai `1e-12`.

## Tóm tắt

<div class="content-box summary-box textbook-block" markdown="1">

- Phương pháp dây cung bỏ qua đạo hàm, chỉ gọi $$f$$ một lần mỗi bước và hội tụ siêu tuyến tính bậc $$\phi = \frac{1 + \sqrt{5}}{2} \approx 1{,}618$$.
- Phương pháp Brent kết hợp tốc độ siêu tuyến tính (dây cung + nội suy bậc hai ngược) với lưới an toàn kẹp nghiệm của chia đôi — là bộ giải 1D mặc định trong thực tế.
- Tại nghiệm bội $$m \geq 2$$, Newton tụt xuống tuyến tính ($$\lambda = \frac{m-1}{m}$$) và bản thân bài toán tìm nghiệm bội cũng mất độ chính xác xuống mức $$u^{1/m}$$; có thể khôi phục tốc độ bậc hai bằng $$x - m f/f'$$ hoặc áp dụng Newton cho $$u = f/f'$$.

</div>
