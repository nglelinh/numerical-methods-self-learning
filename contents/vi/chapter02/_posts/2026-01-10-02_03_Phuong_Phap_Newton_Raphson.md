---
layout: post
title: "Phương pháp Newton–Raphson và hội tụ bậc hai"
chapter: '02'
order: 3
lang: vi
categories:
- chapter02
lesson_type: required
excerpt: "Xấp xỉ tuyến tính cục bộ bằng tiếp tuyến, chứng minh hội tụ bậc hai cho nghiệm đơn và bốn kịch bản kinh điển khiến Newton thất bại."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài này, người học có thể:

- xây dựng công thức lặp Newton–Raphson theo hai cách nhìn (hình học tiếp tuyến và chọn lặp điểm bất động sao cho $$g'(x^*) = 0$$);
- chứng minh định lý hội tụ bậc hai địa phương cho nghiệm đơn với hằng số sai số tiệm cận $$\left\lvert \frac{f''(x^*)}{2 f'(x^*)} \right\rvert$$;
- nhận diện bốn trường hợp Newton thất bại (đạo hàm bằng 0, chu trình tuần hoàn, phân kỳ ra vô cực, nghiệm bội) và cách kết hợp kẹp nghiệm an toàn.

</div>

## 1. Bài toán mở đầu

Ở Bài 2.1, phương pháp chia đôi cần tới **50 bước** để tìm nghiệm của $$f(x) = x^3 - x - 2 = 0$$ trên $$[1, 2]$$ tới độ chính xác `float64`. Bây giờ chạy công thức

$$
x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)} = x_k - \frac{x_k^3 - x_k - 2}{3x_k^2 - 1}
$$

từ $$x_0 = 1{,}5$$:
- $$x_1 = 1{,}521739130434783$$ (sai $$3{,}59 \times 10^{-4}$$)
- $$x_2 = 1{,}521379805964786$$ (sai $$9{,}92 \times 10^{-8}$$)
- $$x_3 = 1{,}521379706804575$$ (sai $$7{,}55 \times 10^{-15}$$)
- $$x_4 = 1{,}521379706804568$$ (đúng tuyệt đối trên `float64`, sai số `0.0`!)

Chỉ **4 bước** thay vì 50 bước.

**Câu hỏi:** Tại sao số chữ số đúng tăng gấp đôi sau mỗi bước Newton, và cái giá phải trả cho tốc độ chóng mặt đó là gì?

## 2. Trực giác và Khám phá

Ý tưởng của Newton vô cùng đơn giản: tại điểm đoán hiện tại $$x_k$$, thay đường cong phi tuyến $$y = f(x)$$ bằng đường tiếp tuyến của nó

$$
L_k(x) = f(x_k) + f'(x_k)(x - x_k),
$$

rồi chọn giao điểm của tiếp tuyến này với trục hoành làm điểm lặp kế tiếp $$x_{k+1}$$:

$$
f(x_k) + f'(x_k)(x_{k+1} - x_k) = 0 \implies x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)}.
$$

Nhìn dưới lăng kính Bài 2.2, Newton chính là lặp điểm bất động với $$g(x) = x - \frac{f(x)}{f'(x)}$$. Tính đạo hàm của $$g$$ tại nghiệm đơn $$x^*$$ (nơi $$f(x^*) = 0$$ và $$f'(x^*) \neq 0$$):

$$
g'(x) = 1 - \frac{[f'(x)]^2 - f(x) f''(x)}{[f'(x)]^2} = \frac{f(x) f''(x)}{[f'(x)]^2} \implies g'(x^*) = 0!
$$

Bởi vì $$g'(x^*) = 0$$, Newton tự động triệt tiêu số hạng sai số bậc nhất và đạt ngay hội tụ bậc hai. Nhưng đánh đổi lại: Newton chỉ có tính chất **địa phương**. Nếu $$x_0$$ đặt quá xa nghiệm, tiếp tuyến có thể nằm gần ngang ($$f'(x_k) \approx 0$$) và hất $$x_{k+1}$$ bay ra rất xa, hoặc rơi vào chu trình tuần hoàn không bao giờ thoát ra được.

## 3. Định nghĩa và Kết quả chính

<div class="textbook-theorem" markdown="1">
**Định lý 1 (Hội tụ bậc hai địa phương của phương pháp Newton–Raphson).** Giả sử $$f \in C^2[a, b]$$ có nghiệm đơn $$x^* \in (a, b)$$ (tức $$f(x^*) = 0$$ và $$f'(x^*) \neq 0$$). Khi đó tồn tại $$\delta > 0$$ sao cho với mọi $$x_0 \in [x^* - \delta,\, x^* + \delta]$$, dãy lặp Newton $$x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)}$$ xác định với mọi $$k$$, hội tụ về $$x^*$$, và thỏa mãn

$$
\lim_{k \to \infty} \frac{\lvert x_{k+1} - x^* \rvert}{\lvert x_k - x^* \rvert^2} = \left\lvert \frac{f''(x^*)}{2 f'(x^*)} \right\rvert.
$$
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.** Khai triển Taylor bậc 2 của $$f(x^*)$$ quanh $$x_k$$:

$$
0 = f(x^*) = f(x_k) + f'(x_k)(x^* - x_k) + \frac{1}{2} f''(\xi_k)(x^* - x_k)^2,
$$

với $$\xi_k$$ nằm giữa $$x_k$$ và $$x^*$$. Chia hai vế cho $$f'(x_k)$$ (khác $$0$$ trong lân cận đủ nhỏ quanh $$x^*$$ do $$f'$$ liên tục) và chuyển vế:

$$
x_{k+1} - x^* = \left(x_k - \frac{f(x_k)}{f'(x_k)}\right) - x^* = \frac{f''(\xi_k)}{2 f'(x_k)}(x_k - x^*)^2.
$$

Chọn $$\delta > 0$$ đủ nhỏ sao cho trên $$I = [x^* - \delta, x^* + \delta]$$ ta có $$\lvert f'(x) \rvert \geq m > 0$$, $$\lvert f''(x) \rvert \leq M$$ và $$K \delta < 1$$ với $$K = \frac{M}{2m}$$. Khi đó nếu $$\lvert e_k \rvert \leq \delta$$ thì $$\lvert e_{k+1} \rvert \leq K \lvert e_k \rvert^2 \leq (K\delta)\lvert e_k \rvert < \lvert e_k \rvert \leq \delta$$, nên quy nạp chứng tỏ $$e_k \to 0$$. Lấy giới hạn $$\lim_{k \to \infty} \frac{\lvert e_{k+1} \rvert}{\lvert e_k \rvert^2} = \left\lvert \frac{f''(x^*)}{2 f'(x^*)} \right\rvert$$.
</div>

Một hệ quả hữu ích trong tính toán không dùng phép chia là tính nghịch đảo $$1/a$$ bằng Newton trên $$f(x) = \frac{1}{x} - a = 0$$:

$$
x_{k+1} = x_k(2 - a x_k),
$$

chỉ dùng phép nhân và phép trừ — kỹ thuật kinh điển dùng trong bộ xử lý số phần cứng (Newton–Raphson division).

## 4. Ví dụ minh họa và Tính toán

<div class="textbook-example" markdown="1">
**Ví dụ 1 (Kiểm chứng hằng số tiệm cận trên $$f(x) = x^3 - x - 2$$).** Tại nghiệm $$x^* \approx 1{,}5213797$$, ta có $$f'(x^*) = 3(x^*)^2 - 1 \approx 5{,}9438$$ và $$f''(x^*) = 6x^* \approx 9{,}1283$$, suy ra hằng số lý thuyết

$$
C = \left\lvert \frac{f''(x^*)}{2 f'(x^*)} \right\rvert \approx \frac{9{,}1283}{2 \times 5{,}9438} \approx 0{,}7679.
$$

Kiểm tra từ bảng lặp đầu bài:
- $$e_1 \approx 3{,}594 \times 10^{-4} \implies C e_1^2 \approx 0{,}7679 \times (3{,}594 \times 10^{-4})^2 \approx 9{,}92 \times 10^{-8}$$, khớp sát với sai số thực $$e_2 = 9{,}916 \times 10^{-8}$$!
- $$C e_2^2 \approx 0{,}7679 \times (9{,}916 \times 10^{-8})^2 \approx 7{,}55 \times 10^{-15}$$, khớp hoàn toàn với $$e_3 = 7{,}550 \times 10^{-15}$$!
</div>

<div class="textbook-example" markdown="1">
**Ví dụ 2 (Bốn kịch bản thất bại kinh điển của Newton).**
1. **Tiếp tuyến nằm ngang:** $$f(x) = x^3 - 3x + 1$$ với $$x_0 = 1$$ cho $$f'(1) = 0$$, chia cho 0 ngay bước đầu.
2. **Chu trình tuần hoàn (limit cycle):** $$f(x) = x^3 - 2x + 2$$ với $$x_0 = 0$$ tạo ra $$0 \to 1 \to 0 \to 1 \to \cdots$$ dao động mãi không bao giờ hội tụ.
3. **Phân kỳ ra vô cực:** $$f(x) = \arctan(x)$$ với $$\lvert x_0 \rvert > 1{,}3917$$ có tiếp tuyến cắt trục hoành ngày càng xa gốc tọa độ, $$\lvert x_k \rvert \to \infty$$.
4. **Nghiệm bội:** Với $$f(x) = (x - 1)^2 e^x$$, vì $$f'(1) = 0$$ nên hội tụ bậc hai biến mất, tụt xuống tuyến tính với tốc độ $$\lambda = 1/2$$ (xem chi tiết ở Bài 2.4).
</div>

## 5. Ứng dụng

- **Tính căn bậc hai và nghịch đảo căn bậc hai trên phần cứng:** Lệnh `sqrt` trong CPU hiện đại dùng một bảng tra thô ban đầu (chính xác ~8 bit) rồi chạy đúng 3 bước Newton $$x_{k+1} = \frac{1}{2}(x_k + a/x_k)$$ để đạt trọn 53 bit `float64`.
- **Tối ưu lồi và phương trình phương vị quỹ đạo Kepler:** Giải phương trình Kepler $$M = E - e \sin E$$ trong cơ học thiên thể gần như luôn dùng Newton (vì $$1 - e \cos E > 0$$ với mọi độ lệch tâm $$0 \leq e < 1$$ nên Newton hội tụ toàn cục sau 3–4 bước).

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản

**Bài 1.1.** Viết công thức lặp Newton cho bài toán tính $$\sqrt[3]{a}$$ ($$a > 0$$) và thực hiện 3 bước bắt đầu từ $$x_0 = 2$$ để tính $$\sqrt[3]{7}$$.

<details markdown="1">
<summary>Đáp án Bài 1.1</summary>

Với $$f(x) = x^3 - a$$: $$x_{k+1} = x_k - \frac{x_k^3 - a}{3x_k^2} = \frac{2x_k^3 + a}{3x_k^2}$$. Với $$a = 7, x_0 = 2$$: $$x_1 = \frac{23}{12} \approx 1{,}916667$$; $$x_2 \approx 1{,}912938$$; $$x_3 \approx 1{,}912931183$$ (đúng 9 chữ số so với $$\sqrt[3]{7} \approx 1{,}912931183$$).

</details>

### Bậc 2: Hiểu khái niệm

**Bài 2.1.** Xác định miền hội tụ của công thức tính nghịch đảo không dùng phép chia $$x_{k+1} = x_k(2 - a x_k)$$ với $$a > 0$$.

<details markdown="1">
<summary>Đáp án Bài 2.1</summary>

Đặt $$e_k = 1 - a x_k$$ (sai số tương đối). Khi đó $$e_{k+1} = 1 - a x_k(2 - a x_k) = (1 - a x_k)^2 = e_k^2$$! Dãy hội tụ về $$1/a$$ khi và chỉ khi $$\lvert 1 - a x_0 \rvert < 1 \iff 0 < x_0 < \frac{2}{a}$$.

</details>

### Bậc 3: Phân tích và Chứng minh

**Bài 3.1 (Định lý hội tụ toàn cục Newton–Fourier).** Giả sử $$f \in C^2[a, b]$$ thỏa mãn $$f(a) < 0 < f(b)$$, $$f'(x) > 0$$ và $$f''(x) \geq 0$$ với mọi $$x \in [a, b]$$ (hàm đồng biến và lồi). Chứng minh rằng xuất phát từ đầu mút phải $$x_0 = b$$, dãy Newton giảm đơn điệu và hội tụ toàn cục về nghiệm duy nhất $$x^* \in (a, b)$$.

<details markdown="1">
<summary>Đáp án Bài 3.1</summary>

Do $$f$$ lồi trên $$[a, b]$$, đường tiếp tuyến tại $$x_k$$ luôn nằm dưới đồ thị $$f$$, nên tại $$x^*$$ ta có $$0 = f(x^*) \geq f(x_k) + f'(x_k)(x^* - x_k)$$. Chia cho $$f'(x_k) > 0$$ suy ra $$x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)} \geq x^*$$. Hơn nữa vì $$f(x_k) \geq 0$$ và $$f'(x_k) > 0$$ nên $$x_{k+1} \leq x_k$$. Vậy $$(x_k)$$ giảm đơn điệu bị chặn dưới bởi $$x^*$$, hội tụ về giới hạn $$L \in [x^*, b]$$ thỏa mãn $$L = L - f(L)/f'(L) \implies f(L) = 0 \implies L = x^*$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện

**Bài 4.1.** Một lập trình viên muốn tránh tính tay đạo hàm $$f'(x)$$ nên thay $$f'(x_k)$$ trong công thức Newton bằng sai phân tiến $$\frac{f(x_k + h) - f(x_k)}{h}$$ với $$h = 10^{-8}$$. Phương pháp này có giữ được tốc độ hội tụ bậc hai tới mức sai số $$10^{-15}$$ không?

<details markdown="1">
<summary>Đáp án Bài 4.1</summary>

Sai phân tiến tại $$h = 10^{-8}$$ có sai số xấp xỉ đạo hàm cỡ $$O(10^{-8})$$, nên khi $$e_k$$ còn lớn hơn $$10^{-8}$$ phương pháp vẫn hội tụ nhanh gần như bậc hai, nhưng khi $$e_k \ll 10^{-8}$$ sai số đạo hàm $$O(10^{-8})$$ làm tốc độ giảm về tuyến tính (với $$\lambda \approx 10^{-8}$$, thực ra chỉ cần thêm 1 bước là chạm $$10^{-16}$$!). Tuy vậy nó tốn 2 lần gọi $$f$$ mỗi bước; phương pháp dây cung ở Bài 2.4 giải quyết gọn hơn chỉ với 1 lần gọi $$f$$ mỗi bước.

</details>

### Bậc 5: Khám phá mở rộng

**Bài 5.1.** Vẽ *fractal Newton* trên mặt phẳng phức cho $$f(z) = z^3 - 1 = 0$$ bằng Python: tô màu từng điểm xuất phát $$z_0 \in [-2, 2] \times [-2, 2]$$ theo nghiệm nào trong ba căn bậc ba của đơn vị mà dãy Newton hội tụ tới. Quan sát biên giữa ba miền hút.

## Tóm tắt

<div class="content-box summary-box textbook-block" markdown="1">

- Phương pháp Newton–Raphson $$x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)}$$ hội tụ **bậc hai** địa phương về mọi nghiệm đơn $$x^*$$ với $$e_{k+1} \approx \left\lvert \frac{f''(x^*)}{2f'(x^*)} \right\rvert e_k^2$$.
- Newton đòi hỏi biết đạo hàm $$f'(x)$$ và có thể phân kỳ, rơi vào chu trình hoặc chia cho 0 nếu điểm đầu $$x_0$$ quá xa nghiệm.
- Trong phần mềm thực tế, luôn kẹp Newton trong một khoảng đổi dấu `[a, b]` (nếu bước Newton nhảy ra ngoài thì lùi về một bước chia đôi).

</div>
