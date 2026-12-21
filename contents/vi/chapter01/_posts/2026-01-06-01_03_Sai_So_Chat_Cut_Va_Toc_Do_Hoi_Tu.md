---
layout: post
title: "Sai số chặt cụt, khai triển Taylor và tốc độ hội tụ"
chapter: '01'
order: 3
lang: vi
categories:
- chapter01
lesson_type: required
excerpt: "Công thức Taylor với phần dư Lagrange là công cụ vạn năng để thiết kế và chặn sai số chặt cụt; phân biệt hội tụ tuyến tính, siêu tuyến tính và bậc hai."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài này, người học có thể:

- dùng định lý Taylor với phần dư Lagrange để lập chặn sai số chặt cụt tiên nghiệm và xác định số hạng cần thiết cho một dung sai cho trước;
- phân biệt tốc độ hội tụ theo bước lưới $$O(h^p)$$ với bậc hội tụ của dãy lặp (tuyến tính, siêu tuyến tính, bậc hai);
- tính số bước lặp cần thiết để đạt độ chính xác máy cho từng loại hội tụ.

</div>

## 1. Bài toán mở đầu

Cần tính $$\ln(1{,}5)$$ chính xác tới $$10^{-6}$$ bằng đa thức Maclaurin của $$\ln(1 + x)$$:

$$
P_n(x) = x - \frac{x^2}{2} + \frac{x^3}{3} - \cdots + (-1)^{n-1}\frac{x^n}{n}.
$$

Nếu dừng ở $$n = 6$$, ta được $$P_6(0{,}5) \approx 0{,}4046875$$, còn lệch $$7{,}78 \times 10^{-4}$$ so với $$\ln(1{,}5) \approx 0{,}4054651$$. Cần lấy bậc $$n$$ tối thiểu bằng bao nhiêu để *chắc chắn* sai số nhỏ hơn $$10^{-6}$$ mà không cần biết trước giá trị đúng của $$\ln(1{,}5)$$?

Mặt khác, xét hai dãy lặp cùng hội tụ về $$0$$: dãy $$a_k = 2^{-k}$$ và dãy $$b_k = 2^{-2^k}$$. Sau $$k = 6$$ bước, $$a_6 \approx 1{,}56 \times 10^{-2}$$ (mới đúng chưa tới 2 chữ số), còn $$b_6 = 2^{-64} \approx 5{,}42 \times 10^{-20}$$ (đã vượt quá độ chính xác `float64`).

**Câu hỏi:** Công cụ nào giúp ta chặn trước sai số chặt cụt của một phép xấp xỉ, và phân loại tốc độ hội tụ của các thuật toán lặp một cách định lượng?

## 2. Trực giác và Khám phá

Nếu số học IEEE 754 giải thích sai số đến từ *phần cứng*, thì khai triển Taylor giải thích sai số đến từ *toán học*. Hầu như mọi công thức trong khoá học này — từ sai phân hữu hạn, công thức hình thang, Simpson, cho tới phương pháp Newton và Runge–Kutta — đều được dẫn ra bằng cách cắt bỏ phần đuôi của một chuỗi Taylor. Phần bị cắt bỏ chính là *sai số chặt cụt* (truncation error).

Với các thuật toán lặp tạo ra dãy $$x_0, x_1, x_2, \dots \to x^*$$, ta quan tâm đến cách sai số $$e_k = \lvert x_k - x^* \rvert$$ co lại sau mỗi bước:
- Nếu $$e_{k+1} \approx \lambda e_k$$ ($$0 < \lambda < 1$$), mỗi bước cộng thêm một số lượng chữ số đúng **không đổi** (ví dụ $$\lambda = 1/2$$ thêm khoảng $$0{,}3$$ chữ số mỗi bước, cần ~53 bước để đạt `float64`).
- Nếu $$e_{k+1} \approx C e_k^2$$, số chữ số đúng **tăng gấp đôi** sau mỗi bước: $$1 \to 2 \to 4 \to 8 \to 16$$, chỉ cần khoảng 5 bước đã chạm đáy `float64`!

## 3. Định nghĩa và Kết quả chính

<div class="textbook-theorem" markdown="1">
**Định lý 1 (Định lý Taylor với phần dư Lagrange).** Giả sử $$f \in C^{n+1}[a, b]$$ và $$x_0, x \in [a, b]$$. Khi đó tồn tại $$\xi$$ nằm giữa $$x_0$$ và $$x$$ sao cho

$$
f(x) = \sum_{k=0}^n \frac{f^{(k)}(x_0)}{k!}(x - x_0)^k + R_n(x),
$$

trong đó phần dư Lagrange là

$$
R_n(x) = \frac{f^{(n+1)}(\xi)}{(n + 1)!}(x - x_0)^{n+1}.
$$
</div>

Vì $$\xi$$ không biết rõ, trong tính toán số ta chặn phần dư bằng cận trên toàn cục của đạo hàm bậc $$n + 1$$ trên đoạn nối $$x_0$$ và $$x$$:

$$
\lvert R_n(x) \rvert \leq \frac{M_{n+1}}{(n + 1)!}\lvert x - x_0 \rvert^{n+1}, \qquad M_{n+1} = \max_{t \in [\min(x_0, x),\, \max(x_0, x)]} \lvert f^{(n+1)}(t) \rvert.
$$

<div class="textbook-definition" markdown="1">
**Định nghĩa 1 (Bậc hội tụ của dãy lặp).** Giả sử dãy $$(x_k)$$ hội tụ về $$x^*$$ với $$e_k = \lvert x_k - x^* \rvert > 0$$. Ta nói dãy hội tụ với *bậc* $$q \geq 1$$ và *hằng số sai số tiệm cận* $$\lambda > 0$$ nếu

$$
\lim_{k \to \infty} \frac{e_{k+1}}{e_k^q} = \lambda.
$$

- Khi $$q = 1$$ và $$0 < \lambda < 1$$: hội tụ **tuyến tính** (linear).
- Khi $$q = 1$$ và $$\lambda = 0$$ (tức $$e_{k+1}/e_k \to 0$$): hội tụ **siêu tuyến tính** (superlinear).
- Khi $$q = 2$$: hội tụ **bậc hai** (quadratic).
</div>

<div class="textbook-theorem" markdown="1">
**Định lý 2 (Số bước lặp để giảm sai số).** Giả sử dãy lặp hội tụ tuyến tính với $$e_{k+1} \leq \lambda e_k$$ ($$0 < \lambda < 1$$). Để giảm sai số từ $$e_0$$ xuống dưới $$\tau$$, số bước lặp đủ là

$$
k \geq \frac{\ln(\tau / e_0)}{\ln \lambda} = \frac{\ln(e_0 / \tau)}{\ln(1 / \lambda)}.
$$

Nếu dãy hội tụ bậc hai với $$e_{k+1} \leq C e_k^2$$ và $$C e_0 < 1$$, thì $$C e_k \leq (C e_0)^{2^k}$$, nên số bước lặp chỉ tăng theo **logarit kép**: $$k = O(\log \log(1/\tau))$$.
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.** Trong trường hợp tuyến tính, quy nạp cho $$e_k \leq \lambda^k e_0$$. Đặt $$\lambda^k e_0 \leq \tau$$ và lấy logarit hai vế (chú ý $$\ln \lambda < 0$$ nên đảo chiều bất đẳng thức) thu được $$k \geq \frac{\ln(\tau/e_0)}{\ln \lambda}$$. Trong trường hợp bậc hai, nhân hai vế của $$e_{k+1} \leq C e_k^2$$ với $$C$$ được $$(C e_{k+1}) \leq (C e_k)^2$$; quy nạp cho $$C e_k \leq (C e_0)^{2^k}$$. Lấy logarit hai lần thu được $$k = O(\log \log(1/\tau))$$.
</div>

## 4. Ví dụ minh họa và Tính toán

<div class="textbook-example" markdown="1">
**Ví dụ 1 (Chặn sai số tiên nghiệm cho $$\ln(1{,}5)$$ bằng phần dư Lagrange).** Với $$f(x) = \ln(1 + x)$$ trên $$[0, 0{,}5]$$, đạo hàm bậc $$n + 1$$ là $$f^{(n+1)}(t) = \frac{(-1)^n n!}{(1 + t)^{n+1}}$$, nên trên $$[0, 0{,}5]$$ ta có $$\lvert f^{(n+1)}(t) \rvert \leq n!$$ (đạt tại $$t = 0$$). Vậy

$$
\lvert R_n(0{,}5) \rvert \leq \frac{n!}{(n + 1)!} (0{,}5)^{n+1} = \frac{1}{(n + 1) 2^{n+1}}.
$$

Đối chiếu cận lý thuyết với sai số thực tế ($$\ln(1{,}5) \approx 0{,}4054651081$$):

| $$n$$ | $$P_n(0{,}5)$$ | Sai số thật $$\lvert P_n - \ln(1{,}5) \rvert$$ | Chặn Lagrange $$\frac{1}{(n+1)2^{n+1}}$$ |
| --- | --- | --- | --- |
| 1 | $$0{,}5000000000$$ | $$9{,}453 \times 10^{-2}$$ | $$1{,}250 \times 10^{-1}$$ |
| 2 | $$0{,}3750000000$$ | $$3{,}047 \times 10^{-2}$$ | $$4{,}167 \times 10^{-2}$$ |
| 4 | $$0{,}4010416667$$ | $$4{,}423 \times 10^{-3}$$ | $$6{,}250 \times 10^{-3}$$ |
| 6 | $$0{,}4046875000$$ | $$7{,}776 \times 10^{-4}$$ | $$1{,}116 \times 10^{-3}$$ |

Để $$\frac{1}{(n + 1)2^{n+1}} \leq 10^{-6}$$, kiểm tra nhanh: với $$n = 15$$ được $$\frac{1}{16 \cdot 2^{16}} \approx 9{,}54 \times 10^{-7} < 10^{-6}$$. Vậy chỉ cần $$n = 15$$ số hạng là chắc chắn đạt sai số dưới $$10^{-6}$$.
</div>

<div class="textbook-example" markdown="1">
**Ví dụ 2 (Ước lượng bậc hội tụ của dãy lặp từ ba bước liên tiếp).** Nếu $$e_{k+1} \approx \lambda e_k^q$$ và $$e_k \approx \lambda e_{k-1}^q$$, chia hai đẳng thức rồi lấy logarit ta có công thức thực nghiệm:

$$
q \approx \frac{\ln(e_{k+1} / e_k)}{\ln(e_k / e_{k-1})}.
$$

Áp dụng cho dãy Newton tìm $$\sqrt{2}$$ bắt đầu từ $$x_0 = 1$$ ($$x_{k+1} = \frac{1}{2}(x_k + 2/x_k)$$): $$e_1 \approx 8{,}58 \times 10^{-2}$$, $$e_2 \approx 2{,}45 \times 10^{-3}$$, $$e_3 \approx 2{,}12 \times 10^{-6}$$. Khi đó

$$
q \approx \frac{\ln(2{,}12 \times 10^{-6} / 2{,}45 \times 10^{-3})}{\ln(2{,}45 \times 10^{-3} / 8{,}58 \times 10^{-2})} = \frac{-7{,}05}{-3{,}56} \approx 1{,}98 \approx 2,
$$

xác nhận hội tụ bậc hai.
</div>

## 5. Ứng dụng

- **Thư viện hàm toán học (`libm`):** Các hàm `sin`, `cos`, `exp`, `log` trong CPU đều thu gọn đối số về một khoảng hẹp (chẳng hạn $$[-\pi/4, \pi/4]$$) rồi đánh giá một đa thức bậc cố định (Taylor hoặc minimax Chebyshev) sao cho sai số chặt cụt nhỏ hơn $$0{,}5\;\text{ulp}$$.
- **Lựa chọn thuật toán tối ưu:** Gradient Descent hội tụ tuyến tính (hàng nghìn vòng lặp khi số điều kiện lớn), BFGS hội tụ siêu tuyến tính, còn phương pháp Newton hội tụ bậc hai (vài bước khi đủ gần nghiệm) — sự khác biệt này hoàn toàn nằm ở bậc $$q$$ trong Định nghĩa 1.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản

**Bài 1.1.** Tìm bậc $$n$$ nhỏ nhất của đa thức Maclaurin cho $$\sin x$$ sao cho sai số trên toàn đoạn $$[-1, 1]$$ nhỏ hơn $$10^{-6}$$.

<details markdown="1">
<summary>Đáp án Bài 1.1</summary>

Với $$\sin x$$, $$\lvert f^{(n+1)}(\xi) \rvert \leq 1$$, nên $$\lvert R_n(x) \rvert \leq \frac{1}{(n + 1)!}$$. Ta có $$9! = 362\,880 < 10^6 < 3\,628\,800 = 10!$$. Do $$P_9(x)$$ bỏ qua số hạng bậc $$10$$ (bằng $$0$$), phần dư đầu tiên là bậc $$11$$ với cận $$\frac{1}{11!} \approx 2{,}5 \times 10^{-8} < 10^{-6}$$, còn $$P_7(x)$$ có phần dư bậc $$9$$ với cận $$\frac{1}{9!} \approx 2{,}76 \times 10^{-6} > 10^{-6}$$. Vậy $$n = 9$$ (5 số hạng lẻ).

</details>

### Bậc 2: Hiểu khái niệm

**Bài 2.1.** Xác định bậc hội tụ (tuyến tính, siêu tuyến tính hay bậc hai) của các dãy hội tụ về $$0$$ sau: (a) $$a_k = \frac{1}{k}$$; (b) $$b_k = \frac{1}{k!}$$; (c) $$c_k = 10^{-2^k}$$.

<details markdown="1">
<summary>Đáp án Bài 2.1</summary>

(a) $$a_{k+1}/a_k = k/(k+1) \to 1$$: hội tụ *dưới tuyến tính* (sublinear, rất chậm).
(b) $$b_{k+1}/b_k = 1/(k+1) \to 0$$ nhưng $$b_{k+1}/b_k^2 = k!/(k+1) \to \infty$$: **siêu tuyến tính**.
(c) $$c_{k+1}/c_k^2 = 1$$: **bậc hai** với $$\lambda = 1$$.

</details>

### Bậc 3: Phân tích và Chứng minh

**Bài 3.1.** Chứng minh công thức sai phân tiến cho đạo hàm bậc hai:

$$
f''(x_0) = \frac{f(x_0 + h) - 2f(x_0) + f(x_0 - h)}{h^2} + O(h^2)
$$

với mọi $$f \in C^4$$, và chỉ ra hệ số đứng trước $$h^2$$ trong số hạng sai số chính.

<details markdown="1">
<summary>Đáp án Bài 3.1</summary>

Khai triển Taylor bậc 4 của $$f(x_0 \pm h)$$ quanh $$x_0$$ rồi cộng hai vế: các số hạng bậc lẻ triệt tiêu, còn lại

$$
f(x_0 + h) + f(x_0 - h) = 2f(x_0) + h^2 f''(x_0) + \frac{h^4}{12} f^{(4)}(\xi).
$$

Suy ra $$\frac{f(x_0 + h) - 2f(x_0) + f(x_0 - h)}{h^2} - f''(x_0) = \frac{h^2}{12} f^{(4)}(\xi)$$, hệ số chính là $$\frac{1}{12} f^{(4)}(x_0)$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện

**Bài 4.1.** Một thuật toán A hội tụ tuyến tính với $$\lambda = 0{,}1$$ (mỗi bước tốn 1 ms), còn thuật toán B hội tụ bậc hai với $$C = 1$$ (mỗi bước tốn 20 ms). Bắt đầu từ $$e_0 = 0{,}5$$ và cần đạt $$e_k < 10^{-12}$$, thuật toán nào nhanh hơn? Điều gì thay đổi nếu $$\lambda = 0{,}9$$?

<details markdown="1">
<summary>Đáp án Bài 4.1</summary>

- Với $$\lambda = 0{,}1$$: A cần $$k \approx 12$$ bước (12 ms). B có $$e_k \leq 0{,}5^{2^k} < 10^{-12} \implies 2^k > 40 \implies k = 6$$ bước (120 ms). Vậy **A nhanh hơn 10 lần**!
- Với $$\lambda = 0{,}9$$: A cần $$k \geq \frac{\ln(0{,}5 \times 10^{12})}{\ln(1/0{,}9)} \approx 256$$ bước (256 ms), lúc này **B nhanh hơn gấp đôi** (120 ms). Bài học: bậc hội tụ chỉ quyết định khi đi kèm chi phí mỗi bước và hằng số $$\lambda$$.

</details>

### Bậc 5: Khám phá mở rộng

**Bài 5.1.** Vì sao khai triển Taylor của $$f(x) = \ln(1 + x)$$ tại $$x = 0$$ lại vô ích để tính $$\ln(3)$$, và có thể biến đổi đại số hàm $$\ln$$ như thế nào (ví dụ dùng $$\ln\frac{1 + t}{1 - t}$$) để tính $$\ln(3)$$ chỉ với chưa đầy 10 số hạng tới sai số $$10^{-10}$$?

## Tóm tắt

<div class="content-box summary-box textbook-block" markdown="1">

- Định lý Taylor với phần dư Lagrange là công cụ chính để dẫn công thức rời rạc và lập chặn sai số chặt cụt tiên nghiệm.
- Tốc độ hội tụ của dãy lặp được phân bậc bởi $$\lim e_{k+1}/e_k^q = \lambda$$: tuyến tính thêm hằng số chữ số mỗi bước, bậc hai nhân đôi số chữ số đúng mỗi bước.
- Khi so sánh hai phương pháp thực tế, luôn đặt bậc hội tụ bên cạnh chi phí mỗi bước lặp và vùng hội tụ ban đầu.

</div>
