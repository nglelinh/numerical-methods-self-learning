---
layout: post
title: "Lặp điểm bất động và định lý ánh xạ co"
chapter: '02'
order: 2
lang: vi
categories:
- chapter02
lesson_type: required
excerpt: "Biến phương trình f(x) = 0 thành x = g(x), điều kiện hội tụ |g'(x)| < 1, định lý điểm bất động Banach và lý do cùng một phương trình có cách lặp hội tụ, cách lặp phân kỳ."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài này, người học có thể:

- chuyển đổi một phương trình $$f(x) = 0$$ thành nhiều dạng điểm bất động $$x = g(x)$$ khác nhau và chọn dạng có $$\lvert g'(x^*) \rvert < 1$$;
- phát biểu và chứng minh định lý điểm bất động Banach trên đoạn đóng $$[a, b]$$ cùng chặn sai số tiên nghiệm và hậu nghiệm;
- xác định tốc độ hội tụ tuyến tính (hoặc bậc hai khi $$g'(x^*) = 0$$) của dãy lặp điểm bất động.

</div>

## 1. Bài toán mở đầu

Cầm máy tính bỏ túi (đặt ở chế độ radian), nhập số `0.5` rồi bấm liên tiếp phím `cos`:

$$
0{,}5 \to 0{,}87758 \to 0{,}63901 \to 0{,}80269 \to 0{,}69478 \to \cdots \to 0{,}73908513\ldots
$$

Dãy số dao động xoắn ốc vào đúng nghiệm duy nhất của phương trình $$\cos x = x$$ (thường gọi là *số Dottie*).

Bây giờ thử làm điều tương tự với phương trình $$x^3 - x - 2 = 0$$ (có nghiệm $$x^* \approx 1{,}5214$$). Ta viết lại thành $$x = g_1(x) = x^3 - 2$$ và bắt đầu từ $$x_0 = 1{,}5$$:

$$
1{,}5 \to 1{,}375 \to 0{,}5996 \to -1{,}7844 \to -7{,}682 \to -455{,}3 \to \cdots
$$

Dãy nổ tung ngay lập tức! Nhưng nếu viết lại chính phương trình đó dưới dạng $$x = g_2(x) = (x + 2)^{1/3}$$, bắt đầu từ $$x_0 = 1{,}5$$, dãy hội tụ êm ru về $$1{,}5213797\ldots$$.

**Câu hỏi:** Điều kiện toán học nào quyết định dãy lặp $$x_{k+1} = g(x_k)$$ hút về điểm bất động $$x^*$$ hay đẩy văng ra xa?

## 2. Trực giác và Khám phá

Vẽ đồ thị $$y = g(x)$$ cùng đường phân giác $$y = x$$ (biểu đồ mạng nhện — cobweb plot). Bước lặp $$x_{k+1} = g(x_k)$$ tương ứng với việc đi thẳng đứng lên đường cong $$y = g(x)$$, rồi đi ngang sang đường $$y = x$$.

Gần điểm bất động $$x^* = g(x^*)$$, theo định lý giá trị trung bình:

$$
x_{k+1} - x^* = g(x_k) - g(x^*) = g'(\xi_k)(x_k - x^*).
$$

Độ dốc $$\lvert g'(x^*) \rvert$$ đóng vai trò hệ số co giãn sai số ở mỗi bước:
- Nếu $$\lvert g'(x^*) \rvert < 1$$, khoảng cách tới nghiệm co lại theo cấp số nhân với công bội $$\lambda = \lvert g'(x^*) \rvert$$. Với $$g_2(x) = (x + 2)^{1/3}$$, ta có $$g_2'(1{,}5214) \approx 0{,}144 < 1$$ nên sai số giảm gần 7 lần mỗi bước.
- Nếu $$\lvert g'(x^*) \rvert > 1$$, mọi nhiễu nhỏ đều bị phóng đại. Với $$g_1(x) = x^3 - 2$$, ta có $$g_1'(1{,}5214) \approx 5{,}94 > 1$$ nên $$x^*$$ là điểm bất động đẩy (repelling).
- Đặc biệt, nếu $$g'(x^*) = 0$$ thì số hạng bậc nhất biến mất và hội tụ nhảy vọt lên **bậc hai** — đó chính là bí mật đằng sau phương pháp Newton ở bài sau.

## 3. Định nghĩa và Kết quả chính

<div class="textbook-definition" markdown="1">
**Định nghĩa 1 (Ánh xạ co — Contraction mapping).** Hàm $$g \colon [a, b] \to \mathbb{R}$$ được gọi là *ánh xạ co* trên $$[a, b]$$ với hằng số co $$L \in [0, 1)$$ nếu:
1. $$g([a, b]) \subseteq [a, b]$$ (bảo toàn miền);
2. $$\lvert g(x) - g(y) \rvert \leq L \lvert x - y \rvert$$ với mọi $$x, y \in [a, b]$$.
</div>

<div class="textbook-theorem" markdown="1">
**Định lý 1 (Định lý điểm bất động Banach trên $$[a, b]$$).** Nếu $$g \colon [a, b] \to [a, b]$$ là ánh xạ co với hằng số $$L \in [0, 1)$$, thì:
1. $$g$$ có **duy nhất** một điểm bất động $$x^* \in [a, b]$$;
2. với mọi điểm xuất phát $$x_0 \in [a, b]$$, dãy $$x_{k+1} = g(x_k)$$ hội tụ về $$x^*$$;
3. sai số thỏa mãn cả chặn tiên nghiệm lẫn chặn hậu nghiệm:

$$
\lvert x_k - x^* \rvert \leq \frac{L^k}{1 - L} \lvert x_1 - x_0 \rvert, \qquad \lvert x_k - x^* \rvert \leq \frac{L}{1 - L} \lvert x_k - x_{k-1} \rvert.
$$
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.**
*Tính duy nhất:* Nếu $$x^*, y^*$$ đều là điểm bất động thì $$\lvert x^* - y^* \rvert = \lvert g(x^*) - g(y^*) \rvert \leq L \lvert x^* - y^* \rvert$$. Do $$L < 1$$ nên $$x^* = y^*$$.

*Tính Cauchy và tồn tại:* Bằng quy nạp, $$\lvert x_{m+1} - x_m \rvert \leq L^m \lvert x_1 - x_0 \rvert$$. Với mọi $$n > k$$, bất đẳng thức tam giác cho

$$
\lvert x_n - x_k \rvert \leq \sum_{m=k}^{n-1} \lvert x_{m+1} - x_m \rvert \leq \left(\sum_{m=k}^{n-1} L^m\right) \lvert x_1 - x_0 \rvert \leq \frac{L^k}{1 - L} \lvert x_1 - x_0 \rvert.
$$

Vì $$L^k \to 0$$, $$(x_k)$$ là dãy Cauchy trên đoạn đóng $$[a, b]$$ nên hội tụ về $$x^* \in [a, b]$$. Do $$g$$ liên tục, $$x^* = \lim x_{k+1} = \lim g(x_k) = g(x^*)$$. Cho $$n \to \infty$$ trong bất đẳng thức trên ta thu được chặn tiên nghiệm. Thay $$x_0$$ bằng $$x_{k-1}$$ (dịch chỉ số đi $$k - 1$$ bước) cho ngay chặn hậu nghiệm $$\lvert x_k - x^* \rvert \leq \frac{L}{1 - L}\lvert x_k - x_{k-1} \rvert$$.
</div>

Trong thực hành, điều kiện đủ dễ kiểm tra nhất là $$g \in C^1[a, b]$$, $$g([a, b]) \subseteq [a, b]$$ và $$\max_{x \in [a, b]} \lvert g'(x) \rvert \leq L < 1$$.

## 4. Ví dụ minh họa và Tính toán

<div class="textbook-example" markdown="1">
**Ví dụ 1 (Kiểm chứng định lý Banach cho $$x = \cos x$$).** Xét $$g(x) = \cos x$$ trên đoạn $$[0, 1]$$.
- Vì $$\cos x$$ giảm trên $$[0, 1]$$, $$g([0, 1]) = [\cos 1, 1] \approx [0{,}5403, 1] \subseteq [0, 1]$$.
- $$\lvert g'(x) \rvert = \lvert -\sin x \rvert \leq \sin 1 \approx 0{,}8415 = L < 1$$ trên $$[0, 1]$$.

Vậy $$g$$ là ánh xạ co trên $$[0, 1]$$, bảo đảm tồn tại duy nhất nghiệm $$x^* \approx 0{,}73908513$$. Xuất phát từ $$x_0 = 0{,}5$$:

| Bước $$k$$ | $$x_k$$ | Sai số thật $$\lvert x_k - x^* \rvert$$ | Tỉ số $$e_k / e_{k-1}$$ |
| --- | --- | --- | --- |
| 1 | $$0{,}87758256$$ | $$1{,}385 \times 10^{-1}$$ | — |
| 2 | $$0{,}63901249$$ | $$1{,}001 \times 10^{-1}$$ | $$0{,}723$$ |
| 3 | $$0{,}80268510$$ | $$6{,}360 \times 10^{-2}$$ | $$0{,}635$$ |
| 4 | $$0{,}69477803$$ | $$4{,}431 \times 10^{-2}$$ | $$0{,}697$$ |
| 5 | $$0{,}76819583$$ | $$2{,}911 \times 10^{-2}$$ | $$0{,}657$$ |
| 6 | $$0{,}71916545$$ | $$1{,}992 \times 10^{-2}$$ | $$0{,}684$$ |
| 7 | $$0{,}75235576$$ | $$1{,}327 \times 10^{-2}$$ | $$0{,}666$$ |

Tỉ số $$e_k / e_{k-1}$$ tiến sát về $$\lvert g'(x^*) \rvert = \sin(0{,}739085) \approx 0{,}6736$$.
</div>

<div class="textbook-example" markdown="1">
**Ví dụ 2 (Khi $$g'(x^*) = 0$$ — tăng tốc lên bậc hai).** Xét bài toán tìm $$\sqrt{2}$$ bằng công thức Babylon $$g(x) = \frac{1}{2}\left(x + \frac{2}{x}\right)$$. Đạo hàm là

$$
g'(x) = \frac{1}{2}\left(1 - \frac{2}{x^2}\right) \implies g'(\sqrt{2}) = 0.
$$

Khai triển Taylor quanh $$\sqrt{2}$$ cho $$x_{k+1} - \sqrt{2} = \frac{g''(\xi_k)}{2}(x_k - \sqrt{2})^2 = \frac{1}{2\sqrt{2}}(x_k - \sqrt{2})^2 + O((x_k - \sqrt{2})^3)$$ — hội tụ bậc hai!
</div>

## 5. Ứng dụng

- **PageRank của Google:** Vectơ xếp hạng trang web là điểm bất động của ánh xạ co $$p = \alpha P^T p + (1 - \alpha) v$$ với hệ số suy giảm $$\alpha = 0{,}85 < 1$$ (hằng số co đúng bằng $$0{,}85$$ trong chuẩn $$\ell_1$$), bảo đảm lặp lũy thừa luôn hội tụ duy nhất.
- **Quy hoạch động và học tăng cường (Bellman operator):** Toán tử tối ưu Bellman $$T$$ là ánh xạ co trong chuẩn $$\ell_\infty$$ với hằng số co là hệ số chiết khấu $$\gamma \in (0, 1)$$, nên thuật toán *Value Iteration* $$V_{k+1} = T V_k$$ chắc chắn hội tụ về hàm giá trị tối ưu $$V^*$$.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản

**Bài 1.1.** Cho phương trình $$x^3 + 4x^2 - 10 = 0$$ có nghiệm duy nhất $$x^* \in [1, 2]$$. Kiểm tra điều kiện $$\lvert g'(x^*) \rvert < 1$$ cho hai dạng lặp: (a) $$g_1(x) = \frac{1}{2}\sqrt{10 - x^3}$$; (b) $$g_2(x) = \sqrt{\frac{10}{4 + x}}$$. Dạng nào hội tụ nhanh hơn?

<details markdown="1">
<summary>Đáp án Bài 1.1</summary>

Nghiệm đúng $$x^* \approx 1{,}36523$$. (a) $$\lvert g_1'(x^*) \rvert = \frac{3(x^*)^2}{4\sqrt{10 - (x^*)^3}} \approx 0{,}512 < 1$$. (b) $$\lvert g_2'(x^*) \rvert = \frac{\sqrt{10}}{2(4 + x^*)^{3/2}} \approx 0{,}128 < 1$$. Cả hai đều hội tụ nhưng $$g_2$$ nhanh hơn gần 4 lần mỗi bước ($$\ln(1/0{,}128) \approx 2{,}06$$ so với $$\ln(1/0{,}512) \approx 0{,}67$$).

</details>

### Bậc 2: Hiểu khái niệm

**Bài 2.1.** Dựa vào chặn hậu nghiệm $$\lvert x_k - x^* \rvert \leq \frac{L}{1 - L}\lvert x_k - x_{k-1} \rvert$$, giải thích vì sao điều kiện dừng $$\lvert x_k - x_{k-1} \rvert < 10^{-6}$$ có thể rất nguy hiểm nếu $$L = 0{,}999$$.

<details markdown="1">
<summary>Đáp án Bài 2.1</summary>

Khi $$L = 0{,}999$$, hệ số $$\frac{L}{1 - L} = 999 \approx 10^3$$: hai bước liên tiếp chỉ cách nhau $$10^{-6}$$ nhưng điểm lặp hiện tại vẫn có thể cách nghiệm đúng tới $$10^{-3}$$ (mất 3 chữ số chính xác).

</details>

### Bậc 3: Phân tích và Chứng minh

**Bài 3.1.** Giả sử $$g \in C^p$$ quanh điểm bất động $$x^*$$ thỏa mãn $$g'(x^*) = g''(x^*) = \cdots = g^{(p-1)}(x^*) = 0$$ và $$g^{(p)}(x^*) \neq 0$$. Chứng minh rằng với $$x_0$$ đủ gần $$x^*$$, dãy lặp $$x_{k+1} = g(x_k)$$ hội tụ với bậc đúng bằng $$p$$ và tìm hằng số sai số tiệm cận $$\lambda$$.

<details markdown="1">
<summary>Đáp án Bài 3.1</summary>

Khai triển Taylor của $$g(x_k)$$ quanh $$x^*$$:

$$
x_{k+1} - x^* = g(x_k) - g(x^*) = \frac{g^{(p)}(\xi_k)}{p!}(x_k - x^*)^p.
$$

Chia hai vế cho $$\lvert x_k - x^* \rvert^p$$ và lấy giới hạn $$k \to \infty$$ (khi đó $$\xi_k \to x^*$$) cho $$\lim \frac{e_{k+1}}{e_k^p} = \frac{\lvert g^{(p)}(x^*) \rvert}{p!} > 0$$, tức hội tụ bậc $$p$$ với $$\lambda = \frac{\lvert g^{(p)}(x^*) \rvert}{p!}$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện

**Bài 4.1.** Điều kiện $$g([a, b]) \subseteq [a, b]$$ trong Định lý 1 có thể bỏ đi nếu chỉ giữ $$\lvert g'(x) \rvert \leq L < 1$$ trên $$[a, b]$$ không? Đưa ra phản ví dụ.

<details markdown="1">
<summary>Đáp án Bài 4.1</summary>

Không thể bỏ. Xét $$g(x) = \frac{1}{2}x + 10$$ trên $$[0, 1]$$: $$\lvert g'(x) \rvert = 0{,}5 < 1$$ nhưng $$g([0, 1]) = [10, 10{,}5]$$ nằm hoàn toàn ngoài $$[0, 1]$$ và không có điểm bất động nào trong $$[0, 1]$$ (điểm bất động thực sự nằm ở $$x^* = 20$$).

</details>

### Bậc 5: Khám phá mở rộng

**Bài 5.1.** Tìm hiểu **phương pháp tăng tốc Aitken $$\Delta^2$$** (và thuật toán Steffensen) biến một dãy lặp điểm bất động hội tụ tuyến tính thành hội tụ bậc hai chỉ bằng cách ngoại suy ba phần tử liên tiếp $$x_k, x_{k+1}, x_{k+2}$$. Thử áp dụng lên $$x_{k+1} = \cos(x_k)$$ và đếm số bước giảm đi để đạt $$10^{-14}$$.

## Tóm tắt

<div class="content-box summary-box textbook-block" markdown="1">

- Lặp điểm bất động $$x_{k+1} = g(x_k)$$ hội tụ địa phương nếu $$\lvert g'(x^*) \rvert < 1$$ (hệ số co càng nhỏ hội tụ càng nhanh) và đạt bậc hai khi $$g'(x^*) = 0$$.
- Định lý Banach trên $$[a, b]$$ cho đồng thời sự tồn tại duy nhất, hội tụ từ mọi $$x_0 \in [a, b]$$ và hai chặn sai số tiên nghiệm/hậu nghiệm.
- Khi $$L$$ tiến gần $$1$$, khoảng cách $$\lvert x_k - x_{k-1} \rvert$$ nhỏ không bảo đảm sai số thật nhỏ do hệ số khuếch đại $$\frac{L}{1 - L}$$.

</div>
