---
layout: post
title: "Số điều kiện của bài toán và độ ổn định của thuật toán"
chapter: '01'
order: 4
lang: vi
categories:
- chapter01
lesson_type: required
excerpt: "Tổng hợp hoàn chỉnh mối quan hệ giữa tính nhạy của bài toán, ổn định xuôi, ổn định ngược và bài toán truy hồi tích phân I_n."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài này, người học có thể:

- phát biểu chính xác định nghĩa *ổn định xuôi*, *ổn định ngược* và *ổn định hỗn hợp* cho một thuật toán số;
- giải thích hiện tượng khuếch đại sai số theo hàm mũ trong các hệ thức truy hồi không ổn định (như tích phân $$I_n = \int_0^1 x^n e^{x-1}\,dx$$) và cách đảo chiều truy hồi để thu được thuật toán ổn định;
- thiết kế một bảng chẩn đoán gồm bốn bước khi kết quả số sai lệch bất thường.

</div>

## 1. Bài toán mở đầu

Cần tính dãy tích phân

$$
I_n = \int_0^1 x^n e^{x - 1}\,dx \qquad (n = 0, 1, \dots, 25).
$$

Tích phân từng phần một dòng cho ngay hệ thức truy hồi tuyệt đẹp:

$$
I_0 = 1 - \frac{1}{e}, \qquad I_n = 1 - n I_{n-1} \quad (n \geq 1).
$$

Dễ thấy $$0 < I_n < \int_0^1 x^n\,dx = \frac{1}{n + 1}$$, nên $$I_{25}$$ phải nằm trong $$(0,\, 0{,}0385)$$. Nhưng chạy vòng lặp `for n in range(1, 26): I = 1.0 - n * I` trên `float64`, giá trị nhận được ở $$n = 25$$ lại là một con số **khổng lồ và âm** (vượt quá $$-10^8$$)!

**Câu hỏi:** Không có phép chia cho 0, không có số lớn, mọi bước đều là một phép nhân và một phép trừ — vì sao dãy $$I_n$$ lại bùng nổ hoàn toàn chỉ sau 25 bước, và đảo chiều truy hồi có chữa khỏi được không?

## 2. Trực giác và Khám phá

Theo dõi sai số $$e_n = \tilde{I}_n - I_n$$ ở mỗi bước của truy hồi xuôi $$I_n = 1 - n I_{n-1}$$:

$$
e_n = -n e_{n-1} \implies \lvert e_n \rvert = n! \, \lvert e_0 \rvert.
$$

Chỉ cần giá trị khởi tạo $$I_0 = 1 - e^{-1}$$ mang sai số làm tròn ban đầu cỡ $$10^{-16}$$, sau $$25$$ bước sai số bị nhân với $$25! \approx 1{,}55 \times 10^{25}$$, phình lên thành $$10^{9}$$ — lớn hơn nghiệm thật tới $$10^{11}$$ lần!

Bây giờ hãy giải ngược công thức truy hồi theo $$I_{n-1}$$:

$$
I_{n-1} = \frac{1 - I_n}{n}.
$$

Sai số lúc này biến đổi theo quy luật ngược hẳn lại:

$$
\lvert e_{n-1} \rvert = \frac{\lvert e_n \rvert}{n}.
$$

Bắt đầu từ một giá trị đoán thô bất kỳ tại $$N = 40$$ (chẳng hạn $$\tilde{I}_{40} = 0$$, có sai số ban đầu $$\lvert e_{40} \rvert < \frac{1}{41} \approx 0{,}024$$), chỉ cần lùi 15 bước về $$n = 25$$, sai số ban đầu bị chia cho $$40 \cdot 39 \cdots 26 > 10^{22}$$, nhỏ hơn cả epsilon máy `float64`! Một công thức đại số duy nhất $$I_n + n I_{n-1} = 1$$ cho ra *hai* thuật toán: chạy xuôi là thảm họa, chạy ngược đạt chính xác tuyệt đối 16 chữ số.

## 3. Định nghĩa và Kết quả chính

<div class="textbook-definition" markdown="1">
**Định nghĩa 1 (Ổn định xuôi, ổn định ngược và ổn định hỗn hợp).** Xét bài toán $$f \colon X \to Y$$ có số điều kiện $$\kappa_f(x)$$ và thuật toán số $$\tilde{f}$$.
1. **Ổn định ngược (backward stable):** tồn tại $$\Delta x$$ với $$\lVert \Delta x \rVert / \lVert x \rVert = O(u)$$ sao cho $$\tilde{f}(x) = f(x + \Delta x)$$.
2. **Ổn định hỗn hợp (mixed stable / stable theo Trefethen–Bau):** tồn tại $$\Delta x$$ với $$\lVert \Delta x \rVert / \lVert x \rVert = O(u)$$ sao cho $$\lVert \tilde{f}(x) - f(x + \Delta x) \rVert / \lVert f(x + \Delta x) \rVert = O(u)$$.
3. **Ổn định xuôi (forward stable):** sai số xuôi của thuật toán có cùng bậc với sai số tối ưu của một thuật toán ổn định ngược, tức $$\lVert \tilde{f}(x) - f(x) \rVert / \lVert f(x) \rVert = O(\kappa_f(x)\,u)$$.
</div>

Mối quan hệ kéo theo giữa ba khái niệm là:

$$
\text{Ổn định ngược} \implies \text{Ổn định hỗn hợp} \implies \text{Ổn định xuôi}.
$$

Chiều ngược lại nói chung không đúng: một thuật toán có thể ổn định xuôi mà không ổn định ngược (chẳng hạn khi ảnh của $$f$$ nằm trên một đa tạp con mà kết quả làm tròn $$\tilde{f}(x)$$ rơi nhẹ ra ngoài ảnh của $$f$$).

<div class="textbook-theorem" markdown="1">
**Định lý 1 (Tính ổn định của hệ thức truy hồi tuyến tính bậc nhất).** Xét hệ thức truy hồi $$y_n = a_n y_{n-1} + b_n$$ với $$a_n \neq 0$$. Nếu sai số tại bước $$k$$ là $$\delta_k$$ thì ảnh hưởng của nó lên $$y_n$$ ($$n \geq k$$) là

$$
\left(\prod_{j=k+1}^n a_j\right) \delta_k.
$$

Do đó:
- Truy hồi xuôi ổn định nếu $$\left\lvert \prod_{j=k+1}^n a_j \right\rvert$$ bị chặn (hoặc không lớn hơn nhiều so với tỉ số $$\lvert y_n / y_k \rvert$$).
- Nếu $$\lvert a_n \rvert > 1$$ làm nhiễu phình to theo chiều xuôi, truy hồi ngược $$y_{n-1} = (y_n - b_n)/a_n$$ có hệ số co $$1/\lvert a_n \rvert < 1$$ nên tự triệt tiêu nhiễu.
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.** Gọi $$\tilde{y}_n = a_n \tilde{y}_{n-1} + b_n + \delta_n$$ là dãy tính trên máy với nhiễu làm tròn $$\delta_n$$ tại bước $$n$$. Đặt $$e_n = \tilde{y}_n - y_n$$, ta có $$e_n = a_n e_{n-1} + \delta_n$$. Triển khai đệ quy từ $$0$$ đến $$n$$:

$$
e_n = \sum_{k=0}^n \left(\prod_{j=k+1}^n a_j\right) \delta_k
$$

(quy ước tích rỗng bằng $$1$$). Khi đảo chiều thành $$y_{n-1} = \frac{1}{a_n} y_n - \frac{b_n}{a_n}$$, hệ số nhân sai số ở mỗi bước lùi là $$1/a_n$$, nên nhiễu ban đầu $$e_N$$ bị nén bởi thừa số $$\prod_{j=n+1}^N a_j^{-1}$$.
</div>

## 4. Ví dụ minh họa và Tính toán

<div class="textbook-example" markdown="1">
**Ví dụ 1 (Đối chiếu truy hồi xuôi và ngược cho $$I_n = \int_0^1 x^n e^{x - 1}\,dx$$).** Ta biết tích phân thỏa mãn $$0 < I_n < \frac{1}{n + 1}$$.

- *Truy hồi xuôi:* Từ $$I_0 = 1 - e^{-1} \approx 0{,}6321205588285577$$, các bước đầu ($$n \leq 10$$) vẫn còn chính xác nhiều chữ số, nhưng đến $$n = 18$$ sai số vượt quá $$10^{-1}$$, và đến $$n = 25$$ kết quả bùng nổ hoàn toàn vô nghĩa.
- *Truy hồi ngược:* Bắt đầu từ $$\tilde{I}_{35} = 0$$ (sai số đầu vào $$< 1/36 \approx 0{,}028$$), lùi 10 bước về $$n = 25$$:

$$
\lvert \tilde{I}_{25} - I_{25} \rvert \leq \frac{1}{36} \cdot \frac{25!}{35!} = \frac{25!}{36!} < 4{,}2 \times 10^{-17} < u.
$$

Chỉ tốn đúng 10 phép trừ và 10 phép chia, ta thu được $$I_{25}, I_{24}, \dots, I_0$$ chính xác trọn vẹn cả 16 chữ số trên `float64`.
</div>

<div class="textbook-example" markdown="1">
**Ví dụ 2 (Ma trận chẩn đoán bốn trường hợp).** Khi một chương trình tính số cho kết quả sai, luôn phân tích theo bảng sau trước khi sửa mã:

| Tình huống | Bài toán ($$\kappa_f$$) | Thuật toán (ổn định ngược) | Hành động đúng |
| --- | --- | --- | --- |
| Tốt + Ổn định | Nhỏ | Có | Kết quả tin cậy tới cỡ $$\kappa_f u$$ |
| Tốt + Kém ổn định | Nhỏ | Không | **Viết lại thuật toán** (nhân liên hợp, đảo truy hồi, chọn trụ) |
| Xấu + Ổn định | Lớn | Có | **Chính quy hoá / đổi mô hình** (Tikhonov, đổi cơ sở đa thức) |
| Xấu + Kém ổn định | Lớn | Không | Sửa cả mô hình lẫn thuật toán |
</div>

## 5. Ứng dụng

- **Tính hàm đặc biệt (hàm Bessel $$J_n(x)$$, đa thức Legendre):** Các hàm Bessel thỏa mãn truy hồi ba số hạng $$J_{n+1}(x) = \frac{2n}{x} J_n(x) - J_{n-1}(x)$$. Khi $$n > x$$, truy hồi xuôi không ổn định vì nghiệm tạp $$Y_n(x)$$ tăng rất nhanh; các thư viện toán học (như `scipy.special`) dùng **thuật toán Miller** — chạy truy hồi *ngược* từ $$N \gg n$$ rồi chuẩn hóa lại.
- **Bộ lọc số (IIR filters) trong xử lý tín hiệu:** Một bộ lọc đệ quy chỉ ổn định nếu mọi cực nằm trong đường tròn đơn vị $$\lvert z \rvert < 1$$; nếu có cực nằm ngoài, nhiễu lượng tử hoá sẽ khuếch đại theo hàm mũ giống hệt truy hồi xuôi của $$I_n$$.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản

**Bài 1.1.** Cho hệ thức truy hồi $$y_n = 5 y_{n-1} - 1$$ với nghiệm đúng là hằng số $$y_n = \frac{1}{4}$$ cho mọi $$n \geq 0$$. Nếu khởi tạo $$\tilde{y}_0 = 0{,}25 + 10^{-10}$$, hỏi đến $$n$$ nào thì sai số tuyệt đối vượt quá $$1$$?

<details markdown="1">
<summary>Đáp án Bài 1.1</summary>

Sai số thỏa mãn $$e_n = 5^n e_0 = 5^n \cdot 10^{-10}$$. Điều kiện $$5^n > 10^{10}$$ cho $$n > \frac{10}{\log_{10} 5} \approx 14{,}3$$, nên tại $$n = 15$$ sai số đã vượt quá $$1$$ ($$5^{15} \cdot 10^{-10} \approx 3{,}05$$).

</details>

### Bậc 2: Hiểu khái niệm

**Bài 2.1.** Xét dãy $$E_n = \int_0^1 \frac{x^n}{x + 5}\,dx$$ thỏa mãn $$E_n + 5 E_{n-1} = \frac{1}{n}$$ với $$E_0 = \ln(6/5)$$. Muốn tính $$E_{20}$$ chính xác tới 12 chữ số, nên dùng truy hồi xuôi hay truy hồi ngược? Giải thích.

<details markdown="1">
<summary>Đáp án Bài 2.1</summary>

Nên dùng **truy hồi ngược** $$E_{n-1} = \frac{1}{5}\left(\frac{1}{n} - E_n\right)$$. Truy hồi xuôi nhân sai số với $$-5$$ mỗi bước (sau 20 bước khuếch đại $$5^{20} \approx 9{,}5 \times 10^{13}$$ lần), trong khi truy hồi ngược chia sai số cho $$5$$ mỗi bước.

</details>

### Bậc 3: Phân tích và Chứng minh

**Bài 3.1.** Trong Bài 2.1, chứng minh $$\frac{1}{6(n + 1)} \leq E_n \leq \frac{1}{5(n + 1)}$$. Nếu bắt đầu truy hồi ngược từ $$\tilde{E}_N = 0$$, tìm $$N$$ nhỏ nhất để bảo đảm $$\lvert \tilde{E}_{20} - E_{20} \rvert < 10^{-12}$$.

<details markdown="1">
<summary>Đáp án Bài 3.1</summary>

Vì $$5 \leq x + 5 \leq 6$$ trên $$[0, 1]$$, tích phân $$\int_0^1 x^n\,dx = \frac{1}{n + 1}$$ cho ngay $$\frac{1}{6(n + 1)} \leq E_n \leq \frac{1}{5(n + 1)}$$. Khi bắt đầu từ $$\tilde{E}_N = 0$$, sai số ban đầu $$\lvert e_N \rvert \leq \frac{1}{5(N + 1)}$$, và sau $$N - 20$$ bước lùi:

$$
\lvert e_{20} \rvert \leq \frac{1}{5^{N - 20} \cdot 5(N + 1)}.
$$

Với $$N = 35$$: $$\frac{1}{5^{16} \cdot 36} \approx 1{,}82 \times 10^{-13} < 10^{-12}$$ (với $$N = 34$$ được $$9{,}36 \times 10^{-13} < 10^{-12}$$). Vậy $$N = 34$$ đã đủ.

</details>

### Bậc 4: So sánh và Tư duy phản biện

**Bài 4.1.** Có người cho rằng *"Một thuật toán ổn định ngược luôn cho sai số tương đối cỡ $$10^{-16}$$ trên `float64`."* Phát biểu này đúng hay sai? Minh họa bằng một ví dụ cụ thể.

<details markdown="1">
<summary>Đáp án Bài 4.1</summary>

**Sai.** Ổn định ngược chỉ bảo đảm sai số *ngược* cỡ $$10^{-16}$$; sai số *xuôi* vẫn bị nhân thêm số điều kiện $$\kappa_f(x)$$. Giải hệ $$H_{10} x = b$$ bằng phân rã LU có chọn trụ là thuật toán ổn định ngược, nhưng vì $$\kappa_2(H_{10}) \approx 1{,}6 \times 10^{13}$$ nên sai số xuôi của nghiệm vẫn ở cỡ $$10^{-3}$$.

</details>

### Bậc 5: Khám phá mở rộng

**Bài 5.1.** Hãy cài đặt thuật toán Miller (truy hồi ngược rồi chuẩn hóa bằng đồng nhất thức $$J_0(x) + 2\sum_{k=1}^{\infty} J_{2k}(x) = 1$$) để tính $$J_0(1), J_1(1), \dots, J_{15}(1)$$ bằng Python và so sánh sai số với `scipy.special.jv` cũng như với truy hồi xuôi từ $$J_0(1), J_1(1)$$.

## Tóm tắt

<div class="content-box summary-box textbook-block" markdown="1">

- Chuỗi kéo theo chuẩn trong phân tích số: **ổn định ngược $$\implies$$ ổn định hỗn hợp $$\implies$$ ổn định xuôi**, gắn chặt với định lý $$\text{sai số xuôi} \lesssim \kappa_f \cdot \text{sai số ngược}$$.
- Hệ thức truy hồi có hệ số khuếch đại $$\lvert a_n \rvert > 1$$ sẽ nổ sai số theo chiều xuôi nhưng lại nén sai số theo hàm mũ khi chạy ngược.
- Khi kết quả số bị sai, luôn tách bạch hai nguyên nhân: bài toán điều kiện xấu (cần đổi mô hình/chính quy hoá) hay thuật toán không ổn định (cần đổi công thức/hướng tính).

</div>
