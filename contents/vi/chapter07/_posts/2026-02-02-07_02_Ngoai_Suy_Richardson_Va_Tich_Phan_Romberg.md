---
layout: post
title: "Ngoại suy Richardson và tích phân Romberg"
chapter: '07'
order: 2
lang: vi
categories:
- chapter07
lesson_type: required
excerpt: "Kỹ thuật nâng bậc hội tụ bằng ngoại suy Richardson từ khai triển tiệm cận sai số, công thức Euler–Maclaurin và thuật toán tích phân Romberg."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Thiết lập công thức ngoại suy Richardson để khử số hạng sai số chủ đạo $$c_p h^p$$ từ hai ước lượng ở bước $$h$$ và $$h/2$$.
- Lặp lại ngoại suy Richardson thành một bảng tam giác nâng bậc hội tụ liên tiếp cho đạo hàm số và tích phân số.
- Phát biểu vai trò của khai triển Euler–Maclaurin trong việc giải thích vì sao quy tắc hình thang ghép chỉ chứa lũy thừa chẵn của $$h$$.
- Cài đặt và thực hành thuật toán tích phân Romberg cùng tiêu chuẩn nhận biết khi nào hàm không đủ trơn để Romberg hoạt động hiệu quả.

</div>

## 1. Bài toán mở đầu

Giả sử bạn tính gần đúng tích phân $$I = \int_0^1 e^x \, dx = e - 1 \approx 1.718281828459$$ bằng quy tắc hình thang ghép. Với $$m = 2$$ khoảng ($$h = 1/2$$), ta được $$T(h) \approx 1.75393109$$ (sai số $$3.56 \times 10^{-2}$$). Chia đôi bước lưới thành $$m = 4$$ khoảng ($$h/2 = 1/4$$), ta được $$T(h/2) \approx 1.72722190$$ (sai số $$8.94 \times 10^{-3}$$).

Nhìn kỹ tỷ số hai sai số: $$3.56 \times 10^{-2} / 8.94 \times 10^{-3} \approx 3.98 \approx 4$$. Điều đó không ngẫu nhiên: sai số của quy tắc hình thang giảm gần đúng 4 lần khi bước $$h$$ giảm một nửa. Vậy thay vì chia nhỏ lưới thêm hàng trăm lần nữa, liệu ta có thể kết hợp ngay hai con số $$1.75393109$$ và $$1.72722190$$ vừa tính được để "đoán" phần sai số còn lại và khử nó đi không?

Hãy thử tính tổ hợp đơn giản:

$$R = \frac{4 T(h/2) - T(h)}{3} = \frac{4(1.72722190) - 1.75393109}{3} \approx 1.71831884.$$

Chỉ bằng một phép nhân và một phép trừ, sai số lập tức tụt từ $$8.94 \times 10^{-3}$$ xuống còn $$3.70 \times 10^{-5}$$—tăng độ chính xác lên hơn 240 lần mà không cần đánh giá thêm bất kỳ điểm hàm nào! Đó chính là ý tưởng cốt lõi của **ngoại suy Richardson** (Richardson extrapolation), và khi lặp lại nhiều tầng cho quy tắc hình thang, ta thu được **tích phân Romberg**.

## 2. Trực giác và khám phá

Ngoại suy Richardson hoạt động như một chiếc "lọc tầng" cho sai số. Giả sử một thuật toán số phụ thuộc bước lưới $$h$$ tạo ra ước lượng $$A(h)$$ có dạng khai triển tiệm cận theo lũy thừa của $$h$$:

$$A(h) = I + c_1 h^p + c_2 h^q + c_3 h^r + \dots, \qquad 0 < p < q < r < \dots,$$

trong đó ta biết trước các số mũ $$p, q, r$$ từ lý thuyết nhưng **không cần biết** các hằng số $$c_1, c_2, c_3$$ (vốn chứa đạo hàm bậc cao chưa biết của hàm $$f$$). Nếu tính thêm $$A(h/2)$$, số hạng đầu tiên giảm đi đúng $$2^p$$ lần thành $$c_1 (h/2)^p = 2^{-p} c_1 h^p$$. Do đó, lấy $$2^p A(h/2) - A(h)$$ sẽ triệt tiêu hoàn toàn ẩn số $$c_1 h^p$$; chia cho $$2^p - 1$$ để chuẩn hóa hệ số của $$I$$ về 1, ta thu được một ước lượng mới có sai số bắt đầu từ $$O(h^q)$$.

Điểm thú vị là phép kết hợp tuyến tính đó bảo toàn cấu trúc khai triển lũy thừa của các số hạng còn lại. Vì vậy ta có thể áp dụng cùng một thủ thuật lên cột ước lượng mới để khử tiếp $$O(h^q)$$, rồi $$O(h^r)$$, tạo thành một bảng tam giác có tốc độ hội tụ siêu tuyến tính (thậm chí gần như hàm mũ đối với hàm giải tích).

## 3. Định nghĩa hình thức và kết quả chính

**Định lý 3.1 (Ngoại suy Richardson tổng quát).** Giả sử đại lượng xấp xỉ $$A(h)$$ thỏa mãn khai triển tiệm cận

$$A(h) = I + c_1 h^{p_1} + c_2 h^{p_2} + O(h^{p_3}), \qquad 0 < p_1 < p_2 < p_3,$$

với các hằng số $$c_1, c_2$$ độc lập với $$h$$. Khi đó, với tỷ số thu bước $$r > 1$$ (thường chọn $$r = 2$$), tổ hợp

$$A_1(h) = \frac{r^{p_1} A(h/r) - A(h)}{r^{p_1} - 1}$$

thỏa mãn $$A_1(h) = I + \tilde{c}_2 h^{p_2} + O(h^{p_3})$$, trong đó $$\tilde{c}_2 = c_2 \frac{r^{p_1 - p_2} - 1}{r^{p_1} - 1}$$.

*Chứng minh.* Thay khai triển của $$A(h/r)$$ và $$A(h)$$ vào tử số:

$$r^{p_1} A(h/r) - A(h) = (r^{p_1} - 1) I + c_1 (r^{p_1} r^{-p_1} - 1) h^{p_1} + c_2 (r^{p_1 - p_2} - 1) h^{p_2} + O(h^{p_3}).$$

Hệ số của $$h^{p_1}$$ bằng đúng $$0$$. Chia hai vế cho $$r^{p_1} - 1$$ cho điều phải chứng minh.

**Định lý 3.2 (Công thức khai triển Euler–Maclaurin).** Cho $$f \in C^{2k+2}[a, b]$$ và quy tắc hình thang ghép $$T(h)$$ với $$m$$ khoảng đều, $$h = (b-a)/m$$. Khi đó:

$$T(h) = \int_a^b f(x) \, dx + \sum_{j=1}^{k} \frac{B_{2j}}{(2j)!} \left[f^{(2j-1)}(b) - f^{(2j-1)}(a)\right] h^{2j} + O(h^{2k+2}),$$

trong đó $$B_{2j}$$ là các số Bernoulli ($$B_2 = 1/6, B_4 = -1/30, B_6 = 1/42, \dots$$).

Điều quan trọng nhất của Định lý 3.2 là khai triển sai số của $$T(h)$$ **chỉ chứa các lũy thừa chẵn** $$h^2, h^4, h^6, \dots$$. Nhờ vậy, mỗi tầng ngoại suy Richardson nhân bậc chính xác thêm 2 (từ $$O(h^2)$$ lên $$O(h^4)$$, rồi $$O(h^6), O(h^8), \dots$$).

**Định nghĩa 3.3 (Bảng tích phân Romberg).** Với $$n = 0, 1, 2, \dots$$, đặt $$h_n = (b-a)/2^n$$ và ký hiệu cột đầu tiên là các giá trị hình thang ghép $$R_{n, 0} = T(h_n)$$. Các cột tiếp theo được tính đệ quy theo công thức ngoại suy Richardson cho lũy thừa chẵn $$h^{2k}$$:

$$R_{n, k} = R_{n, k-1} + \frac{R_{n, k-1} - R_{n-1, k-1}}{4^k - 1}, \qquad 1 \le k \le n.$$

Đáng chú ý là ta không cần tính lại toàn bộ các giá trị hàm khi chuyển từ $$R_{n-1, 0}$$ sang $$R_{n, 0}$$: các nút cũ được tái sử dụng hoàn toàn, chỉ cần cộng thêm trung điểm của các khoảng con cũ:

$$R_{n, 0} = \frac{1}{2} R_{n-1, 0} + h_n \sum_{j=1}^{2^{n-1}} f\left(a + (2j - 1) h_n\right).$$

Nhờ quy tắc tái sử dụng nút, tính đến dòng thứ $$n$$ chỉ tốn tổng cộng $$2^n + 1$$ lần đánh giá hàm $$f$$.

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Bảng Romberg đầy đủ cho $$\int_0^1 e^x \, dx = e - 1 \approx 1.718281828459$$).** Ta tính cột đầu $$R_{n,0}$$ với $$m = 1, 2, 4, 8$$ khoảng ($$n = 0, 1, 2, 3$$):

- $$R_{0,0} = \frac{1}{2}(e^0 + e^1) = 1.859140914230$$
- $$R_{1,0} = \frac{1}{2} R_{0,0} + \frac{1}{2} e^{0.5} = 1.753931092465$$
- $$R_{2,0} = \frac{1}{2} R_{1,0} + \frac{1}{4}(e^{0.25} + e^{0.75}) = 1.727221904558$$
- $$R_{3,0} = \frac{1}{2} R_{2,0} + \frac{1}{8}(e^{0.125} + e^{0.375} + e^{0.625} + e^{0.875}) = 1.720518592164$$

Từ đó điền các cột ngoại suy bằng hệ số chia $$4^1 - 1 = 3$$, $$4^2 - 1 = 15$$, $$4^3 - 1 = 63$$:

| $$n$$ | $$m = 2^n$$ | $$R_{n,0}$$ ($$O(h^2)$$) | $$R_{n,1}$$ ($$O(h^4)$$) | $$R_{n,2}$$ ($$O(h^6)$$) | $$R_{n,3}$$ ($$O(h^8)$$) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 0 | 1 | $$1.8591409142$$ | | | |
| 1 | 2 | $$1.7539310925$$ | $$1.7188611519$$ | | |
| 2 | 4 | $$1.7272219046$$ | $$1.7183188419$$ | $$1.7182826879$$ | |
| 3 | 8 | $$1.7205185922$$ | $$1.7182841547$$ | $$1.7182818422$$ | $$1.7182818288$$ |

Hãy kiểm tra sai số trên đường chéo chính:
- $$\lvert R_{0,0} - I \rvert = 1.41 \times 10^{-1}$$
- $$\lvert R_{1,1} - I \rvert = 5.79 \times 10^{-4}$$ (chính là quy tắc Simpson ghép $$m = 2$$!)
- $$\lvert R_{2,2} - I \rvert = 8.59 \times 10^{-7}$$ (chính là quy tắc Boole ghép!)
- $$\lvert R_{3,3} - I \rvert = 3.2 \times 10^{-10}$$ — đạt 9 chữ số đúng chỉ với 9 điểm đánh giá hàm $$f$$!

**Ví dụ 4.2 (Ngoại suy Richardson cho đạo hàm số).** Với sai phân trung tâm $$D_0(h) = f'(x) + c_2 h^2 + c_4 h^4 + \dots$$, một bước ngoại suy Richardson cho

$$D_1(h) = \frac{4 D_0(h/2) - D_0(h)}{3} = f'(x) + O(h^4).$$

Khác với tích phân, khi áp dụng ngoại suy cho đạo hàm ta phải dừng sớm trước khi $$h$$ nhỏ tới vùng nhiễu làm tròn, vì hệ số ngoại suy khuếch đại nhẹ nhiễu dấu phẩy động.

**Ví dụ 4.3 (Khi nào Romberg thất bại?).** Xét $$\int_0^1 \sqrt{x} \, dx = 2/3$$. Đạo hàm $$f'(x) = \frac{1}{2\sqrt{x}}$$ tiến tới vô cùng tại $$x = 0$$, nên điều kiện $$f \in C^{2k+2}[0, 1]$$ của định lý Euler–Maclaurin bị vi phạm. Khai triển sai số của $$T(h)$$ xuất hiện số hạng phân số $$O(h^{3/2})$$ thay vì $$O(h^2)$$, khiến bảng Romberg với hệ số $$4^k - 1$$ không khử được sai số chủ đạo và hội tụ rất chậm.

## 5. Ứng dụng thực tế

- **Tích phân hàm tuần hoàn trơn (Phép cầu phương hình thang tuần hoàn):** Công thức Euler–Maclaurin cho thấy một hệ quả bất ngờ: nếu $$f$$ là hàm tuần hoàn trơn trên $$[a, b]$$ sao cho $$f^{(2j-1)}(b) = f^{(2j-1)}(a)$$ với mọi $$j$$, mọi số hạng lũy thừa $$h^{2j}$$ trong sai số đều **triệt tiêu đồng nhất**! Khi đó quy tắc hình thang thuần túy hội tụ nhanh hơn bất kỳ lũy thừa nào của $$h$$ (hội tụ phổ — spectral accuracy), là nền tảng của biến đổi Fourier rời rạc và phương pháp tích phân biên (boundary element methods).
- **Phương pháp Bulirsch–Stoer cho bài toán ODE:** Thay vì ngoại suy tích phân, thuật toán Bulirsch–Stoer áp dụng ngoại suy Richardson (hoặc ngoại suy hữu tỷ) cho phương pháp điểm giữa biến đổi trong giải phương trình vi phân thường, đạt độ chính xác rất cao trong cơ học thiên thể.
- **Định giá tài sản và kiểm chứng hội tụ lưới trong CFD:** Trong mô phỏng động lực học chất lưu (CFD), kỹ sư chạy mô phỏng trên 2–3 mức lưới tinh dần ($$h, h/2, h/4$$) và dùng ngoại suy Richardson để ước lượng nghiệm giới hạn lưới vô hạn (Grid Convergence Index — GCI).

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Một bước ngoại suy).** Một phương pháp hội tụ bậc $$p = 1$$ cho các ước lượng $$A(h) = 2.40$$ và $$A(h/2) = 2.25$$. Hãy tính ước lượng ngoại suy Richardson $$A_1(h)$$. Nếu phương pháp thực chất hội tụ bậc $$p = 2$$, kết quả ngoại suy sẽ là bao nhiêu?

<details markdown="1">
<summary>Lời giải gợi ý</summary>

- Với $$p = 1$$: $$A_1 = \frac{2^1(2.25) - 2.40}{2^1 - 1} = 4.50 - 2.40 = 2.10$$.
- Với $$p = 2$$: $$A_1 = \frac{2^2(2.25) - 2.40}{2^2 - 1} = \frac{9.00 - 2.40}{3} = 2.20$$.

</details>

**Bài tập 2 (Bậc 2 — Liên hệ giữa $$R_{n,1}$$ và quy tắc Simpson).** Chứng minh bằng đại số trực tiếp rằng đối với mọi hàm $$f$$, phần tử $$R_{1,1} = \frac{4 R_{1,0} - R_{0,0}}{3}$$ trùng khớp chính xác với quy tắc Simpson đơn trên $$[a, b]$$:

$$S(a, b) = \frac{b-a}{6}\left[f(a) + 4 f\left(\frac{a+b}{2}\right) + f(b)\right].$$

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Đặt $$m = (a+b)/2$$ và $$H = b - a$$. Ta có $$R_{0,0} = \frac{H}{2}[f(a) + f(b)]$$ và $$R_{1,0} = \frac{H}{4}[f(a) + 2f(m) + f(b)]$$. Do đó:

$$\frac{4 R_{1,0} - R_{0,0}}{3} = \frac{H[f(a) + 2f(m) + f(b)] - \frac{H}{2}[f(a) + f(b)]}{3} = \frac{H}{6}[f(a) + 4f(m) + f(b)].$$

</details>

**Bài tập 3 (Bậc 3 — Ước lượng thực nghiệm bậc hội tụ $$p$$).** Giả sử ta chưa biết bậc hội tụ $$p$$ của một thuật toán có dạng $$A(h) = I + c h^p + O(h^{p+1})$$, nhưng ta đã tính được ba giá trị $$A(h)$$, $$A(h/2)$$, và $$A(h/4)$$. Chứng minh rằng:

$$p \approx \log_2 \left\lvert \frac{A(h) - A(h/2)}{A(h/2) - A(h/4)} \right\rvert.$$

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Bỏ qua số hạng $$O(h^{p+1})$$, ta có $$A(h) - A(h/2) \approx c h^p (1 - 2^{-p})$$ và $$A(h/2) - A(h/4) \approx c (h/2)^p (1 - 2^{-p}) = 2^{-p} [A(h) - A(h/2)]$$. Lấy thương của hai hiệu rồi lấy $$\log_2$$ thu được $$p$$. Đây là công thức chuẩn để kiểm tra thực nghiệm xem mã nguồn giải số có đạt đúng bậc lý thuyết hay không.

</details>

**Bài tập 4 (Bậc 4 — Tính thủ công bảng Romberg).** Tính các phần tử $$R_{0,0}, R_{1,0}, R_{2,0}, R_{1,1}, R_{2,1}, R_{2,2}$$ cho tích phân $$\int_0^1 \frac{4}{1+x^2} \, dx = \pi$$ và tính sai số của $$R_{2,2}$$ so với $$\pi \approx 3.1415926536$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Với $$f(x) = 4/(1+x^2)$$: $$f(0)=4$$, $$f(0.25)=64/17 \approx 3.76470588$$, $$f(0.5)=3.2$$, $$f(0.75)=64/25 = 2.56$$, $$f(1)=2$$.
- $$R_{0,0} = \frac{1}{2}(4 + 2) = 3.00000000$$.
- $$R_{1,0} = \frac{1}{2}(3) + \frac{1}{2}(3.2) = 3.10000000$$.
- $$R_{2,0} = \frac{1}{2}(3.1) + \frac{1}{4}(3.76470588 + 2.56) = 3.13117647$$.
- $$R_{1,1} = (4 \cdot 3.1 - 3)/3 = 3.13333333$$.
- $$R_{2,1} = (4 \cdot 3.13117647 - 3.1)/3 = 3.14156863$$.
- $$R_{2,2} = (16 \cdot 3.14156863 - 3.13333333)/15 = 3.14211765$$ (sai số $$5.25 \times 10^{-4}$$).

</details>

**Bài tập 5 (Bậc 5 — Thí nghiệm hàm tuần hoàn vs. hàm có kỳ dị).** Cài đặt hàm `romberg(f, a, b, tol)` bằng Python tái sử dụng các nút hình thang cũ. Chạy thử trên ba tích phân: (a) $$\int_0^{2\pi} e^{\cos x} \, dx$$, (b) $$\int_0^1 e^x \, dx$$, và (c) $$\int_0^1 \sqrt{x} \, dx$$. Ghi lại số lần đánh giá hàm cần thiết để đạt sai số $$10^{-10}$$ ở mỗi bài và giải thích sự chênh lệch theo công thức Euler–Maclaurin.

## Tóm tắt

- Ngoại suy Richardson kết hợp các ước lượng ở bước lưới khác nhau để khử tuần tự các số hạng sai số chủ đạo $$c_k h^{p_k}$$ mà không cần biết giá trị hằng số $$c_k$$.
- Theo công thức Euler–Maclaurin, sai số của quy tắc hình thang ghép cho hàm trơn chỉ chứa các lũy thừa chẵn $$h^2, h^4, h^6, \dots$$
- Tích phân Romberg lặp ngoại suy Richardson trên dãy hình thang chia đôi bước lưới, tái sử dụng toàn bộ điểm hàm cũ và nâng bậc hội tụ lên $$O(h^{2k+2})$$ ở cột thứ $$k$$.
- Nếu hàm bị kỳ dị đạo hàm tại biên (như $$\sqrt{x}$$ tại $$0$$), khai triển lũy thừa chẵn bị phá vỡ và Romberg mất lợi thế tốc độ; khi đó cần đổi biến hoặc dùng tích phân thích nghi.
