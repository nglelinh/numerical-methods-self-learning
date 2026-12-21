---
layout: post
title: "Công thức Newton–Cotes ghép: hình thang và Simpson"
chapter: '07'
order: 3
lang: vi
categories:
- chapter07
lesson_type: required
excerpt: "Xây dựng các quy tắc cầu phương Newton–Cotes đóng và mở, chứng minh công thức sai số cho hình thang ghép O(h^2) và Simpson ghép O(h^4), và lý do tránh bậc cao trên lưới đều."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Định nghĩa bậc chính xác đại số (degree of precision) của một công thức cầu phương số.
- Thiết lập quy tắc điểm giữa, quy tắc hình thang, quy tắc Simpson 1/3 và dạng ghép tương ứng trên $$m$$ khoảng con đều.
- Sử dụng công thức sai số để xác định trước số khoảng con $$m$$ tối thiểu cần thiết nhằm bảo đảm sai số nhỏ hơn ngưỡng $$\varepsilon$$ cho trước.
- Giải thích vì sao công thức Newton–Cotes bậc cao ($$n \ge 8$$) xuất hiện trọng số âm và mất ổn định số học.

</div>

## 1. Bài toán mở đầu

Trong bài toán tính chiều dài một cung elip hoặc xác suất đuôi của phân phối chuẩn $$\Phi(x) = \frac{1}{\sqrt{2\pi}} \int_{-\infty}^x e^{-t^2/2} \, dt$$, nguyên hàm sơ cấp không tồn tại. Ta buộc phải xấp xỉ tích phân xác định $$\int_a^b f(x) \, dx$$ bằng một tổng có trọng số của các giá trị hàm:

$$Q(f) = \sum_{i=0}^{n} w_i f(x_i).$$

Cách tự nhiên nhất là nội suy $$f$$ bằng một đa thức bậc $$n$$ tại các nút cách đều trên $$[a, b]$$ rồi lấy tích phân chính xác đa thức đó—ta gọi đây là họ **công thức Newton–Cotes**. Nhưng kinh nghiệm từ hiện tượng Runge ở Chương 6 lập tức nhắc ta một câu hỏi cảnh giác: liệu nên dùng một đa thức bậc cao trên toàn đoạn $$[a, b]$$, hay nên chia $$[a, b]$$ thành nhiều đoạn nhỏ và ghép các quy tắc bậc thấp như hình thang và Simpson?

## 2. Trực giác và khám phá

Nếu chọn một đa thức bậc $$n$$ duy nhất trên lưới đều, khi $$n \ge 8$$ một số trọng số $$w_i$$ bắt đầu mang **dấu âm** và có độ lớn rất lớn. Ví dụ ở $$n = 10$$, tổng giá trị tuyệt đối các trọng số $$\sum \lvert w_i \rvert$$ lớn hơn chiều dài đoạn tích phân $$b-a$$ nhiều lần. Khi đó, sai số làm tròn nhỏ trong $$f(x_i)$$ bị khuếch đại và tổng các số hạng lớn trái dấu gây triệt tiêu số học.

Giải pháp an toàn và hiệu quả là áp dụng **công thức ghép** (composite quadrature): chia $$[a, b]$$ thành $$m$$ đoạn con bằng nhau có độ rộng $$h = (b-a)/m$$, rồi dùng quy tắc bậc thấp có mọi trọng số đều dương (như hình thang hay Simpson) trên từng đoạn con. Vì tất cả trọng số $$w_i > 0$$ và $$\sum w_i = b - a$$, mọi nhiễu làm tròn $$\delta$$ trong phép tính $$f(x_i)$$ chỉ gây sai số tổng không vượt quá $$(b-a)\delta$$—tức hoàn toàn ổn định số học bất kể $$m$$ lớn đến đâu.

Một điều bất ngờ đẹp mắt khác: quy tắc Simpson xây dựng từ đa thức bậc 2 (parabol đi qua 3 điểm), nên ta kỳ vọng nó chỉ chính xác đến bậc 2. Thế nhưng nhờ tính đối xứng của 3 nút quanh trung điểm, tích phân của sai số bậc 3 bằng đúng $$0$$, giúp Simpson "được tặng thêm" một bậc chính xác lên tới **bậc 3** và sai số ghép đạt $$O(h^4)$$!

## 3. Định nghĩa hình thức và kết quả chính

**Định nghĩa 3.1 (Bậc chính xác đại số).** Một công thức cầu phương $$Q(f) = \sum_{i=0}^n w_i f(x_i)$$ được gọi là có **bậc chính xác** (degree of precision) bằng $$d$$ nếu $$Q(p) = \int_a^b p(x)\, dx$$ với mọi đa thức $$p$$ có bậc $$\le d$$, nhưng tồn tại đa thức bậc $$d+1$$ mà $$Q(p) \neq \int_a^b p(x)\, dx$$.

**Định lý 3.2 (Các quy tắc cơ sở trên một đoạn $$[a, b]$$).** Đặt $$h = b - a$$ (cho điểm giữa và hình thang) hoặc $$h = (b-a)/2$$ (cho Simpson):

1. **Quy tắc điểm giữa (Midpoint — Newton–Cotes mở, bậc chính xác 1):**
   $$\int_a^b f(x)\, dx = (b-a) f\left(\frac{a+b}{2}\right) + \frac{(b-a)^3}{24} f''(\xi).$$
2. **Quy tắc hình thang (Trapezoidal — Newton–Cotes đóng, bậc chính xác 1):**
   $$\int_a^b f(x)\, dx = \frac{b-a}{2}\left[f(a) + f(b)\right] - \frac{(b-a)^3}{12} f''(\xi).$$
3. **Quy tắc Simpson 1/3 (Newton–Cotes đóng, bậc chính xác 3):** Với $$c = (a+b)/2$$ và $$h = (b-a)/2$$:
   $$\int_a^b f(x)\, dx = \frac{h}{3}\left[f(a) + 4f(c) + f(b)\right] - \frac{h^5}{90} f^{(4)}(\xi).$$

**Định lý 3.3 (Công thức ghép và chặn sai số).** Chia $$[a, b]$$ bởi các nút $$x_j = a + j h$$ với $$h = (b-a)/m$$.

- **Hình thang ghép ($$m \ge 1$$ bất kỳ):**
  $$T_m(f) = \frac{h}{2}\left[f(x_0) + 2\sum_{j=1}^{m-1} f(x_j) + f(x_m)\right],$$
  với sai số (khi $$f \in C^2[a,b]$$):
  $$\int_a^b f(x)\, dx - T_m(f) = -\frac{b-a}{12} h^2 f''(\xi) = O(h^2).$$
- **Simpson ghép ($$m$$ chẵn):**
  $$S_m(f) = \frac{h}{3}\left[f(x_0) + 4\sum_{j \text{ lẻ}} f(x_j) + 2\sum_{j \text{ chẵn}, \, 0 < j < m} f(x_j) + f(x_m)\right],$$
  với sai số (khi $$f \in C^4[a,b]$$):
  $$\int_a^b f(x)\, dx - S_m(f) = -\frac{b-a}{180} h^4 f^{(4)}(\xi) = O(h^4).$$

*Chứng minh (cho Simpson ghép).* Áp dụng quy tắc Simpson đơn trên $$m/2$$ cặp đoạn $$[x_{2k-2}, x_{2k}]$$ ($$k = 1, \dots, m/2$$), tổng sai số là

$$-\frac{h^5}{90} \sum_{k=1}^{m/2} f^{(4)}(\xi_k) = -\frac{h^5}{90} \cdot \frac{m}{2} \left(\frac{2}{m} \sum_{k=1}^{m/2} f^{(4)}(\xi_k)\right).$$

Vì $$f^{(4)}$$ liên tục trên $$[a, b]$$, giá trị trung bình trong ngoặc bằng $$f^{(4)}(\xi)$$ tại một điểm $$\xi \in (a, b)$$ theo định lý giá trị trung gian. Thay $$m h = b - a$$ ta thu được $$-\frac{b-a}{180} h^4 f^{(4)}(\xi)$$.

**Nhận xét quan trọng về quy tắc điểm giữa:** Dù chỉ dùng một điểm hàm mỗi khoảng con như hình thang, sai số quy tắc điểm giữa có hệ số $$+1/24$$—nhỏ bằng **một nửa** và trái dấu với hệ số $$-1/12$$ của hình thang! Hơn nữa, quy tắc điểm giữa không đánh giá $$f$$ tại hai đầu mút $$a, b$$, nên dùng được trực tiếp khi hàm có kỳ dị tích phân được ở biên (như $$\int_0^1 \frac{\sin x}{x}\, dx$$ hoặc $$\int_0^1 x^{-1/2}\, dx$$).

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (So sánh hình thang ghép và Simpson ghép cho $$\int_0^1 e^x \, dx$$).** Giá trị đúng là $$e - 1 \approx 1.718281828459$$. Kết quả kiểm chứng trên Python:

| Số khoảng $$m$$ | Bước $$h$$ | Hình thang $$T_m$$ | Sai số $$\lvert T_m - I \rvert$$ | Simpson $$S_m$$ | Sai số $$\lvert S_m - I \rvert$$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 2 | $$0.5$$ | $$1.75393109$$ | $$3.56 \times 10^{-2}$$ | $$1.71886115$$ | $$5.79 \times 10^{-4}$$ |
| 4 | $$0.25$$ | $$1.72722190$$ | $$8.94 \times 10^{-3}$$ | $$1.71831884$$ | $$3.70 \times 10^{-5}$$ |
| 8 | $$0.125$$ | $$1.72051859$$ | $$2.24 \times 10^{-3}$$ | $$1.71828415$$ | $$2.33 \times 10^{-6}$$ |

Nhận xét tỷ số giảm sai số mỗi khi tăng đôi $$m$$: ở cột hình thang, sai số giảm đúng 4 lần ($$3.56 \times 10^{-2} \to 8.94 \times 10^{-3} \to 2.24 \times 10^{-3}$$), khớp với $$O(h^2)$$; ở cột Simpson, sai số giảm gần đúng 16 lần ($$5.79 \times 10^{-4} \to 3.70 \times 10^{-5} \to 2.33 \times 10^{-6}$$), khớp với $$O(h^4)$$.

**Ví dụ 4.2 (Chọn trước số khoảng $$m$$ để đạt sai số $$\le 10^{-6}$$).** Với $$\int_0^1 e^x \, dx$$, ta có $$\max_{x \in [0,1]} \lvert f''(x) \rvert = \max_{x \in [0,1]} \lvert f^{(4)}(x) \rvert = e < 2.72$$.
- Với hình thang ghép: cần $$\frac{1}{12} \left(\frac{1}{m}\right)^2 (2.72) \le 10^{-6} \implies m^2 \ge 2.27 \times 10^5 \implies m \ge 477$$.
- Với Simpson ghép: cần $$\frac{1}{180} \left(\frac{1}{m}\right)^4 (2.72) \le 10^{-6} \implies m^4 \ge 15111 \implies m \ge 11.1$$; vì $$m$$ phải chẵn nên chỉ cần $$m = 12$$ khoảng!

Sự chênh lệch giữa 477 khoảng và 12 khoảng minh họa rõ sức mạnh của việc tăng từ bậc $$O(h^2)$$ lên $$O(h^4)$$ đối với hàm trơn.

## 5. Ứng dụng thực tế

- **Xử lý dữ liệu đo thực nghiệm trên lưới rời rạc:** Khi chỉ có bảng số liệu đo vận tốc theo thời gian từ cảm biến (như gia tốc kế trên thiết bị IoT hoặc lưu lượng dòng chảy đo mỗi 10 phút), ta không thể gọi hàm $$f(x)$$ tại điểm tùy ý. Quy tắc hình thang ghép (kể cả trên lưới không đều) hoặc Simpson ghép (`scipy.integrate.trapezoid`, `scipy.integrate.simpson`) là công cụ chuẩn để tính quãng đường hoặc tổng lưu lượng.
- **Đánh giá hàm phân phối tích lũy và mật độ quang phổ:** Trong vật lý và kỹ thuật tín hiệu, năng lượng tín hiệu trên băng tần được tích phân từ phổ công suất rời rạc bằng quy tắc hình thang ghép.
- **Khối xây dựng của tích phân thích nghi và Romberg:** Quy tắc hình thang ghép là cột đầu của bảng Romberg, còn quy tắc Simpson lồng nhau là nền tảng của thuật toán Simpson thích nghi trong bài tiếp theo.

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Tính trực tiếp trên bảng số liệu).** Cho bảng giá trị của hàm $$f$$ trên $$[0, 2]$$: $$f(0)=1$$, $$f(0.5)=1.2$$, $$f(1.0)=1.8$$, $$f(1.5)=2.1$$, $$f(2.0)=2.0$$. Tính xấp xỉ $$\int_0^2 f(x)\, dx$$ bằng quy tắc hình thang ghép và quy tắc Simpson ghép với $$m = 4$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Với $$h = 0.5$$:
- Hình thang ghép: $$T_4 = \frac{0.5}{2}[1 + 2(1.2 + 1.8 + 2.1) + 2.0] = 0.25(13.2) = 3.30$$.
- Simpson ghép: $$S_4 = \frac{0.5}{3}[1 + 4(1.2 + 2.1) + 2(1.8) + 2.0] = \frac{0.5}{3}(19.8) = 3.30$$.

</details>

**Bài tập 2 (Bậc 2 — Định cỡ lưới trước khi tính).** Cần bao nhiêu khoảng con $$m$$ tối thiểu để tính $$\int_1^2 \ln x \, dx$$ với sai số tuyệt đối nhỏ hơn $$10^{-5}$$ bằng (a) quy tắc hình thang ghép và (b) quy tắc Simpson ghép?

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Với $$f(x) = \ln x$$ trên $$[1, 2]$$: $$f''(x) = -x^{-2}$$ nên $$M_2 = 1$$; $$f^{(4)}(x) = -6 x^{-4}$$ nên $$M_4 = 6$$.
- Hình thang: $$\frac{1}{12} \frac{1}{m^2} (1) \le 10^{-5} \implies m^2 \ge 8333.3 \implies m \ge 92$$.
- Simpson: $$\frac{1}{180} \frac{6}{m^4} \le 10^{-5} \implies m^4 \ge 3333.3 \implies m \ge 7.6$$; chọn số chẵn nhỏ nhất $$m = 8$$.

</details>

**Bài tập 3 (Bậc 3 — Kiểm tra bậc chính xác của quy tắc 3/8 Simpson).** Công thức Simpson 3/8 trên $$[a, b]$$ với $$h = (b-a)/3$$ là

$$Q_{3/8}(f) = \frac{3h}{8}\left[f(a) + 3f(a+h) + 3f(a+2h) + f(b)\right].$$

Chứng minh bằng cách thử trên $$1, x, x^2, x^3, x^4$$ trên $$[0, 3]$$ rằng bậc chính xác của $$Q_{3/8}$$ là $$d = 3$$ (bằng với Simpson 1/3 dù dùng 4 điểm thay vì 3 điểm).

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Trên $$[0, 3]$$ với $$h = 1$$: $$Q_{3/8}(f) = \frac{3}{8}[f(0) + 3f(1) + 3f(2) + f(3)]$$.
- $$f(x)=1$$: $$Q = \frac{3}{8}(8) = 3 = \int_0^3 1\,dx$$.
- $$f(x)=x$$: $$Q = \frac{3}{8}(0+3+6+3) = 4.5 = 9/2$$.
- $$f(x)=x^2$$: $$Q = \frac{3}{8}(0+3+12+9) = 9 = 27/3$$.
- $$f(x)=x^3$$: $$Q = \frac{3}{8}(0+3+24+27) = 20.25 = 81/4$$.
- $$f(x)=x^4$$: $$Q = \frac{3}{8}(0+3+48+81) = 49.5 \neq 243/5 = 48.6$$.
Vậy bậc chính xác là $$d = 3$$.

</details>

**Bài tập 4 (Bậc 4 — Tính ổn định trọng số dương).** Giả sử mỗi đánh giá hàm chịu sai số nhiễu $$\lvert \tilde{f}(x_i) - f(x_i) \rvert \le \delta$$. Chứng minh rằng nếu công thức cầu phương có bậc chính xác $$\ge 0$$ và mọi trọng số $$w_i \ge 0$$, thì sai số tích lũy trên kết quả tích phân bị chặn bởi $$(b-a)\delta$$, độc lập với số điểm nút $$n$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Vì bậc chính xác $$\ge 0$$, công thức đúng với $$f(x) \equiv 1$$ nên $$\sum_{i=0}^n w_i = b - a$$. Do $$w_i \ge 0$$, ta có:

$$\left\lvert \sum_{i=0}^n w_i \tilde{f}(x_i) - \sum_{i=0}^n w_i f(x_i) \right\rvert \le \sum_{i=0}^n w_i \lvert \tilde{f}(x_i) - f(x_i) \rvert \le \delta \sum_{i=0}^n w_i = (b-a)\delta.$$

</details>

**Bài tập 5 (Bậc 5 — Kiểm chứng trọng số âm của Newton–Cotes bậc cao).** Viết đoạn mã Python tính các trọng số $$w_i = \int_0^n \ell_i(t)\, dt$$ của công thức Newton–Cotes đóng cho $$n = 2, 4, 6, 8, 10, 12$$. Tính chỉ số ổn định $$\kappa_n = \frac{1}{n}\sum_{i=0}^n \lvert w_i \rvert$$ và minh họa sự mất chính xác khi tích phân hàm Runge $$f(x) = \frac{1}{1+25x^2}$$ trên $$[-1, 1]$$.

## Tóm tắt

- Công thức Newton–Cotes tích phân đa thức nội suy trên lưới đều; bậc chính xác của quy tắc điểm giữa và hình thang là 1, còn Simpson đạt bậc 3 nhờ tính đối xứng.
- Luôn ưu tiên công thức **ghép** bậc thấp (hình thang $$O(h^2)$$, Simpson $$O(h^4)$$) thay vì Newton–Cotes bậc cao trên toàn đoạn vì trọng số dương đảm bảo ổn định số học tuyệt đối.
- Chặn sai số giải tích giúp ước lượng trước số khoảng $$m$$ cần thiết ngay khi biết cận trên đạo hàm $$f''$$ hoặc $$f^{(4)}$$.
- Quy tắc điểm giữa có sai số nhỏ bằng một nửa hình thang và không cần đánh giá hàm tại hai đầu mút.
