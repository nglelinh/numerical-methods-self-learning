---
layout: post
title: "Tích phân thích nghi (Adaptive Quadrature) và xử lý kỳ dị"
chapter: '07'
order: 4
lang: vi
categories:
- chapter07
lesson_type: required
excerpt: "Thuật toán Simpson thích nghi đệ quy tự động chia mịn lưới nơi hàm biến thiên mạnh, ước lượng sai số hậu nghiệm, và kỹ thuật đổi biến xử lý tích phân suy rộng hoặc kỳ dị."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Thiết kế bộ ước lượng sai số hậu nghiệm cho quy tắc Simpson trên hai nửa khoảng để quyết định khi nào cần chia nhỏ tiếp.
- Cài đặt thuật toán tích phân Simpson thích nghi đệ quy với ngân sách dung sai địa phương và giới hạn độ sâu an toàn.
- Nhận diện các bẫy của tích phân thích nghi (hàm có đỉnh nhọn hẹp hoặc dao động tần số cao bị "lọt lưới").
- Biến đổi các tích phân suy rộng trên miền vô hạn hoặc tích phân có kỳ dị tại biên về dạng tích phân trơn trên đoạn hữu hạn trước khi tính số.

</div>

## 1. Bài toán mở đầu

Hãy xét tích phân

$$I = \int_0^1 \left( e^{-1000(x - 0.3)^2} + 0.1 \cos x \right) dx.$$

Trên gần như toàn bộ đoạn $$[0, 1]$$, hàm số phẳng và mượt như $$0.1 \cos x$$, ngoại trừ một đỉnh chuông cực hẹp quanh $$x = 0.3$$ có bề rộng chỉ khoảng $$0.05$$. Nếu bạn dùng quy tắc Simpson ghép trên lưới đều để bắt gọn đỉnh nhọn này với bước $$h = 0.002$$, bạn phải đặt 500 điểm đều khắp đoạn $$[0, 1]$$—trong đó hơn 90% số lần đánh giá hàm bị lãng phí ở vùng phẳng chẳng có gì xảy ra.

Tư duy **tích phân thích nghi** (adaptive quadrature) đảo ngược cách làm: thay vì chia đều từ đầu, ta tự ước lượng sai số trên từng đoạn con. Đoạn nào hàm phẳng và sai số đã đạt ngưỡng thì dừng ngay; đoạn nào hàm biến thiên gắt mới tiếp tục chia đôi. Nhờ vậy, lưới nút tự động dày đặc đúng quanh $$x = 0.3$$ và thưa thoáng ở phần còn lại.

## 2. Trực giác và khám phá

Làm sao máy tính biết sai số trên một đoạn $$[a, b]$$ đang lớn hay nhỏ khi nó chưa biết giá trị đúng $$I$$? Ta dùng chính ý tưởng so sánh hai mức lưới: tính quy tắc Simpson một đoạn $$S(a, b)$$ và tổng quy tắc Simpson trên hai nửa đoạn $$S(a, c) + S(c, b)$$ với $$c = (a+b)/2$$.

Vì quy tắc Simpson có sai số $$O(h^4)$$, khi chia đôi bước lưới, sai số của $$S_2 = S(a, c) + S(c, b)$$ giảm đi xấp xỉ $$2^4 = 16$$ lần so với sai số của $$S_1 = S(a, b)$$. Do đó hiệu $$S_2 - S_1$$ mang thông tin trực tiếp về sai số còn lại của $$S_2$$: cụ thể, sai số của $$S_2$$ xấp xỉ đúng $$\frac{1}{15} \lvert S_2 - S_1 \rvert$$. Nếu đại lượng này nhỏ hơn dung sai phân bổ cho đoạn $$[a, b]$$, ta chấp nhận kết quả (thậm chí cộng thêm số hạng hiệu chỉnh Richardson $$\frac{S_2 - S_1}{15}$$ để đạt bậc $$O(h^6)$$!); ngược lại, ta chia đôi dung sai cho hai nửa đoạn $$[a, c]$$ và $$[c, b]$$ rồi gọi đệ quy.

## 3. Định nghĩa hình thức và kết quả chính

**Định lý 3.1 (Ước lượng sai số hậu nghiệm của Simpson thích nghi).** Giả sử $$f \in C^4[a, b]$$ và $$f^{(4)}(x) \approx C$$ gần như hằng trên đoạn nhỏ $$[a, b]$$. Đặt $$h = (b-a)/2$$, $$c = (a+b)/2$$, ký hiệu $$S_1 = S(a, b)$$ và $$S_2 = S(a, c) + S(c, b)$$. Khi đó:

$$I - S_1 \approx -\frac{h^5}{90} C, \qquad I - S_2 \approx 2\left(-\frac{(h/2)^5}{90} C\right) = -\frac{1}{16} \frac{h^5}{90} C.$$

Trừ hai biểu thức cho nhau, ta suy ra:

$$S_2 - S_1 \approx -\frac{15}{16} \frac{h^5}{90} C = 15 (I - S_2) \implies \lvert I - S_2 \rvert \approx \frac{1}{15} \lvert S_2 - S_1 \rvert.$$

Hơn nữa, phép hiệu chỉnh ngoại suy một bước cho giá trị chính xác hơn:

$$I \approx S_2 + \frac{S_2 - S_1}{15}.$$

**Thuật toán 3.2 (Simpson thích nghi đệ quy).** Để tính $$\int_a^b f(x)\, dx$$ với dung sai toàn cục $$\text{tol}$$ và độ sâu đệ quy tối đa $$d_{\max}$$:
1. Tại nút hiện hành $$[a, b]$$ với dung sai địa phương $$\tau$$, tính $$S_1 = S(a, b)$$ và $$S_2 = S(a, c) + S(c, b)$$ (chỉ cần đánh giá thêm 2 điểm mới là $$(a+c)/2$$ và $$(c+b)/2$$ nếu truyền sẵn $$f(a), f(c), f(b)$$ từ tầng cha).
2. Kiểm tra điều kiện dừng: nếu $$\lvert S_2 - S_1 \rvert \le 15 \tau$$ (hoặc dùng hệ số an toàn $$10 \tau$$ trong thực tế) hoặc đã chạm $$d_{\max}$$, trả về $$S_2 + (S_2 - S_1)/15$$.
3. Ngược lại, trả về kết quả gọi đệ quy trên $$[a, c]$$ với dung sai $$\tau/2$$ cộng với kết quả trên $$[c, b]$$ với dung sai $$\tau/2$$.

Vì tổng các dung sai địa phương trên mọi đoạn lá bằng đúng $$\sum \tau_k = \text{tol}$$, nếu ước lượng địa phương hợp lệ ở mọi lá thì tổng sai số toàn cục được đảm bảo $$\le \text{tol}$$.

**Mệnh đề 3.3 (Các kỹ thuật xử lý tích phân suy rộng và kỳ dị).** Trước khi đưa vào bộ tích phân số (như Simpson thích nghi hay Gauss–Kronrod), ta loại bỏ kỳ dị giải tích bằng một trong ba chiến lược sau:

1. **Đổi biến khử kỳ dị biên dạng lũy thừa:** Với $$\int_0^b x^{-\alpha} g(x)\, dx$$ ($$0 < \alpha < 1$$), đặt $$x = t^p$$ với $$p > \frac{1}{1-\alpha}$$ (ví dụ $$\alpha = 1/2$$ chọn $$x = t^2$$, $$dx = 2t\, dt$$) thì $$x^{-1/2} dx = 2\, dt$$, kỳ dị biến mất hoàn toàn.
2. **Tách phần kỳ dị (Singularity subtraction):** Tách $$f(x) = [f(x) - s(x)] + s(x)$$, trong đó $$s(x)$$ có nguyên hàm giải tích đơn giản và cùng hành vi kỳ dị với $$f$$ tại biên, còn $$f(x) - s(x)$$ trơn để tính số.
3. **Đổi biến miền vô hạn:** Với $$\int_a^\infty f(x)\, dx$$ ($$a > 0$$), đặt $$t = 1/x$$ ($$dx = -dt/t^2$$) đưa về $$\int_0^{1/a} f(1/t) t^{-2}\, dt$$. Với $$\int_{-\infty}^\infty f(x)\, dx$$, có thể đặt $$x = \tan \theta$$ trên $$(-\pi/2, \pi/2)$$ hoặc $$x = \frac{t}{1-t^2}$$ trên $$(-1, 1)$$.

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Khử kỳ dị biên cho $$\int_0^1 \frac{e^x}{\sqrt{x}} \, dx$$).** Tại $$x = 0$$, hàm dưới dấu tích phân tiến ra $$+\infty$$ nên quy tắc hình thang hay Simpson đóng không thể đánh giá $$f(0)$$. Ta áp dụng hai cách:
- *Cách 1 (Đổi biến $$x = t^2$$):* Với $$dx = 2t\, dt$$, tích phân trở thành
  $$\int_0^1 \frac{e^{t^2}}{t} \cdot 2t \, dt = 2 \int_0^1 e^{t^2} \, dt.$$
  Hàm mới $$2 e^{t^2}$$ vô hạn khả vi trên $$[0, 1]$$; Simpson ghép chỉ với $$m = 8$$ đã đạt sai số cỡ $$10^{-5}$$, còn Romberg hoặc Gauss chỉ cần vài điểm là đạt độ chính xác máy $$2.925303491814$$.
- *Cách 2 (Tách kỳ dị):* Viết $$\frac{e^x}{\sqrt{x}} = \frac{e^x - 1}{\sqrt{x}} + \frac{1}{\sqrt{x}}$$. Phần thứ hai có tích phân chính xác bằng $$2$$; phần thứ nhất có giới hạn bằng $$0$$ khi $$x \to 0^+$$ (tuy nhiên đạo hàm của nó vẫn có bậc $$x^{-1/2}$$ nên đổi biến $$x = t^2$$ vẫn mượt hơn nhiều).

**Ví dụ 4.2 (Tích phân suy rộng $$\int_1^\infty \frac{dx}{x^2 + \sin^2 x}$$).** Đặt $$t = 1/x$$ đưa tích phân về

$$\int_0^1 \frac{dt}{1 + t^2 \sin^2(1/t)}.$$

Lưu ý rằng tại $$t \to 0^+$$, hàm bị chặn giữa $$0$$ và $$1$$ nhưng dao động vô hạn lần vì $$\sin(1/t)$$. Trong trường hợp hàm dao động nhanh ở vô cùng, cần tách đoạn $$[1, M]$$ tích phân trực tiếp và ước lượng phần đuôi $$[M, \infty)$$ bằng khai triển tiệm cận hoặc phép đổi biến phù hợp.

## 5. Ứng dụng thực tế

- **Bộ thư viện chuẩn QUADPACK và `scipy.integrate.quad`:** Thay vì dùng Simpson thích nghi, các thư viện khoa học hiện đại (như QUADPACK trong Fortran/SciPy) dùng cặp **Gauss–Kronrod thích nghi** (7 điểm Gauss lồng trong 15 điểm Kronrod, gọi là G7–K15) kèm hàng đợi ưu tiên (priority queue): ở mỗi bước, thuật toán luôn chia nhỏ đoạn con có ước lượng sai số lớn nhất toàn cục, đồng thời kết hợp thuật toán ngoại suy Wynn $$\varepsilon$$-algorithm cho tích phân có kỳ dị.
- **Đồ họa máy tính (Ray Tracing & Light Transport):** Khi tích phân phương trình phản xạ ánh sáng trên bán cầu, ánh sáng tập trung mạnh ở vùng nguồn sáng nhỏ; lấy mẫu thích nghi giúp giảm nhiễu hạt mà không tăng số tia tính toán ở vùng tối đồng nhất.
- **Tính tích phân xác suất đa chiều mức thấp và định giá tài chính:** Tính kỳ vọng theo mật độ chuẩn hoặc Student-$$t$$ trên $$(-\infty, +\infty)$$ sau khi đổi biến miền vô hạn.

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Kiểm tra tiêu chuẩn dừng Simpson thích nghi).** Trên đoạn $$[0, 1]$$, ta tính được $$S(0, 1) = 1.718861$$ và $$S(0, 0.5) + S(0.5, 1) = 1.718319$$. Ước lượng sai số của $$S_2$$ là bao nhiêu? Nếu dung sai cho đoạn này là $$\tau = 10^{-4}$$, thuật toán có dừng lại không, và giá trị hiệu chỉnh trả về là bao nhiêu?

<details markdown="1">
<summary>Lời giải gợi ý</summary>

$$\lvert S_2 - S_1 \rvert = \lvert 1.718319 - 1.718861 \rvert = 5.42 \times 10^{-4}$$. Ước lượng sai số là $$\frac{1}{15}(5.42 \times 10^{-4}) \approx 3.61 \times 10^{-5} < 10^{-4}$$, nên thuật toán **dừng lại**. Giá trị hiệu chỉnh:

$$S_2 + \frac{S_2 - S_1}{15} = 1.718319 - 0.000036 = 1.718283$$

(rất sát giá trị đúng $$e - 1 \approx 1.718282$$).

</details>

**Bài tập 2 (Bậc 2 — Bẫy bỏ sót đỉnh nhọn).** Xây dựng một hàm trơn không âm $$f(x)$$ trên $$[0, 1]$$ sao cho $$\int_0^1 f(x)\, dx > 0$$ nhưng thuật toán Simpson thích nghi xuất phát trên $$[0, 1]$$ trả về đúng $$0$$ ngay ở bước đầu tiên.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Thuật toán Simpson thích nghi ở mức đầu chỉ kiểm tra 5 điểm: $$0, 0.25, 0.5, 0.75, 1$$. Chỉ cần chọn $$f(x) = \sin^2(4\pi x)$$ thì tại cả 5 điểm này $$f(x) = 0$$, nên $$S_1 = 0$$ và $$S_2 = 0$$, thỏa mãn $$\lvert S_2 - S_1 \rvert = 0 \le 15 \tau$$ và thuật toán dừng ngay với kết quả sai bằng $$0$$ (trong khi tích phân đúng bằng $$0.5$$). Vì lý do này, các bộ tích phân chuyên nghiệp luôn chia trước đoạn tích phân tại vài điểm không đối xứng hoặc dùng công thức bậc cao hơn (như 15 điểm Kronrod).

</details>

**Bài tập 3 (Bậc 3 — Khử kỳ dị logarit).** Dùng phép đổi biến thích hợp để biến đổi tích phân $$\int_0^1 \frac{\ln x}{\sqrt{x}} \, dx$$ thành một tích phân không còn kỳ dị tại $$x = 0$$ (có thể kiểm chứng bằng giá trị đúng bằng $$-4$$).

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Đặt $$x = t^2$$ ($$dx = 2t\, dt$$): tích phân thành $$4 \int_0^1 \ln t \, dt$$ (vẫn còn kỳ dị logarit tại $$t = 0$$). Để khử hoàn toàn cả logarit, đặt $$x = e^{-u}$$ với $$u \in [0, \infty)$$, $$dx = -e^{-u}\, du$$:

$$\int_0^1 \frac{\ln x}{\sqrt{x}} \, dx = \int_0^\infty (-u) e^{u/2} e^{-u} \, du = -\int_0^\infty u e^{-u/2} \, du.$$

Hàm dưới dấu tích phân $$u e^{-u/2}$$ trơn vô hạn trên $$[0, \infty)$$ và suy giảm theo hàm mũ; tích phân từng phần cho kết quả chính xác $$-4$$.

</details>

**Bài tập 4 (Bậc 4 — Tích phân suy rộng hai phía).** Viết lại tích phân $$\int_0^\infty \frac{dx}{1 + x^3}$$ thành tổng hai tích phân trên $$[0, 1]$$ bằng cách tách tại $$x = 1$$ và đổi biến $$t = 1/x$$ trên $$[1, \infty)$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Tách $$\int_0^\infty = \int_0^1 + \int_1^\infty$$. Trên $$[1, \infty)$$, đặt $$t = 1/x$$ ($$dx = -dt/t^2$$):

$$\int_1^\infty \frac{dx}{1 + x^3} = \int_0^1 \frac{dt}{t^2 (1 + t^{-3})} = \int_0^1 \frac{t}{t^3 + 1} \, dt.$$

Gộp lại trên cùng đoạn $$[0, 1]$$:

$$\int_0^\infty \frac{dx}{1 + x^3} = \int_0^1 \frac{1 + x}{1 + x^3} \, dx = \int_0^1 \frac{dx}{1 - x + x^2},$$

một hàm hữu tỷ hoàn toàn trơn và không có kỳ dị trên $$[0, 1]$$!

</details>

**Bài tập 5 (Bậc 5 — Cài đặt và trực quan hóa lưới thích nghi).** Viết hàm Python `adaptive_simpson(f, a, b, tol=1e-8)` trả về đồng thời giá trị tích phân và danh sách các điểm $$x$$ đã đánh giá. Chạy trên hàm $$f(x) = e^{-1000(x-0.3)^2} + 0.1\cos x$$ trên $$[0, 1]$$, vẽ biểu đồ phân bố mật độ nút và so sánh tổng số lần gọi hàm với Simpson ghép lưới đều để đạt cùng độ chính xác $$10^{-8}$$.

## Tóm tắt

- Tích phân thích nghi phân bổ mật độ điểm hàm theo độ cong cục bộ của $$f$$, tiết kiệm lớn chi phí tính toán khi hàm có đỉnh nhọn hoặc biến thiên cục bộ.
- Simpson thích nghi ước lượng sai số bằng $$\frac{1}{15} \lvert S_2 - S_1 \rvert$$ và tái sử dụng các điểm hàm cũ qua từng tầng đệ quy.
- Thuật toán thích nghi cần giới hạn độ sâu tối đa và cẩn trọng với các hàm dao động nhanh hoặc đỉnh quá hẹp có thể lọt qua các điểm mẫu ban đầu.
- Đối với tích phân suy rộng hoặc kỳ dị tại biên, đổi biến giải tích (như $$x = t^p$$, $$t = 1/x$$, $$x = e^{-u}$$) hoặc tách kỳ dị trước khi gọi bộ tích phân số luôn hiệu quả hơn ép lưới dày vô hạn.
