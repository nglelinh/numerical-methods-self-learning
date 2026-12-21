---
layout: post
title: "Sai số làm tròn, triệt tiêu số học và tính ổn định ngược"
chapter: '01'
order: 2
lang: vi
categories:
- chapter01
lesson_type: required
excerpt: "Vì sao chuỗi Taylor 100 số hạng của e^(-20) sai gần 200%, công thức phương sai một lượt trả về 0, và cách phân tích sai số ngược của Wilkinson."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài này, người học có thể:

- nhận diện và khắc phục hiện tượng triệt tiêu số học (catastrophic cancellation) trong chuỗi đan dấu, công thức phương sai và biểu thức đại số;
- cài đặt và giải thích nguyên lý cộng bù Kahan (Kahan compensated summation) để giảm sai số tích lũy khi cộng nhiều số;
- phát biểu định nghĩa *ổn định ngược* (backward stability) của Wilkinson và phân biệt sai số xuôi với sai số ngược.

</div>

## 1. Bài toán mở đầu

Cần tính $$e^{-20} \approx 2{,}061153622438558 \times 10^{-9}$$ bằng chuỗi Taylor hội tụ khắp nơi:

$$
e^x = \sum_{k=0}^{\infty} \frac{x^k}{k!}.
$$

Cộng 100 số hạng đầu tiên với $$x = -20$$ trên `float64` (số hạng thứ 100 nhỏ hơn $$10^{-28}$$, nên sai số chặt cụt hoàn toàn bằng 0 trên máy), ta thu được:

$$
S_{100}(-20) \approx 6{,}147561828914626 \times 10^{-9}.
$$

Sai số tương đối lên tới **$$198{,}3\%$$** — kết quả gấp gần 3 lần giá trị đúng! Một ví dụ khác còn gần gũi hơn: tính phương sai mẫu của bốn số $$\{10^9 + 1,\; 10^9 + 2,\; 10^9 + 3,\; 10^9 + 4\}$$. Phương sai đúng rõ ràng là $$1{,}25$$. Nhưng nếu dùng công thức một lượt trong sách xác suất

$$
\sigma^2 = \frac{1}{n}\sum_{i=1}^n x_i^2 - \bar{x}^2,
$$

Python trên `float64` trả về đúng bằng **`0.0`** — sai $$100\%$$.

**Câu hỏi:** Ở cả hai ví dụ trên, mỗi phép cộng, nhân, chia riêng lẻ đều chỉ sai tối đa $$1{,}11 \times 10^{-16}$$. Vì sao sai số lại phình to thành $$100\%$$–$$200\%$$, và có khung lý thuyết nào để đánh giá một thuật toán có "an toàn" trước sai số làm tròn hay không?

## 2. Trực giác và Khám phá

Trong chuỗi Taylor của $$e^{-20}$$, các số hạng quanh $$k = 20$$ đạt kích thước khổng lồ:

$$
\frac{20^{20}}{20!} \approx 4{,}31 \times 10^{7}.
$$

Trên `float64`, sai số làm tròn ở mỗi số hạng cỡ $$4{,}31 \times 10^7 \times 10^{-16} \approx 4 \times 10^{-9}$$ — lớn hơn chính giá trị cần tìm $$e^{-20} \approx 2{,}06 \times 10^{-9}$$! Khi các số hạng dương và âm khổng lồ triệt tiêu nhau để ra một số rất nhỏ, toàn bộ phần thông tin đúng bị xóa sạch, chỉ còn lại rác làm tròn.

Cách sửa cho $$e^{-20}$$ đơn giản đến bất ngờ: tính $$e^{20}$$ trước bằng cùng chuỗi Taylor (mọi số hạng đều dương, không có phép trừ nào) rồi lấy nghịch đảo $$1 / e^{20}$$. Kết quả thu được là $$2{,}061153622438557 \times 10^{-9}$$, sai số tương đối giảm từ $$1{,}98$$ xuống $$4{,}01 \times 10^{-16}$$ — đúng trọn 15 chữ số! Tương tự, với phương sai, công thức hai lượt $$\frac{1}{n}\sum (x_i - \bar{x})^2$$ (hoặc thuật toán Welford) trừ trung bình trước khi bình phương, trả về đúng $$1{,}250000000000000$$.

Một bẫy thứ hai là **tích lũy sai số khi cộng hàng triệu số**. Nếu cộng tổng điều hòa $$H_N = \sum_{k=1}^{10^6} \frac{1}{k}$$ trên `float32`:
- Cộng xuôi từ $$k = 1$$ đến $$10^6$$ cho $$14{,}357358$$ (sai số $$3{,}54 \times 10^{-2}$$), vì khi tổng đã lớn cỡ $$14$$ thì các số hạng $$1/k \approx 10^{-6}$$ bị mất gần hết bit thấp.
- Chỉ cần cộng ngược từ $$k = 10^6$$ về $$1$$, kết quả thành $$14{,}392652$$ (sai số $$7{,}53 \times 10^{-5}$$, chính xác hơn gấp **470 lần** so với $$14{,}392727$$ của `float64`).

## 3. Định nghĩa và Kết quả chính

<div class="textbook-definition" markdown="1">
**Định nghĩa 1 (Sai số xuôi và sai số ngược).** Cho bài toán tính $$y = f(x)$$ và một thuật toán số trả về $$\tilde{y} = \tilde{f}(x)$$.
- *Sai số xuôi* (forward error) là độ lệch ở đầu ra: $$\lVert \tilde{y} - f(x) \rVert$$ (tương đối: $$\lVert \tilde{y} - f(x) \rVert / \lVert f(x) \rVert$$).
- *Sai số ngược* (backward error) là nhiễu nhỏ nhất $$\Delta x$$ ở đầu vào sao cho kết quả tính được là *nghiệm đúng* của bài toán bị nhiễu:

$$
\eta(\tilde{y}) = \inf \left\{ \frac{\lVert \Delta x \rVert}{\lVert x \rVert} \colon f(x + \Delta x) = \tilde{y} \right\}.
$$
</div>

Ý tưởng thiên tài của James H. Wilkinson (thập niên 1960) là: thay vì hỏi *"Kết quả tính ra cách nghiệm đúng bao xa?"* (câu hỏi bị trộn lẫn với số điều kiện của bài toán), hãy hỏi *"Kết quả tính ra là nghiệm chính xác của một bài toán gần bài toán gốc tới mức nào?"*.

<div class="textbook-definition" markdown="1">
**Định nghĩa 2 (Tính ổn định ngược — Backward stability).** Thuật toán $$\tilde{f}$$ được gọi là *ổn định ngược* nếu với mọi đầu vào $$x$$, tồn tại nhiễu đầu vào $$\Delta x$$ thỏa mãn

$$
\tilde{f}(x) = f(x + \Delta x), \qquad \frac{\lVert \Delta x \rVert}{\lVert x \rVert} = O(u),
$$

trong đó hằng số ẩn chỉ phụ thuộc vào kích thước bài toán (chẳng hạn $$c(n)$$), không phụ thuộc vào dữ liệu $$x$$.
</div>

<div class="textbook-theorem" markdown="1">
**Định lý 1 (Định lý cơ bản của phân tích sai số ngược).** Nếu thuật toán $$\tilde{f}$$ ổn định ngược (sai số ngược cỡ $$O(u)$$) và bài toán $$f$$ có số điều kiện tương đối $$\kappa_f(x)$$, thì sai số tương đối xuôi của kết quả tính được thỏa mãn

$$
\frac{\lVert \tilde{f}(x) - f(x) \rVert}{\lVert f(x) \rVert} \lesssim \kappa_f(x) \cdot O(u).
$$
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.** Vì $$\tilde{f}$$ ổn định ngược, tồn tại $$\Delta x$$ với $$\lVert \Delta x \rVert / \lVert x \rVert = O(u)$$ sao cho $$\tilde{f}(x) = f(x + \Delta x)$$. Áp dụng định nghĩa số điều kiện tương đối của $$f$$ tại $$x$$:

$$
\frac{\lVert \tilde{f}(x) - f(x) \rVert}{\lVert f(x) \rVert} = \frac{\lVert f(x + \Delta x) - f(x) \rVert}{\lVert f(x) \rVert} \lesssim \kappa_f(x) \cdot \frac{\lVert \Delta x \rVert}{\lVert x \rVert} = \kappa_f(x) \cdot O(u).
$$
</div>

Định lý 1 cho ta khẩu hiệu cốt lõi của toàn bộ môn Phương pháp số:

$$
\text{Sai số xuôi} \;\lesssim\; \text{Số điều kiện} \times \text{Sai số ngược}.
$$

Nếu một thuật toán ổn định ngược, nó đã làm tốt hết mức có thể: sai số tính ra không tệ hơn sai số do làm tròn chính dữ liệu đầu vào.

<div class="textbook-theorem" markdown="1">
**Định lý 2 (Chặn sai số của phép cộng tuần tự và cộng bù Kahan).** Khi cộng $$n$$ số thực $$x_1, \dots, x_n$$ tuần tự từ trái sang phải (với $$nu < 1$$), tổng tính được $$\tilde{S}$$ thỏa mãn

$$
\tilde{S} = \sum_{i=1}^n x_i (1 + \theta_i), \qquad \lvert \theta_i \rvert \leq \gamma_{n-1} := \frac{(n - 1)u}{1 - (n - 1)u},
$$

nên sai số tuyệt đối bị chặn bởi $$\gamma_{n-1} \sum_{i=1}^n \lvert x_i \rvert$$ (tăng tuyến tính theo $$n$$). Thuật toán **cộng bù Kahan** (giữ một biến bù `c` lưu lại các bit thấp vừa bị mất ở mỗi bước) hạ sai số xuống mức

$$
\lvert \tilde{S}_{\text{Kahan}} - S \rvert \leq \bigl(2u + O(nu^2)\bigr) \sum_{i=1}^n \lvert x_i \rvert,
$$

gần như độc lập với $$n$$ chừng nào $$nu \ll 1$$.
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh (ý tưởng cho cộng tuần tự).** Gọi $$s_k = \operatorname{fl}(s_{k-1} + x_k) = (s_{k-1} + x_k)(1 + \delta_k)$$ với $$\lvert \delta_k \rvert \leq u$$ và $$s_1 = x_1$$. Khai triển đệ quy cho $$s_n = x_1 \prod_{j=2}^n (1 + \delta_j) + \sum_{k=2}^n x_k \prod_{j=k}^n (1 + \delta_j)$$. Bằng quy nạp (bổ đề Higham), tích của tối đa $$m$$ thừa số $$(1 + \delta_j)$$ với $$\lvert \delta_j \rvert \leq u$$ và $$mu < 1$$ có dạng $$1 + \theta$$ với $$\lvert \theta \rvert \leq \frac{mu}{1 - mu} = \gamma_m$$. Đặt $$m = n - 1$$ ta được điều phải chứng minh.
</div>

## 4. Ví dụ minh họa và Tính toán

<div class="textbook-example" markdown="1">
**Ví dụ 1 (Kiểm chứng ổn định ngược của phép nhân và phép cộng).**
- Với phép nhân $$f(x, y) = xy$$: $$\tilde{f}(x, y) = \operatorname{fl}(xy) = xy(1 + \delta) = (x(1 + \delta)) y$$ với $$\lvert \delta \rvert \leq u$$. Vậy phép nhân **ổn định ngược** (nhiễu hoàn toàn dồn được vào $$x$$ ở mức $$\leq u$$).
- Với phép trừ $$f(x, y) = x - y$$: $$\operatorname{fl}(x - y) = (x - y)(1 + \delta) = x(1 + \delta) - y(1 + \delta)$$. Điều bất ngờ là phép trừ một bước cũng **ổn định ngược**! Hiện tượng triệt tiêu số học khi $$x \approx y$$ xảy ra *không phải* vì phép trừ thiếu ổn định ngược, mà vì chính bản thân phép trừ có số điều kiện $$\kappa \approx \frac{\lvert x \rvert + \lvert y \rvert}{\lvert x - y \rvert}$$ rất lớn — mọi sai số làm tròn từ các bước *trước đó* (khi tính $$x$$ và $$y$$) bị khuếch đại lên tại phép trừ.
</div>

<div class="textbook-example" markdown="1">
**Ví dụ 2 (Cài đặt cộng bù Kahan trong Python).**

```python
import numpy as np

def kahan_sum(xs):
    s = np.float32(0.0)
    c = np.float32(0.0)  # biến bù lưu các bit thấp bị mất
    for x in xs:
        y = np.float32(x - c)
        t = np.float32(s + y)
        c = np.float32((t - s) - y)
        s = t
    return s
```

Khi áp dụng cho tổng điều hòa $$H_{10^6}$$ trên `float32`, cộng bù Kahan cho sai số cỡ $$10^{-6}$$ (tương đương một lần làm tròn duy nhất ở `float32`), vượt xa cộng xuôi (sai $$3{,}5 \times 10^{-2}$$) mà không cần sắp xếp lại dãy.
</div>

## 5. Ứng dụng

- **Tính `log-sum-exp` và `softmax` trong học sâu:** Tính trực tiếp $$\ln \sum_i e^{z_i}$$ dễ tràn số (`Inf`) khi $$z_i > 709$$ trên `float64` hoặc tràn dưới về `0` khi $$z_i < -745$$. Kỹ thuật dịch cực đại $$m = \max_i z_i$$ rồi viết $$m + \ln \sum_i e^{z_i - m}$$ đảm bảo số hạng lớn nhất đúng bằng $$e^0 = 1$$, triệt tiêu cả tràn trên lẫn tràn dưới.
- **Tích phân động lực học phân tử và đồ họa máy tính:** Khi cộng dồn hàng tỉ bước dịch chuyển nhỏ $$\Delta x$$ vào tọa độ lớn $$x$$, cộng bù Kahan hoặc lưu vị trí tương đối theo ô lưới giúp tránh hiện tượng trôi quỹ đạo do mất bit thấp.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản

**Bài 1.1.** Tính $$e^{-10}$$ bằng 50 số hạng đầu của chuỗi Taylor theo hai cách trên Python: trực tiếp với $$x = -10$$ và qua nghịch đảo $$1 / e^{10}$$. Ghi lại sai số tương đối của từng cách.

<details markdown="1">
<summary>Đáp án Bài 1.1</summary>

Giá trị đúng: $$e^{-10} \approx 4{,}539992976248485 \times 10^{-5}$$. Trực tiếp cho sai số tương đối cỡ $$10^{-9}$$ (mất khoảng 7 chữ số do số hạng cực đại $$10^{10}/10! \approx 2756$$). Qua $$1/e^{10}$$ cho sai số tương đối cỡ $$10^{-16}$$ (chính xác trọn 16 chữ số).

</details>

### Bậc 2: Hiểu khái niệm

**Bài 2.1.** Giải thích vì sao thuật toán Kahan viết `c = (t - s) - y` lại không bị trình biên dịch (nếu tối ưu toán học thuần túy) rút gọn thành `c = 0` trong số học dấu phẩy động.

<details markdown="1">
<summary>Đáp án Bài 2.1</summary>

Vì `t = fl(s + y)` chỉ giữ lại các bit cao của `y`, nên `t - s` chính là phần của `y` *thực sự được cộng vào* `s`. Do đó `(t - s) - y` bằng đúng âm của phần bit thấp bị mất đi. (Lưu ý: cờ biên dịch `-ffast-math` trong C/C++ có thể phá hỏng thuật toán Kahan vì nó giả định phép cộng có tính kết hợp!)

</details>

### Bậc 3: Phân tích và Chứng minh

**Bài 3.1.** Chứng minh rằng với thuật toán tính tổng $$n$$ số dương bằng cách chia đôi cây nhị phân (pairwise summation), chặn sai số tuyệt đối giảm từ $$O(nu)$$ xuống $$O((\log_2 n)\, u)$$ nhân với tổng $$\sum x_i$$.

<details markdown="1">
<summary>Đáp án Bài 3.1</summary>

Trong cây cộng nhị phân cân bằng có $$n = 2^k$$ lá, mỗi phần tử $$x_i$$ chỉ đi qua đúng $$k = \log_2 n$$ phép cộng từ lá lên gốc. Do đó hệ số nhiễu tích lũy lên mỗi $$x_i$$ là tích của đúng $$k$$ thừa số $$(1 + \delta_j)$$, bị chặn bởi $$\gamma_{\log_2 n} \approx (\log_2 n)\,u$$ thay vì $$(n - 1)u$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện

**Bài 4.1.** So sánh hai công thức tính $$\ln(1 + x)$$ khi $$\lvert x \rvert = 10^{-12}$$: dùng trực tiếp `math.log(1 + x)` so với `math.log1p(x)` (hoặc chuỗi $$x - x^2/2 + x^3/3$$). Giải thích nguồn sai số của `math.log(1 + x)`.

<details markdown="1">
<summary>Đáp án Bài 4.1</summary>

Khi $$x = 10^{-12}$$, bước `1 + x` làm tròn mất 12 chữ số thấp nhất của $$x$$ ngay trước khi gọi `log`, nên `math.log(1 + x)` chỉ còn khoảng 4 chữ số đúng. Hàm `math.log1p(x)` dùng xấp xỉ đa thức/hữu tỉ trực tiếp quanh $$0$$, giữ trọn 16 chữ số có nghĩa.

</details>

### Bậc 5: Khám phá mở rộng

**Bài 5.1.** Cài đặt thuật toán **Welford** một lượt ổn định số cho phương sai mẫu (chỉ duyệt dữ liệu đúng một lần mà không bị triệt tiêu số học) và kiểm tra trên tập $$\{10^9 + 1, 10^9 + 2, 10^9 + 3, 10^9 + 4\}$$. Chứng minh ngắn gọn đẳng thức cập nhật của Welford.

## Tóm tắt

<div class="content-box summary-box textbook-block" markdown="1">

- Triệt tiêu số học xảy ra khi trừ hai đại lượng lớn xấp xỉ nhau (như chuỗi đan dấu của $$e^{-20}$$ hay công thức phương sai một lượt), phóng đại sai số làm tròn từ các bước trước.
- Phân tích sai số ngược của Wilkinson tách rạch ròi lỗi do bài toán ($$\kappa_f$$) với lỗi do thuật toán (sai số ngược): $$\text{Sai số xuôi} \lesssim \kappa_f \times \text{Sai số ngược}$$.
- Cộng bù Kahan và cộng nhị phân (pairwise) chặn được sự tích lũy sai số tuyến tính $$O(nu)$$ khi cộng lượng lớn số hạng.

</div>
