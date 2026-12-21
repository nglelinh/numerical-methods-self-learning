---
layout: post
title: "Biểu diễn dấu phẩy động chuẩn IEEE 754 và epsilon máy"
chapter: '01'
order: 1
lang: vi
categories:
- chapter01
lesson_type: required
excerpt: "Cấu trúc bit của số dấu phẩy động 64-bit, lý do 0.1 + 0.2 khác 0.3, số dưới chuẩn (subnormal) và đơn vị làm tròn epsilon máy."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài này, người học có thể:

- giải mã và mã hóa một số thực sang dạng nhị phân chuẩn hóa IEEE 754 `float64` (1 bit dấu, 11 bit mũ lệch 1023, 52 bit định trị);
- tính khoảng cách giữa hai số dấu phẩy động kề nhau (ULP) và định nghĩa chính xác epsilon máy $$\varepsilon_{\text{mach}}$$;
- giải thích vai trò của số dưới chuẩn (subnormal), tràn trên (`Inf`), tràn dưới (`0`) và `NaN` trong tính toán số.

</div>

## 1. Bài toán mở đầu

Gõ `0.1 + 0.2 == 0.3` vào Python, C++, Java hay JavaScript, câu trả lời đều là `False`. In ra 20 chữ số thập phân của từng số trong chuẩn 64-bit:

- `0.1` được lưu thành $$0{,}100000000000000005551\ldots$$
- `0.2` được lưu thành $$0{,}200000000000000011102\ldots$$
- `0.1 + 0.2` thành $$0{,}300000000000000044409\ldots$$
- `0.3` được lưu thành $$0{,}299999999999999988898\ldots$$

Không có lỗi phần cứng nào ở đây. Trong hệ cơ số 10, phân số $$1/3 = 0{,}3333\ldots$$ vô hạn tuần hoàn; tương tự, trong hệ nhị phân (cơ số 2), $$1/10$$ là một chuỗi bit vô hạn tuần hoàn:

$$
(0{,}1)_{10} = (0{,}00011001100110011\ldots)_2 = 1{,}\overline{1001}_2 \times 2^{-4}.
$$

**Câu hỏi:** Chuẩn IEEE 754 cắt ngắn và làm tròn chuỗi bit vô hạn này như thế nào trong đúng 64 bit, và sai số tương đối lớn nhất của phép làm tròn đó bằng bao nhiêu?

## 2. Trực giác và Khám phá

Để lưu số thực từ cỡ nguyên tử ($$10^{-300}$$) tới cỡ thiên văn ($$10^{300}$$) trong cùng một thanh ghi 64 bit, máy tính dùng ký hiệu khoa học nhị phân:

$$
x = (-1)^s \cdot (1{,}b_1 b_2 \cdots b_{52})_2 \cdot 2^{e},
$$

trong đó $$s \in \{0, 1\}$$ là bit dấu, $$e \in [-1022, 1023]$$ là số mũ, và phần định trị (significand) luôn bắt đầu bằng chữ số `1` đứng trước dấu phẩy nhị phân. Vì chữ số đầu tiên này *luôn bằng 1* với mọi số chuẩn hóa khác không, chuẩn IEEE 754 không cần lưu nó — tiết kiệm được 1 bit miễn phí (gọi là *hidden bit*), nâng tổng độ chính xác lên $$53$$ bit nhị phân.

Một tính chất hình học rất quan trọng: tập số dấu phẩy động $$\mathbb{F}$$ **không phân bố đều** trên trục số thực. Trên mỗi khoảng $$[2^e, 2^{e+1})$$ có đúng $$2^{52}$$ số dấu phẩy động cách đều nhau một khoảng $$\text{ulp}(x) = 2^{e - 52}$$. Khi $$e$$ tăng thêm $$1$$, khoảng cách giữa hai số kề nhau tăng gấp đôi:

- Trên $$[1, 2)$$, hai số kề nhau cách nhau $$2^{-52} \approx 2{,}22 \times 10^{-16}$$.
- Trên $$[2^{52}, 2^{53})$$, hai số kề nhau cách nhau đúng $$1$$: mọi số nguyên tới $$2^{53} \approx 9{,}007 \times 10^{15}$$ đều biểu diễn chính xác tuyệt đối, nhưng $$2^{53} + 1$$ bị làm tròn về lại $$2^{53}$$.
- Trên $$[2^{53}, 2^{54})$$, chỉ còn lưu được các số nguyên chẵn!

Nhờ cách giãn khoảng theo lũy thừa của $$2$$, *sai số tương đối* của phép làm tròn giữ nguyên ở mức xấp xỉ hằng số trên toàn bộ dải chuẩn hóa, thay vì bùng nổ ở các số nhỏ.

## 3. Định nghĩa và Kết quả chính

<div class="textbook-definition" markdown="1">
**Định nghĩa 1 (Chuẩn IEEE 754 `binary64` / `float64`).** Một số dấu phẩy động 64-bit gồm ba trường bit:
- $$1$$ bit dấu $$s \in \{0, 1\}$$;
- $$11$$ bit mũ lưu số nguyên không dấu $$E \in \{0, 1, \dots, 2047\}$$ với độ lệch (bias) $$1023$$;
- $$52$$ bit phần lẻ $$f = \sum_{k=1}^{52} b_k 2^{-k}$$.

Giá trị của số được quy định theo ba miền của $$E$$:
1. **Số chuẩn hóa** ($$1 \leq E \leq 2046$$): $$x = (-1)^s (1 + f)\, 2^{E - 1023}$$.
2. **Số dưới chuẩn — subnormal** ($$E = 0$$): $$x = (-1)^s f \cdot 2^{-1022}$$ (cho phép lấp dần khoảng trống quanh $$0$$, gọi là *gradual underflow*; khi $$f = 0$$ ta có $$+0$$ và $$-0$$).
3. **Giá trị đặc biệt** ($$E = 2047$$): $$\pm \infty$$ nếu $$f = 0$$, và `NaN` (Not a Number) nếu $$f \neq 0$$.
</div>

So sánh nhanh hai chuẩn phổ biến nhất trong tính toán khoa học và học máy:

| Chuẩn | Tổng bit | Bit mũ (bias) | Bit phần lẻ ($$p$$) | $$\varepsilon_{\text{mach}} = 2^{-(p-1)}$$ | Dải chuẩn hóa dương |
| --- | --- | --- | --- | --- | --- |
| `float32` (single) | 32 | 8 (127) | 23 ($$p = 24$$) | $$2^{-23} \approx 1{,}19 \times 10^{-7}$$ | $$[1{,}18 \times 10^{-38},\; 3{,}40 \times 10^{38}]$$ |
| `float64` (double) | 64 | 11 (1023) | 52 ($$p = 53$$) | $$2^{-52} \approx 2{,}22 \times 10^{-16}$$ | $$[2{,}23 \times 10^{-308},\; 1{,}80 \times 10^{308}]$$ |

<div class="textbook-definition" markdown="1">
**Định nghĩa 2 (Epsilon máy và đơn vị làm tròn).** *Epsilon máy* $$\varepsilon_{\text{mach}}$$ là khoảng cách từ $$1$$ tới số dấu phẩy động lớn hơn $$1$$ gần nhất:

$$
\varepsilon_{\text{mach}} = 2^{-(p - 1)} \qquad (= 2^{-52} \approx 2{,}220446 \times 10^{-16} \text{ ở } \texttt{float64}).
$$

*Đơn vị làm tròn* (unit roundoff) $$u$$ là chặn trên sai số tương đối khi làm tròn về số gần nhất (round-to-nearest-even):

$$
u = \frac{1}{2} \varepsilon_{\text{mach}} = 2^{-p} \qquad (= 2^{-53} \approx 1{,}110223 \times 10^{-16} \text{ ở } \texttt{float64}).
$$
</div>

*(Chú ý: một số tài liệu như Trefethen–Bau ký hiệu $$\varepsilon_{\text{machine}} = 2^{-53}$$ tức là $$u$$, trong khi chuẩn IEEE/MATLAB/NumPy `np.finfo(float).eps` trả về $$2^{-52}$$. Trong khoá học này ta tách rõ $$\varepsilon_{\text{mach}} = 2^{-52}$$ và $$u = \frac{1}{2}\varepsilon_{\text{mach}} = 2^{-53}$$ để tránh nhầm hệ số 2.)*

<div class="textbook-theorem" markdown="1">
**Định lý 1 (Mô hình cơ bản của phép làm tròn IEEE 754).** Với mọi số thực $$x$$ nằm trong dải chuẩn hóa của chuẩn `float64`, ký hiệu $$\operatorname{fl}(x)$$ là số dấu phẩy động gần $$x$$ nhất (chọn bit cuối chẵn nếu nằm chính giữa). Khi đó tồn tại $$\delta \in \mathbb{R}$$ sao cho

$$
\operatorname{fl}(x) = x(1 + \delta), \qquad \lvert \delta \rvert \leq u = \frac{1}{2}\varepsilon_{\text{mach}} = 2^{-53}.
$$
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.** Không mất tính tổng quát giả sử $$x > 0$$ và $$2^e \leq x < 2^{e+1}$$. Trên khoảng $$[2^e, 2^{e+1})$$, các số dấu phẩy động cách đều nhau một khoảng $$\text{ulp}(x) = 2^{e - 52}$$. Do chọn số gần nhất, sai số tuyệt đối thỏa mãn

$$
\lvert \operatorname{fl}(x) - x \rvert \leq \frac{1}{2} \cdot 2^{e - 52} = 2^{e - 53}.
$$

Chia hai vế cho $$x \geq 2^e$$ ta thu được

$$
\lvert \delta \rvert = \frac{\lvert \operatorname{fl}(x) - x \rvert}{x} \leq \frac{2^{e - 53}}{2^e} = 2^{-53} = u.
$$
</div>

Chuẩn IEEE 754 còn bảo đảm *làm tròn đúng* (correctly rounded arithmetic) cho mọi phép toán cơ bản $$\circ \in \{+, -, \times, /, \sqrt{\cdot}\}$$, tức là

$$
\operatorname{fl}(x \circ y) = (x \circ y)(1 + \delta), \qquad \lvert \delta \rvert \leq u,
$$

miễn là không xảy ra tràn trên hoặc tràn dưới.

## 4. Ví dụ minh họa và Tính toán

<div class="textbook-example" markdown="1">
**Ví dụ 1 (Mã hóa $$-6{,}5$$ sang chuẩn IEEE 754 `float64`).**
- Dấu âm nên $$s = 1$$.
- Đổi sang nhị phân: $$6{,}5 = 4 + 2 + 0{,}5 = (110{,}1)_2 = 1{,}101_2 \times 2^2$$.
- Số mũ thật $$e = 2 \implies E = 2 + 1023 = 1025 = (10000000001)_2$$.
- Phần lẻ sau dấu phẩy: $$101$$ theo sau bởi $$49$$ chữ số $$0$$.

Chuỗi 64 bit hoàn chỉnh là `1 | 10000000001 | 101000...0`. Do $$6{,}5$$ là tổng hữu hạn các lũy thừa của $$2$$, nó được biểu diễn *chính xác tuyệt đối* không có sai số làm tròn.
</div>

<div class="textbook-example" markdown="1">
**Ví dụ 2 (Giải thích bit-by-bit vì sao `0.1 + 0.2 != 0.3`).** Ta có $$0{,}1 = 1{,}\overline{1001}_2 \times 2^{-4}$$, nên $$E = 1023 - 4 = 1019 = (01111111011)_2$$. 52 bit phần lẻ lặp mẫu `1001` đúng 13 lần; bit thứ 53 là `1` và phần còn lại lớn hơn nửa ULP nên phải làm tròn lên, biến bốn bit cuối từ `1001` thành `1010`. Kết quả:

$$
\operatorname{fl}(0{,}1) = 0{,}1 + \frac{2}{5} \cdot 2^{-55} \approx 0{,}1 + 5{,}551 \times 10^{-18}.
$$

Tương tự, $$\operatorname{fl}(0{,}2) = 2\operatorname{fl}(0{,}1)$$ cũng bị làm tròn *lên*. Tổng $$\operatorname{fl}(0{,}1) + \operatorname{fl}(0{,}2)$$ làm tròn lên thêm lần nữa thành $$0{,}3000000000000000444\ldots$$, trong khi $$\operatorname{fl}(0{,}3)$$ lại làm tròn *xuống* thành $$0{,}2999999999999999889\ldots$$. Hai số cách nhau đúng $$1\;\text{ulp}(0{,}3) = 2^{-54} \approx 5{,}55 \times 10^{-17}$$.
</div>

## 5. Ứng dụng

- **Tài chính và kế toán:** Không bao giờ dùng `float64` để lưu tiền tệ vì những sai lệch $$10^{-17}$$ tích lũy qua hàng triệu giao dịch làm lệch sổ cái; hệ thống tài chính dùng số nguyên theo đơn vị nhỏ nhất (cent/đồng) hoặc kiểu thập phân chính xác (`Decimal`).
- **Huấn luyện mô hình AI với `float16` / `bfloat16`:** `float16` chỉ có 5 bit mũ (tràn trên ngay ở $$65\,504$$) nên gradient dễ thành `Inf` hoặc tràn dưới về `0` (cần kỹ thuật *loss scaling*). `bfloat16` hy sinh phần lẻ xuống còn 7 bit để giữ nguyên 8 bit mũ như `float32`, tránh tràn dải khi huấn luyện mạng sâu.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản

**Bài 1.1.** Viết biểu diễn IEEE 754 `float64` (ghi rõ bit dấu $$s$$, 11 bit mũ $$E$$ và các bit đầu của phần lẻ) cho: (a) $$12{,}75$$; (b) $$-0{,}375$$.

<details markdown="1">
<summary>Đáp án Bài 1.1</summary>

(a) $$12{,}75 = (1100{,}11)_2 = 1{,}10011_2 \times 2^3$$: $$s = 0$$, $$E = 1026 = (10000000010)_2$$, phần lẻ `1001100...0`.

(b) $$-0{,}375 = -(0{,}011)_2 = -1{,}1_2 \times 2^{-2}$$: $$s = 1$$, $$E = 1021 = (01111111101)_2$$, phần lẻ `1000...0`.

</details>

**Bài 1.2.** Tính giá trị của $$\operatorname{fl}(1 + 2^{-53})$$ và $$\operatorname{fl}(1 + 2^{-53} + 2^{-53})$$ trong chuẩn `float64` (làm tròn về số chẵn gần nhất).

<details markdown="1">
<summary>Đáp án Bài 1.2</summary>

$$1 + 2^{-53}$$ nằm chính giữa $$1$$ (bit cuối `0`, chẵn) và $$1 + 2^{-52}$$ (bit cuối `1`, lẻ), nên làm tròn về số chẵn gần nhất cho $$\operatorname{fl}(1 + 2^{-53}) = 1$$. Do phép cộng thực hiện từ trái sang phải, $$\operatorname{fl}\bigl(\operatorname{fl}(1 + 2^{-53}) + 2^{-53}\bigr) = \operatorname{fl}(1 + 2^{-53}) = 1$$, dù $$1 + (2^{-53} + 2^{-53}) = 1 + 2^{-52} > 1$$!

</details>

### Bậc 2: Hiểu khái niệm

**Bài 2.1.** Tại sao chuẩn IEEE 754 lại phải có *số dưới chuẩn* (subnormal) thay vì đẩy mọi số nhỏ hơn $$2^{-1022}$$ thẳng về $$0$$?

<details markdown="1">
<summary>Đáp án Bài 2.1</summary>

Không có số dưới chuẩn, nếu $$x \neq y$$ rất gần $$2^{-1022}$$ (ví dụ $$x = 1{,}5 \times 2^{-1022}$$ và $$y = 1{,}25 \times 2^{-1022}$$), hiệu $$x - y = 0{,}25 \times 2^{-1022}$$ sẽ bị tràn dưới về $$0$$, phá vỡ tính chất cơ bản $$x - y = 0 \iff x = y$$. Số dưới chuẩn bảo toàn khẳng định $$x - y = 0 \iff x = y$$ trên toàn bộ tập số hữu hạn.

</details>

### Bậc 3: Phân tích và Chứng minh

**Bài 3.1.** Chứng minh rằng trong chuẩn `float64`, số dương chuẩn hóa nhỏ nhất là $$2^{-1022}$$ và số dương dưới chuẩn nhỏ nhất khác không là $$2^{-1074}$$. Có tất cả bao nhiêu số dấu phẩy động dương chuẩn hóa trong `float64`?

<details markdown="1">
<summary>Đáp án Bài 3.1</summary>

Số chuẩn hóa dương nhỏ nhất ứng với $$E = 1, f = 0$$: $$1{,}0 \times 2^{1 - 1023} = 2^{-1022}$$. Số dưới chuẩn dương nhỏ nhất ứng với $$E = 0, b_{52} = 1$$ (các bit khác $$0$$): $$2^{-52} \cdot 2^{-1022} = 2^{-1074}$$. Số lượng số dương chuẩn hóa là $$2046 \times 2^{52}$$ (ứng với $$E \in \{1, \dots, 2046\}$$ và $$2^{52}$$ tổ hợp phần lẻ).

</details>

### Bậc 4: So sánh và Tư duy phản biện

**Bài 4.1.** So sánh phép cộng dấu phẩy động với phép cộng trên trường $$\mathbb{R}$$: các tính chất giao hoán, kết hợp và phân phối có còn đúng trong chuẩn IEEE 754 không? Đưa ra phản ví dụ cụ thể cho mỗi tính chất bị phá vỡ.

<details markdown="1">
<summary>Đáp án Bài 4.1</summary>

- *Giao hoán* ($$a \oplus b = b \oplus a$$): **vẫn đúng** (vì kết quả đúng $$a + b = b + a$$ được làm tròn cùng quy tắc).
- *Kết hợp*: **sai**. Ví dụ $$(10^{16} + (-10^{16})) + 1 = 1$$ nhưng $$10^{16} + ((-10^{16}) + 1) = 0$$ trên `float64`.
- *Phân phối*: **sai**. Ví dụ với $$a = 10^{16}, b = 1, c = 1$$ hoặc $$a = 1/3, b = 1, c = 2$$ có thể lệch $$1$$ ULP giữa $$a \otimes (b \oplus c)$$ và $$(a \otimes b) \oplus (a \otimes c)$$.

</details>

### Bậc 5: Khám phá mở rộng

**Bài 5.1.** Dùng mô-đun `struct` trong Python để viết một hàm ngắn hiển thị bit dấu, 11 bit mũ và 52 bit phần lẻ của một số `float` bất kỳ. Kiểm tra biểu diễn bit của `0.0`, `-0.0`, `float('inf')`, `float('nan')` và `2.0**-1074`. Điều gì xảy ra khi tính `0.0 == -0.0` và `1.0 / 0.0` so với `1.0 / (-0.0)`?

## Tóm tắt

<div class="content-box summary-box textbook-block" markdown="1">

- Chuẩn IEEE 754 `float64` dùng 1 bit dấu, 11 bit mũ lệch 1023 và 52 bit phần lẻ (53 bit chính xác nhờ hidden bit).
- Khoảng cách giữa các số dấu phẩy động giãn theo $$2^e$$, nhờ đó sai số làm tròn tương đối luôn bị chặn bởi đơn vị làm tròn $$u = \frac{1}{2}\varepsilon_{\text{mach}} = 2^{-53} \approx 1{,}11 \times 10^{-16}$$.
- Phép cộng dấu phẩy động giữ tính giao hoán nhưng **mất tính kết hợp và phân phối**; các phân số thập phân đơn giản như $$0{,}1$$ không biểu diễn chính xác trong hệ nhị phân.

</div>
