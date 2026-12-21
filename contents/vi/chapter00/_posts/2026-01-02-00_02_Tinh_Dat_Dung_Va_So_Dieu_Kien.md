---
layout: post
title: "Tính đặt đúng, số điều kiện và độ nhạy của bài toán"
chapter: '00'
order: 2
lang: vi
categories:
- chapter00
lesson_type: required
excerpt: "Phân biệt bài toán nhạy nhiễu (ill-conditioned) với thuật toán kém ổn định qua đa thức Wilkinson và ma trận Hilbert."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài này, người học có thể:

- phát biểu ba điều kiện đặt đúng theo nghĩa Hadamard;
- tính số điều kiện tương đối $$\kappa_f(x)$$ cho một hàm khả vi và diễn giải hệ số khuếch đại nhiễu;
- phân biệt rõ *số điều kiện* (thuộc tính nội tại của bài toán) với *độ ổn định* (thuộc tính của thuật toán).

</div>

## 1. Bài toán mở đầu

Xét hệ phương trình tuyến tính $$H_n x = b$$ với ma trận Hilbert cấp $$n$$ có phần tử $$(H_n)_{ij} = \frac{1}{i + j - 1}$$ ($$1 \leq i, j \leq n$$). Chọn nghiệm đúng là vectơ toàn số 1, tức $$x^* = (1, 1, \dots, 1)^T$$, rồi tính vế phải $$b = H_n x^*$$.

Bây giờ, giữ nguyên ma trận $$H_n$$ và chỉ nhiễu vế phải $$b$$ ở chữ số thập phân thứ 14 (mức nhiễu tương đối $$10^{-14}$$). Với $$n = 3$$, nghiệm tính được vẫn giữ nguyên khoảng 11 chữ số đúng. Nhưng với $$n = 10$$, ngay cả khi dùng thuật toán giải hệ tuyến tính chuẩn nhất trong thư viện LAPACK, nghiệm tính ra lệch tới mức đổi cả dấu ở nhiều thành phần.

**Câu hỏi:** Sự sụp đổ độ chính xác ở đây là lỗi của thuật toán giải hệ, hay là bản chất cố hữu của chính ma trận $$H_{10}$$?

## 2. Trực giác và Khám phá

Hãy tách bạch hai câu hỏi hoàn toàn khác nhau:

- **Bài toán có "nhạy cảm" với nhiễu đầu vào không?** Đây là câu hỏi về bản chất toán học của ánh xạ $$x \mapsto f(x)$$, hoàn toàn không phụ thuộc vào máy tính hay ngôn ngữ lập trình. Nếu bản thân đầu vào chỉ có sai số đo đạc $$10^{-6}$$ mà nghiệm đúng đã nhảy tới $$10^{-1}$$, thì không có thuật toán thần kỳ nào cứu được kết quả.
- **Thuật toán có tự làm hỏng một bài toán vốn ổn định không?** Như ở Bài 0.1, bài toán tìm nghiệm nhỏ của $$x^2 - 10^8 x + 1 = 0$$ thực ra rất ổn định (nhiễu hệ số $$10^{-16}$$ chỉ làm nghiệm đúng lệch cỡ $$10^{-16}$$), nhưng công thức $$\frac{b - \sqrt{b^2 - 4}}{2}$$ tự gây ra sai số $$25{,}5\%$$.

Jacques Hadamard đưa ra khái niệm *bài toán đặt đúng* (well-posed problem) từ đầu thế kỷ 20 để sàng lọc những bài toán có thể giải được về nguyên lý. Trong tính toán số, điều kiện liên tục của Hadamard là chưa đủ: ta cần biết *mức độ liên tục định lượng* — tức hệ số khuếch đại sai số tương đối. Đại lượng đo hệ số khuếch đại đó chính là **số điều kiện** (condition number).

## 3. Định nghĩa và Kết quả chính

<div class="textbook-definition" markdown="1">
**Định nghĩa 1 (Bài toán đặt đúng theo Hadamard).** Một bài toán tìm nghiệm $$y = f(x)$$ từ dữ liệu đầu vào $$x$$ được gọi là *đặt đúng* (well-posed) nếu thỏa mãn đồng thời ba điều kiện:
1. **Tồn tại:** với mọi dữ liệu hợp lệ $$x$$, tồn tại nghiệm $$y$$.
2. **Duy nhất:** nghiệm $$y$$ là duy nhất.
3. **Liên tục theo dữ liệu:** nghiệm $$y$$ phụ thuộc liên tục vào $$x$$ (nhiễu nhỏ ở $$x$$ chỉ gây nhiễu nhỏ ở $$y$$).

Nếu vi phạm ít nhất một trong ba điều kiện, bài toán gọi là *đặt sai* (ill-posed).
</div>

<div class="textbook-definition" markdown="1">
**Định nghĩa 2 (Số điều kiện tương đối).** Cho ánh xạ $$f \colon X \to Y$$ giữa hai không gian định chuẩn. *Số điều kiện tương đối* của $$f$$ tại $$x \neq 0$$ (với $$f(x) \neq 0$$) được định nghĩa là

$$
\kappa_f(x) = \lim_{\delta \to 0^+} \sup_{0 < \lVert \Delta x \rVert \leq \delta} \frac{\lVert f(x + \Delta x) - f(x) \rVert / \lVert f(x) \rVert}{\lVert \Delta x \rVert / \lVert x \rVert}.
$$

Nếu $$f \colon \mathbb{R} \to \mathbb{R}$$ khả vi tại $$x$$, công thức rút gọn thành

$$
\kappa_f(x) = \frac{\lvert x f'(x) \rvert}{\lvert f(x) \rvert}.
$$
</div>

Khi $$\kappa_f(x)$$ có cỡ $$1$$ đến $$10^2$$, ta gọi bài toán là *điều kiện tốt* (well-conditioned). Khi $$\kappa_f(x)$$ rất lớn (chẳng hạn $$10^8$$ hoặc $$10^{13}$$), bài toán là *điều kiện xấu* (ill-conditioned).

<div class="textbook-theorem" markdown="1">
**Định lý 1 (Quy tắc mất chữ số có nghĩa).** Giả sử bài toán $$y = f(x)$$ có số điều kiện tương đối $$\kappa_f(x) \approx 10^k$$ và dữ liệu đầu vào bị nhiễu tương đối cỡ $$\varepsilon$$ (trên `float64`, $$\varepsilon \approx 10^{-16}$$). Khi đó sai số tương đối nhỏ nhất có thể kỳ vọng ở nghiệm bị chặn dưới bởi bậc

$$
\frac{\lVert \Delta y \rVert}{\lVert y \rVert} \approx \kappa_f(x) \cdot \frac{\lVert \Delta x \rVert}{\lVert x \rVert} \approx 10^k \varepsilon.
$$

Nói cách khác, bài toán có số điều kiện $$10^k$$ sẽ làm mất xấp xỉ $$k$$ chữ số thập phân có nghĩa, ngay cả với thuật toán hoàn hảo.
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.** Với $$f \colon \mathbb{R} \to \mathbb{R}$$ khả vi, khai triển bậc nhất cho $$\Delta y = f(x + \Delta x) - f(x) = f'(x)\Delta x + o(\Delta x)$$. Chia hai vế cho $$f(x)$$ và tách thừa số $$\Delta x / x$$:

$$
\frac{\Delta y}{y} = \frac{x f'(x)}{f(x)} \cdot \frac{\Delta x}{x} + o\!\left(\frac{\Delta x}{x}\right).
$$

Lấy giá trị tuyệt đối hai vế ta thu được hệ số khuếch đại chính là $$\kappa_f(x) = \lvert x f'(x) / f(x) \rvert$$. Nếu $$\lvert \Delta x / x \rvert \approx 10^{-16}$$ và $$\kappa_f(x) \approx 10^k$$ thì $$\lvert \Delta y / y \rvert \approx 10^{-(16 - k)}$$, tức còn lại tối đa khoảng $$16 - k$$ chữ số đúng.
</div>

## 4. Ví dụ minh họa và Tính toán

<div class="textbook-example" markdown="1">
**Ví dụ 1 (Số điều kiện của phép trừ hai số gần nhau).** Xét hàm $$f(x) = x - c$$ với hằng số $$c \neq 0$$. Ta có $$f'(x) = 1$$, suy ra

$$
\kappa_f(x) = \frac{\lvert x \rvert}{\lvert x - c \rvert}.
$$

Khi $$x = 1{,}000001$$ và $$c = 1$$, ta được $$\kappa_f(x) \approx 10^6$$: phép trừ hai số sai khác nhau ở chữ số thứ 7 tự bản thân nó đã là một bài toán điều kiện xấu với hệ số khuếch đại $$10^6$$, làm mất ngay 6 chữ số có nghĩa của dữ liệu vào.
</div>

<div class="textbook-example" markdown="1">
**Ví dụ 2 (Đa thức Wilkinson và ma trận Hilbert).**
1. *Đa thức Wilkinson:* Xét $$W(x) = \prod_{k=1}^{20} (x - k) = x^{20} - 210 x^{19} + \cdots + 20!$$. Các nghiệm đúng là $$1, 2, \dots, 20$$. Nếu chỉ cộng thêm $$2^{-23} \approx 1{,}19 \times 10^{-7}$$ vào duy nhất hệ số của $$x^{19}$$ (nhiễu tương đối nhỏ hơn $$6 \times 10^{-10}$$), nghiệm $$x = 16$$ và $$x = 17$$ không còn là nghiệm thực nữa mà tách thành cặp nghiệm phức liên hợp $$16{,}73 \pm 2{,}81 i$$. Đây là một ví dụ kinh điển cho thấy *bài toán tìm nghiệm đa thức bậc cao theo hệ số đơn thức* có điều kiện cực kỳ xấu.
2. *Ma trận Hilbert:* Với chuẩn Euclid (sẽ học kỹ ở Chương 3), số điều kiện của $$H_n$$ tăng theo hàm mũ của $$n$$:

| Cấp $$n$$ | $$\kappa_2(H_n)$$ | Số chữ số mất trên `float64` |
| --- | --- | --- |
| 3 | $$5{,}241 \times 10^2$$ | $$\approx 3$$ |
| 5 | $$4{,}766 \times 10^5$$ | $$\approx 6$$ |
| 8 | $$1{,}526 \times 10^{10}$$ | $$\approx 10$$ |
| 10 | $$1{,}602 \times 10^{13}$$ | $$\approx 13$$ |

Với $$n = 10$$, $$\kappa_2(H_{10}) \approx 1{,}6 \times 10^{13}$$ nên nhiễu ở chữ số thứ 14 của $$b$$ bị khuếch đại thành sai số cỡ $$10^{-1}$$, trả lời trọn vẹn câu hỏi mở đầu: lỗi nằm ở bản chất ma trận $$H_{10}$$, không phải ở thuật toán.
</div>

## 5. Ứng dụng

- **Chụp cắt lớp và khôi phục ảnh (inverse problems):** Phép làm mờ ảnh là toán tử tích phân làm mịn; bài toán ngược (khử mờ) có số điều kiện tiến ra vô cùng khi độ phân giải tăng. Vì vậy các kỹ thuật khử mờ thực tế luôn phải thêm số hạng chính quy hoá (Tikhonov regularization) để đổi một bài toán đặt sai thành bài toán điều kiện tốt hơn.
- **Hồi quy tuyến tính đa cộng tuyến:** Khi hai biến đầu vào tương quan gần bằng 1, ma trận thiết kế $$X^T X$$ trở nên gần suy biến ($$\kappa$$ lớn), khiến các hệ số hồi quy dao động dữ dội khi thay đổi vài điểm dữ liệu. Ridge regression thêm $$\lambda I$$ vào $$X^T X$$ chính là để giảm số điều kiện.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản

**Bài 1.1.** Tính số điều kiện tương đối $$\kappa_f(x)$$ cho các hàm sau và xác định các vùng $$x$$ mà bài toán trở nên điều kiện xấu:
(a) $$f(x) = \sqrt{x}$$ ($$x > 0$$); (b) $$f(x) = \ln x$$ ($$x > 0$$); (c) $$f(x) = \cos x$$.

<details markdown="1">
<summary>Đáp án Bài 1.1</summary>

(a) $$\kappa_f(x) = \left\lvert \frac{x \cdot \frac{1}{2\sqrt{x}}}{\sqrt{x}} \right\rvert = \frac{1}{2}$$: luôn điều kiện tốt với mọi $$x > 0$$.

(b) $$\kappa_f(x) = \frac{1}{\lvert \ln x \rvert}$$: điều kiện xấu khi $$x \to 1$$ (vì $$\ln x \to 0$$).

(c) $$\kappa_f(x) = \lvert x \tan x \rvert$$: điều kiện xấu gần các điểm $$x = \frac{\pi}{2} + k\pi$$ (nơi $$\cos x = 0$$) và khi $$\lvert x \rvert$$ lớn.

</details>

### Bậc 2: Hiểu khái niệm

**Bài 2.1.** Phân loại bốn tình huống sau theo hai trục *(điều kiện tốt / xấu)* và *(thuật toán ổn định / không ổn định)*:
(a) Giải $$x^2 - 10^8 x + 1 = 0$$ bằng công thức $$\frac{b - \sqrt{b^2 - 4}}{2}$$;
(b) Giải $$H_{12} x = b$$ bằng khử Gauss có chọn trụ phần tử chính.

<details markdown="1">
<summary>Đáp án Bài 2.1</summary>

(a) Bài toán **điều kiện tốt**, thuật toán **không ổn định**.

(b) Bài toán **điều kiện xấu** ($$\kappa_2(H_{12}) > 10^{16}$$), thuật toán **ổn định** (nhưng không thể vượt quá giới hạn nội tại của bài toán).

</details>

### Bậc 3: Phân tích và Chứng minh

**Bài 3.1.** Cho $$f(x) = x^n$$ với $$n \in \mathbb{N}$$. Tính $$\kappa_f(x)$$. Sau đó xét hàm hợp $$h(x) = g(f(x))$$ với $$f, g$$ khả vi và khác $$0$$ tại điểm xét; chứng minh rằng $$\kappa_h(x) = \kappa_g(f(x)) \cdot \kappa_f(x)$$.

<details markdown="1">
<summary>Đáp án Bài 3.1</summary>

Với $$f(x) = x^n$$: $$\kappa_f(x) = \left\lvert \frac{x \cdot n x^{n-1}}{x^n} \right\rvert = n$$.

Với hàm hợp $$h = g \circ f$$:

$$
\kappa_h(x) = \left\lvert \frac{x g'(f(x)) f'(x)}{g(f(x))} \right\rvert = \left\lvert \frac{f(x) g'(f(x))}{g(f(x))} \right\rvert \cdot \left\lvert \frac{x f'(x)}{f(x)} \right\rvert = \kappa_g(f(x)) \cdot \kappa_f(x).
$$

</details>

### Bậc 4: So sánh và Tư duy phản biện

**Bài 4.1.** Hai phép tính $$\sqrt{x + 1} - \sqrt{x}$$ và $$\frac{1}{\sqrt{x + 1} + \sqrt{x}}$$ biểu diễn cùng một hàm $$f(x)$$ khi $$x \to +\infty$$. Tính $$\kappa_f(x)$$ của chính hàm $$f(x)$$, rồi giải thích vì sao cách tính thứ nhất bị mất chữ số có nghĩa dù bản thân hàm $$f(x)$$ lại có điều kiện rất tốt.

<details markdown="1">
<summary>Đáp án Bài 4.1</summary>

Ta có $$f'(x) = \frac{1}{2\sqrt{x+1}} - \frac{1}{2\sqrt{x}} = \frac{-1}{2\sqrt{x(x+1)}(\sqrt{x+1}+\sqrt{x})}$$, nên

$$
\kappa_f(x) = \frac{x}{2\sqrt{x(x+1)}} = \frac{1}{2}\sqrt{\frac{x}{x+1}} < \frac{1}{2}.
$$

Bản thân hàm $$f$$ có $$\kappa_f(x) < 1/2$$ (điều kiện rất tốt). Cách tính thứ nhất phân rã $$f$$ thành bước trung gian trừ hai số gần bằng nhau $$\sqrt{x+1} - \sqrt{x}$$, đưa vào một bài toán con điều kiện xấu có hệ số khuếch đại cỡ $$2x$$. Cách thứ hai chỉ dùng phép cộng hai số dương (điều kiện tốt) và phép chia (điều kiện tốt), nên giữ được độ ổn định.

</details>

### Bậc 5: Khám phá mở rộng

**Bài 5.1.** Thử tính bằng Python độ nhạy nghiệm của đa thức bậc 10 khi chuyển từ cơ sở đơn thức $$\{1, x, \dots, x^{10}\}$$ sang cơ sở đa thức Chebyshev $$\{T_0(x), \dots, T_{10}(x)\}$$ trên $$[-1, 1]$$. Cơ sở nào ổn định hơn khi nhiễu hệ số ở mức $$10^{-8}$$?

## Tóm tắt

<div class="content-box summary-box textbook-block" markdown="1">

- Một bài toán đặt đúng theo Hadamard phải có nghiệm tồn tại, duy nhất và phụ thuộc liên tục vào dữ liệu.
- **Số điều kiện tương đối** $$\kappa_f(x)$$ đo hệ số khuếch đại sai số tương đối của *bài toán*; với $$\kappa_f(x) \approx 10^k$$, mọi thuật toán đều mất tối thiểu khoảng $$k$$ chữ số có nghĩa.
- Đừng nhầm lỗi do bài toán điều kiện xấu (như ma trận Hilbert $$H_{10}$$) với lỗi do thuật toán kém ổn định (như công thức bậc hai trừ hai số gần nhau).

</div>
