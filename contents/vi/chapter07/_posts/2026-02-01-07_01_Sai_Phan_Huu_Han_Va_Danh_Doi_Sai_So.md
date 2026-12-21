---
layout: post
title: "Sai phân hữu hạn và đánh đổi sai số chặt cụt – làm tròn"
chapter: '07'
order: 1
lang: vi
categories:
- chapter07
lesson_type: required
excerpt: "Xây dựng công thức sai phân tiến, lùi và trung tâm từ khai triển Taylor, phân tích điểm cân bằng giữa sai số chặt cụt và sai số làm tròn, và tính bước tối ưu."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Thiết lập các công thức sai phân tiến, sai phân lùi, sai phân trung tâm cho đạo hàm bậc một và bậc hai bằng khai triển Taylor hoặc đa thức nội suy.
- Giải thích tại sao giảm bước $$h$$ xuống quá nhỏ làm sai số tính đạo hàm tăng vọt trở lại trong số học dấu phẩy động IEEE 754.
- Tính bước tối ưu $$h_{\text{opt}}$$ cho sai phân bậc một ($$h \sim \varepsilon_{\text{mach}}^{1/2}$$) và sai phân trung tâm bậc hai ($$h \sim \varepsilon_{\text{mach}}^{1/3}$$).
- Sử dụng phép tính bước ảo (complex-step differentiation) để tránh triệt tiêu số học khi hàm giải tích cho phép đánh giá trên mặt phẳng phức.

</div>

## 1. Bài toán mở đầu

Giả sử bạn cần tính gần đúng đạo hàm của $$f(x) = \sin x$$ tại $$x = 1$$ (giá trị chính xác $$\cos(1) \approx 0.5403023058681398$$) bằng công thức định nghĩa đạo hàm trong giải tích:

$$D_+ f(x; h) = \frac{f(x+h) - f(x)}{h}.$$

Trực giác giải tích bảo rằng bước $$h$$ càng nhỏ thì kết quả càng sát $$\cos(1)$$. Tuy nhiên, khi chạy thử trong Python với độ chính xác kép (`float64`, $$\varepsilon_{\text{mach}} \approx 2.22 \times 10^{-16}$$), sai số tuyệt đối của sai phân tiến và sai phân trung tâm biến thiên theo một đường chữ V rõ rệt:

- Tại $$h = 10^{-1}$$, sai số sai phân tiến là $$4.29 \times 10^{-2}$$; sai phân trung tâm là $$9.00 \times 10^{-4}$$.
- Tại $$h = 10^{-5}$$, sai phân trung tâm chạm đáy gần $$1.11 \times 10^{-11}$$.
- Tại $$h = 10^{-8}$$, sai phân tiến chạm đáy $$2.97 \times 10^{-9}$$, nhưng sai phân trung tâm đã bắt đầu xấu đi ($$2.58 \times 10^{-9}$$).
- Tại $$h = 10^{-12}$$, cả hai đều hỏng nặng: sai phân tiến sai tới $$4.32 \times 10^{-5}$$ và sai phân trung tâm sai tới $$1.23 \times 10^{-5}$$.

Tại sao một công thức tưởng như càng thu nhỏ $$h$$ càng đúng lại sụp đổ khi $$h = 10^{-12}$$? Câu trả lời nằm ở cuộc giằng co giữa hai nguồn sai số đối nghịch: sai số chặt cụt (truncation error) và sai số làm tròn (roundoff error).

## 2. Trực giác và khám phá

Đạo hàm số là một bài toán **kém ổn định** (ill-posed) theo nghĩa nhẹ: khi $$h$$ nhỏ, tử số $$f(x+h) - f(x)$$ là hiệu của hai số gần bằng nhau. Trong hệ số dấu phẩy động, phép trừ hai số gần nhau gây ra hiện tượng **triệt tiêu thảm khốc** (catastrophic cancellation), xóa mất các chữ số có nghĩa ở đầu. Sau đó, ta lại chia sai số làm tròn cỡ $$\varepsilon_{\text{mach}} \lvert f(x) \rvert$$ cho một số rất nhỏ $$h$$, khuếch đại nhiễu lên theo tỷ lệ $$O(\varepsilon_{\text{mach}} / h)$$.

Ngược lại, nếu chọn $$h$$ quá lớn, các số hạng bậc cao bị bỏ qua trong khai triển Taylor—tức sai số chặt cụt—sẽ chi phối. Nếu biểu diễn logarit của tổng sai số theo $$\log_{10} h$$, ta thấy hai đường thẳng cắt nhau tạo thành đáy chữ V: nhánh bên phải có độ dốc dương $$+p$$ (do sai số chặt cụt $$O(h^p)$$), còn nhánh bên trái có độ dốc âm $$-1$$ (do sai số làm tròn $$O(\varepsilon_{\text{mach}}/h)$$). Đáy chữ V chính là ngưỡng chính xác tốt nhất mà công thức sai phân hữu hạn đạt được trên phần cứng dấu phẩy động.

## 3. Định nghĩa hình thức và kết quả chính

**Định nghĩa 3.1 (Các công thức sai phân cơ bản).** Cho hàm $$f$$ khả vi liên tục đủ cấp quanh $$x$$ và bước $$h > 0$$. Các công thức sai phân chuẩn cho đạo hàm bậc một và bậc hai gồm:

1. **Sai phân tiến (forward difference):**
   $$D_+ f(x; h) = \frac{f(x+h) - f(x)}{h}.$$
2. **Sai phân lùi (backward difference):**
   $$D_- f(x; h) = \frac{f(x) - f(x-h)}{h}.$$
3. **Sai phân trung tâm bậc một (central difference):**
   $$D_0 f(x; h) = \frac{f(x+h) - f(x-h)}{2h}.$$
4. **Sai phân trung tâm bậc hai (second-order central difference):**
   $$D_0^2 f(x; h) = \frac{f(x+h) - 2f(x) + f(x-h)}{h^2}.$$

**Định lý 3.2 (Biểu thức sai số chặt cụt).** Với $$f \in C^4$$ trên đoạn chứa $$x-h$$ và $$x+h$$, tồn tại các điểm $$\xi_1, \xi_2, \xi_3$$ nằm giữa $$x-h$$ và $$x+h$$ sao cho:

$$D_+ f(x; h) - f'(x) = \frac{h}{2} f''(\xi_1) = O(h),$$

$$D_0 f(x; h) - f'(x) = \frac{h^2}{6} f'''(\xi_2) = O(h^2),$$

$$D_0^2 f(x; h) - f''(x) = \frac{h^2}{12} f^{(4)}(\xi_3) = O(h^2).$$

*Chứng minh.* Khai triển Taylor quanh $$x$$ cho $$f(x+h)$$ và $$f(x-h)$$:

$$f(x+h) = f(x) + h f'(x) + \frac{h^2}{2} f''(x) + \frac{h^3}{6} f'''(x) + \frac{h^4}{24} f^{(4)}(\eta_+),$$

$$f(x-h) = f(x) - h f'(x) + \frac{h^2}{2} f''(x) - \frac{h^3}{6} f'''(x) + \frac{h^4}{24} f^{(4)}(\eta_-).$$

Lấy hai phương trình trừ nhau, các số hạng bậc chẵn triệt tiêu; chia cho $$2h$$ thu được sai số $$O(h^2)$$ cho $$D_0 f$$. Lấy hai phương trình cộng lại rồi trừ $$2f(x)$$, các số hạng bậc lẻ triệt tiêu; chia cho $$h^2$$ thu được sai số $$O(h^2)$$ cho $$D_0^2 f$$.

**Định lý 3.3 (Bước tối ưu cân bằng chặt cụt – làm tròn).** Giả sử mỗi lần đánh giá $$\tilde{f}(x)$$ chịu sai số làm tròn bị chặn bởi $$\delta \approx \varepsilon_{\text{mach}} \lvert f(x) \rvert$$.

- Với **sai phân tiến**, tổng chặn trên sai số có dạng
  $$E_+(h) = \frac{M_2}{2} h + \frac{2\delta}{h}, \qquad M_2 = \sup \lvert f'' \rvert.$$
  Đặt $$E_+'(h) = 0$$ cho bước tối ưu và sai số cực tiểu:
  $$h_{\text{opt}, +} = 2\sqrt{\frac{\delta}{M_2}} \sim \varepsilon_{\text{mach}}^{1/2}, \qquad E_+(h_{\text{opt}, +}) = 2\sqrt{M_2 \delta} \sim \varepsilon_{\text{mach}}^{1/2}.$$
- Với **sai phân trung tâm**, tổng chặn trên sai số có dạng
  $$E_0(h) = \frac{M_3}{6} h^2 + \frac{\delta}{h}, \qquad M_3 = \sup \lvert f''' \rvert.$$
  Đặt $$E_0'(h) = 0$$ cho:
  $$h_{\text{opt}, 0} = \left(\frac{3\delta}{M_3}\right)^{1/3} \sim \varepsilon_{\text{mach}}^{1/3}, \qquad E_0(h_{\text{opt}, 0}) \sim \varepsilon_{\text{mach}}^{2/3}.$$

Trong chuẩn `float64` ($$\varepsilon_{\text{mach}} \approx 2.22 \times 10^{-16}$$), sai phân tiến chỉ đạt tối đa khoảng 8 chữ số đúng (sai số cỡ $$10^{-8}$$ tại $$h \approx 1.5 \times 10^{-8}$$), còn sai phân trung tâm đạt khoảng 10 đến 11 chữ số đúng (sai số cỡ $$10^{-11}$$ tại $$h \approx 6 \times 10^{-6}$$).

**Mệnh đề 3.4 (Vi phân bước ảo — Complex-Step Differentiation).** Nếu $$f$$ là hàm giải tích thực trên miền mở chứa $$x$$ và mở rộng được sang mặt phẳng phức, thì với $$h > 0$$ rất nhỏ:

$$f'(x) = \frac{\operatorname{Im} f(x + i h)}{h} + O(h^2).$$

Vì không có phép trừ giữa hai giá trị hàm gần nhau, phương pháp bước ảo **không bị triệt tiêu số học**. Có thể chọn $$h = 10^{-20}$$ hay $$h = 10^{-50}$$ để đạt độ chính xác sát $$\varepsilon_{\text{mach}}$$ (15–16 chữ số đúng).

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Kiểm chứng bảng sai số cho $$f(x) = \sin x$$ tại $$x = 1$$).** Giá trị đúng là $$f'(1) = \cos(1) \approx 0.5403023058681398$$. Các kết quả đo trong chuẩn IEEE 754 `float64`:

| Bước $$h$$ | Sai số sai phân tiến $$\lvert D_+ f - \cos 1 \rvert$$ | Sai số sai phân trung tâm $$\lvert D_0 f - \cos 1 \rvert$$ | Chế độ chi phối |
| :--- | :--- | :--- | :--- |
| $$10^{-1}$$ | $$4.29 \times 10^{-2}$$ | $$9.00 \times 10^{-4}$$ | Sai số chặt cụt |
| $$10^{-3}$$ | $$4.21 \times 10^{-4}$$ | $$9.01 \times 10^{-8}$$ | Sai số chặt cụt |
| $$10^{-5}$$ | $$4.21 \times 10^{-6}$$ | $$1.11 \times 10^{-11}$$ | Đáy tối ưu của $$D_0$$ |
| $$10^{-8}$$ | $$2.97 \times 10^{-9}$$ | $$2.58 \times 10^{-9}$$ | Đáy tối ưu của $$D_+$$; $$D_0$$ bắt đầu nhiễu |
| $$10^{-12}$$ | $$4.32 \times 10^{-5}$$ | $$1.23 \times 10^{-5}$$ | Sai số làm tròn áp đảo |

Quan sát tốc độ giảm sai số khi $$h$$ giảm 100 lần từ $$10^{-1}$$ xuống $$10^{-3}$$: sai phân tiến giảm đúng 100 lần (bậc $$O(h)$$), trong khi sai phân trung tâm giảm đúng $$100^2 = 10^4$$ lần (bậc $$O(h^2)$$). Khi $$h$$ vượt qua ngưỡng $$\varepsilon_{\text{mach}}^{1/3} \approx 6 \times 10^{-6}$$, sai phân trung tâm bị nhiễu làm tròn đẩy ngược lên, thậm chí tại $$h = 10^{-8}$$ sai số hai phương pháp gần ngang nhau.

**Ví dụ 4.2 (Công thức một phía bậc hai tại biên).** Khi chỉ có dữ liệu từ biên trái $$x, x+h, x+2h$$ (không có $$x-h$$), ta tìm tổ hợp tuyến tính $$a f(x) + b f(x+h) + c f(x+2h)$$ triệt tiêu số hạng $$f(x)$$ và $$f''(x)$$ trong khai triển Taylor:

$$a + b + c = 0, \qquad b + 2c = \frac{1}{h}, \qquad b + 4c = 0.$$

Giải hệ thu được $$a = -3/(2h)$$, $$b = 2/h$$, $$c = -1/(2h)$$, dẫn tới công thức sai phân tiến bậc hai:

$$f'(x) = \frac{-3f(x) + 4f(x+h) - f(x+2h)}{2h} + \frac{h^2}{3} f'''(\xi).$$

## 5. Ứng dụng thực tế

- **Kiểm tra đạo hàm giải tích (Gradient Checking) trong tối ưu hóa và học sâu:** Trước khi huấn luyện mô hình tối ưu phi tuyến lớn, kỹ sư dùng sai phân trung tâm với $$h \approx 10^{-6}$$ để kiểm chứng xem gradient cài đặt bằng tay (hoặc thuật toán lan truyền ngược) có khớp với đạo hàm số trong ngưỡng $$10^{-7}$$ hay không.
- **Tài chính định lượng (Tính các hệ số Greeks):** Delta ($$\partial V / \partial S$$) và Gamma ($$\partial^2 V / \partial S^2$$) của quyền chọn định giá bằng Monte Carlo hoặc lưới sai phân thường được tính bằng sai phân trung tâm với cùng một chuỗi số ngẫu nhiên (common random numbers) để giảm phương sai.
- **Tính ma trận Jacobian trong bộ giải ODE/PDE:** Khi người dùng không cung cấp Jacobian giải tích cho hệ phương trình lớn, các thư viện như SciPy (`scipy.optimize`, `scipy.integrate`) tự động xấp xỉ từng cột của Jacobian bằng sai phân hữu hạn với bước thích nghi $$h_j = \sqrt{\varepsilon_{\text{mach}}} \max(1, \lvert x_j \rvert)$$.

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Tính toán cơ bản).** Cho $$f(x) = e^x$$ tại $$x = 0$$ với $$h = 0.1$$. Tính $$D_+ f(0; 0.1)$$, $$D_- f(0; 0.1)$$, và $$D_0 f(0; 0.1)$$, rồi so sánh sai số tuyệt đối của cả ba với giá trị đúng $$f'(0) = 1$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Với $$e^{0.1} \approx 1.105170918$$ và $$e^{-0.1} \approx 0.904837418$$:
- $$D_+ = (1.105170918 - 1)/0.1 = 1.051709$$, sai số $$5.17 \times 10^{-2}$$.
- $$D_- = (1 - 0.904837418)/0.1 = 0.951626$$, sai số $$4.84 \times 10^{-2}$$.
- $$D_0 = (1.105170918 - 0.904837418)/0.2 = 1.001668$$, sai số $$1.67 \times 10^{-3}$$ (nhỏ hơn khoảng 30 lần).

</details>

**Bài tập 2 (Bậc 2 — Thiết lập công thức sai phân).** Dùng hệ số bất định từ khai triển Taylor để chứng minh công thức sai phân trung tâm bậc bốn cho $$f'(x)$$:

$$f'(x) = \frac{-f(x+2h) + 8f(x+h) - 8f(x-h) + f(x-2h)}{12h} + \frac{h^4}{30} f^{(5)}(\xi).$$

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Xét $$D_0(h) = f'(x) + \frac{h^2}{6} f'''(x) + \frac{h^4}{120} f^{(5)}(x) + \dots$$ và $$D_0(2h) = f'(x) + \frac{4h^2}{6} f'''(x) + \frac{16h^4}{120} f^{(5)}(x) + \dots$$. Lấy tổ hợp $$\frac{4 D_0(h) - D_0(2h)}{3}$$ để khử số hạng $$h^2$$:

$$\frac{4}{3} \frac{f(x+h)-f(x-h)}{2h} - \frac{1}{3} \frac{f(x+2h)-f(x-2h)}{4h} = \frac{-f(x+2h) + 8f(x+h) - 8f(x-h) + f(x-2h)}{12h}.$$

Số hạng dư đầu tiên là $$\frac{4(1) - 16}{3 \cdot 120} h^4 f^{(5)}(x) = -\frac{1}{30} h^4 f^{(5)}(x)$$, nên khi chuyển vế ta có $$+\frac{h^4}{30} f^{(5)}(\xi)$$.

</details>

**Bài tập 3 (Bậc 3 — Phân tích bước tối ưu cho đạo hàm bậc hai).** Xét công thức $$D_0^2 f(x; h) = \frac{f(x+h) - 2f(x) + f(x-h)}{h^2}$$. Chứng minh rằng nếu sai số làm tròn của mỗi đánh giá hàm bị chặn bởi $$\delta$$, tổng sai số bị chặn bởi $$\frac{M_4}{12} h^2 + \frac{4\delta}{h^2}$$, và từ đó suy ra $$h_{\text{opt}} \sim \varepsilon_{\text{mach}}^{1/4}$$ cùng sai số cực tiểu chỉ cỡ $$\varepsilon_{\text{mach}}^{1/2}$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Tử số $$f(x+h) - 2f(x) + f(x-h)$$ có tổng các trị tuyệt đối hệ số là $$1 + 2 + 1 = 4$$, nên sai số làm tròn tử số bị chặn bởi $$4\delta$$. Chia cho $$h^2$$ cho thành phần làm tròn $$4\delta / h^2$$. Xét $$E(h) = \frac{M_4}{12} h^2 + \frac{4\delta}{h^2}$$, đặt $$E'(h) = \frac{M_4}{6} h - \frac{8\delta}{h^3} = 0$$ thu được $$h_{\text{opt}} = (48 \delta / M_4)^{1/4} \sim \varepsilon_{\text{mach}}^{1/4}$$. Thay ngược vào $$E(h_{\text{opt}})$$ cho kết quả tỷ lệ với $$\sqrt{M_4 \delta} \sim \varepsilon_{\text{mach}}^{1/2}$$ (chỉ khoảng 8 chữ số đúng trong `float64`).

</details>

**Bài tập 4 (Bậc 4 — Vi phân bước ảo).** Áp dụng khai triển Taylor phức cho $$f(x + ih)$$ đến bậc 3 để chứng minh Mệnh đề 3.4 và xác định chính xác hệ số của số hạng sai số $$O(h^2)$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Với $$f$$ giải tích thực (các đạo hàm thực tại $$x$$ là số thực):

$$f(x+ih) = f(x) + i h f'(x) - \frac{h^2}{2} f''(x) - i \frac{h^3}{6} f'''(x) + \frac{h^4}{24} f^{(4)}(x) + \dots$$

Lấy phần ảo rồi chia cho $$h$$:

$$\frac{\operatorname{Im} f(x+ih)}{h} = f'(x) - \frac{h^2}{6} f'''(x) + O(h^4).$$

Như vậy sai số chặt cụt là $$-\frac{h^2}{6} f'''(x)$$, nhưng không hề có phép trừ giữa hai giá trị hàm nên không bị triệt tiêu số học khi $$h \to 0$$.

</details>

**Bài tập 5 (Bậc 5 — Lập trình khám phá).** Viết một đoạn mã Python vẽ đồ thị log-log của sai số tuyệt đối theo $$h \in [10^{-16}, 10^{-1}]$$ cho hàm $$f(x) = \frac{e^x}{\sqrt{\sin^3 x + \cos^3 x}}$$ tại $$x = 1.5$$ bằng bốn phương pháp: sai phân tiến, sai phân trung tâm, sai phân trung tâm bậc 4, và bước ảo. So sánh đáy chữ V thực nghiệm với công thức lý thuyết $$\varepsilon_{\text{mach}}^{1/2}$$, $$\varepsilon_{\text{mach}}^{1/3}$$, và $$\varepsilon_{\text{mach}}^{1/5}$$.

## Tóm tắt

- Sai phân tiến và lùi có sai số chặt cụt $$O(h)$$, trong khi sai phân trung tâm (cho cả $$f'$$ và $$f''$$) khử được các số hạng bậc chẵn hoặc lẻ nhờ tính đối xứng nên đạt $$O(h^2)$$.
- Trong số học dấu phẩy động, giảm $$h$$ quá mức làm sai số làm tròn $$O(\varepsilon_{\text{mach}}/h)$$ (hoặc $$O(\varepsilon_{\text{mach}}/h^2)$$ cho $$f''$$) bùng nổ.
- Bước tối ưu cân bằng chặt cụt và làm tròn tuân theo quy luật $$h_{\text{opt}} \sim \varepsilon_{\text{mach}}^{1/(p+k)}$$, nơi $$p$$ là bậc sai số chặt cụt và $$k$$ là bậc đạo hàm.
- Với hàm giải tích cho phép đánh giá phức, vi phân bước ảo $$\operatorname{Im} f(x+ih)/h$$ loại bỏ hoàn toàn phép trừ triệt tiêu và đạt độ chính xác sát máy.
