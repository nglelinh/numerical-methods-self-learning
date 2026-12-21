---
layout: post
title: "Tỷ sai phân Newton và nội suy Hermite"
chapter: '06'
order: 2
lang: vi
categories:
- chapter06
lesson_type: required
excerpt: "Xây dựng đa thức nội suy tăng dần không cần tính lại từ đầu bằng bảng tỷ sai phân Newton, dạng Horner lồng và nội suy khớp cả đạo hàm (Hermite)."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- lập bảng **tỷ sai phân Newton** $$f[x_0, \dots, x_k]$$ và viết đa thức nội suy Newton dạng lồng nhau để đánh giá bằng Horner trong $$O(n)$$ phép toán;
- bổ sung một điểm dữ liệu mới $$(x_{n+1}, y_{n+1})$$ vào đa thức nội suy hiện có mà không phải tính lại các hệ số cũ;
- liên hệ tỷ sai phân bậc $$k$$ với đạo hàm bậc $$k$$ và mở rộng tự nhiên sang **nội suy Hermite** (khớp cả giá trị $$f(x_i)$$ lẫn đạo hàm $$f'(x_i)$$);
- viết công thức sai số nội suy Hermite và giải thích lợi thế của nó trong cơ học và đồ họa.

</div>

## 1. Bài toán mở đầu

Giả sử bạn đã xây dựng đa thức nội suy bậc 4 đi qua 5 mốc đo $$(x_0, y_0), \dots, (x_4, y_4)$$, rồi một phút sau cảm biến gửi về thêm điểm thứ 6 $$(x_5, y_5)$$. Nếu dùng công thức Lagrange thông thường, bạn phải tính lại toàn bộ 6 đa thức cơ sở $$\ell_0, \dots, \ell_5$$ từ đầu!

Ngoài ra, trong bài toán quỹ đạo robot hay mô phỏng vật lý, tại mỗi mốc thời gian $$t_i$$ bạn biết không chỉ **vị trí** $$f(t_i)$$ mà còn biết cả **vận tốc** $$f'(t_i)$$. Làm sao xây dựng một đa thức duy nhất vừa đi qua mọi vị trí, vừa có tiếp tuyến khớp chính xác mọi vận tốc? **Tỷ sai phân Newton** giải quyết gọn cả hai bài toán này cùng lúc!

## 2. Trực giác và Khám phá

Thay vì viết $$P_n$$ theo cơ sở Lagrange (mỗi số hạng đều bậc $$n$$), Newton viết $$P_n$$ theo cơ sở bậc tăng dần:

$$P_n(x) = c_0 + c_1(x - x_0) + c_2(x - x_0)(x - x_1) + \dots + c_n \prod_{j=0}^{n-1}(x - x_j).$$

Nhờ cấu trúc tam giác dưới này:
- $$c_0 = P_n(x_0) = y_0$$;
- $$c_1 = \frac{y_1 - y_0}{x_1 - x_0}$$ (đúng là tỷ sai phân bậc 1!);
- Khi thêm nút mới $$(x_{n+1}, y_{n+1})$$, mọi hệ số $$c_0, \dots, c_n$$ **giữ nguyên hoàn toàn** — ta chỉ cần cộng thêm đúng một số hạng $$c_{n+1} \prod_{j=0}^n (x - x_j)$$!

Hơn nữa, cho hai nút $$x_1 \to x_0$$ tiến sát nhau trong tỷ sai phân bậc 1: $$\lim_{x_1 \to x_0} f[x_0, x_1] = f'(x_0)$$. Do đó, muốn khớp cả $$f(x_i)$$ và $$f'(x_i)$$ (**nội suy Hermite**), ta chỉ việc **lặp đôi mỗi nút** $$z_{2i} = z_{2i+1} = x_i$$ trong bảng tỷ sai phân Newton và thay biểu thức $$0/0$$ của $$f[x_i, x_i]$$ bằng $$f'(x_i)$$!

## 3. Định nghĩa và Kết quả chính

### Định nghĩa 6.1 (Tỷ sai phân Newton)
- Tỷ sai phân bậc 0: $$f[x_i] = f(x_i)$$.
- Tỷ sai phân bậc $$k$$ (truy hồi):
  $$f[x_i, x_{i+1}, \dots, x_{i+k}] = \frac{f[x_{i+1}, \dots, x_{i+k}] - f[x_i, \dots, x_{i+k-1}]}{x_{i+k} - x_i}.$$

### Định lý 6.3 (Công thức nội suy Newton và Định lý giá trị trung bình)
1. Đa thức nội suy duy nhất qua $$n + 1$$ điểm là
   $$P_n(x) = f[x_0] + f[x_0, x_1](x - x_0) + \dots + f[x_0, \dots, x_n] \prod_{j=0}^{n-1}(x - x_j).$$
2. Tỷ sai phân bất biến theo thứ tự hoán vị các nút, và nếu $$f \in C^k([a, b])$$ thì tồn tại $$\xi \in (a, b)$$ sao cho
   $$f[x_0, \dots, x_k] = \frac{f^{(k)}(\xi)}{k!}.$$

### Định lý 6.4 (Nội suy Hermite và Công thức sai số)
Cho $$n + 1$$ nút phân biệt $$x_0, \dots, x_n$$ cùng các giá trị $$f(x_i)$$ và đạo hàm $$f'(x_i)$$. Tồn tại **duy nhất** đa thức $$H_{2n+1}(x)$$ bậc $$\le 2n + 1$$ thỏa mãn $$H_{2n+1}(x_i) = f(x_i)$$ và $$H'_{2n+1}(x_i) = f'(x_i)$$ với mọi $$i = 0, \dots, n$$. Nếu $$f \in C^{2n+2}([a, b])$$, thì với mỗi $$x \in [a, b]$$ tồn tại $$\xi_x \in (a, b)$$ sao cho

$$f(x) - H_{2n+1}(x) = \frac{f^{(2n+2)}(\xi_x)}{(2n + 2)!} \prod_{i=0}^{n} (x - x_i)^2.$$

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 6.2: Lập bảng tỷ sai phân Newton và đánh giá Horner
Cho 4 điểm $$(0, 1), (1, 2), (2, 1), (3, 10)$$:

| $$x_i$$ | $$f[\cdot]$$ | Bậc 1 | Bậc 2 | Bậc 3 |
|---:|---:|---:|---:|---:|
| 0 | **1** | | | |
| 1 | 2 | **1** | | |
| 2 | 1 | $$-1$$ | **$$-1$$** | |
| 3 | 10 | 9 | 5 | **2** |

Đọc các hệ số dọc đường chéo trên: $$c = (1, 1, -1, 2)$$:

$$P_3(x) = 1 + 1(x - 0) - 1(x)(x - 1) + 2(x)(x - 1)(x - 2).$$

Đánh giá bằng lược đồ Horner lồng nhau tại $$x = 1.5$$:
$$P_3(1.5) = 1 + 1.5\bigl(1 + (1.5 - 1)(-1 + (1.5 - 2)(2))\bigr) = 1 + 1.5(1 + 0.5(-2)) = 1.0.$$

### Ví dụ 6.3: Nội suy Hermite bậc 3 trên $$[0, 1]$$
Khớp $$f(0) = 0, f'(0) = 1$$ và $$f(1) = 1, f'(1) = 0$$. Đặt $$z = (0, 0, 1, 1)$$:
- $$f[0, 0] = f'(0) = 1$$; $$f[0, 1] = \frac{1 - 0}{1 - 0} = 1$$; $$f[1, 1] = f'(1) = 0$$.
- $$f[0, 0, 1] = \frac{1 - 1}{1 - 0} = 0$$; $$f[0, 1, 1] = \frac{0 - 1}{1 - 0} = -1$$.
- $$f[0, 0, 1, 1] = \frac{-1 - 0}{1 - 0} = -1$$.

Thu được $$H_3(x) = 0 + 1 \cdot x + 0 \cdot x^2 - 1 \cdot x^2(x - 1) = -x^3 + x^2 + x$$. Kiểm tra: $$H_3(0) = 0, H_3'(0) = 1, H_3(1) = 1, H_3'(1) = 0$$!

## 5. Ứng dụng

1. **Đường cong Cubic Hermite và Bézier trong đồ họa máy tính.** Mọi đường cong vector mượt trong thiết kế CAD, font chữ (TrueType/OpenType) và hoạt hình chuyển động đều là các đoạn đa thức Hermite bậc 3 nối tiếp nhau (khớp vị trí và tiếp tuyến ở hai đầu mút).
2. **Suy ra công thức cầu phương Gauss và sai phân hữu hạn.** Nội suy Hermite là công cụ chứng minh trực tiếp độ chính xác bậc $$2n - 1$$ của cầu phương Gauss ở Bài 7.5.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Lập bảng tỷ sai phân Newton cho 3 điểm $$(1, 0), (2, 3), (4, 15)$$ và viết $$P_2(x)$$. Sau đó thêm điểm thứ tư $$(5, 24)$$ để cập nhật thành $$P_3(x)$$ mà không tính lại phần cũ.
2. Tìm đa thức Hermite bậc 3 thỏa $$H(0) = 1, H'(0) = 0, H(1) = 0, H'(1) = 0$$ (hàm chuyển mượt `smoothstep`).

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$P_2(x) = 0 + 3(x - 1) + 1(x - 1)(x - 2) = x^2 - 1$$. Thêm $$(5, 24)$$ cho $$f[1, 2, 4, 5] = 0$$ nên $$P_3(x) = P_2(x) = x^2 - 1$$.
2. $$H(x) = 1 - 3x^2 + 2x^3$$ (tương ứng $$1 - \text{smoothstep}(x)$$).

</details>

### Bậc 2: Hiểu khái niệm
3. Vì sao bảng tỷ sai phân Newton có thể tính hoàn toàn **tại chỗ (in-place)** chỉ bằng một mảng 1 chiều độ dài $$n + 1$$?
4. Trong đồ họa, một **đoạn Hermite bậc 3** trên $$[0, 1]$$ cần 4 thông số $$(p_0, m_0, p_1, m_1)$$. Giải thích ý nghĩa hình học của việc nhân đôi độ dài hai vector tiếp tuyến $$m_0, m_1$$ trong khi giữ nguyên hướng.

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

3. Ở vòng lặp bậc $$k$$, nếu cập nhật mảng `c[i]` từ cuối lên đầu (`i = n, n-1, ..., k`): `c[i] = (c[i] - c[i-1]) / (x[i] - x[i-k])`, thì giá trị `c[i-1]` vẫn còn nguyên từ bậc $$k - 1$$ và đường chéo chính giữ nguyên các hệ số Newton $$c_0, \dots, c_n$$.
4. Đường cong vẫn đi qua $$p_0, p_1$$ với cùng góc tiếp tuyến ở hai đầu, nhưng "phồng" mạnh hơn theo hướng tiếp tuyến trước khi bẻ cong vào giữa.

</details>

### Bậc 3: Phân tích và Chứng minh
5. Chứng minh tỷ sai phân Newton $$f[x_0, \dots, x_n]$$ đúng bằng hệ số bậc cao nhất (hệ số của $$x^n$$) trong đa thức nội suy $$P_n(x)$$.
6. Chứng minh bằng cách biến đổi công thức sai số Hermite rằng với $$f \in C^4([0, h])$$, sai số tối đa của nội suy Hermite bậc 3 trên $$[0, h]$$ được chặn bởi $$\frac{h^4}{384} \max_{\xi \in [0, h]} \lvert f^{(4)}(\xi) \rvert$$.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

5. Trong dạng Newton $$P_n(x) = \sum_{k=0}^n f[x_0, \dots, x_k] \prod_{j=0}^{k-1}(x - x_j)$$, chỉ có số hạng cuối $$k = n$$ chứa $$x^n$$ và hệ số của nó đúng bằng $$f[x_0, \dots, x_n]$$.
6. Trên $$[0, h]$$, $$\max_{x \in [0, h]} x^2(h - x)^2$$ đạt tại $$x = h/2$$ với giá trị $$(h/2)^4 = h^4/16$$. Chia cho $$4! = 24$$ cho hệ số $$\frac{1}{16 \cdot 24} = \frac{1}{384}$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
7. So sánh dạng Newton và dạng Lagrange trọng tâm khi: (a) cần thêm dần nút nội suy trực tuyến; (b) bộ nút cố định (ví dụ nút Chebyshev) và cần tính giá trị tại 10\,000 điểm.

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

7. (a) Newton vượt trội vì thêm nút chỉ tốn $$O(n)$$ và giữ nguyên hệ số cũ. (b) Lagrange trọng tâm vượt trội về độ ổn định số ở bậc cao ($$n > 30$$), nhất là khi trọng số Chebyshev có công thức đóng.

</details>

### Bậc 5: Khám phá mở rộng
8. Viết hàm Python `newton_divided_diff(x, y)` tính tại chỗ trong $$O(n^2)$$ và `newton_eval(x_nodes, coef, x_val)` theo Horner lồng nhau; kiểm tra trên $$f(x) = e^x$$ với $$n = 6$$.

## Tóm tắt
- Tỷ sai phân Newton xây dựng đa thức nội suy theo bậc tăng dần, cho phép thêm điểm mới trong $$O(n)$$ và đánh giá bằng Horner lồng nhau trong $$O(n)$$.
- Lặp đôi mỗi nút trong bảng tỷ sai phân và thay $$f[x_i, x_i] = f'(x_i)$$ tạo ra **nội suy Hermite** bậc $$2n + 1$$ khớp đồng thời giá trị và đạo hàm.
- Sai số Hermite tỉ lệ với $$\prod (x - x_i)^2 / (2n+2)!$$, nền tảng của các đường cong Cubic Hermite/Bézier.
