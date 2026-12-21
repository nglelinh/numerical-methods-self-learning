---
layout: post
title: "Nội suy đa thức Lagrange và dạng trọng tâm (Barycentric)"
chapter: '06'
order: 1
lang: vi
categories:
- chapter06
lesson_type: required
excerpt: "Sự tồn tại duy nhất của đa thức nội suy bậc n, vì sao ma trận Vandermonde xấu điều kiện, công thức Lagrange và dạng trọng tâm O(n) ổn định ngược."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- phát biểu và chứng minh định lý tồn tại duy nhất của đa thức nội suy bậc $$\le n$$ qua $$n + 1$$ điểm có hoành độ phân biệt;
- xây dựng đa thức cơ sở Lagrange $$\ell_j(x)$$ và chứng minh công thức phần dư nội suy Cauchy;
- giải thích vì sao giải hệ **Vandermonde** trực tiếp kém ổn định và tại sao công thức **trọng tâm (Barycentric Lagrange)** tính $$P_n(x)$$ chỉ trong $$O(n)$$ phép toán với độ ổn định số vượt trội.

</div>

## 1. Bài toán mở đầu

Cho $$n + 1$$ điểm dữ liệu $$(x_0, y_0), \dots, (x_n, y_n)$$ với các hoành độ $$x_0, \dots, x_n$$ đôi một khác nhau. Bạn muốn tìm một đa thức bậc tối đa $$n$$, $$P_n(x) = c_0 + c_1 x + \dots + c_n x^n$$, đi qua chính xác mọi điểm đó ($$P_n(x_j) = y_j$$).

Cách tự nhiên đầu tiên là lập hệ phương trình tuyến tính $$V c = y$$ với **ma trận Vandermonde** $$V_{ij} = x_i^j$$. Nhưng với $$n = 20$$ nút đều trên $$[0, 1]$$, số điều kiện của ma trận Vandermonde vượt quá $$\kappa_2(V) > 10^{15}$$ — mất sạch chữ số trong `float64` dù bài toán nội suy hoàn toàn xác định!

Lagrange tránh hoàn toàn việc giải hệ tuyến tính bằng cách đổi cơ sở. Nhưng công thức Lagrange sách giáo khoa lại tốn $$O(n^2)$$ mỗi lần tính giá trị $$P_n(x)$$ và dễ bị tràn/dưới tràn tích các hiệu $$(x - x_k)$$. Làm thế nào viết lại Lagrange sang **dạng trọng tâm (Barycentric)** để vừa tốn chỉ $$O(n)$$ mỗi điểm đánh giá, vừa ổn định ngược tuyệt đối?

## 2. Trực giác và Khám phá

Thay vì dùng cơ sở đơn thức $$1, x, \dots, x^n$$, Lagrange thiết kế $$n + 1$$ "đa thức công tắc" $$\ell_0(x), \dots, \ell_n(x)$$ bậc $$n$$ sao cho

$$\ell_j(x_k) = \delta_{jk} = \begin{cases} 1 & \text{nếu } k = j, \\ 0 & \text{nếu } k \ne j. \end{cases}$$

Để $$\ell_j$$ bằng 0 tại tất cả các nút $$x_k$$ ($$k \ne j$$) và bằng 1 tại $$x_j$$, ta chỉ cần viết trực tiếp:

$$\ell_j(x) = \prod_{\substack{k=0 \\ k \ne j}}^{n} \frac{x - x_k}{x_j - x_k}, \qquad P_n(x) = \sum_{j=0}^{n} y_j \ell_j(x).$$

Đặt đa thức nút $$\omega(x) = \prod_{k=0}^n (x - x_k)$$ và các **trọng số trọng tâm** $$w_j = \frac{1}{\prod_{k \ne j}(x_j - x_k)}$$. Khi đó $$\ell_j(x) = \omega(x) \frac{w_j}{x - x_j}$$, nên

$$P_n(x) = \omega(x) \sum_{j=0}^{n} \frac{w_j}{x - x_j} y_j.$$

Mẹo đỉnh cao: áp dụng đúng công thức trên cho hàm hằng $$f(x) \equiv 1$$ (có $$y_j = 1$$ và $$P_n(x) \equiv 1$$) rồi **chia hai đẳng thức cho nhau**, thừa số $$\omega(x)$$ triệt tiêu sạch sẽ:

$$P_n(x) = \frac{\sum_{j=0}^{n} \frac{w_j}{x - x_j} y_j}{\sum_{j=0}^{n} \frac{w_j}{x - x_j}}!$$

## 3. Định nghĩa và Kết quả chính

### Định lý 6.1 (Tồn tại và Duy nhất của Đa thức nội suy)
Với mọi bộ $$n + 1$$ nút phân biệt $$x_0, \dots, x_n$$ và mọi giá trị $$y_0, \dots, y_n \in \mathbb{R}$$, tồn tại **duy nhất** một đa thức $$P_n$$ bậc $$\le n$$ thỏa mãn $$P_n(x_j) = y_j$$ với mọi $$j = 0, \dots, n$$.

**Chứng minh.** Sự tồn tại có ngay từ công thức Lagrange. Nếu $$P_n$$ và $$Q_n$$ cùng bậc $$\le n$$ và cùng đi qua $$n + 1$$ điểm, thì hiệu $$D(x) = P_n(x) - Q_n(x)$$ là đa thức bậc $$\le n$$ có ít nhất $$n + 1$$ nghiệm phân biệt $$x_0, \dots, x_n$$, buộc $$D(x) \equiv 0$$ theo định lý cơ bản của đại số. $$\square$$

### Định lý 6.2 (Công thức sai số nội suy Cauchy)
Nếu $$f \in C^{n+1}([a, b])$$ và $$x_0, \dots, x_n \in [a, b]$$, thì với mỗi $$x \in [a, b]$$ tồn tại $$\xi_x \in (a, b)$$ sao cho

$$f(x) - P_n(x) = \frac{f^{(n+1)}(\xi_x)}{(n + 1)!} \prod_{j=0}^{n} (x - x_j).$$

Công thức này hé lộ hai nguồn sai số hoàn toàn tách biệt: độ trơn của hàm $$f^{(n+1)}$$ và độ lớn của đa thức nút $$\lvert \prod (x - x_j) \rvert$$ — chìa khóa dẫn đến nút Chebyshev ở Bài 6.3!

### Công thức Lagrange trọng tâm dạng 2 (Barycentric Form)
- Tiền xử lý trọng số $$w_j = 1 / \prod_{k \ne j}(x_j - x_k)$$ một lần duy nhất ($$O(n^2)$$, hoặc công thức đóng $$O(n)$$ cho nút Chebyshev!).
- Tính $$P_n(x)$$ tại bất kỳ điểm $$x \ne x_j$$ nào chỉ tốn **$$O(n)$$ phép toán** và không phụ thuộc thang đo của $$w_j$$ (mọi thừa số chung của $$w_j$$ tự triệt tiêu giữa tử và mẫu!).

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 6.1: Nội suy $$f(x) = \ln x$$ tại 3 điểm $$x_0 = 1, x_1 = 2, x_2 = 4$$
Ta có $$y_0 = 0, \; y_1 = \ln 2 \approx 0.693147, \; y_2 = \ln 4 \approx 1.386294$$.
Trọng số trọng tâm:
- $$w_0 = \frac{1}{(1 - 2)(1 - 4)} = \frac{1}{3}$$,
- $$w_1 = \frac{1}{(2 - 1)(2 - 4)} = -\frac{1}{2}$$,
- $$w_2 = \frac{1}{(4 - 1)(4 - 2)} = \frac{1}{6}$$.

Nhân cả 3 trọng số với $$6$$ cho số nguyên đẹp: $$(2, -3, 1)$$. Tính $$P_2(3)$$ bằng công thức trọng tâm:

$$P_2(3) = \frac{\frac{2}{3-1}(0) + \frac{-3}{3-2}(\ln 2) + \frac{1}{3-4}(\ln 4)}{\frac{2}{2} + \frac{-3}{1} + \frac{1}{-1}} = \frac{-3\ln 2 - 2\ln 2}{1 - 3 - 1} = \frac{5}{3} \ln 2 \approx 1.155245.$$

Giá trị đúng $$\ln 3 \approx 1.098612$$ (sai số $$0.0566$$). Kiểm tra chặn sai số Cauchy: $$f'''(\xi) = 2/\xi^3 \le 2$$ trên $$[1, 4]$$ và $$\lvert (3-1)(3-2)(3-4) \rvert = 2$$, nên $$\lvert e(3) \rvert \le \frac{2}{6} \cdot 2 = 0.667$$.

## 5. Ứng dụng

1. **Thư viện `scipy.interpolate.BarycentricInterpolator` và hệ thống `Chebfun`.** Công thức trọng tâm dạng 2 là chuẩn mực công nghiệp hiện nay để đánh giá đa thức nội suy bậc hàng trăm đến hàng nghìn mà không bị tràn số.
2. **Mật mã học — Chia sẻ bí mật Shamir (Shamir's Secret Sharing).** Muốn chia một khóa bí mật $$S$$ cho $$N$$ người sao cho bất kỳ $$k$$ người nào ghép lại đều khôi phục được $$S$$, ta đặt $$S = P_{k-1}(0)$$ của một đa thức ngẫu nhiên bậc $$k - 1$$ trên trường hữu hạn và phát mỗi người một điểm $$(x_i, P_{k-1}(x_i))$$; $$k$$ người dùng nội suy Lagrange tại $$x = 0$$ để lấy lại $$S$$!

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Viết đa thức nội suy Lagrange bậc 2 đi qua $$(0, 1), (1, 3), (2, 7)$$ và rút gọn về dạng chính tắc.
2. Tính các trọng số trọng tâm $$w_0, w_1, w_2, w_3$$ (đã rút gọn thừa số chung) cho 4 nút đều $$x = (-3, -1, 1, 3)$$.

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$P_2(x) = 1 \cdot \frac{(x-1)(x-2)}{2} + 3 \cdot \frac{x(x-2)}{-1} + 7 \cdot \frac{x(x-1)}{2} = x^2 + x + 1$$.
2. $$w_j \propto (-1)^j \binom{3}{j} = (1, -3, 3, -1)$$.

</details>

### Bậc 2: Hiểu khái niệm
3. Vì sao trong công thức trọng tâm dạng 2, ta có thể nhân tất cả các trọng số $$w_j$$ với cùng một hằng số tùy ý $$C \ne 0$$ mà giá trị $$P_n(x)$$ không thay đổi? Điều này giúp ích gì khi $$n = 500$$?
4. Nếu hàm $$f(x)$$ chính là một đa thức bậc $$m \le n$$, công thức sai số Cauchy nói gì về $$P_n(x)$$?

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

3. Hằng số $$C$$ xuất hiện ở cả tử và mẫu nên tự triệt tiêu. Nhờ đó, khi $$n$$ lớn làm $$\prod (x_j - x_k)$$ tràn `Inf` hoặc `0` (ví dụ cỡ $$2^{-500}$$), ta có thể chuẩn hóa trọng số về cỡ $$O(1)$$ trước khi tính!
4. Vì $$f^{(n+1)}(x) \equiv 0$$ nên $$f(x) - P_n(x) \equiv 0$$: nội suy Lagrange tái tạo **chính xác** mọi đa thức bậc $$\le n$$.

</details>

### Bậc 3: Phân tích và Chứng minh
5. Chứng minh Định lý 6.2 bằng cách cố định $$x \ne x_j$$, xét hàm phụ $$g(t) = f(t) - P_n(t) - \frac{f(x) - P_n(x)}{\omega(x)} \omega(t)$$ và áp dụng Định lý Rolle $$n + 1$$ lần.
6. Chứng minh đẳng thức $$\sum_{j=0}^{n} \ell_j(x) \equiv 1$$ với mọi $$x \in \mathbb{R}$$.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

5. Hàm $$g(t)$$ bằng 0 tại $$n + 2$$ điểm phân biệt $$x_0, \dots, x_n, x$$. Áp dụng Định lý Rolle $$n + 1$$ lần liên tiếp cho thấy tồn tại $$\xi_x$$ sao cho $$g^{(n+1)}(\xi_x) = 0$$. Vì $$P_n^{(n+1)} \equiv 0$$ và $$\omega^{(n+1)}(t) = (n+1)!$$, ta suy ra ngay công thức sai số.
6. Đa thức $$Q(x) = \sum_{j=0}^n \ell_j(x)$$ có bậc $$\le n$$ và thỏa $$Q(x_k) = 1$$ tại $$n + 1$$ điểm; theo tính duy nhất, $$Q(x) \equiv 1$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
7. Một điểm $$x$$ rất gần (nhưng không trùng) nút $$x_j$$ (chẳng hạn $$x - x_j = 10^{-15}$$). Có xảy ra hiện tượng mất chữ số hay chia cho 0 trong công thức trọng tâm dạng 2 không? Giải thích.

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

7. Không! Cả tử và mẫu đều bị thống trị bởi cùng một số hạng khổng lồ $$\frac{w_j}{x - x_j}$$ nhân với $$y_j$$ (ở tử) và $$1$$ (ở mẫu), nên tỉ số hội tụ trơn về đúng $$y_j$$ một cách ổn định tuyệt đối (Higham 2004). Chỉ cần kiểm tra `if x == x_j: return y_j` để tránh `0/0`.

</details>

### Bậc 5: Khám phá mở rộng
8. Cài đặt công thức trọng tâm dạng 2 trong Python và so sánh thời gian đánh giá trên 1000 điểm và độ chính xác với cách giải hệ Vandermonde `np.linalg.solve(np.vander(x), y)` cho $$f(x) = \sin(3x)$$ với $$n = 25$$ nút Chebyshev trên $$[-1, 1]$$.

## Tóm tắt
- Qua $$n + 1$$ điểm có hoành độ phân biệt, tồn tại duy nhất một đa thức nội suy bậc $$\le n$$.
- Tránh giải hệ Vandermonde do số điều kiện tăng theo hàm mũ; dùng công thức Lagrange trọng tâm dạng 2 để đánh giá trong $$O(n)$$ flops với độ ổn định số cao nhất.
- Sai số nội suy Cauchy $$f(x) - P_n(x) = \frac{f^{(n+1)}(\xi)}{(n+1)!} \prod (x - x_j)$$ tách rõ vai trò của độ trơn hàm $$f$$ và vị trí các nút nội suy.
