---
layout: post
title: "Cầu phương Gauss (Gauss–Legendre, Gauss–Chebyshev)"
chapter: '07'
order: 5
lang: vi
categories:
- chapter07
lesson_type: required
excerpt: "Lựa chọn tối ưu đồng thời cả nút và trọng số để đạt bậc chính xác cực đại 2n-1, liên hệ với nghiệm đa thức trực giao, công thức đổi cận, và thuật toán Golub–Welsch."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:
- Chứng minh vì sao một công thức cầu phương $$n$$ điểm có bậc chính xác đại số tối đa bằng $$2n - 1$$ và đạt được duy nhất khi các nút là nghiệm của đa thức trực giao bậc $$n$$.
- Áp dụng công thức Gauss–Legendre (với phép đổi biến tuyến tính từ $$[a, b]$$ về $$[-1, 1]$$) và Gauss–Chebyshev cho tích phân có trọng số $$(1-x^2)^{-1/2}$$.
- Sử dụng định lý Golub–Welsch để tính đồng thời các nút và trọng số Gauss từ bài toán trị riêng của ma trận Jacobi ba đường chéo đối xứng.
- So sánh trực diện hiệu năng giữa cầu phương Gauss, Simpson ghép và Romberg trên cả hàm trơn lẫn hàm có đạo hàm kém trơn.

</div>

## 1. Bài toán mở đầu

Trong Bài 07_03, quy tắc Simpson ghép với $$m = 8$$ khoảng (9 điểm đánh giá hàm) tính $$\int_0^1 e^x \, dx$$ đạt sai số $$2.33 \times 10^{-6}$$. Bây giờ, hãy thử một công thức chỉ dùng **3 điểm** kỳ lạ trên $$[0, 1]$$:

$$x_1 = \frac{1}{2}\left(1 - \sqrt{\frac{3}{5}}\right), \qquad x_2 = \frac{1}{2}, \qquad x_3 = \frac{1}{2}\left(1 + \sqrt{\frac{3}{5}}\right),$$

với trọng số $$w_1 = \frac{5}{18}$$, $$w_2 = \frac{4}{9}$$, $$w_3 = \frac{5}{18}$$. Kết quả là $$1.718281004373$$—sai số chỉ $$8.24 \times 10^{-7}$$, chính xác gấp gần 3 lần Simpson 9 điểm dù chỉ tốn **1/3 số lần đánh giá hàm**!

Bí quyết ở đâu? Công thức Newton–Cotes cố định trước các nút cách đều và chỉ tối ưu $$n$$ trọng số $$w_i$$, nên lãng phí một nửa số bậc tự do. Carl Friedrich Gauss đặt câu hỏi: nếu ta được quyền tự do chọn **cả $$n$$ nút $$x_i$$ lẫn $$n$$ trọng số $$w_i$$** (tổng cộng $$2n$$ tham số), liệu ta có thể làm công thức đúng chính xác cho mọi đa thức đến bậc $$2n - 1$$ không?

## 2. Trực giác và khám phá

Để công thức $$\sum_{i=1}^n w_i f(x_i)$$ đúng với $$1, x, x^2, \dots, x^{2n-1}$$, ta có $$2n$$ phương trình phi tuyến cho $$2n$$ ẩn $$(x_1, \dots, x_n, w_1, \dots, w_n)$$. Giải trực tiếp hệ phi tuyến này cho $$n = 20$$ là bất khả thi. Thế nhưng đa thức trực giao (Bài 06_05) biến bài toán phi tuyến thành một chứng minh cực kỳ gọn gàng.

Lấy bất kỳ đa thức $$p(x)$$ có bậc $$\le 2n - 1$$ và chia có dư cho đa thức trực giao $$\phi_n(x)$$ (bậc $$n$$, trực giao với mọi đa thức bậc $$< n$$ theo trọng số $$\omega(x) > 0$$):

$$p(x) = q(x) \phi_n(x) + r(x), \qquad \deg q \le n - 1, \quad \deg r \le n - 1.$$

Khi lấy tích phân có trọng số $$\omega(x)$$, số hạng $$\int_a^b \omega(x) q(x) \phi_n(x)\, dx$$ **bằng đúng $$0$$** nhờ tính trực giao! Ở phía tổng cầu phương, nếu ta chọn các nút $$x_1, \dots, x_n$$ là đúng $$n$$ **nghiệm của $$\phi_n(x)$$**, thì $$\phi_n(x_i) = 0$$ làm số hạng $$q(x_i) \phi_n(x_i)$$ cũng biến mất hoàn toàn. Phần còn lại $$r(x)$$ có bậc $$\le n - 1$$, mà công thức nội suy với $$n$$ trọng số Lagrange đã tích phân chính xác mọi đa thức bậc $$\le n - 1$$. Thế là xong!

## 3. Định nghĩa hình thức và kết quả chính

**Định lý 3.1 (Định lý cầu phương Gauss).** Cho hàm trọng số không âm $$\omega(x)$$ trên $$(a, b)$$ và $$\phi_n(x)$$ là đa thức trực giao bậc $$n$$ đối với tích vô hướng $$\langle f, g \rangle = \int_a^b \omega(x) f(x) g(x)\, dx$$.
1. $$\phi_n(x)$$ có đúng $$n$$ nghiệm thực đơn $$x_1 < x_2 < \dots < x_n$$ nằm hoàn toàn trong khoảng mở $$(a, b)$$.
2. Với các trọng số $$w_i = \int_a^b \omega(x) \ell_i(x)\, dx$$ (trong đó $$\ell_i$$ là đa thức cơ sở Lagrange ứng với các nút $$x_1, \dots, x_n$$), mọi trọng số đều **dương** ($$w_i > 0$$) và công thức
   $$G_n(f) = \sum_{i=1}^n w_i f(x_i)$$
   có bậc chính xác đại số bằng $$2n - 1$$.
3. Không tồn tại công thức cầu phương $$n$$ điểm nào đạt bậc chính xác $$2n$$ (vì với $$p(x) = \prod_{i=1}^n (x - x_i)^2 \ge 0$$ có bậc $$2n$$, ta có $$G_n(p) = 0 < \int_a^b \omega(x) p(x)\, dx$$).

*Chứng minh tính dương của trọng số.* Đa thức $$\ell_i(x)^2$$ có bậc $$2n - 2 \le 2n - 1$$, nên công thức Gauss tích phân chính xác nó:

$$0 < \int_a^b \omega(x) \ell_i(x)^2 \, dx = \sum_{j=1}^n w_j \ell_i(x_j)^2 = w_i \cdot 1^2 = w_i.$$

Vì $$w_i > 0$$ với mọi $$i$$ và $$\sum w_i = \int_a^b \omega(x)\, dx$$, cầu phương Gauss **tuyệt đối ổn định** về mặt số học cho mọi $$n$$ lớn (trái ngược hoàn toàn với Newton–Cotes bậc cao).

**Định lý 3.2 (Sai số cầu phương Gauss).** Nếu $$f \in C^{2n}[a, b]$$, tồn tại $$\xi \in (a, b)$$ sao cho

$$\int_a^b \omega(x) f(x)\, dx - \sum_{i=1}^n w_i f(x_i) = \frac{f^{(2n)}(\xi)}{(2n)!} \int_a^b \omega(x) \left(\tilde{\phi}_n(x)\right)^2 dx,$$

trong đó $$\tilde{\phi}_n$$ là đa thức trực giao đơn thức (monic) bậc $$n$$. Với Gauss–Legendre trên $$[-1, 1]$$ ($$\omega(x) \equiv 1$$), sai số có dạng cụ thể:

$$E_n(f) = \frac{2^{2n+1} (n!)^4}{(2n+1) [(2n)!]^3} f^{(2n)}(\xi).$$

**Các họ cầu phương Gauss thông dụng:**

| Họ cầu phương | Miền tích phân | Trọng số $$\omega(x)$$ | Đa thức trực giao |
| :--- | :--- | :--- | :--- |
| Gauss–Legendre | $$[-1, 1]$$ | $$1$$ | Legendre $$P_n(x)$$ |
| Gauss–Chebyshev | $$[-1, 1]$$ | $$(1 - x^2)^{-1/2}$$ | Chebyshev $$T_n(x)$$; $$x_k = \cos\frac{(2k-1)\pi}{2n}$$, $$w_k = \frac{\pi}{n}$$ |
| Gauss–Laguerre | $$[0, \infty)$$ | $$e^{-x}$$ | Laguerre $$L_n(x)$$ |
| Gauss–Hermite | $$(-\infty, \infty)$$ | $$e^{-x^2}$$ | Hermite $$H_n(x)$$ |

**Đổi cận tuyến tính cho Gauss–Legendre:** Để tích phân trên đoạn $$[a, b]$$ bất kỳ, đặt $$x = \frac{b-a}{2} t + \frac{a+b}{2}$$ với $$t \in [-1, 1]$$:

$$\int_a^b f(x)\, dx = \frac{b-a}{2} \int_{-1}^1 f\left(\frac{b-a}{2} t + \frac{a+b}{2}\right) dt \approx \frac{b-a}{2} \sum_{i=1}^n w_i f\left(\frac{b-a}{2} t_i + \frac{a+b}{2}\right).$$

**Định lý 3.3 (Thuật toán Golub–Welsch).** Các đa thức trực giao chuẩn hóa thỏa mãn hệ thức truy hồi 3 số hạng $$x p_{k-1}(x) = \beta_{k-1} p_{k-2}(x) + \alpha_k p_{k-1}(x) + \beta_k p_k(x)$$. Lập ma trận Jacobi ba đường chéo đối xứng $$J_n \in \mathbb{R}^{n \times n}$$ có đường chéo chính $$\alpha_1, \dots, \alpha_n$$ và đường chéo phụ $$\beta_1, \dots, \beta_{n-1}$$. Khi đó:
- Các nút Gauss $$x_1, \dots, x_n$$ chính là các **trị riêng** của $$J_n$$.
- Các trọng số Gauss là $$w_i = \mu_0 v_{1, i}^2$$, trong đó $$\mu_0 = \int_a^b \omega(x)\, dx$$ và $$v_{1, i}$$ là thành phần thứ nhất của vector riêng đơn vị ứng với $$x_i$$.

Với Gauss–Legendre trên $$[-1, 1]$$, ta có $$\alpha_k = 0$$, $$\beta_k = \frac{k}{\sqrt{4k^2 - 1}}$$, và $$\mu_0 = 2$$. Chỉ bằng một lệnh tính trị riêng ma trận đối xứng $$O(n^2)$$ (Chương 5), ta sinh được nút và trọng số Gauss cho mọi $$n$$ với độ chính xác máy.

## 4. Ví dụ minh họa và tính toán

**Ví dụ 4.1 (Gauss–Legendre 2 điểm và 3 điểm cho $$\int_0^1 e^x \, dx$$).** Đổi cận từ $$[0, 1]$$ về $$[-1, 1]$$ qua $$x = \frac{1}{2}(t + 1)$$ và hệ số $$\frac{b-a}{2} = \frac{1}{2}$$.
- **$$n = 2$$** (nghiệm của $$P_2(t) = \frac{1}{2}(3t^2 - 1)$$ là $$t_{1,2} = \pm 1/\sqrt{3}$$, trọng số $$w_1 = w_2 = 1$$):
  $$G_2 = \frac{1}{2}\left(e^{\frac{1 - 1/\sqrt{3}}{2}} + e^{\frac{1 + 1/\sqrt{3}}{2}}\right) \approx 1.717896378008,$$
  sai số tuyệt đối $$3.85 \times 10^{-4}$$ (nhỏ hơn cả Simpson $$m = 2$$ vốn cần 3 điểm!).
- **$$n = 3$$** (nghiệm của $$P_3(t) = \frac{1}{2}(5t^3 - 3t)$$ là $$t = -\sqrt{3/5}, 0, \sqrt{3/5}$$, trọng số $$5/9, 8/9, 5/9$$):
  $$G_3 = \frac{1}{2}\left[\frac{5}{9} e^{\frac{1-\sqrt{3/5}}{2}} + \frac{8}{9} e^{1/2} + \frac{5}{9} e^{\frac{1+\sqrt{3/5}}{2}}\right] \approx 1.718281004373,$$
  sai số tuyệt đối $$8.24 \times 10^{-7}$$.

**Ví dụ 4.2 (Gauss–Chebyshev khử trực tiếp kỳ dị biên).** Tính $$\int_{-1}^1 \frac{\cos x}{\sqrt{1-x^2}} \, dx = \pi J_0(1) \approx 2.4039394306$$. Nhờ nhận diện đúng trọng số $$\omega(x) = (1-x^2)^{-1/2}$$, ta áp dụng trực tiếp Gauss–Chebyshev với $$f(x) = \cos x$$:

$$G_n^{\text{Cheb}} = \frac{\pi}{n} \sum_{k=1}^n \cos\left(\cos \frac{(2k-1)\pi}{2n}\right).$$

Chỉ với $$n = 4$$ điểm, công thức cho $$2.40393935$$ (sai số $$8 \times 10^{-8}$$), không hề phải xử lý kỳ dị tại $$\pm 1$$.

## 5. Ứng dụng thực tế

- **Phương pháp Phần tử Hữu hạn (FEM — Chương 9):** Trong FEM, ma trận độ cứng phần tử yêu cầu tích phân các đa thức bậc $$2p - 2$$ trên từng phần tử chuẩn $$[-1, 1]$$ hoặc tam giác chuẩn. Cầu phương Gauss–Legendre với $$n = p$$ điểm tích phân **chính xác tuyệt đối** các ma trận này với số phép tính tối thiểu.
- **Lồng nút Gauss–Kronrod trong tích phân thích nghi:** Một nhược điểm của Gauss–Legendre là các nút của $$G_n$$ và $$G_{2n}$$ gần như không trùng nhau (trừ $$0$$ khi $$n$$ lẻ), nên khi tăng $$n$$ phải bỏ hết các đánh giá hàm cũ. Năm 1964, Kronrod khắc phục điều này bằng cách giữ nguyên $$n$$ nút Gauss và chèn thêm $$n+1$$ nút tối ưu mới, tạo thành cặp lồng nhau $$(G_n, K_{2n+1})$$ có bậc chính xác $$3n+1$$—chính là lõi của hàm `quad` trong MATLAB và SciPy.
- **Kỳ vọng Gaussian trong lọc Kalman và học máy Bayes:** Tích phân kỳ vọng dưới phân phối chuẩn $$\mathbb{E}_{X \sim \mathcal{N}(\mu, \sigma^2)}[g(X)]$$ được biến đổi thẳng về cầu phương Gauss–Hermite, trở thành nền tảng của bộ lọc Gauss–Hermite Kalman Filter.

## 6. Bài tập và mở rộng

**Bài tập 1 (Bậc 1 — Thiết lập Gauss–Legendre $$n = 2$$ trực tiếp).** Không dùng đa thức Legendre, hãy giải trực tiếp hệ 4 phương trình phi tuyến $$\sum_{i=1}^2 w_i x_i^k = \int_{-1}^1 x^k \, dx$$ ($$k = 0, 1, 2, 3$$) để tìm $$x_1, x_2, w_1, w_2$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Hệ phương trình: $$w_1 + w_2 = 2$$, $$w_1 x_1 + w_2 x_2 = 0$$, $$w_1 x_1^2 + w_2 x_2^2 = 2/3$$, $$w_1 x_1^3 + w_2 x_2^3 = 0$$. Từ phương trình 2 và 4: $$w_1 x_1 (x_1^2 - x_2^2) = 0$$. Vì $$x_1 \neq x_2$$ và $$w_1, x_1 \neq 0$$, suy ra $$x_1 = -x_2$$. Khi đó $$w_1 = w_2 = 1$$, và phương trình 3 cho $$2 x_2^2 = 2/3 \implies x_2 = 1/\sqrt{3}, \; x_1 = -1/\sqrt{3}$$.

</details>

**Bài tập 2 (Bậc 2 — Đổi cận và áp dụng Gauss–Legendre).** Dùng công thức Gauss–Legendre 2 điểm để tính gần đúng $$\int_1^3 \frac{dx}{x} = \ln 3 \approx 1.09861229$$ và tính sai số tuyệt đối.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Đổi cận $$x = t + 2$$, $$dx = dt$$. Hai nút là $$x_1 = 2 - 1/\sqrt{3} \approx 1.42264973$$ và $$x_2 = 2 + 1/\sqrt{3} \approx 2.57735027$$ với trọng số $$w_1 = w_2 = 1$$:

$$G_2 = \frac{1}{2 - 1/\sqrt{3}} + \frac{1}{2 + 1/\sqrt{3}} = \frac{4}{4 - 1/3} = \frac{12}{11} \approx 1.09090909.$$

Sai số tuyệt đối là $$7.70 \times 10^{-3}$$.

</details>

**Bài tập 3 (Bậc 3 — Chứng minh mọi nghiệm của $$\phi_n$$ nằm trong $$(a, b)$$ và đơn).** Giả sử $$\phi_n$$ trực giao với mọi đa thức bậc $$< n$$ theo trọng số $$\omega(x) > 0$$ trên $$(a, b)$$. Chứng minh bằng phản chứng rằng $$\phi_n$$ phải đổi dấu ít nhất $$n$$ lần trong khoảng mở $$(a, b)$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Giả sử $$\phi_n$$ chỉ đổi dấu tại $$k < n$$ điểm $$r_1, \dots, r_k \in (a, b)$$. Xét đa thức $$q(x) = \prod_{j=1}^k (x - r_j)$$ có bậc $$k < n$$ (nếu $$k = 0$$ lấy $$q(x) = 1$$). Khi đó tích $$\phi_n(x) q(x)$$ không đổi dấu trên toàn khoảng $$(a, b)$$ và không đồng nhất bằng $$0$$, nên $$\int_a^b \omega(x) \phi_n(x) q(x)\, dx \neq 0$$. Điều này mâu thuẫn với giả thiết $$\phi_n$$ trực giao với mọi đa thức bậc $$< n$$. Vì $$\deg \phi_n = n$$, nó có đúng $$n$$ nghiệm thực đơn nằm trong $$(a, b)$$.

</details>

**Bài tập 4 (Bậc 4 — Ma trận Golub–Welsch cho $$n = 3$$).** Viết ma trận Jacobi $$J_3$$ của đa thức Legendre chuẩn hóa trên $$[-1, 1]$$ từ $$\alpha_k = 0$$ và $$\beta_k = \frac{k}{\sqrt{4k^2 - 1}}$$. Tính trị riêng và vector riêng của $$J_3$$ để kiểm chứng lại nút $$\pm \sqrt{3/5}, 0$$ và trọng số $$5/9, 8/9, 5/9$$.

<details markdown="1">
<summary>Lời giải gợi ý</summary>

Ta có $$\beta_1 = 1/\sqrt{3}$$ và $$\beta_2 = 2/\sqrt{15}$$, nên

$$J_3 = \begin{pmatrix} 0 & 1/\sqrt{3} & 0 \\ 1/\sqrt{3} & 0 & 2/\sqrt{15} \\ 0 & 2/\sqrt{15} & 0 \end{pmatrix}.$$

Đa thức đặc trưng là $$-\lambda(\lambda^2 - 1/3 - 4/15) = -\lambda(\lambda^2 - 3/5)$$, cho đúng 3 trị riêng $$\lambda = 0, \pm \sqrt{3/5}$$. Với $$\lambda = 0$$, vector riêng đơn vị là $$v = (2/3, 0, -\sqrt{5}/3)^T$$, nên trọng số tương ứng là $$w = 2 v_1^2 = 2(4/9) = 8/9$$. Tương tự với $$\lambda = \pm \sqrt{3/5}$$, $$v_1^2 = 5/18$$ nên $$w = 2(5/18) = 5/9$$.

</details>

**Bài tập 5 (Bậc 5 — Cài đặt Golub–Welsch và so sánh hội tụ).** Viết hàm Python 10 dòng dùng `numpy.linalg.eigh` để tính nút và trọng số Gauss–Legendre bằng thuật toán Golub–Welsch cho $$n = 2, 4, \dots, 32$$. So sánh tốc độ giảm sai số với Simpson ghép trên hai tích phân: (a) $$\int_{-1}^1 \frac{dx}{1+25x^2}$$ (giải tích) và (b) $$\int_{-1}^1 \lvert x \rvert^3 \, dx$$ (chỉ thuộc $$C^2$$). Giải thích sự khác biệt rõ rệt giữa hai đường cong hội tụ.

## Tóm tắt

- Cầu phương Gauss chọn tối ưu đồng thời cả $$n$$ nút (nghiệm đa thức trực giao bậc $$n$$) và $$n$$ trọng số (đều dương), đạt bậc chính xác cực đại $$2n - 1$$.
- Đối với hàm giải tích trơn, Gauss–Legendre hội tụ theo hàm mũ theo $$n$$, vượt xa mọi công thức Newton–Cotes ghép.
- Khi hàm có trọng số kỳ dị hoặc miền vô hạn khớp chuẩn (Chebyshev, Laguerre, Hermite), chọn đúng họ Gauss tương ứng giúp khử kỳ dị tự nhiên.
- Thuật toán Golub–Welsch biến việc tìm nút và trọng số thành bài toán trị riêng ma trận đối xứng ba đường chéo $$J_n$$, cực kỳ nhanh và ổn định.
