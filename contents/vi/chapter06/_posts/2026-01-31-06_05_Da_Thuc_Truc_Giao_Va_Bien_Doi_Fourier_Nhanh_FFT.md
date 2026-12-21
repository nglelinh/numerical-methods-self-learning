---
layout: post
title: "Đa thức trực giao, xấp xỉ bình phương tối thiểu và FFT"
chapter: '06'
order: 5
lang: vi
categories:
- chapter06
lesson_type: required
excerpt: "Tránh ma trận Hilbert bằng cơ sở đa thức trực giao Legendre/Chebyshev, biến đổi Fourier rời rạc (DFT) và thuật toán chia để trị Cooley–Tukey FFT O(N log N)."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- xây dựng xấp xỉ bình phương tối thiểu liên tục $$\min_{P \in \mathcal{P}_n} \int_a^b w(x)(f(x) - P(x))^2 dx$$ bằng họ **đa thức trực giao** (Legendre, Chebyshev) để biến ma trận chuẩn thành **ma trận đường chéo**;
- phát biểu định lý **truy hồi 3 số hạng** cho mọi họ đa thức trực giao;
- định nghĩa **Biến đổi Fourier rời rạc (DFT)** và chứng minh cách thuật toán **Cooley–Tukey FFT** giảm độ phức tạp từ $$O(N^2)$$ xuống $$O(N \log_2 N)$$;
- áp dụng `numpy.fft.fft` để phân tích phổ tần số và nhân đa thức nhanh.

</div>

## 1. Bài toán mở đầu

Ở Bài 3.3, bạn đã chứng kiến thảm họa của ma trận Hilbert $$H_n$$: khi muốn xấp xỉ một hàm liên tục $$f(x)$$ trên $$[0, 1]$$ bằng đa thức bậc $$n$$ theo nghĩa bình phương tối thiểu $$\min \int_0^1 (f(x) - \sum c_k x^k)^2 dx$$, phương trình chuẩn tạo ra đúng ma trận Hilbert có $$\kappa_2(H_{12}) > 10^{16}$$!

Thế nhưng vấn đề hoàn toàn không nằm ở bài toán xấp xỉ — nó nằm ở việc chọn cơ sở đơn thức $$1, x, x^2, \dots, x^n$$ vốn ngày càng gần song song nhau! Chỉ cần đổi sang cơ sở **đa thức trực giao** (Legendre, Chebyshev), ma trận hệ thống lập tức trở thành **ma trận đường chéo** ($$\kappa = 1$$!). Và trên hàm tuần hoàn, cơ sở trực giao tự nhiên nhất là các sóng phức $$e^{2\pi i k x}$$ — dẫn thẳng tới một trong những thuật toán có tầm ảnh hưởng lớn nhất lịch sử nhân loại: **Biến đổi Fourier nhanh (FFT)**.

## 2. Trực giác và Khám phá

### Đa thức trực giao biến tích phân thành phép chiếu trực giao
Với tích vô hướng có trọng số $$\langle f, g \rangle_w = \int_a^b w(x) f(x) g(x) \, dx$$, nếu chọn họ đa thức trực giao $$\{\phi_0, \phi_1, \dots, \phi_n\}$$ thỏa $$\langle \phi_j, \phi_k \rangle_w = 0$$ ($$j \ne k$$), thì nghiệm bình phương tối thiểu $$P_n^*(x) = \sum_{k=0}^n c_k \phi_k(x)$$ có các hệ số **độc lập hoàn toàn nhau**:

$$c_k = \frac{\langle f, \phi_k \rangle_w}{\langle \phi_k, \phi_k \rangle_w}!$$

Không cần giải hệ tuyến tính, không có ma trận Hilbert, và muốn nâng bậc từ $$n$$ lên $$n + 1$$ chỉ cần tính thêm đúng một hệ số $$c_{n+1}$$!

### Ý tưởng chia để trị của Cooley–Tukey FFT
Biến đổi Fourier rời rạc (DFT) của vector $$x = (x_0, \dots, x_{N-1})$$ tính

$$X_k = \sum_{j=0}^{N-1} x_j \, \omega_N^{jk}, \qquad \omega_N = e^{-2\pi i / N}, \qquad k = 0, \dots, N - 1.$$

Tính trực tiếp tốn $$N^2$$ phép nhân phức (với $$N = 10^6$$ mất $$10^{12}$$ phép toán — vài phút). Khi $$N$$ chẵn, tách tổng theo chỉ số **chẵn** $$2m$$ và **lẻ** $$2m + 1$$:

$$X_k = \underbrace{\sum_{m=0}^{N/2-1} x_{2m} \, \omega_{N/2}^{mk}}_{E_k} + \omega_N^k \underbrace{\sum_{m=0}^{N/2-1} x_{2m+1} \, \omega_{N/2}^{mk}}_{O_k}.$$

Vì $$\omega_N^{k + N/2} = -\omega_N^k$$ và $$E_k, O_k$$ tuần hoàn chu kỳ $$N/2$$, ta nhận được **cả hai giá trị cùng lúc** (phép tính "cánh bướm" — butterfly):

$$X_k = E_k + \omega_N^k O_k, \qquad X_{k + N/2} = E_k - \omega_N^k O_k \qquad (k = 0, \dots, N/2 - 1).$$

Công thức đệ quy chi phí $$T(N) = 2 T(N/2) + O(N)$$ cho ra **$$O(N \log_2 N)$$**! Với $$N = 10^6$$, $$N \log_2 N \approx 2 \times 10^7$$ — nhanh hơn **50\,000 lần** so với DFT trực tiếp!

## 3. Định nghĩa và Kết quả chính

### Hai họ đa thức trực giao kinh điển trên $$[-1, 1]$$
1. **Đa thức Legendre $$P_n(x)$$** (trọng số $$w(x) = 1$$):
   $$P_0(x) = 1, \quad P_1(x) = x, \quad (n + 1) P_{n+1}(x) = (2n + 1) x P_n(x) - n P_{n-1}(x), \quad \langle P_n, P_n \rangle = \frac{2}{2n + 1}.$$
2. **Đa thức Chebyshev $$T_n(x)$$** (trọng số $$w(x) = (1 - x^2)^{-1/2}$$):
   $$T_0(x) = 1, \quad T_1(x) = x, \quad T_{n+1}(x) = 2x T_n(x) - T_{n-1}(x), \quad \langle T_n, T_n \rangle_w = \begin{cases} \pi & (n = 0), \\ \pi/2 & (n \ge 1). \end{cases}$$

### Định lý 6.7 (Tính chất của Ma trận DFT và Định lý Tích chập)
1. Ma trận DFT chuẩn hóa $$F_N = \frac{1}{\sqrt{N}} [\omega_N^{jk}]$$ là **ma trận unita** ($$F_N^* F_N = I_N$$, nên $$\kappa_2(F_N) = 1$$ — biến đổi Fourier hoàn toàn bảo toàn chuẩn và siêu ổn định số!).
2. **Định lý tích chập (Convolution Theorem):** Tích chập tuần hoàn của hai vector (và tích hai đa thức bậc $$N$$) biến thành phép nhân từng phần tử trong miền tần số:
   $$\operatorname{DFT}(a * b) = \operatorname{DFT}(a) \odot \operatorname{DFT}(b),$$
   giúp nhân hai đa thức bậc $$N$$ (hoặc hai số nguyên lớn triệu chữ số) chỉ trong $$O(N \log N)$$ thay vì $$O(N^2)$$!

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 6.8: Xấp xỉ bình phương tối thiểu $$f(x) = e^x$$ bậc 2 trên $$[-1, 1]$$ bằng Legendre
Tính 3 tích phân độc lập với $$P_0 = 1, P_1 = x, P_2 = \frac{1}{2}(3x^2 - 1)$$:
- $$c_0 = \frac{1}{2} \int_{-1}^1 e^x dx = \sinh(1) \approx 1.175201$$,
- $$c_1 = \frac{3}{2} \int_{-1}^1 x e^x dx = 3 e^{-1} \approx 1.103638$$,
- $$c_2 = \frac{5}{2} \int_{-1}^1 \frac{3x^2 - 1}{2} e^x dx = 5(e - 7e^{-1})/2 \approx 0.357814$$.

Do đó $$P_2^*(x) \approx 1.1752 + 1.1036 x + 0.3578 \cdot \frac{3x^2 - 1}{2} \approx 0.9963 + 1.1036 x + 0.5367 x^2$$ — chính xác hơn hẳn đa thức Taylor $$1 + x + 0.5 x^2$$ trên toàn đoạn $$[-1, 1]$$!

### Ví dụ 6.9: Lọc nhiễu tín hiệu bằng FFT trong Python

```python
import numpy as np

N = 1024
t = np.linspace(0, 1, N, endpoint=False)
# Tín hiệu gồm tần số 5 Hz và 20 Hz + nhiễu trắng
sig = np.sin(2 * np.pi * 5 * t) + 0.5 * np.sin(2 * np.pi * 20 * t)
noisy = sig + 0.8 * np.random.default_rng(0).standard_normal(N)

freqs = np.fft.rfftfreq(N, d=1.0 / N)
spec = np.fft.rfft(noisy)
# Giữ các thành phần phổ mạnh hơn ngưỡng
spec_clean = np.where(np.abs(spec) > 100, spec, 0.0)
denoised = np.fft.irfft(spec_clean, n=N)
print(f"Noisy RMSE = {np.sqrt(np.mean((noisy - sig)**2)):.3f}, "
      f"Denoised RMSE = {np.sqrt(np.mean((denoised - sig)**2)):.3f}")
```

## 5. Ứng dụng

1. **Xử lý tín hiệu số, âm thanh MP3, ảnh JPEG và viễn thông 5G/OFDM.** Toàn bộ hạ tầng truyền thông không dây và nén đa phương tiện hiện đại chạy trên FFT / DCT (Biến đổi cosin rời rạc — chính là FFT của khai triển Chebyshev!).
2. **Nhân số nguyên khổng lồ và bộ giải PDE phổ.** Các phép tính hàng tỷ chữ số của $$\pi$$ dùng nhân FFT, và bộ giải phương trình Poisson tuần hoàn trên lưới $$N \times N$$ giải chính xác trong $$O(N^2 \log N)$$ chỉ bằng 2 lệnh `fft2` và `ifft2`.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Kiểm tra trực tiếp tính trực giao $$\int_{-1}^1 P_1(x) P_2(x) dx = 0$$ và $$\int_{-1}^1 P_0(x) P_2(x) dx = 0$$ với $$P_2(x) = \frac{1}{2}(3x^2 - 1)$$.
2. Tính tay DFT của vector độ dài $$N = 4$$: $$x = (1, 0, -1, 0)^T$$.

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$P_1 P_2$$ là hàm lẻ nên tích phân trên $$[-1, 1]$$ bằng $$0$$; $$\int_{-1}^1 \frac{3x^2 - 1}{2} dx = [\frac{x^3 - x}{2}]_{-1}^1 = 0$$.
2. $$\omega_4 = -i$$: $$X_0 = 1 - 1 = 0$$; $$X_1 = 1 - (-i)^2 = 2$$; $$X_2 = 1 - (-1)^2 = 0$$; $$X_3 = 1 - i^2 = 2$$. Kết quả $$X = (0, 2, 0, 2)^T$$.

</details>

### Bậc 2: Hiểu khái niệm
3. Tại sao xấp xỉ bình phương tối thiểu bậc $$n$$ theo đa thức trực giao lại khác với khai triển Taylor bậc $$n$$ (và thường tốt hơn nhiều trên cả đoạn $$[-1, 1]$$)?
4. Điều gì xảy ra nếu ta gọi `np.fft.fft` trên vector có độ dài $$N$$ là một **số nguyên tố lớn** so với $$N = 2^m$$?

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

3. Taylor dồn toàn bộ thông tin vào một điểm duy nhất $$x = 0$$ nên sai số rất nhỏ quanh 0 nhưng lớn ở $$\pm 1$$; xấp xỉ bình phương tối thiểu phân bổ sai số đều trên cả đoạn $$[-1, 1]$$.
4. Thuật toán Cooley–Tukey cơ bản cần $$N$$ phân tích được thành thừa số nhỏ (2, 3, 5); với $$N$$ nguyên tố, thư viện phải dùng thuật toán Bluestein (nhúng về lũy thừa của 2 lớn hơn), chậm hơn đáng kể nên thực hành chuẩn hay đệm số 0 (zero-padding) lên $$2^m$$ gần nhất.

</details>

### Bậc 3: Phân tích và Chứng minh
5. Chứng minh định lý Parseval cho DFT: $$\sum_{k=0}^{N-1} \lvert X_k \rvert^2 = N \sum_{j=0}^{N-1} \lvert x_j \rvert^2$$.
6. Chứng minh mọi nghiệm của đa thức trực giao bậc $$n$$ (với trọng số $$w(x) > 0$$ trên $$(a, b)$$) đều **thực, đơn và nằm hoàn toàn trong khoảng mở $$(a, b)$$** (nền tảng của cầu phương Gauss ở Bài 7.5!).

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

5. Vì $$F_N = \frac{1}{\sqrt{N}} [\omega_N^{jk}]$$ là ma trận unita nên $$\lVert F_N x \rVert_2^2 = \lVert x \rVert_2^2$$; nhân hai vế với $$N$$ cho $$\lVert X \rVert_2^2 = N \lVert x \rVert_2^2$$.
6. Giả sử $$\phi_n$$ chỉ đổi dấu tại $$k < n$$ điểm $$r_1, \dots, r_k \in (a, b)$$. Đặt $$q(x) = \prod_{j=1}^k (x - r_j)$$ (bậc $$k < n$$). Khi đó $$\phi_n(x) q(x)$$ không đổi dấu trên $$(a, b)$$ nên $$\langle \phi_n, q \rangle_w \ne 0$$, mâu thuẫn với tính trực giao của $$\phi_n$$ với mọi đa thức bậc $$< n$$!

</details>

### Bậc 4: So sánh và Tư duy phản biện
7. Cần nhân hai đa thức bậc $$N = 100\,000$$. So sánh số phép toán giữa nhân học đường $$O(N^2)$$ và nhân bằng FFT $$O(N \log_2 N)$$.

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

7. Nhân trực tiếp: $$\approx 10^{10}$$ phép nhân. Nhân bằng FFT (đệm lên $$2^{18} = 262\,144$$): $$\approx 3 \times 5 N \log_2 N \approx 7 \times 10^7$$ flops — nhanh hơn hơn **140 lần**!

</details>

### Bậc 5: Khám phá mở rộng
8. Viết hàm Python nhân hai đa thức bằng `np.fft.rfft` và `np.fft.irfft` (nhớ đệm độ dài $$\ge \deg P + \deg Q + 1$$) và đối chiếu kết quả với `np.convolve(p, q)` trên hai đa thức bậc $$50\,000$$.

## Tóm tắt
- Đổi từ cơ sở đơn thức sang **đa thức trực giao** (Legendre, Chebyshev) biến phương trình chuẩn bình phương tối thiểu thành hệ đường chéo ($$\kappa = 1$$) và loại bỏ hoàn toàn ma trận Hilbert.
- Ma trận DFT chuẩn hóa là unita ($$\kappa_2 = 1$$), và thuật toán chia để trị **Cooley–Tukey FFT** cắt độ phức tạp từ $$O(N^2)$$ xuống $$O(N \log_2 N)$$.
- Định lý tích chập kết hợp FFT cho phép lọc tín hiệu, nhân đa thức bậc cao và giải PDE tuần hoàn trong thời gian gần tuyến tính.
