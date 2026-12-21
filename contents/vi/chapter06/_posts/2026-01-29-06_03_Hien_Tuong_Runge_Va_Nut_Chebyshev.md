---
layout: post
title: "Hiện tượng Runge, hằng số Lebesgue và nút Chebyshev"
chapter: '06'
order: 3
lang: vi
categories:
- chapter06
lesson_type: required
excerpt: "Tại sao tăng bậc đa thức nội suy trên nút cách đều làm sai số phân kỳ lên vô cực, cực tiểu hóa tích nút bằng đa thức Chebyshev và hội tụ hàm mũ."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- giải thích **hiện tượng Runge** trên hàm $$f(x) = \frac{1}{1 + 25x^2}$$ với nút cách đều và tại sao trực giác "càng nhiều điểm càng chính xác" bị phá vỡ;
- định nghĩa **hằng số Lebesgue** $$\Lambda_n$$ và so sánh tốc độ tăng hàm mũ $$O(2^n / (n \ln n))$$ của nút đều với tốc độ tăng logarit $$O(\ln n)$$ của nút Chebyshev;
- phát biểu tính chất cực tiểu chuẩn cực đại của **đa thức Chebyshev** $$T_n(x) = \cos(n \arccos x)$$ và tính tọa độ **nút Chebyshev** trên đoạn tổng quát $$[a, b]$$;
- áp dụng công thức trọng tâm có sẵn trọng số Chebyshev để nội suy bậc cao ổn định tuyệt đối.

</div>

## 1. Bài toán mở đầu

Xét hàm cực kỳ trơn (khả vi vô hạn lần trên toàn $$\mathbb{R}$$), hình chuông đối xứng đẹp mắt — **hàm Runge**:

$$f(x) = \frac{1}{1 + 25 x^2}, \qquad x \in [-1, 1].$$

Nếu bạn lấy $$n + 1$$ nút **cách đều** trên $$[-1, 1]$$ và tăng dần bậc đa thức nội suy $$n$$:
- $$n = 6$$: sai số cực đại $$\max \lvert f - P_6 \rvert = \mathbf{0.617}$$;
- $$n = 10$$: sai số cực đại vọt lên **$$1.916$$**;
- $$n = 14$$: sai số cực đại nổ tung lên **$$7.195$$** (lớn gấp 7 lần biên độ của chính hàm $$f$$!) — càng thêm nhiều điểm đo, đa thức nội suy càng dao động dữ dội ở gần hai đầu mút $$\pm 1$$ và **phân kỳ ra $$\infty$$**!

Thế nhưng, nếu bạn **chỉ đổi vị trí lấy mẫu** sang các nút dồn dày hơn về hai đầu mút (nút Chebyshev), trên chính hàm Runge đó:
- $$n = 6$$: sai số $$0.264$$;
- $$n = 10$$: sai số giảm xuống $$0.109$$;
- $$n = 14$$: sai số giảm tiếp xuống **$$0.0466$$** — hội tụ theo hàm mũ về $$0$$!

Vì sao chỉ dịch chuyển vị trí các nút nội suy lại biến một thảm họa phân kỳ thành hội tụ hàm mũ?

## 2. Trực giác và Khám phá

Nhìn lại công thức sai số Cauchy (Định lý 6.2):

$$f(x) - P_n(x) = \frac{f^{(n+1)}(\xi)}{(n+1)!} \omega_{n+1}(x), \qquad \omega_{n+1}(x) = \prod_{j=0}^{n} (x - x_j).$$

Với nút cách đều trên $$[-1, 1]$$, đa thức nút $$\omega_{n+1}(x)$$ nhỏ ở giữa đoạn nhưng **phình khổng lồ gần hai biên $$\pm 1$$** (lớn gấp hàng nghìn lần so với ở tâm!). Ngược lại, nếu ta đặt các điểm phân bố đều trên **nửa đường tròn đơn vị** rồi chiếu thẳng góc xuống đường kính $$[-1, 1]$$:

$$x_j = \cos\!\left(\frac{(2j + 1)\pi}{2(n + 1)}\right), \qquad j = 0, 1, \dots, n,$$

mật độ nút tự nhiên dày đặc gần $$\pm 1$$ (tỉ lệ $$1/\sqrt{1 - x^2}$$), ép biên độ của $$\omega_{n+1}(x)$$ phẳng đều trên toàn đoạn $$[-1, 1]$$ xuống mức **nhỏ nhất có thể về mặt toán học**: $$2^{-n}$$!

## 3. Định nghĩa và Kết quả chính

### Định nghĩa 6.2 (Đa thức Chebyshev loại 1 và Nút Chebyshev)
**Đa thức Chebyshev bậc $$n$$** trên $$[-1, 1]$$ định nghĩa bởi

$$T_n(x) = \cos(n \arccos x),$$

thỏa truy hồi 3 số hạng: $$T_0(x) = 1, \; T_1(x) = x, \; T_{n+1}(x) = 2x T_n(x) - T_{n-1}(x)$$, có hệ số bậc cao nhất là $$2^{n-1}$$ (với $$n \ge 1$$) và luôn dao động đều giữa $$-1$$ và $$+1$$.

**Nút Chebyshev** (nghiệm của $$T_{n+1}(x)$$) trên đoạn tổng quát $$[a, b]$$ là:

$$x_j = \frac{a + b}{2} + \frac{b - a}{2} \cos\!\left(\frac{(2j + 1)\pi}{2(n + 1)}\right), \qquad j = 0, 1, \dots, n.$$

### Định lý 6.5 (Tính chất cực tiểu Minimax của Đa thức Chebyshev)
Trong tất cả các đa thức monic (hệ số bậc cao nhất bằng 1) bậc $$n + 1$$ trên $$[-1, 1]$$, đa thức duy nhất cực tiểu hóa chuẩn cực đại $$\max_{x \in [-1, 1]} \lvert q(x) \rvert$$ chính là $$\tilde{T}_{n+1}(x) = 2^{-n} T_{n+1}(x)$$:

$$\min_{\text{monic } q \text{ bậc } n+1} \max_{x \in [-1, 1]} \lvert q(x) \rvert = \max_{x \in [-1, 1]} \left\lvert \frac{T_{n+1}(x)}{2^n} \right\rvert = \frac{1}{2^n}.$$

Do đó, chọn nút Chebyshev cực tiểu hóa thừa số $$\max \lvert \omega_{n+1}(x) \rvert$$ trong công thức sai số Cauchy xuống chính xác $$\frac{1}{2^n}$$ (trên $$[a, b]$$ là $$\frac{(b-a)^{n+1}}{2^{2n+1}}$$)!

### Định nghĩa 6.3 (Hằng số Lebesgue)
Đặt hàm Lebesgue $$L_n(x) = \sum_{j=0}^{n} \lvert \ell_j(x) \rvert$$ và **hằng số Lebesgue** $$\Lambda_n = \max_{x \in [-1, 1]} L_n(x)$$. Khi đó với mọi hàm liên tục $$f$$:

$$\lVert f - P_n \rVert_\infty \le (1 + \Lambda_n) E_n^*(f),$$

trong đó $$E_n^*(f)$$ là sai số của đa thức xấp xỉ tốt nhất bậc $$n$$!
- **Nút cách đều:** $$\Lambda_n \sim \frac{2^{n+1}}{e \, n \ln n}$$ (tăng hàm mũ — khuếch đại nhiễu cực mạnh!).
- **Nút Chebyshev:** $$\Lambda_n \le \frac{2}{\pi} \ln(n + 1) + 1$$ (tăng logarit cực chậm — ngay cả khi $$n = 1000$$, $$\Lambda_{1000} < 5.4$$!).

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 6.4: Bảng so sánh thực nghiệm trên hàm Runge $$f(x) = (1 + 25x^2)^{-1}$$

| Bậc $$n$$ | Sai số cực đại (nút đều) | Sai số cực đại (nút Chebyshev) |
|---:|---:|---:|
| 6 | $$6.17 \times 10^{-1}$$ | $$2.64 \times 10^{-1}$$ |
| 10 | $$1.92 \times 10^{0}$$ | $$1.09 \times 10^{-1}$$ |
| 14 | $$7.19 \times 10^{0}$$ | $$4.66 \times 10^{-2}$$ |

Tại $$n = 14$$, nút Chebyshev đã chính xác hơn nút đều **154 lần**, và đến $$n = 50$$ sai số nút Chebyshev rơi xuống cỡ $$10^{-5}$$ trong khi nút đều bùng nổ lên $$10^8$$!

### Ví dụ 6.5: Đánh giá nội suy nút Chebyshev trong Python

```python
import numpy as np
from scipy.interpolate import BarycentricInterpolator

f = lambda x: 1.0 / (1.0 + 25.0 * x**2)
n = 30
j = np.arange(n + 1)
x_cheb = np.cos((2 * j + 1) * np.pi / (2 * (n + 1)))
p_cheb = BarycentricInterpolator(x_cheb, f(x_cheb))

xs = np.linspace(-1, 1, 2001)
print(f"n={n}, Chebyshev max error = {np.max(np.abs(f(xs) - p_cheb(xs))):.3e}")
```

## 5. Ứng dụng

1. **Hệ thống tính toán hàm `Chebfun` (Oxford).** Biểu diễn mọi hàm trơn trên $$[a, b]$$ bằng đa thức nội suy tại các nút Chebyshev bậc thích nghi (thường $$n \le 200$$) tới tận độ chính xác `1e-16`, biến tích phân, đạo hàm và tìm nghiệm hàm thành phép toán đại số tức thì.
2. **Thiết kế bộ lọc điện tử Chebyshev và phương pháp phổ (Spectral Collocation).** Giải PDE với độ chính xác hàm mũ trên lưới Chebyshev thay vì lưới đều bậc 2.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Viết tường minh $$T_2(x), T_3(x), T_4(x)$$ từ công thức truy hồi $$T_{n+1}(x) = 2x T_n(x) - T_{n-1}(x)$$.
2. Tính 4 nút Chebyshev ($$n = 3$$) trên đoạn $$[0, 4]$$.

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$T_2(x) = 2x^2 - 1$$; $$T_3(x) = 4x^3 - 3x$$; $$T_4(x) = 8x^4 - 8x^2 + 1$$.
2. Trên $$[-1, 1]$$ là $$\cos(\pi/8), \cos(3\pi/8), \cos(5\pi/8), \cos(7\pi/8) \approx \pm 0.9239, \pm 0.3827$$. Ánh xạ sang $$[0, 4]$$ ($$2 + 2t$$): $$3.8478, 2.7654, 1.2346, 0.1522$$.

</details>

### Bậc 2: Hiểu khái niệm
3. Vì sao hàm Runge $$f(x) = 1/(1 + 25x^2)$$ trơn vô hạn trên $$\mathbb{R}$$ mà nội suy nút đều vẫn phân kỳ? (Gợi ý: xét các cực của $$f(z)$$ trên mặt phẳng phức!)
4. Nếu dữ liệu thực nghiệm **bắt buộc phải lấy cách đều** (ví dụ tín hiệu lấy mẫu theo đồng hồ), ta có nên dùng đa thức nội suy bậc cao không? Nên thay bằng công cụ nào?

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

3. Trên mặt phẳng phức, $$f(z) = 1/(1 + 25z^2)$$ có hai cực tại $$z = \pm 0.2 i$$ nằm quá gần trục thực (bên trong miền hội tụ của nút đều), khiến đạo hàm bậc $$n$$ tăng nhanh hơn mức suy giảm của $$\omega_{n+1}(x)/(n+1)!$$ gần $$\pm 1$$.
4. Tuyệt đối không dùng đa thức bậc cao trên nút đều! Thay bằng **Spline bậc ba từng khúc** (Bài 6.4) hoặc xấp xỉ bình phương tối thiểu bậc thấp.

</details>

### Bậc 3: Phân tích và Chứng minh
5. Chứng minh Định lý 6.5 (tính cực tiểu minimax của $$2^{-n} T_{n+1}(x)$$) bằng phản chứng: giả sử có đa thức monic $$q(x)$$ bậc $$n + 1$$ có $$\max \lvert q(x) \rvert < 2^{-n}$$, xét hiệu $$h(x) = 2^{-n} T_{n+1}(x) - q(x)$$ tại $$n + 2$$ điểm cực trị $$\cos(k\pi/(n+1))$$ của $$T_{n+1}$$.
6. Chứng minh công thức chặn sai số cho nội suy hàm $$f(x) = \sin x$$ trên $$[-1, 1]$$ bằng $$n + 1$$ nút Chebyshev: $$\max_{x \in [-1, 1]} \lvert \sin x - P_n(x) \rvert \le \frac{1}{2^n (n + 1)!}$$.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

5. Tại $$n + 2$$ điểm cực trị $$t_k = \cos(k\pi/(n+1))$$ ($$k = 0, \dots, n+1$$), $$2^{-n} T_{n+1}(t_k) = (-1)^k 2^{-n}$$ đổi dấu luân phiên và thắng $$\lvert q(t_k) \rvert < 2^{-n}$$, nên $$h(t_k)$$ đổi dấu $$n + 1$$ lần $$\implies h$$ có ít nhất $$n + 1$$ nghiệm! Nhưng $$h$$ bậc $$\le n$$ (hai số hạng $$x^{n+1}$$ triệt tiêu nhau), buộc $$h \equiv 0$$, vô lý.
6. Vì $$\lvert (\sin x)^{(n+1)} \rvert \le 1$$ và $$\max \lvert \omega_{n+1}(x) \rvert = 2^{-n}$$ theo Định lý 6.5, thay thẳng vào Định lý 6.2 cho $$\frac{1}{2^n (n+1)!}$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
7. Cần bao nhiêu nút Chebyshev để nội suy $$\sin x$$ trên $$[-1, 1]$$ đạt sai số dưới $$10^{-15}$$? Nếu dùng bảng tra tuyến tính từng khúc trên lưới đều (sai số $$h^2/8$$) thì cần bao nhiêu điểm?

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

7. Với nút Chebyshev: ở $$n = 12$$, $$\frac{1}{2^{12} \cdot 13!} \approx 3.9 \times 10^{-14}$$, ở $$n = 13$$ là $$1.4 \times 10^{-15}$$ (chỉ cần **14 điểm**!). Với nội suy tuyến tính từng khúc: $$h^2/8 \le 10^{-15} \implies h \approx 9 \times 10^{-8}$$, cần tới **22 triệu điểm**!

</details>

### Bậc 5: Khám phá mở rộng
8. Viết script Python vẽ hàm Lebesgue $$L_{15}(x) = \sum_{j=0}^{15} \lvert \ell_j(x) \rvert$$ cho nút cách đều và nút Chebyshev trên $$[-1, 1]$$ để thấy rõ tại sao nút đều khuếch đại nhiễu đo ở hai đầu mút lên hơn 500 lần.

## Tóm tắt
- Nội suy đa thức bậc cao trên nút cách đều có thể phân kỳ dữ dội gần hai biên (hiện tượng Runge) do hằng số Lebesgue tăng theo hàm mũ $$O(2^n / (n\ln n))$$.
- Chọn **nút Chebyshev** cực tiểu hóa $$\max \lvert \omega_{n+1}(x) \rvert = 2^{-n}$$ và hạ hằng số Lebesgue xuống $$O(\ln n)$$, cho hội tụ hàm mũ trên mọi hàm giải tích.
- Khi dữ liệu cố định trên lưới đều, tuyệt đối không tăng bậc đa thức toàn cục — hãy chuyển sang Spline từng khúc (Bài 6.4).
