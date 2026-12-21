---
layout: post
title: "Phương pháp lũy thừa, lặp nghịch đảo và lặp thương Rayleigh"
chapter: '05'
order: 2
lang: vi
categories:
- chapter05
lesson_type: required
excerpt: "Tìm trị riêng trội bằng phép nhân ma trận lặp, tốc độ hội tụ |lambda_2/lambda_1|^k, lặp nghịch đảo dịch chuyển và hội tụ bậc ba của thương Rayleigh."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- cài đặt **phương pháp lũy thừa** (Power Iteration) chuẩn hóa và chứng minh tốc độ hội tụ tuyến tính theo tỉ số $$\lvert \lambda_2 / \lambda_1 \rvert^k$$;
- sử dụng **thương Rayleigh** $$r(v) = v^T A v / (v^T v)$$ để tăng gấp đôi số chữ số chính xác cho trị riêng của ma trận đối xứng;
- chuyển sang **lặp nghịch đảo dịch chuyển** (Shifted Inverse Iteration) với $$(A - \mu I)^{-1}$$ để tìm trị riêng gần bất kỳ giá trị $$\mu$$ nào;
- giải thích tại sao **lặp thương Rayleigh (RQI)** đạt tốc độ hội tụ **bậc ba** (gấp ba số chữ số mỗi bước!) trên ma trận đối xứng.

</div>

## 1. Bài toán mở đầu

Google PageRank cần tìm **duy nhất một vector riêng** ứng với trị riêng trội $$\lambda_1 = 1$$ của một ma trận chuyển trạng thái web kích thước hàng tỷ hàng và hàng tỷ cột. Bạn không thể (và cũng không cần) tính toàn bộ hàng tỷ trị riêng còn lại — chỉ cần nhân ma trận thưa đó liên tiếp với một vector:

$$v^{(k+1)} = \frac{A v^{(k)}}{\lVert A v^{(k)} \rVert_2}.$$

Chỉ cần đúng phép nhân ma trận–vector lặp đi lặp lại này, dãy $$v^{(k)}$$ tự động xoay thẳng về phía vector riêng trội $$q_1$$! Nhưng nếu bạn muốn tìm trị riêng **nhỏ nhất** (ví dụ tần số dao động cơ bản của một cây cầu) hoặc muốn hội tụ trong 3 bước thay vì 300 bước, ta cần biến thể nào của phương pháp lũy thừa?

## 2. Trực giác và Khám phá

Giả sử $$A$$ đối xứng có các trị riêng $$\lvert \lambda_1 \rvert > \lvert \lambda_2 \rvert \ge \dots \ge \lvert \lambda_n \rvert$$ và cơ sở vector riêng trực chuẩn $$q_1, \dots, q_n$$. Khai triển vector đầu $$v^{(0)} = c_1 q_1 + c_2 q_2 + \dots + c_n q_n$$ (với $$c_1 \ne 0$$). Sau $$k$$ lần nhân với $$A$$:

$$A^k v^{(0)} = \lambda_1^k \left( c_1 q_1 + c_2 \left(\frac{\lambda_2}{\lambda_1}\right)^k q_2 + \dots + c_n \left(\frac{\lambda_n}{\lambda_1}\right)^k q_n \right).$$

Vì $$\lvert \lambda_j / \lambda_1 \rvert < 1$$ với mọi $$j \ge 2$$, mọi thành phần phụ đều tắt dần theo hàm mũ $$\lvert \lambda_2 / \lambda_1 \rvert^k$$, để lại phương thuần túy của $$q_1$$! (Chuẩn hóa ở mỗi bước chỉ để tránh tràn số `Inf` hoặc `0` do $$\lambda_1^k$$.)

**Cú đảo ngược thiên tài (Lặp nghịch đảo):** Trị riêng của $$(A - \mu I)^{-1}$$ là $$\frac{1}{\lambda_j - \mu}$$. Nếu bạn chọn dịch chuyển $$\mu$$ gần với một trị riêng $$\lambda_m$$ nào đó, thì $$\frac{1}{\lambda_m - \mu}$$ lập tức trở thành **trị riêng trội khổng lồ** của $$(A - \mu I)^{-1}$$! Chạy phương pháp lũy thừa trên $$(A - \mu I)^{-1}$$ (bằng cách giải $$(A - \mu I) w = v^{(k)}$$ qua phân rã LU một lần) sẽ bắt dính $$\lambda_m$$ cực nhanh!

**Bước nhảy bậc ba (Lặp thương Rayleigh — RQI):** Thay vì giữ cố định $$\mu$$, ở mỗi bước ta cập nhật ngay $$\mu_k = r(v^{(k)}) = (v^{(k)})^T A v^{(k)}$$ làm dịch chuyển mới. Trên ma trận đối xứng, sai số trị riêng bằng **bình phương** sai số vector riêng ($$\lvert \mu_k - \lambda \rvert = O(\theta_k^2)$$), nên bước tiếp theo cho $$\theta_{k+1} = O(\lvert \mu_k - \lambda \rvert \theta_k) = O(\theta_k^3)$$ — **hội tụ bậc ba**!

## 3. Định nghĩa và Kết quả chính

### Thuật toán 5.1 (Phương pháp lũy thừa và Lặp thương Rayleigh)
- **Lũy thừa (Power Iteration):** Khởi tạo $$v^{(0)}$$ có $$\lVert v^{(0)} \rVert_2 = 1$$. Với $$k = 1, 2, \dots$$:
  $$w = A v^{(k-1)}, \qquad v^{(k)} = \frac{w}{\lVert w \rVert_2}, \qquad \lambda^{(k)} = (v^{(k)})^T A v^{(k)}.$$
- **Lặp thương Rayleigh (RQI, cho $$A$$ đối xứng):** Với $$k = 1, 2, \dots$$:
  $$\mu_{k-1} = (v^{(k-1)})^T A v^{(k-1)}, \qquad \text{giải } (A - \mu_{k-1} I) w = v^{(k-1)}, \qquad v^{(k)} = \frac{w}{\lVert w \rVert_2}.$$

### Định lý 5.3 (Tính chất dừng của Thương Rayleigh)
Với ma trận đối xứng thực $$A$$, **thương Rayleigh** $$r(v) = \frac{v^T A v}{v^T v}$$ có gradient bằng 0 tại mọi vector riêng $$q$$ của $$A$$. Do đó, nếu $$\lVert v - q \rVert_2 = O(\varepsilon)$$ (với $$\lVert v \rVert_2 = \lVert q \rVert_2 = 1$$), thì

$$\lvert r(v) - \lambda \rvert = O(\varepsilon^2).$$

Nói cách khác, khi vector riêng mới đúng 4 chữ số, thương Rayleigh đã cho trị riêng đúng tới **8 chữ số**!

### Định lý 5.4 (Tốc độ hội tụ)
- **Phương pháp lũy thừa:** $$\lVert v^{(k)} - (\pm q_1) \rVert_2 = O\bigl(\lvert \lambda_2 / \lambda_1 \rvert^k\bigr)$$, và với $$A$$ đối xứng thì $$\lvert \lambda^{(k)} - \lambda_1 \rvert = O\bigl(\lvert \lambda_2 / \lambda_1 \rvert^{2k}\bigr)$$.
- **Lặp nghịch đảo dịch chuyển $$\mu$$:** Tuyến tính theo $$\left\lvert \frac{\lambda_m - \mu}{\lambda_{\text{kế}} - \mu} \right\rvert^k$$.
- **Lặp thương Rayleigh ($$A$$ đối xứng):** **Hội tụ bậc ba** cục bộ ($$\theta_{k+1} \le C \theta_k^3$$): từ sai số $$10^{-1} \to 10^{-3} \to 10^{-9} \to 10^{-16}$$ chỉ sau 3 bước!

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 5.2: Phương pháp lũy thừa trên $$M = \begin{pmatrix} 2 & 1 \\ 1 & 3 \end{pmatrix}$$
Trị riêng đúng là $$\lambda_1 = \frac{5 + \sqrt{5}}{2} \approx 3.61803399$$ và $$\lambda_2 = \frac{5 - \sqrt{5}}{2} \approx 1.38196601$$. Tỉ số $$\lambda_2 / \lambda_1 \approx 0.382$$ nên với $$M$$ đối xứng, sai số thương Rayleigh giảm theo hệ số $$(\lambda_2 / \lambda_1)^2 \approx 0.146$$ mỗi bước (giảm gần 7 lần mỗi bước!).

Xuất phát từ $$v^{(0)} = (1, 0)^T$$:

| Bước $$k$$ | Thương Rayleigh $$\lambda^{(k)}$$ | Sai số $$\lvert \lambda^{(k)} - \lambda_1 \rvert$$ | Tỉ số giảm |
|---:|---:|---:|---:|
| 1 | 3.00000000 | $$6.18 \times 10^{-1}$$ | — |
| 2 | 3.50000000 | $$1.18 \times 10^{-1}$$ | 0.191 |
| 3 | 3.60000000 | $$1.80 \times 10^{-2}$$ | 0.153 |
| 4 | 3.61538462 | $$2.65 \times 10^{-3}$$ | 0.147 |
| 5 | 3.61764706 | $$3.87 \times 10^{-4}$$ | 0.146 |

Tỉ số giảm hội tụ chính xác về $$(\lambda_2 / \lambda_1)^2 = 0.1459$$ như Định lý 5.4 dự đoán!

## 5. Ứng dụng

1. **Google PageRank và xếp hạng mạng lưới.** PageRank là ứng dụng nổi tiếng nhất của phương pháp lũy thừa: ma trận Google có $$\lvert \lambda_2 / \lambda_1 \rvert \le \alpha = 0.85$$ (hệ số tắt dần), đảm bảo hội tụ sau ~50–100 bước nhân ma trận thưa trên đồ thị hàng tỷ đỉnh.
2. **Phân tích dao động riêng kết cấu (Modal Analysis).** Kỹ sư xây dựng và hàng không quan tâm nhất đến các tần số dao động **thấp nhất** (trị riêng nhỏ nhất của $$K u = \omega^2 M u$$), được tìm trực tiếp bằng lặp nghịch đảo với dịch chuyển $$\mu = 0$$.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Thực hiện 2 bước phương pháp lũy thừa từ $$v^{(0)} = (1, 0)^T$$ cho $$A = \begin{pmatrix} 5 & 2 \\ 2 & 2 \end{pmatrix}$$ và tính thương Rayleigh sau mỗi bước.
2. Nếu $$A$$ đối xứng có $$\lambda_1 = 10, \; \lambda_2 = 9$$, cần xấp xỉ bao nhiêu bước phương pháp lũy thừa để giảm sai số thương Rayleigh xuống $$10^{-10}$$?

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. Trị riêng đúng $$\lambda_1 = 6, \lambda_2 = 1$$. $$k = 1$$: $$w = (5, 2)^T, r = 169/29 \approx 5.8276$$; $$k = 2$$: $$w = (29, 14)^T, r \approx 5.9952$$.
2. Sai số thương Rayleigh giảm theo $$(0.9)^{2k} = (0.81)^k \le 10^{-10} \implies k \ge \frac{-10}{\log_{10}(0.81)} \approx 109$$ bước.

</details>

### Bậc 2: Hiểu khái niệm
3. Điều gì xảy ra với phương pháp lũy thừa khi $$\lambda_1 = -\lambda_2$$ (hai trị riêng trội đối dấu) hoặc khi cặp trị riêng trội là hai số phức liên hợp?
4. Trong lặp thương Rayleigh, tại sao ma trận $$A - \mu_k I$$ ngày càng **gần suy biến** khi $$\mu_k \to \lambda$$ nhưng nghiệm sau chuẩn hóa $$v^{(k+1)} = w / \lVert w \rVert_2$$ vẫn cực kỳ chính xác?

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

3. Cả hai thành phần không triệt tiêu lẫn nhau nên hướng vector $$v^{(k)}$$ dao động qua lại trong không gian con 2 chiều mà không hội tụ về một đường thẳng duy nhất.
4. Khi $$\mu_k \approx \lambda$$, ma trận $$(A - \mu_k I)^{-1}$$ khuếch đại cực mạnh thành phần song song với vector riêng $$q$$, nên sai số làm tròn lớn nhất lại nằm **đúng theo phương của $$q$$**! Sau khi chia cho $$\lVert w \rVert_2$$, sai số theo phương vuông góc với $$q$$ vẫn cực nhỏ.

</details>

### Bậc 3: Phân tích và Chứng minh
5. Chứng minh Định lý 5.3: với $$A = A^T$$, tính gradient $$\nabla r(v) = \frac{2}{v^T v}(A v - r(v) v)$$ và kết luận $$\nabla r(q) = 0$$ tại mọi vector riêng $$q$$.
6. Chứng minh với mọi vector $$v \ne 0$$ và ma trận đối xứng $$A$$, thương Rayleigh luôn thỏa $$\lambda_{\min}(A) \le r(v) \le \lambda_{\max}(A)$$.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

5. Dùng quy tắc đạo hàm thương cho $$r(v) = (v^T A v)/(v^T v)$$: $$\nabla r(v) = \frac{2 A v (v^T v) - (v^T A v)(2 v)}{(v^T v)^2} = \frac{2}{v^T v}(A v - r(v) v)$$. Nếu $$A q = \lambda q$$ thì $$r(q) = \lambda$$ nên $$\nabla r(q) = 0$$.
6. Khai triển $$v = \sum c_i q_i$$ trên cơ sở trực chuẩn các vector riêng: $$r(v) = \frac{\sum \lambda_i c_i^2}{\sum c_i^2}$$, là trung bình có trọng số của các $$\lambda_i$$ nên nằm giữa $$\lambda_{\min}$$ và $$\lambda_{\max}$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
7. So sánh chi phí mỗi bước của lặp nghịch đảo dịch chuyển cố định $$\mu$$ với lặp thương Rayleigh (RQI) trên ma trận dày $$n \times n$$. Khi nào RQI đáng giá hơn?

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

7. Dịch chuyển cố định chỉ phân rã LU một lần ($$O(n^3)$$) rồi mỗi bước chỉ tốn $$O(n^2)$$. RQI đổi $$\mu_k$$ mỗi bước nên phải phân rã lại $$O(n^3)$$ mỗi bước — nhưng vì hội tụ bậc ba chỉ sau 3–4 bước (và khi ma trận đã đưa về dạng ba đường chéo đối xứng ở Bài 5.3 thì mỗi bước giải chỉ còn $$O(n)$$!), RQI cực kỳ nhanh trên ma trận ba đường chéo.

</details>

### Bậc 5: Khám phá mở rộng
8. Cài đặt Power Iteration và RQI trong Python trên một ma trận đối xứng $$10 \times 10$$ ngẫu nhiên, in ra bảng sai số $$\lvert \mu_k - \lambda \rvert$$ theo $$k$$ để thấy rõ sự khác biệt giữa hội tụ tuyến tính và hội tụ bậc ba.

## Tóm tắt
- Phương pháp lũy thừa tìm trị riêng trội với tốc độ tuyến tính $$\lvert \lambda_2 / \lambda_1 \rvert^k$$ (bình phương tốc độ cho thương Rayleigh của ma trận đối xứng).
- Lặp nghịch đảo với $$(A - \mu I)^{-1}$$ nhắm trúng trị riêng gần $$\mu$$ nhất.
- Lặp thương Rayleigh (RQI) cập nhật $$\mu_k = r(v^{(k)})$$ mỗi bước và đạt tốc độ hội tụ **bậc ba** trên ma trận đối xứng.
