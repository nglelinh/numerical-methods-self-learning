---
layout: post
title: "Thuật toán QR dịch chuyển và rút gọn về dạng Hessenberg"
chapter: '05'
order: 3
lang: vi
categories:
- chapter05
lesson_type: required
excerpt: "Thuật toán tìm toàn bộ trị riêng trong LAPACK: giai đoạn 1 rút gọn Hessenberg/ba đường chéo O(n^3), giai đoạn 2 lặp QR dịch chuyển Wilkinson O(n^2) hoặc O(n) mỗi bước."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- viết được thuật toán **QR cơ bản** ($$A_k = Q_k R_k, \; A_{k+1} = R_k Q_k$$) và chứng minh nó bảo toàn toàn bộ trị riêng qua phép đồng dạng trực giao;
- giải thích hai đột phá biến thuật toán QR thành bộ giải trị riêng nhanh nhất thế kỷ 20: **rút gọn về dạng Hessenberg (hoặc ba đường chéo đối xứng)** trước khi lặp, và **dịch chuyển phổ (Rayleigh / Wilkinson shift)**;
- phân tích chi phí: giảm mỗi bước QR từ $$O(n^3)$$ xuống $$O(n^2)$$ (Hessenberg) hoặc $$O(n)$$ (ba đường chéo đối xứng);
- hiểu cách khử nghiệm (deflation) và dịch chuyển kép Francis (implicit double shift) xử lý cặp trị riêng phức liên hợp chỉ bằng số học thực.

</div>

## 1. Bài toán mở đầu

Phương pháp lũy thừa ở Bài 5.2 chỉ tìm được **một** trị riêng tại một thời điểm. Khi bạn gọi `np.linalg.eig(A)` hoặc `np.linalg.eigvalsh(A)` để tìm **toàn bộ $$n$$ trị riêng** của một ma trận dày $$n \times n$$, thuật toán nào đang chạy bên dưới LAPACK?

Câu trả lời là **thuật toán QR** của Francis và Kublanovskaya (1961) — được bầu chọn là một trong **10 thuật toán quan trọng nhất thế kỷ 20**. Điều gây kinh ngạc là ý tưởng lõi của nó chỉ dài đúng hai dòng:

$$A_k = Q_k R_k \qquad \longrightarrow \qquad A_{k+1} = R_k Q_k.$$

Chỉ cần phân rã QR rồi **nhân ngược thứ tự** $$R_k Q_k$$ lặp đi lặp lại, ma trận $$A_k$$ tự động tiến về dạng tam giác trên (dạng Schur) với toàn bộ trị riêng hiện ra trên đường chéo chính! Nhưng nếu chạy thẳng hai dòng đó trên ma trận dày, mỗi bước tốn $$O(n^3)$$ nên tổng cộng tốn $$O(n^4)$$ — quá chậm. Hai cải tiến thiên tài nào đã đưa toàn bộ thuật toán về đúng $$O(n^3)$$?

## 2. Trực giác và Khám phá

Vì $$Q_k$$ trực giao nên

$$A_{k+1} = R_k Q_k = Q_k^T (Q_k R_k) Q_k = Q_k^T A_k Q_k.$$

Mỗi bước QR là một **phép biến đổi đồng dạng trực giao**: vừa giữ nguyên toàn bộ trị riêng, vừa giữ nguyên tính đối xứng (nếu $$A$$ đối xứng), vừa không bao giờ khuếch đại sai số làm tròn ($$\kappa_2(Q_k) = 1$$)! Về bản chất toán học, lặp QR chính là chạy đồng thời phương pháp lũy thừa trên toàn bộ không gian con $$n$$ chiều kèm trực giao hóa liên tục.

Để đạt tốc độ $$O(n^3)$$ tổng thể, LAPACK tách thành **2 giai đoạn**:

1. **Giai đoạn 1 (Hữu hạn, $$O(n^3)$$, làm một lần):** Dùng $$n - 2$$ phép phản xạ Householder đồng dạng $$Q^T A Q = H$$ để đưa $$A$$ về dạng **Hessenberg trên** (toàn bộ phần tử nằm dưới đường chéo phụ thứ nhất đều bằng 0; nếu $$A$$ đối xứng thì $$H$$ tự động trở thành **ba đường chéo đối xứng**!).
2. **Giai đoạn 2 (Lặp QR có dịch chuyển):**
   - Dạng Hessenberg (và ba đường chéo) được **bảo toàn nguyên vẹn** qua mỗi bước QR!
   - Phân rã QR của ma trận Hessenberg chỉ cần $$n - 1$$ phép quay Givens $$\implies$$ chi phí rơi từ $$O(n^3)$$ xuống **$$O(n^2)$$** (và chỉ còn **$$O(n)$$** cho ma trận ba đường chéo đối xứng!).
   - Thêm dịch chuyển $$\mu_k$$ ở góc dưới-phải: $$H_k - \mu_k I = Q_k R_k, \; H_{k+1} = R_k Q_k + \mu_k I$$ làm phần tử dưới đường chéo cuối cùng $$h_{n, n-1}$$ hội tụ về $$0$$ với tốc độ **bậc hai** (hoặc **bậc ba** cho ma trận đối xứng!). Trung bình chỉ cần **1.5–2 bước QR cho mỗi trị riêng**, sau đó cắt bỏ hàng/cột cuối (deflation) và tiếp tục trên ma trận con $$(n-1) \times (n-1)$$.

## 3. Định nghĩa và Kết quả chính

### Định nghĩa 5.1 (Ma trận Hessenberg trên và Dạng Schur)
- Ma trận $$H \in \mathbb{R}^{n \times n}$$ là **Hessenberg trên** nếu $$h_{ij} = 0$$ với mọi $$i > j + 1$$. Nếu $$H$$ đồng thời đối xứng, $$H$$ là ma trận **ba đường chéo đối xứng**.
- **Định lý phân rã Schur thực:** Mọi ma trận thực $$A$$ đều đồng dạng trực giao $$Q^T A Q = T$$ với một ma trận **gần tam giác trên** $$T$$ có các khối $$1 \times 1$$ (trị riêng thực) và $$2 \times 2$$ (cặp trị riêng phức liên hợp) trên đường chéo.

### Thuật toán 5.2 (Thuật toán QR dịch chuyển hai giai đoạn)
1. **Rút gọn Hessenberg:** Tính $$H_0 = Q_0^T A Q_0$$ bằng $$n - 2$$ phản xạ Householder (tốn $$\frac{10}{3}n^3$$ flops cho ma trận tổng quát, hoặc $$\frac{4}{3}n^3$$ cho ma trận đối xứng).
2. **Vòng lặp QR dịch chuyển:** Với $$k = 0, 1, 2, \dots$$:
   - Chọn dịch chuyển $$\mu_k$$ (ví dụ **dịch chuyển Rayleigh** $$\mu_k = h_{nn}$$, hoặc **dịch chuyển Wilkinson** bằng trị riêng của khối góc $$2 \times 2$$ cuối gần $$h_{nn}$$ nhất).
   - Tính phân rã QR bằng phép quay Givens: $$H_k - \mu_k I = Q_k R_k$$.
   - Cập nhật $$H_{k+1} = R_k Q_k + \mu_k I$$.
   - Khi $$\lvert h_{n, n-1} \rvert \le u (\lvert h_{n-1,n-1} \rvert + \lvert h_{nn} \rvert)$$, ghi nhận trị riêng $$h_{nn}$$ và khử kích thước $$n \leftarrow n - 1$$.

### Định lý 5.5 (Bảo toàn dạng Hessenberg và Hội tụ toàn cục với dịch chuyển Wilkinson)
1. Nếu $$H$$ là Hessenberg trên (hoặc ba đường chéo đối xứng) và $$H - \mu I = Q R$$, thì $$H_+ = R Q + \mu I$$ cũng là Hessenberg trên (hoặc ba đường chéo đối xứng).
2. Trên mọi ma trận ba đường chéo đối xứng không phân rã được, thuật toán QR với **dịch chuyển Wilkinson** hội tụ **toàn cục** (không bao giờ bị kẹt chu trình) với tốc độ tiệm cận **bậc ba**!

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 5.3: Quan sát QR cơ bản vs. QR dịch chuyển bằng Python

```python
import numpy as np

# Ma trận ba đường chéo đối xứng 4x4
T = np.diag([4.0, 3.0, 2.0, 1.0]) + np.diag([1.0, 1.0, 1.0], 1) + np.diag([1.0, 1.0, 1.0], -1)

# 15 bước QR không dịch chuyển vs 4 bước QR có dịch chuyển Rayleigh
A_plain = T.copy()
for _ in range(15):
    Q, R = np.linalg.qr(A_plain)
    A_plain = R @ Q

A_shift = T.copy()
for _ in range(4):
    mu = A_shift[-1, -1]
    Q, R = np.linalg.qr(A_shift - mu * np.eye(4))
    A_shift = R @ Q + mu * np.eye(4)

print("Exact eigvals: ", np.sort(np.linalg.eigvalsh(T)))
print("15 plain QR:   ", np.round(np.abs(A_plain[-1, -2]), 6))
print("4 shifted QR:  ", f"{abs(A_shift[-1, -2]):.2e}")
```

Chỉ sau 4 bước dịch chuyển Rayleigh, phần tử dưới đường chéo cuối đã rơi thẳng xuống mức máy, trong khi 15 bước QR không dịch chuyển mới chỉ giảm chậm chạp!

## 5. Ứng dụng

1. **Mọi lệnh `eig`, `eigvalsh` và `svd` dày trong NumPy, SciPy, MATLAB, Julia.** Đều chạy hai giai đoạn: rút gọn Hessenberg / ba đường chéo / hai đường chéo (cho SVD) bằng Householder, rồi chạy QR dịch chuyển ẩn (implicit QR / Golub–Kahan–Reinsch cho SVD).
2. **Tính nghiệm đa thức `numpy.roots` (Bài 2.5).** Ma trận đồng hành Frobenius **đã ở sẵn dạng Hessenberg trên** (chỉ có một đường chéo dưới toàn số 1), nên LAPACK nhảy thẳng vào Giai đoạn 2 của thuật toán QR!

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Tại sao một phép phản xạ Householder $$H_1$$ ở cột 1 của ma trận $$A$$ kích thước $$4 \times 4$$ chỉ được phép triệt tiêu từ hàng 3 xuống hàng 4 (giữ nguyên hàng 2) khi rút gọn về dạng Hessenberg?
2. Ma trận $$A = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$$ có dịch chuyển Rayleigh $$\mu = a_{22} = 0$$. Chuyện gì xảy ra khi chạy QR với dịch chuyển Rayleigh, và dịch chuyển Wilkinson giải quyết nó ra sao?

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. Vì ta thực hiện phép **đồng dạng** $$H_1 A H_1$$ (nhân cả bên trái lẫn bên phải!). Nếu $$H_1$$ tác động lên hàng 1 để triệt tiêu cả hàng 2, thì phép nhân bên phải $$A H_1$$ sẽ lập tức điền đầy lại cột 1! Giữ nguyên hàng 1 giúp $$A H_1$$ không đụng vào cột 1.
2. Với $$\mu = 0$$, $$A = Q R$$ với $$Q = A, R = I$$ nên $$R Q = A$$ — bị kẹt vĩnh viễn! Dịch chuyển Wilkinson chọn trị riêng của góc $$2 \times 2$$ là $$\mu = 1$$ (hoặc $$-1$$), giúp hội tụ ngay trong **1 bước duy nhất**.

</details>

### Bậc 2: Hiểu khái niệm
3. Làm thế nào thuật toán QR tìm được cặp trị riêng phức liên hợp $$\alpha \pm i \beta$$ của ma trận thực $$A$$ mà không cần chuyển sang số học phức?
4. Tính tổng chi phí của giai đoạn lặp QR cho ma trận ba đường chéo đối xứng ($$O(n)$$ mỗi bước, ~2 bước mỗi trị riêng) và so sánh với giai đoạn rút gọn Householder ban đầu ($$\frac{4}{3}n^3$$).

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

3. **Dịch chuyển kép ẩn Francis (Implicit Double Shift):** Kết hợp hai dịch chuyển liên hợp $$\mu_1, \mu_2$$ thành đa thức thực $$(H - \mu_1 I)(H - \mu_2 I) = H^2 - (\mu_1 + \mu_2) H + \mu_1 \mu_2 I$$, giữ toàn bộ phép tính trong $$\mathbb{R}$$ và tách ra khối $$2 \times 2$$ trên đường chéo của dạng Schur thực.
4. Giai đoạn 2 tốn $$O(n) \times O(n) = O(n^2)$$ tổng cộng — nhỏ hơn hẳn $$\frac{4}{3}n^3$$ của Giai đoạn 1! Hầu hết thời gian chạy của `eigvalsh` thực ra nằm ở bước rút gọn ba đường chéo!

</details>

### Bậc 3: Phân tích và Chứng minh
5. Chứng minh Định lý 5.5 phần 1: nếu $$H$$ là Hessenberg trên và $$H = Q R$$, thì $$Q$$ là Hessenberg trên và $$R Q$$ cũng là Hessenberg trên.
6. Chứng minh nếu $$A$$ đối xứng thực thì mọi bước rút gọn Hessenberg $$H = Q^T A Q$$ tự động cho ra ma trận **ba đường chéo đối xứng**.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

5. Vì $$H = Q R$$ nên $$Q = H R^{-1}$$ (giả sử $$R$$ khả nghịch). Nhân một ma trận Hessenberg trên bên phải với ma trận tam giác trên $$R^{-1}$$ giữ nguyên dạng Hessenberg trên (tổng tuyến tính của các cột $$1 \dots j$$ không tạo phần tử khác 0 dưới hàng $$j + 1$$). Tương tự, nhân $$R$$ (tam giác trên) bên trái $$Q$$ (Hessenberg trên) giữ nguyên dạng Hessenberg trên.
6. $$H^T = (Q^T A Q)^T = Q^T A^T Q = H$$. Ma trận vừa Hessenberg trên ($$h_{ij} = 0$$ khi $$i > j + 1$$) vừa đối xứng ($$h_{ij} = h_{ji}$$) bắt buộc có $$h_{ij} = 0$$ khi $$\lvert i - j \rvert > 1$$ — tức là ba đường chéo!

</details>

### Bậc 4: So sánh và Tư duy phản biện
7. Tại sao tìm toàn bộ trị riêng của ma trận đối xứng $$A$$ bằng QR lại nhanh hơn ~3–5 lần so với ma trận không đối xứng cùng kích thước?

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

7. Rút gọn đối xứng về ba đường chéo chỉ tốn $$\frac{4}{3}n^3$$ (vs. $$\frac{10}{3}n^3$$ cho Hessenberg không đối xứng), và mỗi bước QR trên ba đường chéo chỉ tốn $$O(n)$$ (vs. $$O(n^2)$$ cho Hessenberg) lại có tốc độ hội tụ bậc ba!

</details>

### Bậc 5: Khám phá mở rộng
8. Tự cài đặt thuật toán QR với dịch chuyển Wilkinson và bước khử nghiệm (deflation) cho ma trận ba đường chéo đối xứng trong Python, chạy trên ma trận Poisson $$20 \times 20$$ và đếm tổng số bước QR cần thiết (kiểm chứng xem có xấp xỉ $$1.5n \approx 30$$ bước không).

## Tóm tắt
- Thuật toán QR lặp $$A_k = Q_k R_k \to A_{k+1} = R_k Q_k$$ dùng biến đổi đồng dạng trực giao, ổn định ngược tuyệt đối.
- Rút gọn một lần về dạng Hessenberg (hoặc ba đường chéo đối xứng) bằng Householder giảm chi phí mỗi bước QR từ $$O(n^3)$$ xuống $$O(n^2)$$ (hoặc $$O(n)$$).
- Dịch chuyển Wilkinson đảm bảo hội tụ toàn cục với tốc độ bậc ba trên ma trận đối xứng, trung bình chỉ ~1.5–2 bước cho mỗi trị riêng.
