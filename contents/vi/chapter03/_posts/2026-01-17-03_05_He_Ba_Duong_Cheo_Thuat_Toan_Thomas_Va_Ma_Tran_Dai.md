---
layout: post
title: "Hệ ba đường chéo, thuật toán Thomas và ma trận dải"
chapter: '03'
order: 5
lang: vi
categories:
- chapter03
lesson_type: required
excerpt: "Khai thác cấu trúc thưa để giảm độ phức tạp từ O(n^3) xuống O(n) bằng thuật toán Thomas (8n flops), điều kiện chéo trội và hiện tượng điền đầy (fill-in)."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- nhận diện hệ tuyến tính ba đường chéo và ma trận dải có bề rộng băng $$p, q$$ trong sai phân hữu hạn và nội suy spline;
- suy ra và cài đặt **thuật toán Thomas** (TDMA) giải hệ ba đường chéo trong đúng $$O(n)$$ phép toán ($$\approx 8n$$ flops) và $$O(n)$$ bộ nhớ;
- phát biểu điều kiện **chéo trội chặt** (strictly diagonally dominant) đảm bảo thuật toán Thomas ổn định mà không cần chọn trụ;
- tính độ phức tạp $$O(n p q)$$ của phân rã LU cho ma trận dải và nhận biết hiện tượng **điền đầy (fill-in)** trên ma trận thưa tổng quát.

</div>

## 1. Bài toán mở đầu

Rời rạc hóa phương trình truyền nhiệt dừng 1 chiều $$-u''(x) = f(x)$$ trên $$[0, 1]$$ với $$n = 100\,000$$ nút lưới bằng sai phân trung tâm tạo ra hệ tuyến tính $$n \times n$$:

$$-u_{i-1} + 2 u_i - u_{i+1} = h^2 f(x_i), \qquad i = 1, \dots, n.$$

Nếu bạn lưu ma trận $$A$$ dạng dày (dense) trong `float64`, nó ngốn $$10^{10} \times 8 = 80\text{ GB}$$ RAM — làm tràn ngay bộ nhớ máy tính cá nhân — và khử Gauss dày cần $$\frac{2}{3} \cdot 10^{15}$$ phép toán (vài giờ đồng hồ)!

Thế nhưng trên mỗi hàng của $$A$$ chỉ có tối đa **3 phần tử khác 0**, nằm gọn trên đường chéo chính và hai đường chéo kế cận. Khai thác cấu trúc **ba đường chéo** này bằng thuật toán Thomas chỉ cần **3.2 MB RAM** và **800 nghìn phép toán** — chạy xong trong chưa tới 1 mili-giây!

## 2. Trực giác và Khám phá

Xét ma trận ba đường chéo kích thước $$n \times n$$:

$$A = \begin{pmatrix} d_1 & c_1 & 0 & \dots & 0 \\ a_2 & d_2 & c_2 & \dots & 0 \\ 0 & a_3 & d_3 & \ddots & \vdots \\ \vdots & \vdots & \ddots & \ddots & c_{n-1} \\ 0 & 0 & \dots & a_n & d_n \end{pmatrix}.$$

Khi chạy khử Gauss không chọn trụ trên $$A$$:
- Ở bước $$k = 1$$, ta chỉ cần khử **đúng một phần tử** $$a_2$$ ở hàng 2 (vì từ hàng 3 trở xuống cột 1 đã bằng 0 sẵn!). Phép trừ hàng 1 khỏi hàng 2 chỉ cập nhật đúng một phần tử đường chéo $$d_2$$ và vế phải $$b_2$$ — **không tạo ra bất kỳ phần tử khác 0 mới nào** bên ngoài ba đường chéo!
- Lặp quy nạp cho $$k = 2, \dots, n - 1$$, ta thu được phân rã $$A = LU$$ trong đó $$L$$ là ma trận **hai đường chéo dưới** và $$U$$ là ma trận **hai đường chéo trên**.

Thay vì $$O(n^2)$$ phép toán ở mỗi cột như khử Gauss dày, mỗi bước khử bây giờ chỉ tốn một số hằng phép toán!

## 3. Định nghĩa và Kết quả chính

### Thuật toán 3.3 (Thuật toán Thomas / TDMA)
Cho hệ ba đường chéo $$a_i x_{i-1} + d_i x_i + c_i x_{i+1} = b_i$$ ($$i = 1, \dots, n$$, với $$a_1 = c_n = 0$$):

1. **Quét xuôi** ($$i = 2, 3, \dots, n$$):
   $$m_i = \frac{a_i}{d_{i-1}}, \qquad d_i \leftarrow d_i - m_i c_{i-1}, \qquad b_i \leftarrow b_i - m_i b_{i-1}.$$
2. **Thế ngược**:
   $$x_n = \frac{b_n}{d_n}, \qquad x_i = \frac{b_i - c_i x_{i+1}}{d_i} \quad (i = n - 1, \dots, 1).$$

**Chi phí tính toán:** Quét xuôi dùng $$3(n-1)$$ phép nhân/chia và $$2(n-1)$$ phép trừ; thế ngược dùng $$2n - 1$$ phép nhân/chia và $$n - 1$$ phép trừ. Tổng cộng đúng $$8n - 7$$ phép toán dấu phẩy động ($$O(n)$$) và $$4n$$ số thực bộ nhớ!

### Định nghĩa 3.5 (Ma trận chéo trội chặt)
Ma trận $$A \in \mathbb{R}^{n \times n}$$ được gọi là **chéo trội chặt theo hàng** (strictly diagonally dominant) nếu với mọi $$i = 1, \dots, n$$:

$$\lvert a_{ii} \rvert > \sum_{j \ne i} \lvert a_{ij} \rvert.$$

### Định lý 3.6 (Ổn định không cần chọn trụ của thuật toán Thomas)
Nếu ma trận ba đường chéo $$A$$ là **chéo trội chặt** (hoặc là SPD, hay chéo trội không giảm được như ma trận Poisson $$-1, 2, -1$$ với điều kiện biên Dirichlet), thì:

1. $$A$$ khả nghịch và mọi trụ trung gian $$d_i$$ trong thuật toán Thomas đều khác 0;
2. các hệ số nhân bị chặn ($$\lvert m_i \rvert < 1$$ trong trường hợp chéo trội chặt theo cột, hoặc $$\lvert c_{i-1}/d_{i-1} \rvert < 1$$ khi chéo trội theo hàng), do đó thuật toán Thomas **ổn định số học mà không cần chọn trụ**.

### Mở rộng: Ma trận dải và Hiện tượng điền đầy (Fill-in)
Một ma trận có **băng dưới $$p$$** và **băng trên $$q$$** nếu $$a_{ij} = 0$$ với mọi $$i - j > p$$ hoặc $$j - i > q$$.
- Không chọn trụ: $$L$$ giữ nguyên băng dưới $$p$$, $$U$$ giữ nguyên băng trên $$q$$, chi phí phân rã giảm xuống $$O(n p q)$$.
- Có chọn trụ từng phần: băng trên của $$U$$ phình thêm tối đa thành $$p + q$$, nhưng vẫn giữ độ phức tạp tuyến tính theo $$n$$ nếu $$p, q \ll n$$ (`scipy.linalg.solve_banded`).
- **Cảnh báo fill-in:** Nếu một ma trận thưa có phần tử khác 0 nằm xa đường chéo (ví dụ ma trận mũi tên có hàng 1 và cột 1 đầy đủ), khử Gauss không sắp xếp lại thứ tự ẩn sẽ biến phần ruột toàn 0 thành **đầy đặc** (fill-in), đẩy chi phí vọt trở lại $$O(n^3)$$! Chỉ cần đánh số lại nút đầu tiên xuống vị trí cuối cùng, fill-in biến mất hoàn toàn.

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 3.9: Giải bài toán Poisson 1D $$-u''(x) = 1$$ trên $$[0, 1]$$
Với $$u(0) = u(1) = 0$$ và bước lưới $$h = 0.2$$ (4 nút trong $$x_i = 0.2, 0.4, 0.6, 0.8$$), hệ ba đường chéo là $$T u = 0.04 \cdot \mathbf{1}$$ với $$a_i = -1, \; d_i = 2, \; c_i = -1$$ và $$b = (0.04, 0.04, 0.04, 0.04)^T$$:

- **Quét xuôi:**
  - $$i = 2$$: $$m_2 = -1/2 = -0.5$$; $$d_2 = 2 - (-0.5)(-1) = 1.5$$; $$b_2 = 0.04 - (-0.5)(0.04) = 0.06$$.
  - $$i = 3$$: $$m_3 = -1/1.5 = -2/3$$; $$d_3 = 2 - (-2/3)(-1) = 4/3$$; $$b_3 = 0.04 - (-2/3)(0.06) = 0.08$$.
  - $$i = 4$$: $$m_4 = -1/(4/3) = -3/4$$; $$d_4 = 2 - (-3/4)(-1) = 5/4$$; $$b_4 = 0.04 - (-3/4)(0.08) = 0.10$$.
- **Thế ngược:**
  - $$u_4 = 0.10 / (5/4) = 0.08$$,
  - $$u_3 = (0.08 + 0.08) / (4/3) = 0.12$$,
  - $$u_2 = (0.06 + 0.12) / 1.5 = 0.12$$,
  - $$u_1 = (0.04 + 0.12) / 2 = 0.08$$.

So sánh với nghiệm giải tích $$u(x) = \frac{1}{2} x(1 - x)$$: tại $$0.2, 0.4, 0.6, 0.8$$ cho đúng $$(0.08, 0.12, 0.12, 0.08)$$ — khớp chính xác tuyệt đối vì đạo hàm bậc 4 của đa thức bậc 2 bằng 0!

### Ví dụ 3.10: Thuật toán Thomas trong Python và `scipy.linalg.solve_banded`

```python
import numpy as np
from scipy.linalg import solve_banded

def thomas_solve(a, d, c, b):
    """Giải hệ ba đường chéo: a[1:] đường chéo dưới, d đường chéo chính, c[:-1] trên."""
    n = len(d)
    d = d.astype(float).copy()
    b = b.astype(float).copy()
    for i in range(1, n):
        m = a[i] / d[i - 1]
        d[i] -= m * c[i - 1]
        b[i] -= m * b[i - 1]
    x = np.zeros(n)
    x[-1] = b[-1] / d[-1]
    for i in range(n - 2, -1, -1):
        x[i] = (b[i] - c[i] * x[i + 1]) / d[i]
    return x

n = 4
a = np.array([0.0, -1.0, -1.0, -1.0])
d = np.array([2.0, 2.0, 2.0, 2.0])
c = np.array([-1.0, -1.0, -1.0, 0.0])
b = np.full(n, 0.04)
print("Thomas:", thomas_solve(a, d, c, b))  # [0.08 0.12 0.12 0.08]

# Dùng SciPy (có chọn trụ từng phần an toàn cho mọi ma trận dải)
ab = np.vstack([np.r_[0.0, c[:-1]], d, np.r_[a[1:], 0.0]])
print("SciPy: ", solve_banded((1, 1), ab, b))
```

## 5. Ứng dụng

1. **Nội suy Cubic Spline tự nhiên (Chương 6).** Việc tìm các đạo hàm bậc hai $$M_i$$ tại $$n$$ nút nội suy dẫn đến một hệ ba đường chéo chéo trội chặt, giải xong trong $$O(n)$$ nhờ thuật toán Thomas.
2. **Phương pháp Crank–Nicolson cho phương trình nhiệt 1D và định giá quyền chọn Black–Scholes (Chương 9).** Ở mỗi bước thời gian, ta chỉ cần giải một hệ ba đường chéo chéo trội chặt — cho phép mô phỏng hàng trăm nghìn bước thời gian trong vài giây.
3. **Sắp thứ tự nút giảm fill-in trong phần tử hữu hạn 2D/3D.** Các thuật toán như Reverse Cuthill–McKee (thu nhỏ bề rộng băng) hay Nested Dissection (chia để trị đồ thị lưới) là chìa khóa giúp bộ giải trực tiếp thưa (`scipy.sparse.linalg.spsolve` / SuperLU) xử lý được lưới hàng triệu nút.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Dùng thuật toán Thomas giải hệ ba đường chéo $$T x = (1, 0, 0, 1)^T$$ với $$T$$ là ma trận $$4 \times 4$$ ở Ví dụ 3.9 (đường chéo chính $$2$$, hai đường chéo phụ $$-1$$).
2. Kiểm tra xem ma trận $$A = \begin{pmatrix} 4 & -1 & 0 \\ -2 & 5 & -2 \\ 0 & -1 & 3 \end{pmatrix}$$ có chéo trội chặt theo hàng hay không.
3. Tính số phép toán gần đúng khi giải hệ ba đường chéo kích thước $$n = 10^6$$ bằng thuật toán Thomas.

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$x = (1, 1, 1, 1)^T$$ (kiểm tra nhanh: $$2 - 1 = 1$$, $$-1 + 2 - 1 = 0$$, $$-1 + 2 - 1 = 0$$, $$-1 + 2 = 1$$).
2. Hàng 1: $$4 > 1$$; hàng 2: $$5 > 2 + 2 = 4$$; hàng 3: $$3 > 1$$. Có, $$A$$ chéo trội chặt theo hàng.
3. $$\approx 8 \times 10^6$$ phép toán (dưới 10 mili-giây trên CPU thông thường).

</details>

### Bậc 2: Hiểu khái niệm
4. Cho ví dụ một ma trận ba đường chéo **khả nghịch** nhưng thuật toán Thomas (không chọn trụ) vẫn chia cho 0 ngay ở bước $$i = 2$$.
5. Ma trận $$A$$ kích thước $$n \times n$$ có phần tử khác 0 ở đường chéo chính, hàng 1 và cột 1 (hình mũi tên hướng góc trên-trái). Điều gì xảy ra sau đúng 1 bước khử Gauss ở cột 1?

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

4. $$A = \begin{pmatrix} 0 & 1 & 0 \\ 1 & 0 & 1 \\ 0 & 1 & 2 \end{pmatrix}$$ ($$\det(A) = -2 \ne 0$$ nhưng $$d_1 = 0$$ nên $$m_2 = a_2 / d_1$$ chia cho 0).
5. Khử cột 1 lấy hàng 1 (đầy đủ phần tử khác 0) nhân với $$m_{i1} \ne 0$$ rồi trừ vào mọi hàng $$2 \dots n$$, biến toàn bộ ma trận con $$(n-1) \times (n-1)$$ thành **đầy đặc** (100% fill-in)! Nếu đổi hàng/cột 1 xuống hàng/cột cuối, không có bất kỳ fill-in nào xảy ra.

</details>

### Bậc 3: Phân tích và Chứng minh
6. Chứng minh bằng quy nạp rằng nếu $$A$$ ba đường chéo và chéo trội chặt theo hàng ($$\lvert d_i \rvert > \lvert a_i \rvert + \lvert c_i \rvert$$), thì ở mọi bước quét xuôi của thuật toán Thomas ta luôn có $$\lvert d_i^{\text{mới}} \rvert > \lvert c_i \rvert$$ (đặc biệt $$d_i^{\text{mới}} \ne 0$$).
7. Chứng minh bằng định lý vòng tròn Gershgorin (hoặc chứng minh trực tiếp bằng phản chứng) rằng mọi ma trận chéo trội chặt theo hàng đều khả nghịch.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

6. Bước cơ sở $$i = 1$$: $$\lvert d_1 \rvert > \lvert c_1 \rvert$$ (vì $$a_1 = 0$$). Giả sử $$\lvert d_{i-1}' \rvert > \lvert c_{i-1} \rvert$$. Khi đó $$\lvert c_{i-1} / d_{i-1}' \rvert < 1$$, nên $$\lvert d_i' \rvert = \lvert d_i - a_i (c_{i-1}/d_{i-1}') \rvert \ge \lvert d_i \rvert - \lvert a_i \rvert \cdot 1 > \lvert c_i \rvert$$.
7. Giả sử tồn tại $$x \ne 0$$ sao cho $$Ax = 0$$. Chọn chỉ số $$k$$ sao cho $$\lvert x_k \rvert = \max_j \lvert x_j \rvert > 0$$. Từ $$\sum_j a_{kj} x_j = 0$$ suy ra $$\lvert a_{kk} \rvert \lvert x_k \rvert \le \sum_{j \ne k} \lvert a_{kj} \rvert \lvert x_j \rvert \le \left(\sum_{j \ne k} \lvert a_{kj} \rvert\right) \lvert x_k \rvert$$, mâu thuẫn với $$\lvert a_{kk} \rvert > \sum_{j \ne k} \lvert a_{kj} \rvert$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
8. Một hệ ba đường chéo **tuần hoàn** (có thêm hai góc khác 0 là $$a_{1n} \ne 0$$ và $$a_{n1} \ne 0$$, gặp trong bài toán biên tuần hoàn) không thể dùng trực tiếp thuật toán Thomas thuần túy. Hãy nêu cách dùng công thức Sherman–Morrison để vẫn giải hệ này trong $$O(n)$$ phép toán.

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

8. Tách $$A_{\text{cyc}} = T + u v^T$$, trong đó $$T$$ là ma trận ba đường chéo thuần túy và $$u v^T$$ là ma trận hạng 1 chứa hai phần tử góc $$a_{1n}, a_{n1}$$. Dùng thuật toán Thomas giải hai hệ ba đường chéo $$T y = b$$ và $$T z = u$$, rồi kết hợp bằng công thức Sherman–Morrison: $$x = y - \frac{v^T y}{1 + v^T z} z$$ — tổng chi phí chỉ khoảng $$16n$$ flops!

</details>

### Bậc 5: Khám phá mở rộng
9. Benchmark trong Python thời gian giải hệ Poisson 1D kích thước $$n = 500, 1000, 2000, 5000$$ giữa `np.linalg.solve` (dày), `solve_banded` (dải) và `thomas_solve` tự cài đặt, rồi vẽ đồ thị log–log để đối chiếu độ dốc $$O(n^3)$$ với $$O(n)$$.

## Tóm tắt
- Thuật toán Thomas chính là khử Gauss không chọn trụ viết gọn cho ma trận ba đường chéo, giải hệ kích thước $$n$$ trong đúng $$8n - 7$$ phép toán và $$O(n)$$ bộ nhớ.
- Tính chéo trội chặt (hoặc SPD) đảm bảo thuật toán Thomas không bao giờ chia cho 0 và ổn định số mà không cần chọn trụ.
- Với ma trận dải tổng quát bề rộng băng $$(p, q)$$, chi phí giải giảm xuống $$O(n p q)$$; với ma trận thưa tùy ý, cần sắp thứ tự đỉnh để tránh hiện tượng điền đầy (fill-in).
