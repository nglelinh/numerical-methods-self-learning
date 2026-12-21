---
layout: post
title: "Khử Gauss, đếm phép tính và chiến lược chọn trụ"
chapter: '03'
order: 1
lang: vi
categories:
- chapter03
lesson_type: required
excerpt: "Tại sao khử Gauss không chọn trụ cho sai số 100% trên hệ 2x2 tốt điều kiện, chi phí O(2n^3/3) và nguyên lý chọn trụ từng phần."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- thực hiện phép khử Gauss xuôi và thế ngược cho hệ $$Ax = b$$, đồng thời tính chính xác chi phí $$\frac{2}{3}n^3 + O(n^2)$$ phép toán dấu phẩy động;
- giải thích bằng ví dụ cụ thể tại sao phần tử trụ nhỏ (khác 0 nhưng gần 0) gây mất toàn bộ chữ số có nghĩa trong số học `float64`;
- áp dụng chiến lược **chọn trụ từng phần** (partial pivoting) và **chọn trụ có chuẩn hóa hàng** (scaled partial pivoting) để kiểm soát hệ số nhân $$\lvert m_{ik} \rvert \le 1$$;
- phân biệt vai trò của chọn trụ từng phần với chọn trụ toàn phần và hiểu tại sao thư viện số hiện đại (LAPACK) dùng chọn trụ từng phần làm chuẩn mặc định.

</div>

## 1. Bài toán mở đầu

Xét hệ phương trình tuyến tính $$2 \times 2$$ rất đơn giản trong số học IEEE 754 `float64`:

$$\begin{pmatrix} 10^{-17} & 1 \\ 1 & 1 \end{pmatrix} \begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} 1 \\ 2 \end{pmatrix}.$$

Nghiệm đúng là $$x_1 = \frac{1}{1 - 10^{-17}} \approx 1$$ và $$x_2 = \frac{1 - 2 \cdot 10^{-17}}{1 - 10^{-17}} \approx 1$$. Ma trận này rất **tốt điều kiện** (số điều kiện $$\kappa_\infty \approx 4$$): nhiễu nhỏ ở dữ liệu đầu vào hầu như không làm thay đổi nghiệm.

Thế nhưng, nếu bạn chạy khử Gauss sách giáo khoa mà không đổi hàng, hệ số nhân ở bước 1 là $$m_{21} = 1 / 10^{-17} = 10^{17}$$. Phương trình thứ hai trở thành:

$$(1 - 10^{17}) x_2 = 2 - 10^{17}.$$

Vì $$10^{17} > 2^{53} \approx 9 \times 10^{15}$$, trong `float64` cả $$1 - 10^{17}$$ lẫn $$2 - 10^{17}$$ đều làm tròn về đúng $$-10^{17}$$! Thế ngược cho $$x_2 = 1.0$$, rồi từ phương trình đầu:

$$x_1 = \frac{1 - 1.0}{10^{-17}} = 0.0.$$

Sai số tương đối của $$x_1$$ là **100%** trên một hệ $$2 \times 2$$ hoàn toàn lành tính! Chỉ cần đổi chỗ hai hàng trước khi khử, hệ số nhân rơi xuống $$m_{21} = 10^{-17}$$, và khử Gauss trả về $$x_1 = 1.0, \; x_2 = 1.0$$ chính xác đủ 16 chữ số. Điều gì vừa xảy ra bên trong phép tính?

## 2. Trực giác và Khám phá

Mục tiêu của khử Gauss là biến đổi hệ $$Ax = b$$ thành hệ tam giác trên $$Ux = c$$ bằng các phép biến đổi hàng sơ cấp (cộng bội của hàng trụ vào các hàng bên dưới), sau đó giải ngược từ $$x_n$$ lên $$x_1$$.

Khi phần tử trụ $$a_{kk}^{(k)}$$ rất nhỏ so với các phần tử cùng cột bên dưới nó, hệ số nhân $$m_{ik} = a_{ik}^{(k)} / a_{kk}^{(k)}$$ phình to khổng lồ. Khi tính $$a_{ij}^{(k+1)} = a_{ij}^{(k)} - m_{ik} a_{kj}^{(k)}$$, số hạng lớn $$m_{ik} a_{kj}^{(k)}$$ sẽ **nuốt chửng** thông tin của $$a_{ij}^{(k)}$$ do độ rộng phần định trị hữu hạn (53 bit) — giống hệt hiện tượng cộng số lớn với số nhỏ ở Chương 1.

Cách khắc phục tự nhiên nhất là: trước khi khử cột $$k$$, ta quét từ hàng $$k$$ xuống hàng $$n$$, tìm phần tử có trị tuyệt đối lớn nhất $$\lvert a_{pk}^{(k)} \rvert = \max_{k \le i \le n} \lvert a_{ik}^{(k)} \rvert$$ và hoán vị hàng $$k$$ với hàng $$p$$. Khi đó mọi hệ số nhân đều thỏa mãn

$$\lvert m_{ik} \rvert \le 1,$$

chặn đứng sự khuếch đại nhiễu ở từng bước khử.

## 3. Định nghĩa và Kết quả chính

### Thuật toán 3.1 (Khử Gauss với chọn trụ từng phần)
Cho ma trận khả nghịch $$A \in \mathbb{R}^{n \times n}$$ và vector $$b \in \mathbb{R}^n$$:

1. **Khử xuôi** (với $$k = 1, 2, \dots, n - 1$$):
   - Tìm chỉ số trụ $$p \in \{k, \dots, n\}$$ sao cho $$\lvert a_{pk} \rvert = \max_{k \le i \le n} \lvert a_{ik} \rvert$$.
   - Nếu $$p \ne k$$, đổi chỗ hàng $$k$$ và hàng $$p$$ trong cả $$A$$ và $$b$$.
   - Với mỗi hàng $$i = k + 1, \dots, n$$: đặt $$m_{ik} = a_{ik} / a_{kk}$$, sau đó cập nhật
     $$a_{ij} \leftarrow a_{ij} - m_{ik} a_{kj} \quad (j = k + 1, \dots, n), \qquad b_i \leftarrow b_i - m_{ik} b_k.$$
2. **Thế ngược** (với $$i = n, n - 1, \dots, 1$$):
   $$x_i = \frac{1}{a_{ii}} \left( b_i - \sum_{j=i+1}^{n} a_{ij} x_j \right).$$

### Định lý 3.1 (Độ phức tạp tính toán của khử Gauss)
Khử Gauss cho hệ dày $$n \times n$$ cần:

- **Khử xuôi:** $$\sum_{k=1}^{n-1} 2(n - k)^2 + O(n^2) = \frac{2}{3} n^3 + O(n^2)$$ phép toán dấu phẩy động (khoảng $$\frac{1}{3} n^3$$ phép nhân/chia và $$\frac{1}{3} n^3$$ phép cộng/trừ).
- **Thế ngược:** $$n^2$$ phép toán dấu phẩy động.

Do đó, tăng kích thước ma trận lên gấp $$10$$ lần làm thời gian khử Gauss tăng lên khoảng $$1000$$ lần.

### Nhận xét 3.1 (Chọn trụ từng phần, chọn trụ chuẩn hóa hàng và chọn trụ toàn phần)
1. **Chọn trụ từng phần (Partial pivoting):** Chỉ tìm trụ trên cột $$k$$ hiện tại, tốn $$O(n^2)$$ phép so sánh trên toàn bộ quá trình — không đáng kể so với $$\frac{2}{3}n^3$$.
2. **Chọn trụ có chuẩn hóa hàng (Scaled partial pivoting):** Nếu ta nhân phương trình đầu của ví dụ mở đầu với $$10^{17}$$, nó trở thành $$x_1 + 10^{17} x_2 = 10^{17}$$. Chọn trụ từng phần thuần túy thấy $$1 = 1$$ nên không đổi hàng và lại mất hết chữ số! Chiến lược chuẩn hóa hàng tính trước hệ số tỉ lệ $$s_i = \max_{1 \le j \le n} \lvert a_{ij} \rvert$$ rồi chọn $$p$$ tối đa hóa $$\lvert a_{ik} \rvert / s_i$$.
3. **Chọn trụ toàn phần (Complete pivoting):** Tìm phần tử lớn nhất trên toàn bộ ma trận con $$A_{k:n, k:n}$$ (đổi cả hàng lẫn cột). Tốn thêm $$O(n^3)$$ phép so sánh nhưng thực tế chọn trụ từng phần đã ổn định ngược cho hầu như mọi ma trận xuất hiện trong khoa học và kỹ thuật.

### Định lý 3.2 (Hệ số tăng trưởng Wilkinson — nhận định ổn định ngược)
Theo kết quả kinh điển của Wilkinson, nghiệm $$\hat{x}$$ tính bằng khử Gauss trong số học đơn vị làm tròn $$u$$ là nghiệm đúng của hệ nhiễu $$(A + \Delta A) \hat{x} = b$$ với

$$\frac{\lVert \Delta A \rVert_\infty}{\lVert A \rVert_\infty} \le c_n \, \rho_n \, u,$$

trong đó $$\rho_n = \frac{\max_{i,j,k} \lvert a_{ij}^{(k)} \rvert}{\max_{i,j} \lvert a_{ij} \rvert}$$ là **hệ số tăng trưởng** (growth factor). Với chọn trụ từng phần, trường hợp xấu nhất lý thuyết là $$\rho_n = 2^{n-1}$$ (đạt được trên ma trận Wilkinson đặc biệt), nhưng trong thực tế $$\rho_n$$ hầu như luôn nhỏ (cỡ $$O(\sqrt{n})$$ đến $$O(n)$$).

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 3.1: Khử Gauss có chọn trụ từng phần trên hệ $$3 \times 3$$
Giải hệ

$$\begin{pmatrix} 2 & 1 & 1 \\ 4 & -6 & 0 \\ -2 & 7 & 2 \end{pmatrix} \begin{pmatrix} x_1 \\ x_2 \\ x_3 \end{pmatrix} = \begin{pmatrix} 5 \\ -2 \\ 9 \end{pmatrix}.$$

- **Bước $$k = 1$$:** Cột 1 là $$(2, 4, -2)^T$$. Phần tử lớn nhất là $$4$$ ở hàng 2 $$\implies$$ đổi chỗ hàng 1 và hàng 2:
  $$A^{(1)} = \begin{pmatrix} 4 & -6 & 0 \\ 2 & 1 & 1 \\ -2 & 7 & 2 \end{pmatrix}, \qquad b^{(1)} = \begin{pmatrix} -2 \\ 5 \\ 9 \end{pmatrix}.$$
  Hệ số nhân: $$m_{21} = 2/4 = 0.5$$, $$m_{31} = -2/4 = -0.5$$ (cả hai đều có $$\lvert m \rvert \le 1$$). Khử cột 1 cho:
  $$A^{(2)} = \begin{pmatrix} 4 & -6 & 0 \\ 0 & 4 & 1 \\ 0 & 4 & 2 \end{pmatrix}, \qquad b^{(2)} = \begin{pmatrix} -2 \\ 6 \\ 8 \end{pmatrix}.$$
- **Bước $$k = 2$$:** Cột 2 từ hàng 2 xuống là $$(4, 4)^T$$, giữ nguyên hàng 2 làm trụ. Hệ số nhân $$m_{32} = 4/4 = 1$$. Khử cột 2 cho:
  $$U = \begin{pmatrix} 4 & -6 & 0 \\ 0 & 4 & 1 \\ 0 & 0 & 1 \end{pmatrix}, \qquad c = \begin{pmatrix} -2 \\ 6 \\ 2 \end{pmatrix}.$$
- **Thế ngược:**
  $$x_3 = \frac{2}{1} = 2, \qquad x_2 = \frac{6 - 1(2)}{4} = 1, \qquad x_1 = \frac{-2 - (-6)(1) - 0(2)}{4} = 1.$$

Vậy $$x = (1, 1, 2)^T$$.

### Ví dụ 3.2: Cài đặt Python gọn và kiểm chứng sai số không chọn trụ

```python
import numpy as np

def gauss_partial_pivot(A, b):
    A = A.astype(float).copy()
    b = b.astype(float).copy()
    n = len(b)
    for k in range(n - 1):
        p = k + np.argmax(np.abs(A[k:, k]))
        if A[p, k] == 0.0:
            raise ValueError("Ma trận suy biến.")
        if p != k:
            A[[k, p]] = A[[p, k]]
            b[[k, p]] = b[[p, k]]
        m = A[k+1:, k] / A[k, k]
        A[k+1:, k:] -= np.outer(m, A[k, k:])
        b[k+1:] -= m * b[k]

    x = np.zeros(n)
    for i in range(n - 1, -1, -1):
        x[i] = (b[i] - np.dot(A[i, i+1:], x[i+1:])) / A[i, i]
    return x

A_bad = np.array([[1e-17, 1.0], [1.0, 1.0]])
b_bad = np.array([1.0, 2.0])
print(gauss_partial_pivot(A_bad, b_bad))  # [1. 1.]
```

## 5. Ứng dụng

1. **Phân tích mạch điện tuyến tính (KVL/KCL).** Áp dụng định luật dòng điện Kirchhoff tại $$n$$ nút của một mạch điện trở phức tạp dẫn trực tiếp tới hệ $$G v = i$$, trong đó $$G$$ là ma trận dẫn nạp. Khi điện trở trong mạch chênh nhau vài bậc độ lớn (từ $$\text{m}\Omega$$ đến $$\text{M}\Omega$$), chọn trụ ngăn sai số làm tròn phá hỏng điện áp nút.
2. **Phân tích kết cấu cơ học (phương pháp phần tử hữu hạn cỡ nhỏ).** Hệ phương trình cân bằng lực $$K u = f$$ liên hệ ma trận độ cứng $$K$$ với chuyển vị nút $$u$$.
3. **Tính định thức an toàn.** Không bao giờ tính $$\det(A)$$ bằng khai triển Laplace (tốn $$O(n!)$$ phép toán). Khử Gauss với chọn trụ cho $$\det(A) = (-1)^s \prod_{i=1}^n u_{ii}$$ (với $$s$$ là số lần đổi hàng) chỉ trong $$\frac{2}{3}n^3$$ phép toán.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Dùng khử Gauss có chọn trụ từng phần giải hệ:
   $$\begin{pmatrix} 1 & 2 & -1 \\ 2 & 1 & -2 \\ -3 & 1 & 1 \end{pmatrix} \begin{pmatrix} x_1 \\ x_2 \\ x_3 \end{pmatrix} = \begin{pmatrix} 3 \\ 3 \\ -6 \end{pmatrix}.$$
2. Một máy tính thực hiện $$10^{10}$$ phép toán dấu phẩy động mỗi giây (10 GFLOP/s). Ước lượng thời gian khử Gauss cho hệ dày kích thước $$n = 3000$$.
3. Trong thuật toán thế ngược, chứng minh tổng số phép nhân/chia và cộng/trừ đúng bằng $$n^2$$.

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. Bước 1 đổi hàng 1 và hàng 3 (trụ $$-3$$); giải ra $$x = (3, 1, 2)^T$$.
2. Số phép toán $$\approx \frac{2}{3}(3000)^3 = 1.8 \times 10^{10}$$ flops $$\implies t \approx 1.8$$ giây.
3. Ở hàng $$i$$ (từ $$n$$ xuống $$1$$), có $$n - i$$ phép nhân, $$n - i$$ phép trừ và $$1$$ phép chia, tức $$2(n - i) + 1$$ phép toán. Tổng $$\sum_{i=1}^{n} (2(n - i) + 1) = \sum_{k=0}^{n-1} (2k + 1) = n^2$$.

</details>

### Bậc 2: Hiểu khái niệm
4. Tại sao nhân phương trình đầu của hệ mở đầu với $$10^{17}$$ (thành $$x_1 + 10^{17} x_2 = 10^{17}$$) lại đánh lừa được chọn trụ từng phần thuần túy, trong khi chọn trụ có chuẩn hóa hàng vẫn đổi chỗ hai hàng?
5. Vì sao ta **không bao giờ** giải hệ $$Ax = b$$ bằng cách tính nghịch đảo $$A^{-1}$$ rồi nhân $$x = A^{-1} b$$?

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

4. Chọn trụ từng phần chỉ so sánh $$\lvert 1 \rvert$$ với $$\lvert 1 \rvert$$ trên cột 1 nên không đổi hàng, dẫn tới hệ số nhân $$m = 1$$ nhưng bước cập nhật hàng 2 tính $$1 - 10^{17}$$ vẫn nuốt mất số $$1$$. Chuẩn hóa hàng chia cột 1 cho chuẩn hàng $$s_1 = 10^{17}, s_2 = 1$$, so sánh $$10^{-17}$$ với $$1$$ nên lập tức chọn hàng 2 làm trụ.
5. Tính $$A^{-1}$$ tốn khoảng $$2n^3$$ phép toán — **gấp 3 lần** chi phí giải trực tiếp $$Ax = b$$ ($$\frac{2}{3}n^3$$) — đồng thời có hằng số sai số làm tròn kém hơn.

</details>

### Bậc 3: Phân tích và Chứng minh
6. Chứng minh đẳng thức $$\sum_{k=1}^{n-1} 2(n - k)^2 = \frac{2}{3}n^3 - n^2 + \frac{1}{3}n$$ cho tổng số phép toán ở phần lõi khử xuôi.
7. Xét ma trận $$n \times n$$ có $$a_{ii} = 1$$, $$a_{in} = 1$$, $$a_{ij} = -1$$ với $$i > j$$, và $$0$$ ở các vị trí còn lại (ma trận Wilkinson). Chứng minh chọn trụ từng phần không thực hiện đổi hàng nào và phần tử góc cuối tăng lên $$u_{nn} = 2^{n-1}$$.

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

6. Đặt $$m = n - k$$ chạy từ $$1$$ đến $$n - 1$$: $$2 \sum_{m=1}^{n-1} m^2 = 2 \cdot \frac{(n-1)n(2n-1)}{6} = \frac{2n^3 - 3n^2 + n}{3} = \frac{2}{3}n^3 - n^2 + \frac{1}{3}n$$.
7. Ở mỗi bước $$k$$, cột trụ có $$1$$ ở hàng $$k$$ và $$-1$$ ở các hàng dưới nên mọi hệ số nhân là $$m_{ik} = -1$$ (không cần đổi hàng). Cột cuối cộng dồn $$a_{in}^{(k+1)} = a_{in}^{(k)} + a_{kn}^{(k)}$$, nên ở bước $$k$$ phần tử cuối nhân đôi theo quy nạp: $$1 \to 2 \to 4 \to \dots \to 2^{n-1}$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
8. Một sinh viên đề xuất dùng **quy tắc Cramer** (tính $$n + 1$$ định thức bằng khai triển theo dòng) thay cho khử Gauss. Nếu máy tính thực hiện $$10^{12}$$ phép toán/giây, hãy so sánh thời gian chạy của hai cách khi $$n = 25$$.

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

8. Khử Gauss cần $$\approx \frac{2}{3}(25)^3 \approx 10^4$$ phép toán ($$10^{-8}$$ giây). Quy tắc Cramer bằng khai triển Laplace cần $$(n+1) \cdot n! \approx 26 \times 1.55 \times 10^{25} \approx 4 \times 10^{26}$$ phép toán, tức khoảng **12.7 triệu năm**!

</details>

### Bậc 5: Khám phá mở rộng
9. Viết script Python sinh 1000 ma trận ngẫu nhiên chuẩn hóa $$A \sim \mathcal{N}(0, 1)^{n \times n}$$ với $$n = 50, 100, 200$$ và đo hệ số tăng trưởng thực nghiệm $$\rho_n$$ của khử Gauss có chọn trụ từng phần. Kiểm chứng xem $$\rho_n$$ thực tế gần $$\sqrt{n}$$ hơn hay $$2^{n-1}$$ hơn.

## Tóm tắt
- Khử Gauss giải hệ $$n \times n$$ dày trong $$\frac{2}{3}n^3 + O(n^2)$$ phép toán (khử xuôi) cộng $$n^2$$ phép toán (thế ngược).
- Thiếu chọn trụ, phần tử trụ nhỏ tạo ra hệ số nhân khổng lồ khiến phép trừ số lớn nuốt mất chữ số có nghĩa ngay cả trên hệ tốt điều kiện.
- Chọn trụ từng phần đảm bảo $$\lvert m_{ik} \rvert \le 1$$ chỉ với $$O(n^2)$$ phép so sánh và là tiêu chuẩn thực tế; chọn trụ có chuẩn hóa hàng xử lý thêm trường hợp các phương trình chênh nhau mạnh về thang đo.
