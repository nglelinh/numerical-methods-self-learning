---
layout: post
title: "Không gian con Krylov: Lanczos, Arnoldi và tính SVD quy mô lớn"
chapter: '05'
order: 4
lang: vi
categories:
- chapter05
lesson_type: required
excerpt: "Chiếu ma trận thưa hàng triệu chiều xuống ma trận ba đường chéo/Hessenberg nhỏ k x k: vòng lặp 3 số hạng Lanczos, Arnoldi, giá trị Ritz và SVD ngẫu nhiên."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài học này, bạn sẽ có thể:

- giải thích tại sao các thuật toán dày $$O(n^3)$$ (như QR đầy đủ) bất khả thi khi $$n = 10^6$$ và nguyên lý chiếu Rayleigh–Ritz lên **không gian con Krylov** $$\mathcal{K}_k(A, b)$$;
- xây dựng **thuật toán Arnoldi** (chiếu ra ma trận Hessenberg nhỏ $$H_k$$) và **thuật toán Lanczos** (chiếu ra ma trận ba đường chéo đối xứng $$T_k$$ chỉ bằng truy hồi 3 số hạng);
- hiểu cách tính vài trị riêng hoặc giá trị kỳ dị lớn nhất/nhỏ nhất bằng `scipy.sparse.linalg.eigsh` và `svds`;
- nắm nguyên lý **SVD ngẫu nhiên (Randomized SVD)** cho ma trận dữ liệu khổng lồ trong học máy.

</div>

## 1. Bài toán mở đầu

Giả sử bạn cần tìm **10 trạng thái năng lượng thấp nhất** (10 trị riêng nhỏ nhất) của một hệ lượng tử mô tả bởi ma trận Hamilton thưa đối xứng kích thước $$n = 10^6$$, hoặc tìm **20 giá trị kỳ dị lớn nhất** (PCA) của một ma trận người dùng–sản phẩm kích thước $$10^6 \times 10^5$$.

Rút gọn Householder toàn phần tốn $$\frac{4}{3} \cdot 10^{18}$$ flops và phá hủy hoàn toàn tính thưa (ngốn 8000 TB RAM!). Ta chỉ có quyền truy cập $$A$$ như một "hộp đen" thực hiện phép nhân ma trận–vector $$v \mapsto A v$$. Phương pháp lũy thừa chỉ giữ lại vector cuối $$A^k b$$ và vứt bỏ toàn bộ các vector trước $$b, Ab, \dots, A^{k-1} b$$ — một sự lãng phí thông tin khổng lồ! Nếu ta giữ lại toàn bộ không gian con Krylov $$\mathcal{K}_k(A, b)$$ và trực giao hóa nó, điều kỳ diệu gì xảy ra?

## 2. Trực giác và Khám phá

Thay vì tìm vector riêng trong toàn bộ không gian $$\mathbb{R}^n$$ khổng lồ, **phương pháp chiếu Rayleigh–Ritz** xây dựng một cơ sở trực chuẩn $$Q_k = [q_1, \dots, q_k] \in \mathbb{R}^{n \times k}$$ (với $$k \ll n$$, chẳng hạn $$k = 50$$) cho không gian con Krylov

$$\mathcal{K}_k(A, b) = \operatorname{span}\{b, A b, A^2 b, \dots, A^{k-1} b\},$$

rồi chiếu bài toán trị riêng khổng lồ xuống ma trận tí hon $$k \times k$$:

$$H_k = Q_k^T A Q_k.$$

Trị riêng của $$H_k$$ (gọi là **giá trị Ritz**) có thể tính tức thì bằng thuật toán QR (Bài 5.3) trong $$O(k^3)$$ (vài micro-giây khi $$k = 50$$), và hội tụ cực nhanh về các trị riêng biên (lớn nhất và nhỏ nhất) của $$A$$!

- Với $$A$$ tổng quát, $$H_k$$ có dạng **Hessenberg trên** — đó là **thuật toán Arnoldi**.
- Khi $$A$$ đối xứng thực, $$H_k = Q_k^T A Q_k$$ vừa Hessenberg trên vừa đối xứng nên tự động là **ma trận ba đường chéo đối xứng** $$T_k$$! Điều đó kéo theo mỗi vector mới $$q_{k+1}$$ chỉ cần trực giao hóa với **đúng 2 vector ngay trước nó** ($$q_k$$ và $$q_{k-1}$$) — truy hồi 3 số hạng của **thuật toán Lanczos**!

## 3. Định nghĩa và Kết quả chính

### Thuật toán 5.3 (Thuật toán Arnoldi — $$A$$ tổng quát)
Cho $$q_1 = b / \lVert b \rVert_2$$. Với $$j = 1, 2, \dots, k$$:

1. $$w = A q_j$$.
2. Trực giao hóa Gram–Schmidt cải tiến: với $$i = 1, \dots, j$$:
   $$h_{ij} = q_i^T w, \qquad w \leftarrow w - h_{ij} q_i.$$
3. Đặt $$h_{j+1, j} = \lVert w \rVert_2$$; nếu $$h_{j+1, j} = 0$$ thì dừng (đã tìm được không gian con bất biến chính xác!); ngược lại $$q_{j+1} = w / h_{j+1, j}$$.

Ta thu được quan hệ Arnoldi $$A Q_k = Q_k H_k + h_{k+1,k} q_{k+1} e_k^T$$.

### Thuật toán 5.4 (Thuật toán Lanczos — $$A$$ đối xứng)
Cho $$q_0 = 0, \; \beta_0 = 0, \; q_1 = b / \lVert b \rVert_2$$. Với $$j = 1, 2, \dots, k$$:

1. $$w = A q_j - \beta_{j-1} q_{j-1}$$.
2. $$\alpha_j = q_j^T w$$.
3. $$w \leftarrow w - \alpha_j q_j$$.
4. $$\beta_j = \lVert w \rVert_2$$; nếu $$\beta_j = 0$$ dừng; ngược lại $$q_{j+1} = w / \beta_j$$.

Ma trận chiếu $$T_k = \operatorname{tridiag}(\beta_{j-1}, \alpha_j, \beta_j)$$ có đúng $$k$$ phần tử đường chéo chính $$\alpha_j$$ và $$k - 1$$ phần tử đường chéo phụ $$\beta_j$$.

**Lưu ý số học quan trọng:** Trong `float64`, sai số làm tròn khiến các vector Lanczos mất tính trực giao khi một giá trị Ritz hội tụ (tạo ra các "trị riêng ma" lặp lại). Các thư viện chuẩn như ARPACK (`eigsh`, `eigs`, `svds`) kết hợp **khởi động lại ẩn (Implicitly Restarted Arnoldi/Lanczos)** cùng tái trực giao hóa chọn lọc để giữ bộ nhớ thấp và độ chính xác máy.

### SVD ngẫu nhiên (Randomized SVD — Halko, Martinsson, Tropp 2011)
Để tính xấp xỉ hạng $$k$$ của ma trận khổng lồ $$A \in \mathbb{R}^{m \times n}$$ trong học máy chỉ với **2 lần quét qua $$A$$**:
1. Sinh ma trận ngẫu nhiên chuẩn $$\Omega \in \mathbb{R}^{n \times (k + p)}$$ (với tham số lấy dư $$p \approx 10$$) và tính $$Y = A \Omega$$.
2. Tính QR rút gọn $$Y = Q R$$ ($$Q \in \mathbb{R}^{m \times (k+p)}$$ nắm bắt không gian cột trội của $$A$$).
3. Chiếu xuống ma trận nhỏ $$B = Q^T A \in \mathbb{R}^{(k+p) \times n}$$, tính SVD của $$B = \tilde{U} \Sigma V^T$$, rồi đặt $$U = Q \tilde{U}$$.

## 4. Ví dụ minh họa và Tính toán

### Ví dụ 5.4: Tìm 5 trị riêng nhỏ nhất của ma trận thưa $$10\,000 \times 10\,000$$ bằng Lanczos (`eigsh`)

```python
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

n = 10_000
A = diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(n, n), format="csr")

# 5 trị riêng nhỏ nhất (SM = Smallest Magnitude) qua shift-invert sigma=0
evals, evecs = eigsh(A, k=5, sigma=0.0, which="LM")
exact = [4.0 * np.sin(j * np.pi / (2 * (n + 1)))**2 for j in range(1, 6)]
print("Lanczos eigsh:", np.round(evals, 12))
print("Exact:        ", np.round(exact, 12))
```

Chỉ mất vài mili-giây trên ma trận $$10\,000 \times 10\,000$$ (nếu dùng `eigvalsh` dày sẽ cần vài chục giây và gần 1 GB RAM)!

## 5. Ứng dụng

1. **Hóa học lượng tử và Vật lý chất rắn.** Tìm trạng thái cơ bản (ground state) và vài mức kích thích đầu tiên của toán tử Hamilton thưa hàng triệu chiều bằng thuật toán Lanczos / Davidson.
2. **Phân cụm phổ (Spectral Clustering) và PCA dữ liệu lớn.** `scikit-learn`'s `TruncatedSVD` dùng Randomized SVD (mặc định) hoặc ARPACK (`svds`) để trích xuất vài chục thành phần chính trên ma trận văn bản TF-IDF hàng triệu tài liệu.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản
1. Thực hiện 2 bước thuật toán Lanczos bằng tay cho $$A = \begin{pmatrix} 2 & 1 & 0 \\ 1 & 2 & 1 \\ 0 & 1 & 2 \end{pmatrix}$$ xuất phát từ $$q_1 = (1, 0, 0)^T$$ để tìm $$T_2$$.
2. So sánh số phép nhân ma trận–vector và bộ nhớ cần thiết của Lanczos với $$k = 30$$ bước trên ma trận thưa $$n = 10^6$$ (10 phần tử khác 0/hàng) so với `eigvalsh` dày.

<details markdown="1">
<summary>Đáp án (Bậc 1)</summary>

1. $$j = 1$$: $$w = (2, 1, 0)^T, \; \alpha_1 = 2, \; w \leftarrow (0, 1, 0)^T, \; \beta_1 = 1, \; q_2 = (0, 1, 0)^T$$. $$j = 2$$: $$w = (1, 2, 1)^T - 1(1, 0, 0)^T = (0, 2, 1)^T, \; \alpha_2 = 2, \; \beta_2 = 1$$. Do đó $$T_2 = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$$.
2. Lanczos: 30 lần nhân $$Av$$ ($$3 \times 10^8$$ flops) và bộ nhớ chỉ ~30 vector ($$240$$ MB). `eigvalsh` dày: $$1.3 \times 10^{18}$$ flops và 8000 TB RAM.

</details>

### Bậc 2: Hiểu khái niệm
3. Tại sao trong `eigsh(A, k=5, sigma=0.0, which="LM")`, việc tìm trị riêng nhỏ nhất lại đặt `sigma=0.0` và `which="LM"` (Largest Magnitude) thay vì `which="SM"` trực tiếp trên $$A$$?
4. Trong Randomized SVD, vì sao ta thêm một bước lấy lũy thừa $$Y = (A A^T)^q A \Omega$$ (với $$q = 1$$ hoặc $$2$$) khi các giá trị kỳ dị của $$A$$ suy giảm chậm?

<details markdown="1">
<summary>Đáp án (Bậc 2)</summary>

3. Lanczos hội tụ nhanh nhất cho các trị riêng **cô lập ở biên lớn nhất**; khi các trị riêng nhỏ nhất nằm sát nhau gần 0, áp dụng Lanczos lên $$(A - 0 \cdot I)^{-1} = A^{-1}$$ (shift-invert) biến các trị riêng nhỏ nhất thành các trị riêng lớn nhất và tách xa nhau hẳn!
4. Nhân thêm $$(A A^T)^q$$ nâng các giá trị kỳ dị từ $$\sigma_i$$ lên $$\sigma_i^{2q+1}$$, làm khoảng cách tương đối giữa $$\sigma_k$$ và $$\sigma_{k+1}$$ tách rộng ra theo hàm mũ để không gian con $$Q$$ bắt chính xác hơn.

</details>

### Bậc 3: Phân tích và Chứng minh
5. Chứng minh nếu $$\beta_j = 0$$ ở bước $$j$$ của thuật toán Lanczos, thì mọi trị riêng của $$T_j$$ đều là trị riêng **chính xác** của $$A$$.
6. Liên hệ giữa Lanczos và SVD: cho $$A \in \mathbb{R}^{m \times n}$$, chứng minh ma trận đối xứng khối $$B = \begin{pmatrix} 0 & A \\ A^T & 0 \end{pmatrix}$$ có các trị riêng đúng bằng $$\pm \sigma_1, \dots, \pm \sigma_r$$ (và $$0$$).

<details markdown="1">
<summary>Đáp án (Bậc 3)</summary>

5. Khi $$\beta_j = 0$$, quan hệ Lanczos trở thành $$A Q_j = Q_j T_j$$. Nếu $$T_j s = \theta s$$ thì $$A (Q_j s) = Q_j T_j s = \theta (Q_j s)$$ với $$Q_j s \ne 0$$, nên $$\theta$$ là trị riêng chính xác của $$A$$.
6. Nếu $$A v_i = \sigma_i u_i$$ và $$A^T u_i = \sigma_i v_i$$, thì $$B \begin{pmatrix} u_i \\ \pm v_i \end{pmatrix} = \pm \sigma_i \begin{pmatrix} u_i \\ \pm v_i \end{pmatrix}$$.

</details>

### Bậc 4: So sánh và Tư duy phản biện
7. Khi nào bạn nên dùng Randomized SVD thay vì `scipy.sparse.linalg.svds` (ARPACK/Lanczos)?

<details markdown="1">
<summary>Đáp án (Bậc 4)</summary>

7. Randomized SVD vượt trội trên ma trận dữ liệu dày hoặc lưu ngoài đĩa/GPU (vì dùng phép nhân ma trận–ma trận BLAS-3 $$A \Omega$$ song song cực nhanh và chỉ quét dữ liệu 2–4 lần), khi cần độ chính xác vừa phải ($$10^{-3}$$–$$10^{-6}$$). `svds` phù hợp hơn khi $$A$$ rất thưa và cần độ chính xác mức máy ($$10^{-14}$$).

</details>

### Bậc 5: Khám phá mở rộng
8. Cài đặt thuật toán Randomized SVD (10 dòng NumPy) và đo sai số $$\lVert A - U_k \Sigma_k V_k^T \rVert_2 / \sigma_{k+1}$$ trên một ma trận ngẫu nhiên $$1000 \times 1000$$ có giá trị kỳ dị suy giảm $$\sigma_j = j^{-2}$$ với $$k = 20$$, $$q = 0, 1, 2$$.

## Tóm tắt
- Arnoldi và Lanczos chiếu bài toán trị riêng quy mô lớn lên không gian con Krylov $$\mathcal{K}_k(A, b)$$, thu gọn về ma trận Hessenberg $$H_k$$ hoặc ba đường chéo $$T_k$$ nhỏ $$k \times k$$.
- Trên ma trận đối xứng, Lanczos chỉ cần truy hồi 3 số hạng, kết hợp shift-invert (`eigsh`) để tìm cực nhanh vài trị riêng bất kỳ của ma trận hàng triệu chiều.
- Randomized SVD tìm xấp xỉ hạng $$k$$ của ma trận dữ liệu khổng lồ chỉ trong vài phép nhân ma trận–ma trận song song.
