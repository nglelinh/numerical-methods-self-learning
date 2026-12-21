---
layout: post
title: "Phương pháp chia đôi và chặn sai số tiên nghiệm"
chapter: '02'
order: 1
lang: vi
categories:
- chapter02
lesson_type: required
excerpt: "Thuật toán kẹp nghiệm chắc chắn nhất dựa trên định lý giá trị trung gian, chặn sai số tiên nghiệm và bẫy tính trung điểm trong số học hữu hạn."
---

<div class="textbook-objectives" markdown="1">

**Mục tiêu học tập.** Sau bài này, người học có thể:

- thiết lập thuật toán chia đôi (bisection) từ định lý giá trị trung gian Bolzano và tính trước số bước lặp cần thiết cho dung sai $$\tau$$;
- viết công thức tính trung điểm và kiểm tra đổi dấu an toàn trước hiện tượng tràn số (overflow) và tràn dưới (underflow);
- phân tích ưu điểm (hội tụ toàn cục tuyệt đối) và hạn chế (hội tụ chậm, không tìm được nghiệm bội chẵn) của phương pháp chia đôi.

</div>

## 1. Bài toán mở đầu

Phương trình bậc ba

$$
f(x) = x^3 - x - 2 = 0
$$

có thể giải bằng công thức Cardano, nhưng biểu thức căn bậc ba lồng căn bậc hai khá cồng kềnh và với các phương trình siêu việt như $$\cos x - x = 0$$ thì không còn công thức căn thức nào nữa. Tuy nhiên, ta thấy ngay $$f(1) = -2 < 0$$ và $$f(2) = 4 > 0$$. Vì $$f$$ liên tục trên $$[1, 2]$$, đồ thị buộc phải cắt trục hoành ít nhất một lần giữa $$1$$ và $$2$$.

**Câu hỏi:** Chỉ dùng duy nhất dấu của $$f(x)$$ mà không cần đạo hàm, ta cần tối đa bao nhiêu lần tính $$f$$ để khoanh vùng nghiệm chính xác tới $$10^{-12}$$?

## 2. Trực giác và Khám phá

Phương pháp chia đôi hoạt động y hệt trò chơi đoán số nhị phân (binary search). Giả sử ta có một *khoảng kẹp nghiệm* (bracket) $$[a_0, b_0]$$ với $$f(a_0)$$ và $$f(b_0)$$ trái dấu. Xét trung điểm $$c_0 = \frac{a_0 + b_0}{2}$$:
- Nếu $$f(c_0) = 0$$, ta trúng ngay nghiệm.
- Nếu $$f(a_0)$$ và $$f(c_0)$$ trái dấu, nghiệm nằm trong nửa trái $$[a_0, c_0]$$; ngược lại, nó nằm trong nửa phải $$[c_0, b_0]$$.

Sau mỗi bước, độ dài khoảng chứa nghiệm giảm đúng một nửa. Không cần hàm khả vi, không sợ phân kỳ, không sợ bước nhảy quá đà: miễn là ban đầu kẹp đúng hai đầu trái dấu, thuật toán chắc chắn hội tụ về một nghiệm trên $$[a_0, b_0]$$.

Một chi tiết cài đặt hay bị bỏ qua: đừng viết `c = (a + b) / 2` nếu `a, b` rất lớn (phép cộng `a + b` có thể tràn trên `Inf`); hãy viết `c = a + (b - a) / 2`. Tương tự, thay vì kiểm tra `f(a) * f(c) < 0` (có thể tràn dưới về `0.0` khi hai giá trị rất nhỏ cỡ $$10^{-200}$$), nên so sánh trực tiếp dấu `np.sign(fa) != np.sign(fc)`.

## 3. Định nghĩa và Kết quả chính

<div class="textbook-theorem" markdown="1">
**Định lý 1 (Hội tụ và chặn sai số tiên nghiệm của phương pháp chia đôi).** Giả sử $$f \in C[a_0, b_0]$$ và $$f(a_0) f(b_0) < 0$$. Ký hiệu $$[a_k, b_k]$$ là khoảng kẹp sau $$k$$ bước chia đôi và $$c_k = a_k + \frac{b_k - a_k}{2}$$ là trung điểm thứ $$k$$ (bắt đầu từ $$c_1$$ ứng với khoảng $$[a_0, b_0]$$). Khi đó tồn tại nghiệm $$x^* \in [a_0, b_0]$$ của $$f(x) = 0$$ sao cho với mọi $$k \geq 1$$:

$$
\lvert c_k - x^* \rvert \leq \frac{b_0 - a_0}{2^k}.
$$

Do đó, để bảo đảm $$\lvert c_k - x^* \rvert \leq \tau$$, số bước lặp đủ là

$$
k \geq \left\lceil \log_2\!\left(\frac{b_0 - a_0}{\tau}\right) \right\rceil.
$$
</div>

<div class="textbook-proof" markdown="1">
**Chứng minh.** Bằng quy nạp, các khoảng $$[a_k, b_k]$$ lồng nhau, có độ dài $$b_k - a_k = \frac{b_0 - a_0}{2^k}$$ và luôn thỏa mãn $$f(a_k) f(b_k) \leq 0$$. Dãy $$(a_k)$$ tăng bị chặn trên và $$(b_k)$$ giảm bị chặn dưới với $$b_k - a_k \to 0$$, nên theo nguyên lý Cantor chúng cùng hội tụ về một điểm chung $$x^* \in \bigcap_{k \geq 0} [a_k, b_k]$$. Do $$f$$ liên tục, $$f(x^*)^2 = \lim_{k \to \infty} f(a_k) f(b_k) \leq 0$$, suy ra $$f(x^*) = 0$$. Vì cả $$x^*$$ và trung điểm $$c_k$$ đều thuộc $$[a_{k-1}, b_{k-1}]$$ (độ dài $$\frac{b_0 - a_0}{2^{k-1}}$$), khoảng cách từ trung điểm tới bất kỳ điểm nào trong đoạn không vượt quá nửa độ dài đoạn, tức $$\lvert c_k - x^* \rvert \leq \frac{b_0 - a_0}{2^k}$$. Giải $$\frac{b_0 - a_0}{2^k} \leq \tau$$ cho $$k \geq \log_2((b_0 - a_0)/\tau)$$.
</div>

Chú ý một điểm tinh tế: sai số thực tế $$\lvert c_k - x^* \rvert$$ **không nhất thiết giảm đơn điệu** theo từng bước (cận trên giảm đều theo $$2^{-k}$$, nhưng ở bước $$k + 1$$ trung điểm có thể tạm nằm xa $$x^*$$ hơn bước $$k$$).

## 4. Ví dụ minh họa và Tính toán

<div class="textbook-example" markdown="1">
**Ví dụ 1 (Giải $$x^3 - x - 2 = 0$$ trên $$[1, 2]$$).** Nghiệm đúng là $$x^* \approx 1{,}5213797068$$. Bảy bước chia đôi đầu tiên:

| Bước $$k$$ | $$a_{k-1}$$ | $$b_{k-1}$$ | Trung điểm $$c_k$$ | $$f(c_k)$$ | Sai số thật $$\lvert c_k - x^* \rvert$$ | Chặn $$2^{-k}$$ |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | $$1{,}000000$$ | $$2{,}000000$$ | $$1{,}500000$$ | $$-0{,}125000$$ | $$2{,}138 \times 10^{-2}$$ | $$0{,}500000$$ |
| 2 | $$1{,}500000$$ | $$2{,}000000$$ | $$1{,}750000$$ | $$+1{,}609375$$ | $$2{,}286 \times 10^{-1}$$ | $$0{,}250000$$ |
| 3 | $$1{,}500000$$ | $$1{,}750000$$ | $$1{,}625000$$ | $$+0{,}666016$$ | $$1{,}036 \times 10^{-1}$$ | $$0{,}125000$$ |
| 4 | $$1{,}500000$$ | $$1{,}625000$$ | $$1{,}562500$$ | $$+0{,}252197$$ | $$4{,}112 \times 10^{-2}$$ | $$0{,}062500$$ |
| 5 | $$1{,}500000$$ | $$1{,}562500$$ | $$1{,}531250$$ | $$+0{,}059113$$ | $$9{,}870 \times 10^{-3}$$ | $$0{,}031250$$ |
| 6 | $$1{,}500000$$ | $$1{,}531250$$ | $$1{,}515625$$ | $$-0{,}034054$$ | $$5{,}755 \times 10^{-3}$$ | $$0{,}015625$$ |
| 7 | $$1{,}515625$$ | $$1{,}531250$$ | $$1{,}523438$$ | $$+0{,}012250$$ | $$2{,}058 \times 10^{-3}$$ | $$0{,}007813$$ |

Nhìn cột sai số thật từ bước 1 sang bước 2: sai số tạm tăng gấp 10 lần (từ $$0{,}021$$ lên $$0{,}229$$) trước khi thu hẹp đều đặn. Để đạt $$\tau = 10^{-12}$$ trên $$[1, 2]$$, ta cần $$\lceil \log_2(10^{12}) \rceil = 40$$ bước.
</div>

<div class="textbook-example" markdown="1">
**Ví dụ 2 (Cài đặt chia đôi an toàn bằng Python).**

```python
import math

def bisection(f, a, b, tol=1e-12, max_iter=100):
    fa, fb = f(a), f(b)
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    if math.copysign(1.0, fa) == math.copysign(1.0, fb):
        raise ValueError("f(a) and f(b) must have opposite signs")
    for _ in range(max_iter):
        c = a + 0.5 * (b - a)
        fc = f(c)
        if fc == 0.0 or 0.5 * (b - a) <= tol:
            return c
        if math.copysign(1.0, fa) != math.copysign(1.0, fc):
            b, fb = c, fc
        else:
            a, fa = c, fc
    return a + 0.5 * (b - a)
```

Mỗi vòng lặp chỉ gọi hàm `f` đúng một lần (lưu lại `fa`, không tính lại `f(a)`), và dùng `math.copysign` thay cho phép nhân `fa * fc`.
</div>

## 5. Ứng dụng

- **Tầng bảo vệ an toàn trong bộ giải lai (hybrid solvers):** Các bộ giải thực tế như `scipy.optimize.brentq` luôn giữ một khoảng kẹp nghiệm `[a, b]` theo kiểu chia đôi. Khi bước Newton hoặc nội suy bậc hai nhảy ra ngoài `[a, b]`, bộ giải lập tức lùi về một bước chia đôi để không bao giờ phân kỳ.
- **Tính độ biến động ngụ ý (implied volatility) trong tài chính:** Giá quyền chọn Black–Scholes đơn điệu tăng theo độ biến động $$\sigma$$, nên chia đôi (hoặc Brent) trên khoảng $$[\sigma_{\min}, \sigma_{\max}]$$ đảm bảo tìm được $$\sigma$$ duy nhất ngay cả ở vùng sâu in-the-money nơi đạo hàm Vega gần bằng 0.

## 6. Bài tập và mở rộng

### Bậc 1: Tính toán cơ bản

**Bài 1.1.** Áp dụng 4 bước chia đôi cho phương trình $$\cos x - x = 0$$ trên $$[0, 1]$$. Cần tối thiểu bao nhiêu bước để đạt sai số nhỏ hơn $$10^{-6}$$?

<details markdown="1">
<summary>Đáp án Bài 1.1</summary>

$$c_1 = 0{,}5$$ ($$f > 0$$) $$\to [0{,}5, 1]$$; $$c_2 = 0{,}75$$ ($$f < 0$$) $$\to [0{,}5, 0{,}75]$$; $$c_3 = 0{,}625$$ ($$f > 0$$) $$\to [0{,}625, 0{,}75]$$; $$c_4 = 0{,}6875$$ ($$f > 0$$). Để đạt $$\tau = 10^{-6}$$ trên đoạn độ dài $$1$$, cần $$\lceil \log_2(10^6) \rceil = 20$$ bước.

</details>

### Bậc 2: Hiểu khái niệm

**Bài 2.1.** Phương pháp chia đôi có thể tìm được nghiệm $$x^* = 1$$ của $$f(x) = (x - 1)^2 = 0$$ không? Tại sao?

<details markdown="1">
<summary>Đáp án Bài 2.1</summary>

Không, vì $$f(x) \geq 0$$ với mọi $$x$$ nên không tồn tại hai điểm $$a, b$$ nào mà $$f(a)$$ và $$f(b)$$ trái dấu (nghiệm bội chẵn không đổi dấu khi đi qua nghiệm).

</details>

### Bậc 3: Phân tích và Chứng minh

**Bài 3.1.** Điều gì xảy ra nếu ta chạy phương pháp chia đôi cho $$f(x) = \frac{1}{x - 1}$$ trên $$[0, 3]$$? Giả thiết nào của Định lý 1 bị vi phạm, và dãy $$(c_k)$$ hội tụ về đâu?

<details markdown="1">
<summary>Đáp án Bài 3.1</summary>

$$f(0) = -1 < 0$$ và $$f(3) = 0{,}5 > 0$$ trái dấu, nhưng $$f$$ **không liên tục** tại $$x = 1$$. Dãy chia đôi sẽ hội tụ về cực điểm $$x = 1$$ (không phải nghiệm của $$f(x) = 0$$!). Điều này nhắc nhở luôn kiểm tra $$\lvert f(c_k) \rvert$$ khi thuật toán kết thúc.

</details>

### Bậc 4: So sánh và Tư duy phản biện

**Bài 4.1.** Nếu đặt `tol = 1e-20` cho hàm `bisection` trên `float64` với đoạn $$[1, 2]$$ mà quên đặt `max_iter`, điều gì xảy ra khi `b - a` chạm tới $$1\;\text{ulp}(1{,}5) = 2^{-52}$$?

<details markdown="1">
<summary>Đáp án Bài 4.1</summary>

Khi `a` và `b` là hai số `float64` kề nhau, trung điểm `c = a + 0.5 * (b - a)` sẽ làm tròn thành đúng `a` hoặc `b`, khiến khoảng `[a, b]` không bao giờ thu hẹp thêm nữa và vòng lặp chạy **vô hạn**. Điều kiện dừng an toàn ở mức máy là `c == a or c == b`.

</details>

### Bậc 5: Khám phá mở rộng

**Bài 5.1.** So sánh số lần gọi hàm `f` giữa chia đôi (tỷ lệ $$1/2$$) và "chia ba" (trisection, chia đoạn thành 3 phần bằng nhau mỗi bước, tốn 2 lần gọi hàm `f` mỗi bước). Xét về *số lần gọi hàm `f`* để đạt cùng sai số $$\tau$$, chia đôi hay chia ba hiệu quả hơn?

## Tóm tắt

<div class="content-box summary-box textbook-block" markdown="1">

- Phương pháp chia đôi chỉ cần $$f$$ liên tục và đổi dấu ở hai đầu mút $$[a_0, b_0]$$; sai số sau $$k$$ bước luôn bị chặn bởi $$\frac{b_0 - a_0}{2^k}$$.
- Mỗi bước chia đôi thêm đúng 1 bit ($$\approx 0{,}301$$ chữ số thập phân) độ chính xác — chậm nhưng tuyệt đối không phân kỳ.
- Cài đặt đúng phải dùng `a + 0.5 * (b - a)`, so sánh dấu không qua phép nhân, và dừng khi `c == a or c == b`.

</div>
