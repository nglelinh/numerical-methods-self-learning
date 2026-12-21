---
layout: post
title: contents
chapter: home
order: 1
---

Khoá học trình bày các phương pháp tính toán số cốt lõi ở bậc đại học: từ số học dấu phẩy động, giải phương trình phi tuyến, đại số tuyến tính số, nội suy và cầu phương, đến phương trình vi phân thường và sơ đồ sai phân cho phương trình đạo hàm riêng. Mỗi bài học đi kèm chứng minh định lượng sai số, ví dụ tính tay kiểm chứng bằng số thực tế và năm bậc bài tập.

## Mục tiêu môn học

Sau khi hoàn thành khoá học, người học có thể:

- phân tích hai nguồn sai số chính trong tính toán (sai số làm tròn của chuẩn IEEE 754 và sai số chặt cụt của mô hình xấp xỉ), phân biệt rõ số điều kiện của bài toán với độ ổn định của thuật toán;
- lựa chọn và cài đặt các thuật toán giải phương trình phi tuyến, hệ phương trình tuyến tính (trực tiếp và lặp), bài toán bình phương tối thiểu và bài toán trị riêng;
- xây dựng đa thức nội suy, spline bậc ba, công thức đạo hàm số và cầu phương Gauss, đồng thời đánh giá bậc hội tụ;
- giải bài toán giá trị đầu và bài toán biên cho phương trình vi phân thường, nhận diện bài toán cứng (stiff) và thiết lập sơ đồ sai phân ổn định cho các phương trình đạo hàm riêng cơ bản.

## Nội dung khoá học

### Phần I: Sai số, Số học máy tính và Phương trình phi tuyến

- **Chương 0 — Nhập môn Phương pháp số:** Toán giải tích và toán tính toán; tính đặt đúng và số điều kiện; môi trường thực hành Python/NumPy và kiểm chứng thuật toán.
- **Chương 1 — Số học dấu phẩy động và Phân tích sai số:** Chuẩn IEEE 754 và epsilon máy; sai số làm tròn, triệt tiêu số học và ổn định ngược; sai số chặt cụt theo Taylor và tốc độ hội tụ; số điều kiện và độ ổn định.
- **Chương 2 — Giải phương trình phi tuyến một biến:** Chia đôi; lặp điểm bất động và ánh xạ co; Newton–Raphson; dây cung, phương pháp Brent và nghiệm bội; lược đồ Horner và tìm nghiệm đa thức.

### Phần II: Đại số tuyến tính số

- **Chương 3 — Giải trực tiếp hệ phương trình tuyến tính:** Khử Gauss và phân rã LU; chiến lược chọn trụ; phân rã Cholesky; chuẩn ma trận và số điều kiện $$\kappa(A)$$; thuật toán Thomas cho ma trận ba đường chéo.
- **Chương 4 — Phương pháp lặp cho hệ tuyến tính và Bình phương tối thiểu:** Jacobi, Gauss–Seidel, SOR; bán kính phổ và hội tụ; Gradient liên hợp (CG) và tiền điều kiện; phương trình chuẩn; phân rã QR (Householder, Givens) và SVD.
- **Chương 5 — Bài toán trị riêng và vectơ riêng:** Định lý Gershgorin; phương pháp lũy thừa, lặp nghịch đảo và thương Rayleigh; thuật toán QR dịch chuyển và dạng Hessenberg; tính SVD và không gian con Krylov (Lanczos, Arnoldi).

### Phần III: Nội suy, Xấp xỉ hàm, Đạo hàm và Tích phân số

- **Chương 6 — Nội suy và Xấp xỉ hàm:** Nội suy Lagrange; nội suy Newton và hiện tượng Runge; nút Chebyshev; nội suy Hermite và spline bậc ba; đa thức trực giao và biến đổi Fourier nhanh (FFT).
- **Chương 7 — Đạo hàm số và Tích phân số:** Sai phân hữu hạn và đánh đổi sai số; ngoại suy Richardson; công thức Newton–Cotes (hình thang, Simpson); tích phân Romberg và cầu phương thích nghi; cầu phương Gauss.

### Phần IV: Phương trình vi phân và Hệ phi tuyến

- **Chương 8 — Bài toán giá trị đầu cho phương trình vi phân thường:** Euler hiện, sai số địa phương và toàn cục; họ Runge–Kutta (RK2, RK4, RKF45); phương pháp đa bước Adams; bài toán cứng (stiff) và ổn định tuyệt đối; Euler ẩn, BDF và tích phân symplectic.
- **Chương 9 — Bài toán biên, Hệ phi tuyến và Nhập môn PDE:** Newton và Broyden cho hệ phi tuyến; bài toán biên hai điểm (bắn và sai phân hữu hạn); phương trình truyền nhiệt và điều kiện CFL; phương trình sóng và phân tích von Neumann; phương trình Laplace/Poisson và giới thiệu FEM.

## Giáo trình chính

- R. L. Burden, J. D. Faires, A. M. Burden, *Numerical Analysis*, 10th ed., Cengage Learning, 2016.
- L. N. Trefethen, D. Bau III, *Numerical Linear Algebra*, SIAM, 1997.
- T. Sauer, *Numerical Analysis*, 3rd ed., Pearson, 2018.

## Tài liệu tham khảo

- K. E. Atkinson, *An Introduction to Numerical Analysis*, 2nd ed., Wiley, 1989.
- A. Quarteroni, R. Sacco, F. Saleri, *Numerical Mathematics*, 2nd ed., Springer, 2007.
- E. Hairer, S. P. Nørsett, G. Wanner, *Solving Ordinary Differential Equations I & II*, Springer, 1993–1996.
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM, 2002.