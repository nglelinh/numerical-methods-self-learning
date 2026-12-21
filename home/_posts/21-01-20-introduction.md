---
layout: post
title: introduction
order: 3
chapter: home
---

# Tự học Phương pháp số

Hầu hết các bài toán nảy sinh trong vật lý, kỹ thuật và học máy đều không có nghiệm viết được bằng công thức đóng. Tích phân $$\int_0^1 e^{-x^2}\,dx$$ không có nguyên hàm sơ cấp; đa thức bậc năm trở lên không có công thức nghiệm bằng căn thức; hệ phương trình tuyến tính một triệu ẩn không thể giải bằng quy tắc Cramer. Phương pháp số nghiên cứu cách thay một bài toán liên tục bằng một dãy phép toán hữu hạn trên máy tính, sao cho kết quả nhận được vừa nhanh, vừa có chặn sai số chặt chẽ.

## Kiến thức tiên quyết

Để theo dõi mạch lạc các chứng minh và ví dụ trong khoá học, người học cần nắm vững:

- **Giải tích một biến và nhiều biến:** giới hạn, đạo hàm, công thức Taylor với phần dư Lagrange, tích phân Riemann và chuỗi lũy thừa.
- **Đại số tuyến tính:** hệ phương trình tuyến tính, không gian vectơ, chuẩn vectơ, trị riêng, vectơ riêng và phép chéo hoá.
- **Phương trình vi phân cơ bản:** bài toán giá trị đầu cho phương trình tuyến tính bậc nhất và bậc hai (dùng cho Phần IV).
- **Lập trình cơ bản:** viết được vòng lặp, hàm và thao tác mảng bằng Python/NumPy để tự chạy lại các thí nghiệm số.

## Cách học hiệu quả

Mỗi bài học được biên soạn theo cấu trúc thống nhất: bắt đầu từ một tình huống tính toán cụ thể (thường là nơi công thức giải tích quen thuộc bị hỏng khi chạy trên máy), đi qua trực giác hình học hoặc thí nghiệm số, rồi mới phát biểu định lý, chứng minh chặn sai số và tính tay một ví dụ có đối chiếu từng chữ số.

Cuối mỗi bài có năm bậc bài tập, từ tính toán cơ bản đến phân tích hội tụ, phản biện thuật toán và câu hỏi mở. Người học nên tự cài đặt lại từng thuật toán bằng vài chục dòng Python thay vì chỉ gọi hàm có sẵn trong thư viện: chỉ khi tự thấy một phép trừ hai số gần bằng nhau làm mất sạch 8 chữ số có nghĩa, khái niệm *ổn định số* mới thật sự trở nên rõ ràng.