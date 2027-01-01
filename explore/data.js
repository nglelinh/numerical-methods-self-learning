window.EXPLORE_CHAPTERS = {
  "01": {
    "vi": "Sai số số học & Tìm nghiệm",
    "en": "Error Analysis & Root Finding"
  },
  "02": {
    "vi": "Nội suy & Tích phân số",
    "en": "Interpolation & Quadrature"
  },
  "03": {
    "vi": "Hệ tuyến tính & ODE số",
    "en": "Linear Solvers & ODEs"
  }
};

window.EXPLORE_NODES = {
  "overview": {
    "id": "overview",
    "level": 1,
    "parent": null,
    "scene": "overview",
    "children": [
      "errors-roots",
      "interp-quadrature",
      "ode-solvers"
    ],
    "rel": [],
    "chapters": [
      "01",
      "02",
      "03"
    ],
    "title": {
      "vi": "Bản đồ Giải tích số & Tính toán Khoa học",
      "en": "Numerical Methods Concept Map"
    },
    "lead": {
      "vi": "Từ sai số IEEE 754 và tìm nghiệm Newton–Raphson qua tích phân Simpson đến giải ODE bằng Runge–Kutta RK4.",
      "en": "From IEEE 754 rounding and Newton–Raphson root finding through Simpson quadrature to RK4 ODE solvers."
    },
    "what": {
      "vi": "Giải tích số xấp xỉ các bài toán liên tục bằng phép toán hữu hạn chính xác, kiểm soát chặt sai số cắt cụt và làm tròn.",
      "en": "Numerical methods approximate continuous problems with finite arithmetic while bounding truncation and rounding errors."
    },
    "how": {
      "vi": "Phương pháp Newton–Raphson đạt hội tụ bậc hai: $$x_{n+1} = x_n - \\frac{f(x_n)}{f'(x_n)}$$",
      "en": "Newton–Raphson achieves quadratic convergence: $$x_{n+1} = x_n - \\frac{f(x_n)}{f'(x_n)}$$"
    },
    "why": {
      "vi": "Cung cấp bộ giải chính xác bên dưới MATLAB, SciPy, mô phỏng vật lý và thiết kế kỹ thuật.",
      "en": "Drives the core solvers inside MATLAB, SciPy, physics engines, and engineering CAD."
    },
    "specs": [
      [
        {
          "vi": "IEEE 754 FP64",
          "en": "FP64 eps"
        },
        "$\\varepsilon_{\\text{mach}} \\approx 2.22 \\times 10^{-16}$"
      ],
      [
        {
          "vi": "Tìm nghiệm",
          "en": "Root finding"
        },
        "Bisection, Newton–Raphson, Secant"
      ],
      [
        {
          "vi": "Giải ODE",
          "en": "ODE solvers"
        },
        "Euler $O(h)$, RK4 $O(h^4)$"
      ]
    ],
    "fact": {
      "vi": "Mở ↗ Interactive Labs để kiểm tra biểu diễn bit dấu phẩy động IEEE 754 trực tiếp.",
      "en": "Open ↗ Interactive Labs to inspect IEEE 754 floating-point bits live."
    }
  },
  "errors-roots": {
    "id": "errors-roots",
    "level": 2,
    "parent": "overview",
    "scene": "errors-roots",
    "children": [],
    "rel": [
      "interp-quadrature",
      "ode-solvers"
    ],
    "chapters": [
      "01"
    ],
    "title": {
      "vi": "Sai số IEEE 754 & Tìm nghiệm",
      "en": "IEEE 754 Errors & Root Finding"
    },
    "lead": {
      "vi": "Biết khi nào cộng trừ hai số gần nhau gây mất chữ số (catastrophic cancellation) là kỹ năng sống còn.",
      "en": "Spotting catastrophic cancellation protects every numerical calculation."
    },
    "what": {
      "vi": "Chia đôi luôn hội tụ nhưng chậm (tuyến tính); Newton–Raphson dùng tiếp tuyến nên tăng gấp đôi số chữ số đúng mỗi bước.",
      "en": "Bisection is guaranteed but linear; Newton doubles accurate digits per iteration near a simple root."
    },
    "how": {
      "vi": "Số điều kiện đo độ khuếch đại sai số đầu vào: $$\\kappa(x) = \\left|\\frac{x f'(x)}{f(x)}\\right|$$",
      "en": "Condition number measures sensitivity: $$\\kappa(x) = \\left|\\frac{x f'(x)}{f(x)}\\right|$$"
    },
    "why": {
      "vi": "Cân bằng giữa độ an toàn hội tụ và số lần gọi hàm tối thiểu.",
      "en": "Balances guaranteed convergence against minimal function evaluations."
    },
    "specs": [
      [
        {
          "vi": "Bisection",
          "en": "Bisection"
        },
        "Giảm sai số một nửa mỗi bước"
      ],
      [
        {
          "vi": "Newton–Raphson",
          "en": "Newton"
        },
        "$|e_{n+1}| \\approx C |e_n|^2$"
      ]
    ],
    "fact": {
      "vi": "Thư viện thực tế (như Brent's method) kết hợp an toàn của chia đôi với tốc độ siêu tuyến tính.",
      "en": "Production solvers like Brent's method fuse bisection safety with superlinear speed."
    }
  },
  "interp-quadrature": {
    "id": "interp-quadrature",
    "level": 2,
    "parent": "overview",
    "scene": "interp-quadrature",
    "children": [],
    "rel": [
      "errors-roots",
      "ode-solvers"
    ],
    "chapters": [
      "02"
    ],
    "title": {
      "vi": "Nội suy & Tích phân số",
      "en": "Interpolation & Quadrature"
    },
    "lead": {
      "vi": "Tăng bậc đa thức toàn cục gây dao động Runge — Spline bậc 3 và Gauss–Legendre là lời giải chuẩn.",
      "en": "High-degree global interpolation suffers Runge oscillation — cubic splines and Gauss quadrature solve it."
    },
    "what": {
      "vi": "Nội suy Lagrange/Newton và Spline; tích phân hình thang, Simpson 1/3 và cầu phương Gauss.",
      "en": "Lagrange/spline interpolation paired with trapezoid, Simpson, and Gauss quadrature."
    },
    "how": {
      "vi": "Quy tắc Simpson tổng hợp chia đôi bước $h$: $$I \\approx \\frac{h}{3}\\Big[f_0 + 4\\sum_{\\text{odd}} f_i + 2\\sum_{\\text{even}} f_i + f_n\\Big]$$",
      "en": "Composite Simpson rule: $$I \\approx \\frac{h}{3}\\Big[f_0 + 4\\sum_{\\text{odd}} f_i + 2\\sum_{\\text{even}} f_i + f_n\\Big]$$"
    },
    "why": {
      "vi": "Tính gần đúng tích phân không có nguyên hàm sơ cấp với độ chính xác máy.",
      "en": "Evaluates non-elementary integrals accurately with tiny compute budgets."
    },
    "specs": [
      [
        {
          "vi": "Hình thang",
          "en": "Trapezoid"
        },
        "Sai số $O(h^2)$"
      ],
      [
        {
          "vi": "Simpson 1/3",
          "en": "Simpson 1/3"
        },
        "Sai số $O(h^4)$ (chính xác bậc 3)"
      ]
    ],
    "fact": {
      "vi": "Cầu phương Gauss $n$ điểm tính CHÍNH XÁC mọi đa thức bậc tới $2n - 1$.",
      "en": "$n$-point Gauss quadrature integrates every polynomial up to degree $2n-1$ exactly."
    }
  },
  "ode-solvers": {
    "id": "ode-solvers",
    "level": 2,
    "parent": "overview",
    "scene": "ode-solvers",
    "children": [],
    "rel": [
      "errors-roots",
      "interp-quadrature"
    ],
    "chapters": [
      "03"
    ],
    "title": {
      "vi": "Hệ tuyến tính & ODE (RK4)",
      "en": "Linear Solvers & ODE (RK4)"
    },
    "lead": {
      "vi": "Runge–Kutta bậc 4 (RK4) là ngựa thồ kinh điển để mô phỏng hệ phương trình vi phân thường.",
      "en": "Classical 4th-order Runge–Kutta (RK4) is the workhorse for non-stiff ODE simulations."
    },
    "what": {
      "vi": "Giải bài toán giá trị ban đầu $y' = f(t, y)$ bằng cách lấy trung bình có trọng số 4 độ dốc trong mỗi bước $h$.",
      "en": "Solves $y' = f(t, y)$ using a weighted average of four slope evaluations per step $h$."
    },
    "how": {
      "vi": "Công thức cập nhật RK4: $$y_{n+1} = y_n + \\frac{h}{6}(k_1 + 2k_2 + 2k_3 + k_4)$$",
      "en": "RK4 step: $$y_{n+1} = y_n + \\frac{h}{6}(k_1 + 2k_2 + 2k_3 + k_4)$$"
    },
    "why": {
      "vi": "Cân bằng tuyệt vời giữa độ chính xác $O(h^4)$ và chi phí tính toán đơn giản.",
      "en": "Delivers superb $O(h^4)$ accuracy at very low implementation cost."
    },
    "specs": [
      [
        {
          "vi": "Euler hiện",
          "en": "Forward Euler"
        },
        "Sai số $O(h)$, dễ mất ổn định"
      ],
      [
        {
          "vi": "RK4",
          "en": "RK4"
        },
        "Sai số $O(h^4)$, tiêu chuẩn công nghiệp"
      ]
    ],
    "fact": {
      "vi": "Với hệ cứng (stiff ODE), bước nhảy của phương pháp hiện bị bóp rất nhỏ nên cần bộ giải ẩn (implicit).",
      "en": "Stiff ODEs force tiny explicit steps, requiring implicit solvers like BDF."
    }
  }
};
