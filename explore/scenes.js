window.EXPLORE_SCENES = {};
(function () {
  const K = window.ExploreKit;

  window.EXPLORE_SCENES["overview"] = function (ctx) {
    const svg = ctx.svg, L = ctx.lang, go = ctx.go;
    K.initStage(svg);
    K.header(svg, L === "en" ? "Numerical Methods \u2014 Accuracy, Stability & Speed" : "Gi\u1ea3i t\u00edch s\u1ed1 \u2014 Ch\u00ednh x\u00e1c, \u1ed4n \u0111\u1ecbnh & T\u1ed1c \u0111\u1ed9", L === "en" ? "Click each pillar (\u2197) to inspect error bounds and convergence rates" : "B\u1ea5m t\u1eebng tr\u1ee5 c\u1ed9t (\u2197) \u0111\u1ec3 kh\u00e1m ph\u00e1 sai s\u1ed1 v\u00e0 t\u1ed1c \u0111\u1ed9 h\u1ed9i t\u1ee5");
    const c1 = K.card(svg, 42, 102, 274, 466, {
      accent: "#10b981",
      badge: L === "en" ? "PILLAR 1 \u00b7 ROOTS" : "TR\u1ee4 C\u1ed8T 1 \u00b7 T\u00ccM NGHI\u1ec6M",
      title: L === "en" ? "IEEE 754 Errors & Root Finding" : "Sai s\u1ed1 IEEE 754 & T\u00ecm nghi\u1ec7m",
      sub: "FP64 \u00b7 Bisection \u00b7 Newton",
      formula: "x_{n+1} = x_n - f(x_n)/f'(x_n)",
      targetId: "errors-roots", go: go
    });
    K.block(svg, "limit-eps-delta", 66, 212, 104, 92, { label: "Error Bound", targetId: "errors-roots", go: go });
    K.block(svg, "derivative-tangent", 188, 212, 104, 92, { label: "Newton Step", targetId: "errors-roots", go: go });
    K.block(svg, "cache", 94, 344, 170, 108, { label: "FP64 Bits", targetId: "errors-roots", go: go });
    K.mathPill(svg, 179, 498, 224, "Quadratic convergence (p = 2)", { accent: "#10b981" });
    const c2 = K.card(svg, 343, 102, 274, 466, {
      accent: "#2563eb",
      badge: L === "en" ? "PILLAR 2 \u00b7 QUADRATURE" : "TR\u1ee4 C\u1ed8T 2 \u00b7 T\u00cdCH PH\u00c2N",
      title: L === "en" ? "Interpolation & Quadrature" : "N\u1ed9i suy & T\u00edch ph\u00e2n s\u1ed1",
      sub: "Spline \u00b7 Simpson \u00b7 Gauss",
      formula: "\u222b f \u2248 (h/3)[f\u2080 + 4f\u2081 + f\u2082]",
      targetId: "interp-quadrature", go: go
    });
    K.block(svg, "integral-riemann", 367, 212, 104, 92, { label: "Quadrature", targetId: "interp-quadrature", go: go });
    K.block(svg, "taylor-series", 489, 212, 104, 92, { label: "Taylor", targetId: "interp-quadrature", go: go });
    K.block(svg, "regression-fit", 395, 344, 170, 108, { label: "Cubic Spline", targetId: "interp-quadrature", go: go });
    K.mathPill(svg, 480, 498, 224, "Simpson error: O(h\u2074)", { accent: "#2563eb" });
    const c3 = K.card(svg, 644, 102, 274, 466, {
      accent: "#7c3aed",
      badge: L === "en" ? "PILLAR 3 \u00b7 ODE" : "TR\u1ee4 C\u1ed8T 3 \u00b7 ODE S\u1ed0",
      title: L === "en" ? "Linear Solvers & ODE (RK4)" : "H\u1ec7 tuy\u1ebfn t\u00ednh & ODE (RK4)",
      sub: "LU \u00b7 Euler \u00b7 Runge-Kutta 4",
      formula: "y_{n+1} = y_n + (h/6)(k\u2081+2k\u2082+2k\u2083+k\u2084)",
      targetId: "ode-solvers", go: go
    });
    K.block(svg, "ode-phase-plane", 668, 212, 104, 92, { label: "ODE Flow", targetId: "ode-solvers", go: go });
    K.block(svg, "matrix-grid", 790, 212, 104, 92, { label: "LU / Pivot", targetId: "ode-solvers", go: go });
    K.block(svg, "pde-heat-wave", 696, 344, 170, 108, { label: "PDE Grid", targetId: "ode-solvers", go: go });
    K.mathPill(svg, 781, 498, 224, "RK4 global error: O(h\u2074)", { accent: "#7c3aed" });
    K.connector(svg, [[316, 330], [343, 330]], { arrow: true, flow: true, color: "#10b981" });
    K.connector(svg, [[617, 330], [644, 330]], { arrow: true, flow: true, color: "#2563eb" });
    const steps = [
      {
            "ch": "01",
            "title": {
                  "vi": "Sai số & Tìm nghiệm",
                  "en": "Errors & Roots"
            },
            "desc": {
                  "vi": "Kiểm soát sai số làm tròn FP64 và tăng tốc tìm nghiệm bằng Newton.",
                  "en": "Controls FP64 rounding and accelerates roots with Newton–Raphson."
            }
      },
      {
            "ch": "02",
            "title": {
                  "vi": "Nội suy & Tích phân",
                  "en": "Interp & Quadrature"
            },
            "desc": {
                  "vi": "Xấp xỉ hàm bằng Spline/Lagrange và tích phân bằng Simpson $O(h^4)$.",
                  "en": "Approximates functions with splines and integrates via Simpson $O(h^4)$."
            }
      },
      {
            "ch": "03",
            "title": {
                  "vi": "ODE & Đại số số",
                  "en": "ODE & Solvers"
            },
            "desc": {
                  "vi": "Tích phân quỹ đạo phương trình vi phân bằng Runge–Kutta bậc 4.",
                  "en": "Integrates ODE trajectories with 4th-order Runge–Kutta."
            }
      }
];
    const groups = [c1, c2, c3];
    return K.stepController(ctx, steps, function (i) { K.highlightGroup(groups, i); });
  };

  window.EXPLORE_SCENES["errors-roots"] = function (ctx) {
    const svg = ctx.svg, L = ctx.lang, go = ctx.go;
    K.initStage(svg);
    K.header(svg, L === "en" ? "IEEE 754 Errors & Root Finding" : "Sai s\u1ed1 IEEE 754 & T\u00ecm nghi\u1ec7m", L === "en" ? "Bounding rounding/truncation errors and solving $f(x)=0$" : "Ki\u1ec3m so\u00e1t sai s\u1ed1 c\u1eaft c\u1ee5t/l\u00e0m tr\u00f2n v\u00e0 t\u0103ng t\u1ed1c t\u00ecm nghi\u1ec7m $f(x)=0$");
    const s1 = K.card(svg, 48, 134, 248, 360, {
      accent: "#10b981",
      badge: "STEP 01",
      title: L === "en" ? "FP64 Error" : "Sai s\u1ed1 FP64",
      sub: "L\u00e0m tr\u00f2n & \u0111i\u1ec1u ki\u1ec7n",
      formula: "\u03b5 \u2248 2.2e-16"
    });
    K.block(svg, "cache", 102, 256, 140, 118, { label: "IEEE 754" });
    K.mathPill(svg, 172, 428, 208, "Watch cancellation", { accent: "#10b981" });
    const s2 = K.card(svg, 356, 134, 248, 360, {
      accent: "#2563eb",
      badge: "STEP 02",
      title: L === "en" ? "Bisection" : "Chia \u0111\u00f4i",
      sub: "f(a)\u00b7f(b) < 0",
      formula: "e\u2099 = (b-a)/2\u207f"
    });
    K.block(svg, "limit-eps-delta", 410, 256, 140, 118, { label: "Bracket" });
    K.mathPill(svg, 480, 428, 208, "Always converges", { accent: "#2563eb" });
    const s3 = K.card(svg, 664, 134, 248, 360, {
      accent: "#7c3aed",
      badge: "STEP 03",
      title: L === "en" ? "Newton" : "Newton\u2013Raphson",
      sub: "Ti\u1ebfp tuy\u1ebfn f'",
      formula: "x - f/f'"
    });
    K.block(svg, "derivative-tangent", 718, 256, 140, 118, { label: "Tangent" });
    K.mathPill(svg, 788, 428, 208, "p = 2 rate", { accent: "#7c3aed" });
    K.connector(svg, [[296, 314], [356, 314]], { arrow: true, flow: true, color: "#10b981" });
    K.connector(svg, [[604, 314], [664, 314]], { arrow: true, flow: true, color: "#2563eb" });
    K.mathPill(svg, 480, 540, 560, "Bisection: guaranteed \u00b7 Newton: fast quadratic", { accent: "#10b981" });
    const steps = [
      {
            "ch": "01",
            "title": {
                  "vi": "Sai số",
                  "en": "Errors"
            },
            "desc": {
                  "vi": "Phân biệt sai số cắt cụt (công thức) và sai số làm tròn (phần cứng).",
                  "en": "Distinguishes truncation error from hardware rounding error."
            }
      },
      {
            "ch": "01",
            "title": {
                  "vi": "Kẹp nghiệm",
                  "en": "Bracketing"
            },
            "desc": {
                  "vi": "Chia đôi giữ chặt nghiệm trong $[a,b]$ đổi dấu.",
                  "en": "Bisection keeps the root strictly bracketed in $[a,b]$."
            }
      },
      {
            "ch": "01",
            "title": {
                  "vi": "Tiếp tuyến",
                  "en": "Newton"
            },
            "desc": {
                  "vi": "Dùng đạo hàm $f'$ để hội tụ bậc hai khi gần nghiệm.",
                  "en": "Uses $f'$ for rapid quadratic convergence near the root."
            }
      }
];
    const groups = [s1, s2, s3];
    return K.stepController(ctx, steps, function (i) { K.highlightGroup(groups, i); });
  };

  window.EXPLORE_SCENES["interp-quadrature"] = function (ctx) {
    const svg = ctx.svg, L = ctx.lang, go = ctx.go;
    K.initStage(svg);
    K.header(svg, L === "en" ? "Interpolation & Quadrature" : "N\u1ed9i suy & T\u00edch ph\u00e2n s\u1ed1", L === "en" ? "Approximating integrals via piecewise polynomials and Gauss nodes" : "Thay th\u1ebf h\u00e0m kh\u00f3 b\u1eb1ng \u0111a th\u1ee9c t\u1eebng m\u1ea3nh \u0111\u1ec3 t\u00edch ph\u00e2n ch\u00ednh x\u00e1c");
    const s1 = K.card(svg, 48, 134, 248, 360, {
      accent: "#10b981",
      badge: "STEP 01",
      title: L === "en" ? "Taylor / Poly" : "Taylor & \u0110a th\u1ee9c",
      sub: "C\u01a1 s\u1edf x\u1ea5p x\u1ec9",
      formula: "f \u2248 \u2211 f\u207d\u1d4f\u207ex\u1d4f/k!"
    });
    K.block(svg, "taylor-series", 102, 256, 140, 118, { label: "Taylor" });
    K.mathPill(svg, 172, 428, 208, "Local error term", { accent: "#10b981" });
    const s2 = K.card(svg, 356, 134, 248, 360, {
      accent: "#2563eb",
      badge: "STEP 02",
      title: L === "en" ? "Cubic Spline" : "Cubic Spline",
      sub: "M\u01b0\u1ee3t C\u00b2",
      formula: "Avoid Runge"
    });
    K.block(svg, "regression-fit", 410, 256, 140, 118, { label: "Spline" });
    K.mathPill(svg, 480, 428, 208, "Piecewise cubic", { accent: "#2563eb" });
    const s3 = K.card(svg, 664, 134, 248, 360, {
      accent: "#7c3aed",
      badge: "STEP 03",
      title: L === "en" ? "Quadrature" : "Simpson / Gauss",
      sub: "T\u1ed5ng c\u00f3 tr\u1ecdng s\u1ed1",
      formula: "O(h\u2074)"
    });
    K.block(svg, "integral-riemann", 718, 256, 140, 118, { label: "Simpson" });
    K.mathPill(svg, 788, 428, 208, "High accuracy", { accent: "#7c3aed" });
    K.connector(svg, [[296, 314], [356, 314]], { arrow: true, flow: true, color: "#10b981" });
    K.connector(svg, [[604, 314], [664, 314]], { arrow: true, flow: true, color: "#2563eb" });
    K.mathPill(svg, 480, 540, 560, "Trapezoid O(h\u00b2) \u2192 Simpson O(h\u2074) \u2192 Gauss", { accent: "#2563eb" });
    const steps = [
      {
            "ch": "02",
            "title": {
                  "vi": "Xấp xỉ",
                  "en": "Taylor"
            },
            "desc": {
                  "vi": "Khai triển Taylor cho phép suy ra ngay bậc sai số của mọi công thức số.",
                  "en": "Taylor expansions directly yield truncation error orders."
            }
      },
      {
            "ch": "02",
            "title": {
                  "vi": "Spline",
                  "en": "Splines"
            },
            "desc": {
                  "vi": "Nối các đa thức bậc 3 mượt $C^2$ tránh dao động biên Runge.",
                  "en": "Joins $C^2$-smooth cubics to eliminate boundary oscillations."
            }
      },
      {
            "ch": "02",
            "title": {
                  "vi": "Tích phân",
                  "en": "Quadrature"
            },
            "desc": {
                  "vi": "Cộng có trọng số các giá trị mẫu thay vì lấy nguyên hàm giải tích.",
                  "en": "Weighted sums of function values approximate integrals accurately."
            }
      }
];
    const groups = [s1, s2, s3];
    return K.stepController(ctx, steps, function (i) { K.highlightGroup(groups, i); });
  };

  window.EXPLORE_SCENES["ode-solvers"] = function (ctx) {
    const svg = ctx.svg, L = ctx.lang, go = ctx.go;
    K.initStage(svg);
    K.header(svg, L === "en" ? "Linear Solvers & ODE (RK4)" : "H\u1ec7 tuy\u1ebfn t\u00ednh & ODE (RK4)", L === "en" ? "Time-stepping dynamical systems with RK4 and stability checks" : "M\u00f4 ph\u1ecfng \u0111\u1ed9ng l\u1ef1c h\u1ecdc theo b\u01b0\u1edbc th\u1eddi gian v\u1edbi RK4 v\u00e0 \u0111\u1ed9 \u1ed5n \u0111\u1ecbnh");
    const s1 = K.card(svg, 48, 134, 248, 360, {
      accent: "#10b981",
      badge: "STEP 01",
      title: L === "en" ? "LU / Pivot" : "H\u1ec7 tuy\u1ebfn t\u00ednh",
      sub: "Kh\u1eed \u1ed5n \u0111\u1ecbnh s\u1ed1",
      formula: "PA = LU"
    });
    K.block(svg, "matrix-grid", 102, 256, 140, 118, { label: "LU Solver" });
    K.mathPill(svg, 172, 428, 208, "Partial pivoting", { accent: "#10b981" });
    const s2 = K.card(svg, 356, 134, 248, 360, {
      accent: "#2563eb",
      badge: "STEP 02",
      title: L === "en" ? "RK4 Stepping" : "B\u01b0\u1edbc RK4",
      sub: "4 \u0111\u1ed9 d\u1ed1c k\u2081..k\u2084",
      formula: "O(h\u2074) error"
    });
    K.block(svg, "ode-phase-plane", 410, 256, 140, 118, { label: "RK4 Flow" });
    K.mathPill(svg, 480, 428, 208, "Stable trajectory", { accent: "#2563eb" });
    const s3 = K.card(svg, 664, 134, 248, 360, {
      accent: "#7c3aed",
      badge: "STEP 03",
      title: L === "en" ? "PDE Grid" : "L\u01b0\u1edbi PDE",
      sub: "Sai ph\u00e2n h\u1eefu h\u1ea1n",
      formula: "CFL condition"
    });
    K.block(svg, "pde-heat-wave", 718, 256, 140, 118, { label: "Finite Diff" });
    K.mathPill(svg, 788, 428, 208, "Heat / Wave", { accent: "#7c3aed" });
    K.connector(svg, [[296, 314], [356, 314]], { arrow: true, flow: true, color: "#10b981" });
    K.connector(svg, [[604, 314], [664, 314]], { arrow: true, flow: true, color: "#2563eb" });
    K.mathPill(svg, 480, 540, 560, "Stiff ODEs require implicit solvers (BDF)", { accent: "#7c3aed" });
    const steps = [
      {
            "ch": "03",
            "title": {
                  "vi": "Hệ tuyến tính",
                  "en": "Linear Systems"
            },
            "desc": {
                  "vi": "Xoay phần tử trụ (partial pivoting) giữ ổn định số khi khử Gauss.",
                  "en": "Partial pivoting keeps Gaussian elimination numerically stable."
            }
      },
      {
            "ch": "03",
            "title": {
                  "vi": "RK4",
                  "en": "RK4"
            },
            "desc": {
                  "vi": "Lấy mẫu độ dốc tại đầu, giữa và cuối bước $h$ để giảm sai số về $O(h^4)$.",
                  "en": "Samples four slopes per step to achieve $O(h^4)$ global accuracy."
            }
      },
      {
            "ch": "03",
            "title": {
                  "vi": "Mở rộng PDE",
                  "en": "PDEs"
            },
            "desc": {
                  "vi": "Rời rạc hóa không gian–thời gian cần tuân thủ điều kiện ổn định CFL.",
                  "en": "Space–time discretization must respect the CFL stability bound."
            }
      }
];
    const groups = [s1, s2, s3];
    return K.stepController(ctx, steps, function (i) { K.highlightGroup(groups, i); });
  };

  window.CourseExplorer.init({
    storageKey: "nm-explore-lang",
    brand: { vi: "Kh\u00e1m ph\u00e1 Gi\u1ea3i t\u00edch s\u1ed1", en: "Numerical Methods Explorer" },
    docTitle: { vi: "Kh\u00e1m ph\u00e1 Gi\u1ea3i t\u00edch s\u1ed1 \u2014 Interactive Explorer", en: "Numerical Methods Explorer \u2014 Interactive Concept Map" },
    rootId: "overview"
  });
})();
