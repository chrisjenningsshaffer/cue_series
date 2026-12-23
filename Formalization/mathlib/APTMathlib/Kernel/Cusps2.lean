/-
  Cusp tables of Γ₁(N), checked by the kernel (`decide +kernel`), part 2.
-/
import APTMathlib.Main
import APT

set_option maxHeartbeats 0
set_option maxRecDepth 100000

open UpperHalfPlane APT APT.Analytic

namespace APT.Analytic.Kernel

-- Paper: no counterpart in the paper (supporting code).
--   The cusp table of Γ₁(10) (cusps and widths) is correct, checked by the kernel.
theorem cusps_10 : cuspCheck 10 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.22, Table A.98 — p. 102; p. 134.
--   The cusp table of Γ₁(16) (cusps and widths) is correct, checked by the kernel.
theorem cusps_16 : cuspCheck 16 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.18 — p. 101.
--   The cusp table of Γ₁(19) (cusps and widths) is correct, checked by the kernel.
theorem cusps_19 : cuspCheck 19 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.7 — p. 98.
--   The cusp table of Γ₁(22) (cusps and widths) is correct, checked by the kernel.
theorem cusps_22 : cuspCheck 22 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.8, Table A.13, Table A.26, Table A.37, Table A.38 — p. 98;
--   pp. 99–100; p. 104; p. 108; pp. 108–109.
--   The cusp table of Γ₁(26) (cusps and widths) is correct, checked by the kernel.
theorem cusps_26 : cuspCheck 26 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.65 — pp. 119–120.
--   The cusp table of Γ₁(29) (cusps and widths) is correct, checked by the kernel.
theorem cusps_29 : cuspCheck 29 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.41, Table A.95, Table A.96, Table A.97 — pp. 109–110; p.
--   133; pp. 133–134.
--   The cusp table of Γ₁(32) (cusps and widths) is correct, checked by the kernel.
theorem cusps_32 : cuspCheck 32 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.3, Table A.43, Table A.69, Table A.70 — p. 96; p. 110; p.
--   121; pp. 121–122.
--   The cusp table of Γ₁(35) (cusps and widths) is correct, checked by the kernel.
theorem cusps_35 : cuspCheck 35 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.19, Table A.85 — pp. 101–102; p. 128.
--   The cusp table of Γ₁(38) (cusps and widths) is correct, checked by the kernel.
theorem cusps_38 : cuspCheck 38 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.78, Table A.79, Table A.80 — p. 125; pp. 125–126; p. 126.
--   The cusp table of Γ₁(41) (cusps and widths) is correct, checked by the kernel.
theorem cusps_41 : cuspCheck 41 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.6, Table A.63, Table A.92, Table A.93 — pp. 97–98; pp.
--   118–119; pp. 131–132; p. 132.
--   The cusp table of Γ₁(45) (cusps and widths) is correct, checked by the kernel.
theorem cusps_45 : cuspCheck 45 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.28, Table A.32, Table A.48 — pp. 104–105; p. 106; pp.
--   112–113.
--   The cusp table of Γ₁(50) (cusps and widths) is correct, checked by the kernel.
theorem cusps_50 : cuspCheck 50 = true := by decide +kernel

end APT.Analytic.Kernel
