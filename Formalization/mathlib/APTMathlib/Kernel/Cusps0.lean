/-
  Cusp tables of Γ₁(N), checked by the kernel (`decide +kernel`), part 0.
-/
import APTMathlib.Main
import APT

set_option maxHeartbeats 0
set_option maxRecDepth 100000

open UpperHalfPlane APT APT.Analytic

namespace APT.Analytic.Kernel

-- Paper: the cusp/width rows of Table A.9 — p. 98.
--   The cusp table of Γ₁(7) (cusps and widths) is correct, checked by the kernel.
theorem cusps_7 : cuspCheck 7 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.11, Table A.21 — p. 99; p. 102.
--   The cusp table of Γ₁(13) (cusps and widths) is correct, checked by the kernel.
theorem cusps_13 : cuspCheck 13 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.15, Table A.49 — p. 100; p. 113.
--   The cusp table of Γ₁(17) (cusps and widths) is correct, checked by the kernel.
theorem cusps_17 : cuspCheck 17 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.51 — pp. 113–114.
--   The cusp table of Γ₁(20) (cusps and widths) is correct, checked by the kernel.
theorem cusps_20 : cuspCheck 20 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.29, Table A.35, Table A.56 — p. 105; pp. 107–108; pp.
--   115–116.
--   The cusp table of Γ₁(24) (cusps and widths) is correct, checked by the kernel.
theorem cusps_24 : cuspCheck 24 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.5 — p. 97.
--   The cusp table of Γ₁(27) (cusps and widths) is correct, checked by the kernel.
theorem cusps_27 : cuspCheck 27 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.40, Table A.58 — p. 109; pp. 116–117.
--   The cusp table of Γ₁(30) (cusps and widths) is correct, checked by the kernel.
theorem cusps_30 : cuspCheck 30 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.68, Table A.83 — pp. 120–121; pp. 127–128.
--   The cusp table of Γ₁(33) (cusps and widths) is correct, checked by the kernel.
theorem cusps_33 : cuspCheck 33 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.24, Table A.44 — p. 103; pp. 110–111.
--   The cusp table of Γ₁(36) (cusps and widths) is correct, checked by the kernel.
theorem cusps_36 : cuspCheck 36 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.12, Table A.14, Table A.45, Table A.60, Table A.74, Table
--   A.86, Table A.87 — p. 99; p. 100; p. 111; p. 117; p. 123; pp. 128–129; p. 129.
--   The cusp table of Γ₁(39) (cusps and widths) is correct, checked by the kernel.
theorem cusps_39 : cuspCheck 39 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.20, Table A.34, Table A.54, Table A.62, Table A.89, Table
--   A.90 — p. 102; p. 107; pp. 114–115; p. 118; p. 130.
--   The cusp table of Γ₁(42) (cusps and widths) is correct, checked by the kernel.
theorem cusps_42 : cuspCheck 42 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.30, Table A.36, Table A.46, Table A.57, Table A.64, Table
--   A.82, Table A.94 — pp. 105–106; p. 108; pp. 111–112; p. 116; p. 119; p. 127; pp. 132–133.
--   The cusp table of Γ₁(48) (cusps and widths) is correct, checked by the kernel.
theorem cusps_48 : cuspCheck 48 = true := by decide +kernel

end APT.Analytic.Kernel
