/-
  Cusp tables of Γ₁(N), checked by the kernel (`decide +kernel`), part 1.
-/
import APTMathlib.Main
import APT

set_option maxHeartbeats 0
set_option maxRecDepth 100000

open UpperHalfPlane APT APT.Analytic

namespace APT.Analytic.Kernel

-- Paper: the cusp/width rows of Table A.10 — pp. 98–99.
--   The cusp table of Γ₁(9) (cusps and widths) is correct, checked by the kernel.
theorem cusps_9 : cuspCheck 9 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.1 — pp. 95–96.
--   The cusp table of Γ₁(14) (cusps and widths) is correct, checked by the kernel.
theorem cusps_14 : cuspCheck 14 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.4, Table A.23 — pp. 96–97; pp. 102–103.
--   The cusp table of Γ₁(18) (cusps and widths) is correct, checked by the kernel.
theorem cusps_18 : cuspCheck 18 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.2, Table A.33, Table A.53 — p. 96; pp. 106–107; p. 114.
--   The cusp table of Γ₁(21) (cusps and widths) is correct, checked by the kernel.
theorem cusps_21 : cuspCheck 21 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.31 — p. 106.
--   The cusp table of Γ₁(25) (cusps and widths) is correct, checked by the kernel.
theorem cusps_25 : cuspCheck 25 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.27, Table A.39 — p. 104; p. 109.
--   The cusp table of Γ₁(28) (cusps and widths) is correct, checked by the kernel.
theorem cusps_28 : cuspCheck 28 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.66, Table A.67 — p. 120.
--   The cusp table of Γ₁(31) (cusps and widths) is correct, checked by the kernel.
theorem cusps_31 : cuspCheck 31 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.16, Table A.17, Table A.42, Table A.50, Table A.59, Table
--   A.84 — pp. 100–101; p. 101; p. 110; p. 113; p. 117; p. 128.
--   The cusp table of Γ₁(34) (cusps and widths) is correct, checked by the kernel.
theorem cusps_34 : cuspCheck 34 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.71, Table A.72, Table A.73 — p. 122; pp. 122–123; p. 123.
--   The cusp table of Γ₁(37) (cusps and widths) is correct, checked by the kernel.
theorem cusps_37 : cuspCheck 37 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.52, Table A.61, Table A.75, Table A.76, Table A.77, Table
--   A.88 — p. 114; pp. 117–118; pp. 123–124; p. 124; pp. 124–125; pp. 129–130.
--   The cusp table of Γ₁(40) (cusps and widths) is correct, checked by the kernel.
theorem cusps_40 : cuspCheck 40 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.25, Table A.55, Table A.81, Table A.91 — pp. 103–104; p.
--   115; pp. 126–127; pp. 130–131.
--   The cusp table of Γ₁(44) (cusps and widths) is correct, checked by the kernel.
theorem cusps_44 : cuspCheck 44 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.47 — p. 112.
--   The cusp table of Γ₁(49) (cusps and widths) is correct, checked by the kernel.
theorem cusps_49 : cuspCheck 49 = true := by decide +kernel

end APT.Analytic.Kernel
