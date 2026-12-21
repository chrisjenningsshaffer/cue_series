/-
  Cusp tables of Γ₁(N), checked by the kernel (`decide +kernel`), part 1.
-/
import APTMathlib.Main
import APT

set_option maxHeartbeats 0
set_option maxRecDepth 100000

open UpperHalfPlane APT APT.Analytic

namespace APT.Analytic.Kernel

-- Paper: the cusp/width rows of Table A.10 — p. 107, lines 14875–14884.
--   The cusp table of Γ₁(9) (cusps and widths) is correct, checked by the kernel.
theorem cusps_9 : cuspCheck 9 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.1 — p. 104, lines 14718–14730.
--   The cusp table of Γ₁(14) (cusps and widths) is correct, checked by the kernel.
theorem cusps_14 : cuspCheck 14 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.4, Table A.23 — p. 105, lines 14776–14785.
--   The cusp table of Γ₁(18) (cusps and widths) is correct, checked by the kernel.
theorem cusps_18 : cuspCheck 18 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.2, Table A.33, Table A.53 — p. 104, lines 14731–14748.
--   The cusp table of Γ₁(21) (cusps and widths) is correct, checked by the kernel.
theorem cusps_21 : cuspCheck 21 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.31 — pp. 114–115, lines 15216–15232.
--   The cusp table of Γ₁(25) (cusps and widths) is correct, checked by the kernel.
theorem cusps_25 : cuspCheck 25 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.27, Table A.39 — p. 113, lines 15134–15148.
--   The cusp table of Γ₁(28) (cusps and widths) is correct, checked by the kernel.
theorem cusps_28 : cuspCheck 28 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.66, Table A.67 — pp. 128–129, lines 15875–15891.
--   The cusp table of Γ₁(31) (cusps and widths) is correct, checked by the kernel.
theorem cusps_31 : cuspCheck 31 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.16, Table A.17, Table A.42, Table A.50, Table A.59, Table
--   A.84 — p. 109, lines 14962–14974.
--   The cusp table of Γ₁(34) (cusps and widths) is correct, checked by the kernel.
theorem cusps_34 : cuspCheck 34 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.71, Table A.72, Table A.73 — pp. 130–131, lines
--   15961–15984.
--   The cusp table of Γ₁(37) (cusps and widths) is correct, checked by the kernel.
theorem cusps_37 : cuspCheck 37 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.52, Table A.61, Table A.75, Table A.76, Table A.77, Table
--   A.88 — pp. 122–123, lines 15593–15614.
--   The cusp table of Γ₁(40) (cusps and widths) is correct, checked by the kernel.
theorem cusps_40 : cuspCheck 40 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.25, Table A.55, Table A.81, Table A.91 — p. 112, lines
--   15092–15116.
--   The cusp table of Γ₁(44) (cusps and widths) is correct, checked by the kernel.
theorem cusps_44 : cuspCheck 44 = true := by decide +kernel

-- Paper: the cusp/width rows of Table A.47 — p. 121, lines 15510–15534.
--   The cusp table of Γ₁(49) (cusps and widths) is correct, checked by the kernel.
theorem cusps_49 : cuspCheck 49 = true := by decide +kernel

end APT.Analytic.Kernel
