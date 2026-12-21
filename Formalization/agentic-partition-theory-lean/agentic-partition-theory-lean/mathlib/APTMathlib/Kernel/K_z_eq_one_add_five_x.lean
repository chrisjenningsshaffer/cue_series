import APTMathlib.Kernel.Cusps0
import APTMathlib.Kernel.Cusps1
import APTMathlib.Kernel.Cusps2

set_option maxHeartbeats 0
set_option maxRecDepth 100000

open UpperHalfPlane APT APT.Analytic APT.Analytic.Kernel

namespace APT.Analytic.Kernel

-- Paper: "z = 1 + 5x" (Section 3.1.1) — p. 34, line 4077.
--   "z = 1 + 5x" (Section 3.1.1) on ℍ, with every finite check done by the kernel (no
--   Lean.ofReduceBool).
/-- `APT.Sec3.Z10`, with every finite condition checked by the kernel (`decide +kernel`). -/
theorem z_eq_one_add_five_x : ∀ τ : ℍ, ModId.evalFun APT.Sec3.Z10 τ = 0 :=
  ModId.vanishes APT.Sec3.Z10 (2) cusps_10 (by decide +kernel)

end APT.Analytic.Kernel
