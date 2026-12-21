import APTMathlib.Kernel.Cusps0
import APTMathlib.Kernel.Cusps1
import APTMathlib.Kernel.Cusps2

set_option maxHeartbeats 0
set_option maxRecDepth 100000

open UpperHalfPlane APT APT.Analytic APT.Analytic.Kernel

namespace APT.Analytic.Kernel

-- Paper: Theorem 2.7 — p. 2, lines 186–205.
--   Theorem 2.7 on ℍ, with every finite check done by the kernel (no Lean.ofReduceBool).
/-- `APT.Sec2.T2_7`, with every finite condition checked by the kernel (`decide +kernel`). -/
theorem theorem_2_7 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_7 τ = 0 :=
  ModId.vanishes APT.Sec2.T2_7 (33) cusps_22 (by decide +kernel)

end APT.Analytic.Kernel
