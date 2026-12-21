import APTMathlib.Kernel.Cusps0
import APTMathlib.Kernel.Cusps1
import APTMathlib.Kernel.Cusps2

set_option maxHeartbeats 0
set_option maxRecDepth 100000

open UpperHalfPlane APT APT.Analytic APT.Analytic.Kernel

namespace APT.Analytic.Kernel

-- Paper: Theorem 2.9 — p. 3, lines 274–279.
--   Theorem 2.9 on ℍ, with every finite check done by the kernel (no Lean.ofReduceBool).
/-- `APT.Sec2.T2_9`, with every finite condition checked by the kernel (`decide +kernel`). -/
theorem theorem_2_9 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_9 τ = 0 :=
  ModId.vanishes APT.Sec2.T2_9 (2) cusps_7 (by decide +kernel)

end APT.Analytic.Kernel
