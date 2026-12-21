import APTMathlib.Kernel.Cusps0
import APTMathlib.Kernel.Cusps1
import APTMathlib.Kernel.Cusps2

set_option maxHeartbeats 0
set_option maxRecDepth 100000

open UpperHalfPlane APT APT.Analytic APT.Analytic.Kernel

namespace APT.Analytic.Kernel

-- Paper: Theorem 2.34 — p. 10, lines 1059–1065.
--   Theorem 2.34 on ℍ, with every finite check done by the kernel (no Lean.ofReduceBool).
/-- `APT.Sec2.T2_34`, with every finite condition checked by the kernel (`decide +kernel`). -/
theorem theorem_2_34 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_34 τ = 0 :=
  ModId.vanishes APT.Sec2.T2_34 (41) cusps_42 (by decide +kernel)

end APT.Analytic.Kernel
