import APTMathlib.Kernel.Cusps0
import APTMathlib.Kernel.Cusps1
import APTMathlib.Kernel.Cusps2

set_option maxHeartbeats 0
set_option maxRecDepth 100000

open UpperHalfPlane APT APT.Analytic APT.Analytic.Kernel

namespace APT.Analytic.Kernel

-- Paper: Theorem 2.40 — p. 12, lines 1243–1251.
--   Theorem 2.40 on ℍ, with every finite check done by the kernel (no Lean.ofReduceBool).
/-- `APT.Sec2.T2_40`, with every finite condition checked by the kernel (`decide +kernel`). -/
theorem theorem_2_40 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_40 τ = 0 :=
  ModId.vanishes APT.Sec2.T2_40 (27) cusps_30 (by decide +kernel)

end APT.Analytic.Kernel
