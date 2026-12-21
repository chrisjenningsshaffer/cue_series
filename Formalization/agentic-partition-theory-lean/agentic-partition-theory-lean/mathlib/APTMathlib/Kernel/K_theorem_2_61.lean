import APTMathlib.Kernel.Cusps0
import APTMathlib.Kernel.Cusps1
import APTMathlib.Kernel.Cusps2

set_option maxHeartbeats 0
set_option maxRecDepth 100000

open UpperHalfPlane APT APT.Analytic APT.Analytic.Kernel

namespace APT.Analytic.Kernel

-- Paper: Theorem 2.61 — p. 17, lines 1995–2000.
--   Theorem 2.61 on ℍ, with every finite check done by the kernel (no Lean.ofReduceBool).
/-- `APT.Sec2.T2_61`, with every finite condition checked by the kernel (`decide +kernel`). -/
theorem theorem_2_61 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_61 τ = 0 :=
  ModId.vanishes APT.Sec2.T2_61 (56) cusps_40 (by decide +kernel)

end APT.Analytic.Kernel
