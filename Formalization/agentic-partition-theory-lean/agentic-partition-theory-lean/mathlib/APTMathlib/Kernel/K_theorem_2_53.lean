import APTMathlib.Kernel.Cusps0
import APTMathlib.Kernel.Cusps1
import APTMathlib.Kernel.Cusps2

set_option maxHeartbeats 0
set_option maxRecDepth 100000

open UpperHalfPlane APT APT.Analytic APT.Analytic.Kernel

namespace APT.Analytic.Kernel

-- Paper: Theorem 2.53 — p. 15, lines 1673–1682.
--   Theorem 2.53 on ℍ, with every finite check done by the kernel (no Lean.ofReduceBool).
/-- `APT.Sec2.T2_53`, with every finite condition checked by the kernel (`decide +kernel`). -/
theorem theorem_2_53 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_53 τ = 0 :=
  ModId.vanishes APT.Sec2.T2_53 (14) cusps_21 (by decide +kernel)

end APT.Analytic.Kernel
