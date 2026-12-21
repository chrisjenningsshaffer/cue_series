import APTMathlib.Kernel.Cusps0
import APTMathlib.Kernel.Cusps1
import APTMathlib.Kernel.Cusps2

set_option maxHeartbeats 0
set_option maxRecDepth 100000

open UpperHalfPlane APT APT.Analytic APT.Analytic.Kernel

namespace APT.Analytic.Kernel

-- Paper: the theta identity in the proof of Theorem 5.5 — p. 59, lines 7607–7620.
--   The theta identity in the proof of Theorem 5.5 on ℍ, with every finite check done by the
--   kernel (no Lean.ofReduceBool).
/-- `APT.Sec5.ThetaId55`, with every finite condition checked by the kernel (`decide +kernel`). -/
theorem theta_identity_5_5 : ∀ τ : ℍ, ModId.evalFun APT.Sec5.ThetaId55 τ = 0 :=
  ModId.vanishes APT.Sec5.ThetaId55 (4) cusps_20 (by decide +kernel)

end APT.Analytic.Kernel
