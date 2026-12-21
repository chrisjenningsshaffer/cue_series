/-
  Negative controls: the same checks reject wrong data.  These guard against the
  certificates being vacuous.
-/
import APT.Sec2.Hauptmoduln
import APT.Sec4.Spt

namespace APT.Controls
open Sec2 Sec4

/-- Theorem 2.1 with one coefficient changed (`-6v²` ↦ `-5v²`) is rejected. -/
example : (ModId.mk 14 t7 (t7.dilate 2)
    (U^3*(V-1)^2 + U^2*(-5*V^2+6*V-1) - U*V*(V^2-6*V+3) - V)).certificate 5 10 = false := by
  native_decide

/-- A wrong stated valence bound is rejected. -/
example : T2_1.certificate 4 10 = false := by native_decide

/-- A wrong stated monomial count is rejected. -/
example : T2_3.certificate 197 33 = false := by native_decide

/-- A function with the wrong power of `q` in front is not admissible. -/
example : (GEQ.mk 0 [br 7 2 2, br 7 3 1, br 7 1 (-3)]).admissible 7 = false := by native_decide

/-- `η(τ)` alone (weight 1/2) is not admissible. -/
example : (GEQ.mk 0 [J 1 1]).admissible 7 = false := by native_decide

/-- The literal reading `Φ₅(X) = -5 + 54X` of the extracted text is false;
`-5 + 5⁴X` (used in `theorem_4_12`) is right. -/
example : (garvanLHS 5 4 10 == PS.mul (PS.mul (Eell 5 10) (Jpow 5 (-1) 10) 10)
    (evalPoly [-5, 54] (Xell 5 10) 10) 10) = false := by native_decide

end APT.Controls
