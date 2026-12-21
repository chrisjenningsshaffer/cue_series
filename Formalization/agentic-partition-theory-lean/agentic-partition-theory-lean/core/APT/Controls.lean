/-
  Negative controls: the same checks reject wrong data.  These guard against the
  certificates being vacuous.
-/
import APT.Sec2.Hauptmoduln
import APT.Sec4.Spt

namespace APT.Controls
open Sec2 Sec4

-- Paper: Theorem 2.1 — p. 1, lines 43–49.
--   Negative control: Theorem 2.1 with -6v² changed to -5v² fails the check, so the check is not
--   vacuous.
/-- Theorem 2.1 with one coefficient changed (`-6v²` ↦ `-5v²`) is rejected. -/
example : (ModId.mk 14 t7 (t7.dilate 2)
    (U^3*(V-1)^2 + U^2*(-5*V^2+6*V-1) - U*V*(V^2-6*V+3) - V)).certificate 5 10 = false := by
  native_decide

-- Paper: Table A.1 ("order at most 6 + 1 - 2 = 5") — p. 104, lines 14718–14730.
--   Negative control: a wrong valence bound (4 instead of 5) is rejected.
/-- A wrong stated valence bound is rejected. -/
example : T2_1.certificate 4 10 = false := by native_decide

-- Paper: Table A.3 / proof of Theorem 2.3 (34 monomials) — p. 2, lines 97–105.
--   Negative control: a wrong monomial count (33 instead of 34) is rejected.
/-- A wrong stated monomial count is rejected. -/
example : T2_3.certificate 197 33 = false := by native_decide

-- Paper: t of Section 2.1 (q^-1 in front) — p. 1, lines 23–30.
--   Negative control: t without its q^-1 is not an admissible function.
/-- A function with the wrong power of `q` in front is not admissible. -/
example : (GEQ.mk 0 [br 7 2 2, br 7 3 1, br 7 1 (-3)]).admissible 7 = false := by native_decide

-- Paper: η(τ) = q^{1/24}(q;q)∞ (Section 3 intro) — p. 33, lines 4005–4012.
--   Negative control: η(τ) alone has weight 1/2 and is rejected.
/-- `η(τ)` alone (weight 1/2) is not admissible. -/
example : (GEQ.mk 0 [J 1 1]).admissible 7 = false := by native_decide

-- Paper: Φ₅ in Theorem 4.12 (text reads "54", meaning 5⁴) — p. 54, lines 6860–6881.
--   Negative control: the literal reading -5 + 54X of the extracted text is false; -5 + 5⁴X is
--   what Theorem 4.12 means.
/-- The literal reading `Φ₅(X) = -5 + 54X` of the extracted text is false;
`-5 + 5⁴X` (used in `theorem_4_12`) is right. -/
example : (garvanLHS 5 4 10 == PS.mul (PS.mul (Eell 5 10) (Jpow 5 (-1) 10) 10)
    (evalPoly [-5, 54] (Xell 5 10) 10) 10) = false := by native_decide

end APT.Controls
