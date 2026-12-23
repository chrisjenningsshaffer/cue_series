/-
  APTMathlib.Axioms — the axioms, stated in Mathlib's language.

  Mathematical axioms (published theorems; they mention only Mathlib objects and the
  explicit formulas of `APT.Eta`):
    * `robins_criterion` — Robins 1994, Thm 3;
    * `order_formula`    — order of a generalized eta quotient at a cusp
                           (Robins 1994; Yang 2004, Cor. 3; Ligozat);
    * `valence_formula`  — the valence formula for weight-0 modular functions on Γ₁(N),
                           in the form "holomorphic on ℍ ⇒ Σ_cusps ord ≤ 0".

  There are no implementation axioms any more:
    * the former `cusp_table_correct` is the theorem `isCuspSystem_of_check`
      (`APTMathlib.CuspProof`);
    * the former `expand_correct` is the theorem `OB_of_checkL`, resting on
      `Apx_expandL` (`APTMathlib.Expansion`): the list computation `APT.Spec.expandL`
      provably gives the q-expansion of the actual function `τ ↦ P(u(τ), v(τ))`.
-/
import APTMathlib.Defs

open UpperHalfPlane Complex CongruenceSubgroup
open scoped MatrixGroups Manifold Real

namespace APT.Analytic

-- Paper: Robins' criterion [100, Theorem 3], used in every Section 2 proof ("is a modular function
--   on Γ₁(14)"); the technique box "Modular function identities by the valence formula"
--   (Introduction) — p. 60; p. 5; p. 3.
--   Axiom (published theorem): an eta quotient satisfying Robins' conditions is a modular function
--   on Γ₁(N).
/-- **Robins' criterion.** A generalized eta quotient of weight 0 satisfying Robins'
conditions on level `N` is a modular function on Γ₁(N), holomorphic on `ℍ`. -/
axiom robins_criterion (N : ℕ) (hN : 0 < N) (f : GEQ) (hf : robinsOK N f = true) :
    IsModFun N f.toFun

-- Paper: the order formula behind the "ord u", "ord v" rows (Appendix A, η_{δ,g}); the technique
--   box "Modular function identities by the valence formula" (Introduction) — p. 95; pp. 95–96; p.
--   3.
--   Axiom (published theorem): order of an eta quotient at each cusp.
/-- **Order formula.** At the cusp `a/c = γ∞` of width `h`, the eta quotient `f` has
order (in `q_h`) at least `⌊h · Σ (order of each factor) ⌋`, where the factor `⟨g⟩_δ^r`
contributes `r · gcd(c,δ)²/(2δ) · P₂(ag/gcd(c,δ))` and `J_d^r` contributes
`r · gcd(c,d)²/(24d)`; `EtaFactor.ordNum` is `24N` times these. -/
axiom order_formula (N : ℕ) (hN : 0 < N) (f : GEQ) (hf : robinsOK N f = true)
    (γ : SL(2, ℤ)) (h : ℕ) (hh : IsWidth N γ h) :
    OrdGe f.toFun γ h (((h : ℤ) * f.ordNum N (cuspA γ) (cuspC γ)) / (24 * (N : ℤ)))

-- Paper: "By the valence formula, a nonzero P(u, v) would have order at most 5 at ∞" (proof of
--   Theorem 2.1); Appendix A convention; the technique box "Modular function identities by the
--   valence formula" (Introduction) — p. 5; p. 95; p. 3.
--   Axiom (published theorem): the valence formula for weight-0 modular functions on Γ₁(N).
/-- **Valence formula** (weight 0, Γ₁(N)). If `F` is a modular function on Γ₁(N),
holomorphic on `ℍ`, with order `≥ m_s` at every cusp `s ≠ ∞` and order
`≥ -Σ_{s≠∞} m_s + 1` at `∞`, then `F = 0`. -/
axiom valence_formula (N : ℕ) (hN : 0 < N) (F : ℍ → ℂ) (hF : IsModFun N F)
    (L : List CuspEntry) (hL : IsCuspSystem N L) (m : CuspEntry → ℤ)
    (hm : ∀ e ∈ L, e.inf = false → OrdGe F e.γ e.h (m e))
    (hinf : OrdGe F 1 1 (-((L.filter (fun e => !e.inf)).map m).sum + 1)) :
    ∀ τ, F τ = 0

end APT.Analytic
