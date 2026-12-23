/-
  APTMathlib.Main — the analytic theorem: a certified `ModId` vanishes identically
  as a function on the upper half-plane.
-/
import APTMathlib.Axioms
import APTMathlib.Lemmas
import APTMathlib.CuspProof
import APTMathlib.Expansion

open UpperHalfPlane Complex CongruenceSubgroup
open scoped MatrixGroups Manifold Real

noncomputable section

namespace APT.Analytic

-- Paper: the checks made in each Section 2 proof — p. 5; pp. 95–96.
--   All checkable side conditions of the analytic theorem.
/-- all checkable side conditions for the analytic version -/
def analyticOK (d : ModId) : Bool :=
  robinsOK d.level d.u && robinsOK d.level d.v && cuspCheck d.level && 0 < d.level &&
    APT.Spec.checkL d d.valenceBound

-- Paper: the "ord P(u, v) ≥" row of the Appendix A tables — p. 95.
--   Per-cusp lower bound fed to the valence formula.
/-- the per-cusp lower bound fed to the valence formula -/
def mOf (d : ModId) (e : CuspEntry) : ℤ := d.minOrd ⟨cuspA e.γ, cuspC e.γ⟩

-- Paper: the Appendix A tables — p. 95.
--   The data of each table entry (order bounds at each cusp).
theorem entry_data {N : ℕ} (hsl : toSLok N = true) {s : Cusp} (hs : s ∈ cuspsGamma1 N) :
    cuspA (toSL s.a s.c) = s.a ∧ cuspC (toSL s.a s.c) = s.c := by
  unfold toSLok at hsl
  rw [List.all_eq_true] at hsl
  have h := hsl s hs
  simp only [Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at h
  obtain ⟨h1, h2⟩ := toSL_apply s.a s.c h.1
  unfold cuspA cuspC
  rw [h1, h2]
  constructor
  · simp
  · simp

-- Paper: the valence bound of Appendix A — p. 95.
--   The computed valence bound equals minus the sum of the lower bounds over cusps ≠ ∞.
/-- the valence bound computed by `APT.Valence` is `-Σ_{s≠∞} mOf` over the entries -/
theorem foldl_eq_sum (d : ModId) {N : ℕ} (hsl : toSLok N = true) (l : List Cusp)
    (hl : ∀ s ∈ l, s ∈ cuspsGamma1 N) (acc : ℤ) :
    l.foldl (fun t s => if s.isInfty N then t else t + d.minOrd s) acc =
      acc + (((l.map fun s => (⟨toSL s.a s.c, s.width N, s.isInfty N⟩ : CuspEntry)).filter
        (fun e => !e.inf)).map (mOf d)).sum := by
  induction l generalizing acc with
  | nil => simp
  | cons s l ih =>
    simp only [List.foldl_cons, List.map_cons]
    rw [ih (fun s' hs' => hl s' (by simp [hs']))]
    have hd := entry_data hsl (hl s (by simp))
    have hm : mOf d ⟨toSL s.a s.c, s.width N, s.isInfty N⟩ = d.minOrd s := by
      unfold mOf; simp only [hd.1, hd.2]
    by_cases hi : s.isInfty N = true
    · simp [hi]
    · have hm' : mOf d ⟨toSL s.a s.c, s.width N, false⟩ = d.minOrd s := by
        unfold mOf; simp only [hd.1, hd.2]
      simp only [hi, List.filter_cons]
      simp [hm']
      ring

-- Paper: the proof of each theorem of Section 2 (written out for Theorem 2.1); the technique box
--   "Modular function identities by the valence formula" (Introduction) — p. 5; p. 4; p. 3.
--   Main theorem: the paper's valence argument, from the three axioms, giving P(u(τ), v(τ)) = 0
--   for all τ.
/-- **Main theorem.** If `d` passes the computational certificate of `APT.Valence`
and the side conditions `analyticOK`, then `P(u(τ), v(τ)) = 0` for every `τ ∈ ℍ`. -/
theorem ModId.vanishes_of_analyticOK (d : ModId) (ha : analyticOK d = true) :
    ∀ τ : ℍ, d.evalFun τ = 0 := by
  unfold analyticOK at ha
  simp only [Bool.and_eq_true, decide_eq_true_eq] at ha
  obtain ⟨⟨⟨⟨hru, hrv⟩, hcc⟩, hN⟩, hspec⟩ := ha
  have hsl : toSLok d.level = true := by
    unfold cuspCheck at hcc; simp only [Bool.and_eq_true] at hcc; exact hcc.1.1.1.1
  set N := d.level with hNdef
  have hu := robins_criterion N hN d.u hru
  have hv := robins_criterion N hN d.v hrv
  have hF : IsModFun N d.evalFun := IsModFun.poly hu hv d.P
  have hL := isCuspSystem_of_check N hN hcc
  apply valence_formula N hN d.evalFun hF (cuspEntries N) hL (mOf d)
  · -- the cusps other than ∞
    intro e he _
    unfold cuspEntries at he
    obtain ⟨s, hs, rfl⟩ := List.mem_map.mp he
    have hw := hL.2.1 _ he
    have hd := entry_data hsl hs
    have ou := order_formula N hN d.u hru _ _ hw
    have ov := order_formula N hN d.v hrv _ _ hw
    simp only [hd.1, hd.2] at ou ov
    unfold OrdGe at ou ov ⊢
    have hpoly := OB_poly d.P _ _ (s.width N) hw.1 ou ov (d.minOrd s) (by
      intro t ht
      have := minOrd_le d s t ht
      unfold ModId.monoOrd ordAt ordNumAt at this
      exact this)
    unfold mOf
    simp only [hd.1, hd.2]
    exact hpoly
  · -- the cusp ∞
    have hexp := OB_of_checkL d d.valenceBound hspec
    unfold OrdGe
    simp only [one_smul, Nat.cast_one, div_one]
    have hsum := foldl_eq_sum d hsl (cuspsGamma1 N) (fun s hs => hs) 0
    unfold ModId.valenceBound at hexp
    rw [hsum] at hexp
    simp only [zero_add] at hexp
    unfold cuspEntries
    push_cast at hexp ⊢
    exact hexp

-- Paper: as above — p. 5.
--   Main theorem in the form used with native_decide.
/-- the version used with `native_decide` (the certificate is no longer needed by the proof) -/
theorem ModId.vanishes_analytic (d : ModId) (B : ℤ) (mm : ℕ)
    (_hc : d.certificate B mm = true) (ha : analyticOK d = true) :
    ∀ τ : ℍ, d.evalFun τ = 0 :=
  ModId.vanishes_of_analyticOK d ha

-- Paper: the checks made in each Section 2 proof (bound and expansion) — p. 5; pp. 95–96.
--   The checks other than the cusp table, with the bound passed as a literal.
/-- the conditions other than the cusp table (which is checked once per level) -/
def identityOK (d : ModId) (B : ℤ) : Bool :=
  robinsOK d.level d.u && robinsOK d.level d.v && 0 < d.level && d.valenceBound == B &&
    APT.Spec.checkL d B

-- Paper: as above; the technique box "Modular function identities by the valence formula"
--   (Introduction) — p. 5; p. 3.
--   Main theorem in the form used with decide +kernel (no Lean.ofReduceBool).
/-- **Main theorem, kernel form.** Both hypotheses are closed by `decide +kernel`, so
no `Lean.ofReduceBool` is involved. -/
theorem ModId.vanishes (d : ModId) (B : ℤ) (hcc : cuspCheck d.level = true)
    (hd : identityOK d B = true) : ∀ τ : ℍ, d.evalFun τ = 0 := by
  apply ModId.vanishes_of_analyticOK
  unfold identityOK at hd
  unfold analyticOK
  simp only [Bool.and_eq_true, beq_iff_eq] at hd ⊢
  obtain ⟨⟨⟨⟨h1, h2⟩, h3⟩, h4⟩, h5⟩ := hd
  subst h4
  exact ⟨⟨⟨⟨h1, h2⟩, hcc⟩, h3⟩, h5⟩

end APT.Analytic
