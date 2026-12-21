/-
  APTMathlib.Defs — the objects of the paper as genuine Mathlib objects.

  * `GEQ.toFun f : ℍ → ℂ` is the eta quotient itself, `q^shift ∏_{m≥1} (1 - q^m)^{e(m)}`
    with `q = e^{2πiτ}`, an infinite product (`∏'`) of functions on the upper half-plane.
  * `ModId.evalFun d : ℍ → ℂ` is `τ ↦ P(u(τ), v(τ))`.
  * `OB G r` says `G = O(q^r)` as `Im τ → ∞` (Mathlib's `IsBoundedAtImInfty`).
  * `OrdGe F γ h m` says `F` has order `≥ m` at the cusp `γ∞`, measured in the local
    parameter `q_h = e^{2πiτ/h}`: `F(γτ) = O(q^{m/h})`.
  * `IsModFun N F`: `F` is holomorphic on `ℍ` (`MDifferentiable`) and invariant under
    Mathlib's `CongruenceSubgroup.Gamma1 N`.
  * `SameCusp`, `IsWidth`, `IsCuspSystem`: cusps of Γ₁(N) and their widths, defined
    directly from the action of `SL(2, ℤ)` on `ℍ`.
-/
import Mathlib.NumberTheory.ModularForms.CongruenceSubgroups
import Mathlib.Analysis.Complex.UpperHalfPlane.Manifold
import Mathlib.Analysis.Complex.UpperHalfPlane.FunctionsBoundedAtInfty
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Data.Int.GCD
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import APT.Valence

open UpperHalfPlane Complex CongruenceSubgroup
open scoped MatrixGroups Manifold Real

noncomputable section

namespace APT.Analytic

-- Paper: "Let q = e^{2πiτ} with τ in the upper half-plane" — p. 1, lines 23–24.
--   q^r = e^{2πirτ} on Mathlib's upper half-plane ℍ.
/-- `q^r = e^{2πi r τ}` for real `r`. -/
def qpow (r : ℝ) (τ : ℍ) : ℂ := cexp (2 * Real.pi * Complex.I * r * (τ : ℂ))

-- Paper: "order at most B at ∞" / "has order ... at ∞" — p. 1, lines 50–57.
--   G = O(q^r) as Im τ → ∞: the meaning of "order at least r at ∞".
/-- `G = O(q^r)` as `Im τ → ∞`. -/
def OB (G : ℍ → ℂ) (r : ℝ) : Prop := IsBoundedAtImInfty (fun τ => G τ * qpow (-r) τ)

-- Paper: the orders at cusps in the Appendix A tables — p. 104, lines 14703–14713; p. 104, lines
--   14718–14730.
--   Order at least m at the cusp γ∞ in the local parameter q_h.
/-- `F` has order at least `m` at the cusp `γ∞`, in the local parameter `q_h`. -/
def OrdGe (F : ℍ → ℂ) (γ : SL(2, ℤ)) (h : ℕ) (m : ℤ) : Prop :=
  OB (fun τ => F (γ • τ)) ((m : ℝ) / h)

-- Paper: "is a modular function on Γ₁(14)" (proof of Theorem 2.1) — p. 1, lines 50–57.
--   Holomorphic on ℍ and invariant under Mathlib's Γ₁(N).
/-- `F` is a modular function on Γ₁(N), holomorphic on `ℍ`. -/
def IsModFun (N : ℕ) (F : ℍ → ℂ) : Prop :=
  MDifferentiable 𝓘(ℂ) 𝓘(ℂ) F ∧ ∀ γ ∈ Gamma1 N, ∀ τ : ℍ, F (γ • τ) = F τ

end APT.Analytic

namespace APT

open Analytic

-- Paper: the functions t, x, y as functions of τ (e.g. t(τ) in Section 2.1) — p. 1, lines 23–30;
--   p. 1, lines 16–17.
--   The eta quotient as an actual function on ℍ: q^shift ∏(1 - q^m)^{e(m)}.
/-- The eta quotient as a function on `ℍ`: `q^shift ∏_{m ≥ 1} (1 - q^m)^{e(m)}`. -/
def GEQ.toFun (f : GEQ) (τ : ℍ) : ℂ :=
  qpow f.shift τ * ∏' m : ℕ, (1 - qpow 1 τ ^ (m + 1)) ^ f.expo (m + 1)

-- Paper: P(u, v) — p. 1, lines 43–49.
--   P(x, y) at complex numbers.
/-- `P(x, y)` for complex `x, y`. -/
def Poly2.evalC (p : Poly2) (x y : ℂ) : ℂ :=
  (p.terms.map fun t => (t.2 : ℂ) * x ^ t.1.1 * y ^ t.1.2).sum

-- Paper: τ ↦ P(u(τ), v(τ)), the left side of each identity — p. 1, lines 43–49.
--   The function whose vanishing each theorem asserts.
/-- `τ ↦ P(u(τ), v(τ))`. -/
def ModId.evalFun (d : ModId) (τ : ℍ) : ℂ := d.P.evalC (d.u.toFun τ) (d.v.toFun τ)

-- Paper: Robins' criterion [125, Theorem 3] — p. 59, lines 7625–7630.
--   Robins' hypotheses as checkable conditions on the data.
/-- Robins' hypotheses, as checkable conditions on the data: every `δ` divides `N`, weight
`0`, the written power of `q` is the forced one (Robins' condition (i)), and the order at
the cusp `0` is integral (Robins' condition (ii)). -/
def robinsOK (N : ℕ) (f : GEQ) : Bool :=
  f.levelOk N && f.weight2 == 0 && f.wellShifted N && f.ordNum N 0 1 % 24 == 0

end APT

namespace APT.Analytic

-- Paper: cusps of Γ₁(N) (Appendix A) — p. 104, lines 14703–14713.
--   Two cusps γ∞, γ'∞ are Γ₁(N)-equivalent.
/-- `γ∞` and `γ'∞` are Γ₁(N)-equivalent: some `g ∈ Γ₁(N)` maps the first column of `γ`
to `±` that of `γ'`. -/
def SameCusp (N : ℕ) (γ γ' : SL(2, ℤ)) : Prop :=
  ∃ g ∈ Gamma1 N, ∃ s : ℤ, (s = 1 ∨ s = -1) ∧
    (g * γ) 0 0 = s * γ' 0 0 ∧ (g * γ) 1 0 = s * γ' 1 0

-- Paper: cusp widths (Appendix A) — p. 104, lines 14703–14713.
--   ±γT^hγ^{-1} ∈ Γ₁(N).
/-- `± γ T^h γ⁻¹ ∈ Γ₁(N)` for one sign `s = ±1`, i.e. (`Gamma1_mem`) its diagonal entries
are `≡ s` and its lower-left entry is `≡ 0 (mod N)`.  Since `-1` acts trivially on `ℍ`,
this says that `γ T^h γ⁻¹` acts on `ℍ` as an element of Γ₁(N). -/
def StabIn (N : ℕ) (γ : SL(2, ℤ)) (h : ℕ) : Prop :=
  ∃ s : ℤ, (s = 1 ∨ s = -1) ∧
    (N : ℤ) ∣ s * (γ * ModularGroup.T ^ (h : ℤ) * γ⁻¹) 0 0 - 1 ∧
    (N : ℤ) ∣ s * (γ * ModularGroup.T ^ (h : ℤ) * γ⁻¹) 1 1 - 1 ∧
    (N : ℤ) ∣ (γ * ModularGroup.T ^ (h : ℤ) * γ⁻¹) 1 0

-- Paper: the "width" row of the Appendix A tables — p. 104, lines 14718–14730.
--   h is the width of γ∞.
/-- `h` is the width of the cusp `γ∞` of Γ₁(N). -/
def IsWidth (N : ℕ) (γ : SL(2, ℤ)) (h : ℕ) : Prop :=
  0 < h ∧ StabIn N γ h ∧ ∀ h' : ℕ, 0 < h' → h' < h → ¬ StabIn N γ h'

-- Paper: a column of an Appendix A table — p. 104, lines 14718–14730.
--   A cusp (as a matrix), its width, and whether it is ∞.
structure CuspEntry where
  γ : SL(2, ℤ)
  h : ℕ
  inf : Bool

-- Paper: the cusp list of an Appendix A table ("12 cusps") — p. 104, lines 14718–14730.
--   L lists every cusp exactly once with its width.
/-- `L` lists every cusp of Γ₁(N) exactly once, with its width, and flags `∞`. -/
def IsCuspSystem (N : ℕ) (L : List CuspEntry) : Prop :=
  (∀ γ : SL(2, ℤ), ∃! i : Fin L.length, SameCusp N (L.get i).γ γ) ∧
  (∀ e ∈ L, IsWidth N e.γ e.h) ∧
  (∀ e ∈ L, e.inf = true ↔ SameCusp N e.γ 1)

-- Paper: cusps a/c — p. 104, lines 14718–14730.
--   A matrix in SL(2, ℤ) with first column (a, c).
/-- A matrix in `SL(2, ℤ)` with first column `(a, c)` (when `gcd(a, c) = 1`). -/
def toSL (a : ℤ) (c : ℕ) : SL(2, ℤ) :=
  if h : a * Int.gcdA a c + (c : ℤ) * Int.gcdB a c = 1 then
    ⟨!![a, -Int.gcdB a c; (c : ℤ), Int.gcdA a c], by
      rw [Matrix.det_fin_two_of]; linear_combination h⟩
  else 1

-- Paper: the cusp list of an Appendix A table — p. 104, lines 14718–14730.
--   The computed cusp table as matrices.
/-- The cusp table of `APT.Cusps`, as matrices. -/
def cuspEntries (N : ℕ) : List CuspEntry :=
  (cuspsGamma1 N).map fun s => ⟨toSL s.a s.c, s.width N, s.isInfty N⟩

-- Paper: cusps a/c — p. 104, lines 14718–14730.
--   The representatives are valid (coprime, c > 0).
/-- the representatives have coprime coordinates and `c > 0` (checkable) -/
def toSLok (N : ℕ) : Bool :=
  (cuspsGamma1 N).all fun s => s.a * Int.gcdA s.a s.c + (s.c : ℤ) * Int.gcdB s.a s.c == 1 && 0 < s.c

-- Paper: cusps a/c — p. 104, lines 14718–14730.
--   Numerator a of the cusp.
/-- the cusp `a/c` read off a matrix, normalized to `c ≥ 0` -/
def cuspA (γ : SL(2, ℤ)) : ℤ := if γ 1 0 < 0 then -γ 0 0 else γ 0 0
-- Paper: cusps a/c — p. 104, lines 14718–14730.
--   Denominator c of the cusp.
def cuspC (γ : SL(2, ℤ)) : ℕ := (γ 1 0).natAbs

end APT.Analytic
