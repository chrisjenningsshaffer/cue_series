/-
  APT.Valence — identities `P(u, v) = 0` between eta quotients, proved as in the
  paper: every monomial `u^i v^j` is a modular function on Γ₁(N); at each cusp
  `s ≠ ∞` the order of `P(u,v)` is at least the least order of its monomials;
  by the valence formula a nonzero `P(u, v)` has order at most
      B = - Σ_{s ≠ ∞} min_{(i,j)} ord_s(u^i v^j)
  at `∞`; so it suffices that the q-expansion vanishes through `q^B`.

  The q-expansion is computed exactly (see `APT.Series`).  The only
  non-computational input is the axiom `valence_principle` at the end of this
  file, which packages three published theorems:
    (1) Robins' criterion: a generalized eta quotient of weight 0 whose orders at
        `∞` and `0` are integral (Robins' conditions) and all of whose `δ` divide
        `N` is a modular function on Γ₁(N), holomorphic and nonvanishing on ℍ
        [Robins 1994, Thm. 3];
    (2) the order formula for `η_{δ,g}` at a cusp `a/c`
        [Robins 1994; Yang 2004, Cor. 3; Ligozat for ordinary η];
    (3) the valence formula for modular functions on Γ₁(N).
-/
import APT.Poly
import APT.Cusps

namespace APT

-- Paper: an identity P(u, v) = 0 of Section 2 with its group Γ₁(L) — p. 1, lines 6–18; p. 1, lines
--   50–57.
--   The data of one identity: the level L of the group Γ₁(L) the proof runs on, the functions u
--   and v, and P.
/-- An identity `P(u, v) = 0` between two eta quotients, to be proved on Γ₁(level). -/
structure ModId where
  level : Nat
  u : GEQ
  v : GEQ
  P : Poly2
  deriving Inhabited

namespace ModId

-- Paper: the monomials u^i v^j in the proofs — p. 1, lines 50–57.
--   The monomials u^i v^j of P with their coefficients.
def monos (d : ModId) : List ((Nat × Nat) × Int) := d.P.terms

-- Paper: Appendix A: orders of the monomials — p. 104, lines 14704–14708.
--   Order of u^i v^j at a cusp: i·ord u + j·ord v.
/-- order of the monomial `u^i v^j` at a cusp -/
def monoOrd (d : ModId) (s : Cusp) (ij : Nat × Nat) : Int :=
  ij.1 * ordAt d.level s d.u + ij.2 * ordAt d.level s d.v

-- Paper: the "ord P(u, v) ≥" row: "the least order among its monomials" — p. 104, lines
--   14704–14708; p. 104, lines 14718–14730.
--   Lower bound for the order of P(u, v) at a cusp, as in the last row of each Appendix A table.
/-- least order of the monomials at a cusp -/
def minOrd (d : ModId) (s : Cusp) : Int :=
  match d.monos with
  | [] => 0
  | t :: ts => ts.foldl (fun m t' => min m (d.monoOrd s t'.1)) (d.monoOrd s t.1)

-- Paper: the valence bound of Appendix A ("minus the sum of these lower bounds over all cusps
--   other than ∞") — p. 104, lines 14704–14708; p. 104, lines 14718–14730.
--   The valence bound B; e.g. 6 + 1 - 2 = 5 for Theorem 2.1 (Table A.1).
/-- `B = - Σ_{s ≠ ∞} min ord_s` -/
def valenceBound (d : ModId) : Int :=
  - (cuspsGamma1 d.level).foldl
      (fun t s => if s.isInfty d.level then t else t + d.minOrd s) 0

-- Paper: the lower bound at ∞ ("the coefficients of q^-7, ..., q^5 vanish") — p. 104, lines
--   14704–14708; p. 104, lines 14718–14730.
--   Lowest power of q that can occur in P(u, v): the start of the "Required" range.
/-- lowest power of `q` that can occur in `P(u, v)` -/
def lowest (d : ModId) : Int :=
  match d.monos with
  | [] => 0
  | t :: ts => ts.foldl (fun m t' => min m (t'.1.1 * d.u.shift + t'.1.2 * d.v.shift))
                (t.1.1 * d.u.shift + t.1.2 * d.v.shift)

-- Paper: "Every coefficient of its q-expansion through q^5 is 0" (proof of Theorem 2.1) — p. 1,
--   lines 50–57; p. 104, lines 14718–14730.
--   Fast exact computation of the coefficients of P(u, v) from q^lowest up to q^B.
/-- The coefficients of `q^lowest, …, q^(P-1)` of `P(u, v)`, computed exactly. -/
def expand (d : ModId) (P : Int) : PS := Id.run do
  let lo := d.lowest
  let len : Nat := (P - lo).toNat
  if len == 0 then return #[]
  -- the power-series parts of u^i v^j are needed modulo q^(len - offset) ≤ q^len
  let M : Nat := len
  let hu := d.u.series M
  let hv := d.v.series M
  let du := d.P.degX
  let dv := d.P.degY
  -- powers
  let mut pu : Array PS := #[PS.one M]
  for _ in [0:du] do pu := pu.push (PS.mul pu.back! hu M)
  let mut pv : Array PS := #[PS.one M]
  for _ in [0:dv] do pv := pv.push (PS.mul pv.back! hv M)
  let mut acc := PS.zero len
  for t in d.monos do
    let i := t.1.1
    let j := t.1.2
    let off : Nat := ((i * d.u.shift + j * d.v.shift) - lo).toNat
    if off < len then
      let prod := PS.mul pu[i]! pv[j]! (len - off)
      for k in [0:len - off] do
        acc := acc.set! (off + k) (acc[off + k]! + t.2 * prod[k]!)
  return acc

-- Paper: the q-expansion of P(u, v) — p. 1, lines 50–57.
--   Exact coefficient of q^n in P(u, v).
/-- the exact coefficient of `q^n` in `P(u, v)` -/
def qcoeff (d : ModId) (n : Int) : Int :=
  if n < d.lowest then 0 else (d.expand (n + 1)).getD (n - d.lowest).toNat 0

-- Paper: "Every coefficient of its q-expansion through q^5 is 0" — p. 1, lines 50–57; p. 104,
--   lines 14718–14730.
--   The expansion vanishes through q^B.
/-- the q-expansion vanishes through `q^B` -/
def checkThrough (d : ModId) (B : Int) : Bool := (d.expand (B + 1)).all (· == 0)

-- Paper: the first sentence of each proof ("Each of the ten monomials u^i v^j is a modular
--   function on Γ₁(14)") — p. 1, lines 50–57.
--   Checks the side conditions of the valence argument: both functions admissible on Γ₁(L).
/-- all side conditions of the valence argument -/
def admissible (d : ModId) : Bool :=
  d.u.admissible d.level && d.v.admissible d.level

end ModId

-- Paper: the proof scheme stated at the start of Section 2 and written out for Theorem 2.1 — p. 1,
--   lines 6–18; p. 1, lines 50–57.
--   Core-project axiom bundling Robins' criterion, the order formula and the valence formula (the
--   Mathlib layer replaces it by three separate published-theorem axioms).
/-- **Axiom (valence principle on Γ₁(N)).**  Packages Robins' criterion, the order
formula for generalized eta functions at the cusps, and the valence formula; see the
module docstring.  If both building blocks pass the computable admissibility test and
the q-expansion of `P(u,v)` vanishes through the computed valence bound, then every
coefficient of `P(u,v)` vanishes. -/
axiom valence_principle (d : ModId) :
    d.admissible = true → d.checkThrough d.valenceBound = true →
    ∀ n : Int, d.qcoeff n = 0

-- Paper: the proof data of Appendix A (bound and monomial count) — p. 1, lines 50–57; p. 104,
--   lines 14718–14730.
--   One Boolean: admissible, monomial count and valence bound as printed, expansion zero through
--   the bound.
/-- Convenience: the full certificate as one boolean, for `native_decide`. -/
def ModId.certificate (d : ModId) (statedBound : Int) (statedMonos : Nat) : Bool :=
  d.admissible && d.valenceBound == statedBound && d.P.terms.length == statedMonos &&
  d.checkThrough d.valenceBound

-- Paper: the proof of Theorem 2.1 and every other Section 2 proof — p. 1, lines 50–57.
--   The paper's argument: if the certificate holds, every coefficient of P(u, v) vanishes, so P(u,
--   v) = 0.
theorem ModId.of_certificate (d : ModId) (B : Int) (m : Nat)
    (h : d.certificate B m = true) : ∀ n : Int, d.qcoeff n = 0 := by
  unfold ModId.certificate at h
  simp only [Bool.and_eq_true] at h
  exact valence_principle d h.1.1.1 h.2

end APT

namespace APT

-- Paper: identities whose bound the paper does not print (Section 3.1.1) — p. 34, lines 4117–4139.
--   Certificate without a printed bound (the bound is computed).
/-- Certificate when the paper does not print the valence bound. -/
def ModId.certificateAuto (d : ModId) (statedMonos : Nat) : Bool :=
  d.admissible && d.P.terms.length == statedMonos && d.checkThrough d.valenceBound

-- Paper: as for ModId.of_certificate — p. 34, lines 4117–4139.
--   The valence argument for identities without a printed bound.
theorem ModId.of_certificateAuto (d : ModId) (m : Nat)
    (h : d.certificateAuto m = true) : ∀ n : Int, d.qcoeff n = 0 := by
  unfold ModId.certificateAuto at h
  simp only [Bool.and_eq_true] at h
  exact valence_principle d h.1.1 h.2

end APT
