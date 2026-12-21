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

/-- An identity `P(u, v) = 0` between two eta quotients, to be proved on Γ₁(level). -/
structure ModId where
  level : Nat
  u : GEQ
  v : GEQ
  P : Poly2
  deriving Inhabited

namespace ModId

def monos (d : ModId) : List ((Nat × Nat) × Int) := d.P.terms

/-- order of the monomial `u^i v^j` at a cusp -/
def monoOrd (d : ModId) (s : Cusp) (ij : Nat × Nat) : Int :=
  ij.1 * ordAt d.level s d.u + ij.2 * ordAt d.level s d.v

/-- least order of the monomials at a cusp -/
def minOrd (d : ModId) (s : Cusp) : Int :=
  match d.monos with
  | [] => 0
  | t :: ts => ts.foldl (fun m t' => min m (d.monoOrd s t'.1)) (d.monoOrd s t.1)

/-- `B = - Σ_{s ≠ ∞} min ord_s` -/
def valenceBound (d : ModId) : Int :=
  - (cuspsGamma1 d.level).foldl
      (fun t s => if s.isInfty d.level then t else t + d.minOrd s) 0

/-- lowest power of `q` that can occur in `P(u, v)` -/
def lowest (d : ModId) : Int :=
  match d.monos with
  | [] => 0
  | t :: ts => ts.foldl (fun m t' => min m (t'.1.1 * d.u.shift + t'.1.2 * d.v.shift))
                (t.1.1 * d.u.shift + t.1.2 * d.v.shift)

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

/-- the exact coefficient of `q^n` in `P(u, v)` -/
def qcoeff (d : ModId) (n : Int) : Int :=
  if n < d.lowest then 0 else (d.expand (n + 1)).getD (n - d.lowest).toNat 0

/-- the q-expansion vanishes through `q^B` -/
def checkThrough (d : ModId) (B : Int) : Bool := (d.expand (B + 1)).all (· == 0)

/-- all side conditions of the valence argument -/
def admissible (d : ModId) : Bool :=
  d.u.admissible d.level && d.v.admissible d.level

end ModId

/-- **Axiom (valence principle on Γ₁(N)).**  Packages Robins' criterion, the order
formula for generalized eta functions at the cusps, and the valence formula; see the
module docstring.  If both building blocks pass the computable admissibility test and
the q-expansion of `P(u,v)` vanishes through the computed valence bound, then every
coefficient of `P(u,v)` vanishes. -/
axiom valence_principle (d : ModId) :
    d.admissible = true → d.checkThrough d.valenceBound = true →
    ∀ n : Int, d.qcoeff n = 0

/-- Convenience: the full certificate as one boolean, for `native_decide`. -/
def ModId.certificate (d : ModId) (statedBound : Int) (statedMonos : Nat) : Bool :=
  d.admissible && d.valenceBound == statedBound && d.P.terms.length == statedMonos &&
  d.checkThrough d.valenceBound

theorem ModId.of_certificate (d : ModId) (B : Int) (m : Nat)
    (h : d.certificate B m = true) : ∀ n : Int, d.qcoeff n = 0 := by
  unfold ModId.certificate at h
  simp only [Bool.and_eq_true] at h
  exact valence_principle d h.1.1.1 h.2

end APT

namespace APT

/-- Certificate when the paper does not print the valence bound. -/
def ModId.certificateAuto (d : ModId) (statedMonos : Nat) : Bool :=
  d.admissible && d.P.terms.length == statedMonos && d.checkThrough d.valenceBound

theorem ModId.of_certificateAuto (d : ModId) (m : Nat)
    (h : d.certificateAuto m = true) : ∀ n : Int, d.qcoeff n = 0 := by
  unfold ModId.certificateAuto at h
  simp only [Bool.and_eq_true] at h
  exact valence_principle d h.1.1 h.2

end APT
