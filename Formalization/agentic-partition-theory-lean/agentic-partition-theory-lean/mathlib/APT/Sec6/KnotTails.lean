/-
  Section 6 of the paper: the tail of the knot 8₅.

      Φ(q) = (q;q)²_∞ Σ_{a,b ≥ 0} q^{a²+a+b²+b} (q)_{a+b} / ((q)_a² (q)_b²).

  Formalized here (no axioms beyond evaluation):
  * the printed expansion of `Φ`, and its q-Chu–Vandermonde form (Section 6.5);
  * the algebra of the saddle point: the critical equations reduce to
    `X³ + X² + X - 1 = 0`, `(1+X)/(1-X) = X⁻²`, `1 - X² = (1-X)²/X²`, the Bloch
    relation `X ∧ (1+X)/(1-X) = 0`, and uniqueness of the real root;
  * the Hessian identities of Proposition 6.6;
  * an enclosure of `X` and of `d₂` (Theorem 6.7), and `d₂ > 0`, which is the input
    of Theorem 6.1.
  The asymptotic expansion (Theorem 6.2), the interval enclosures of
  `V₁, C, d₁,…,d₈`, and the obstruction (Theorems 6.8–6.10, Proposition 6.11) are
  analytic and are not formalized.
-/
import APT.Sec5.Nahm

namespace APT.Sec6
open Poly2

/-! ### The series -/

-- Paper: the tail Φ(q) (Section 6, opening) — p. 69, lines 9332–9334.
--   The double sum Φ(q) of Section 6.
def tail85 (M : Nat) : PS := Id.run do
  let ip := Sec5.invPochs 1 M M
  let pochs : Array PS := (List.range (2 * M + 1)).toArray.map fun n =>
    PS.prodExp (fun m => if m ≤ n then 1 else 0) M
  let mut acc := PS.zero M
  for a in [0:M] do
    for b in [0:M] do
      let e := a * a + a + b * b + b
      if e < M then
        let t := Sec5.mulL [pochs[a + b]!, ip[a]!, ip[a]!, ip[b]!, ip[b]!] M
        acc := PS.add acc (PS.shiftUp t e M) M
  return PS.mul acc (PS.mul (eulerJ M) (eulerJ M) M) M

-- Paper: "= 1 - 2q + q² - 2q⁴ + 3q⁵ - 3q⁸ + q⁹ + ..." — p. 69, lines 9332–9334.
--   Checks the printed expansion of Φ.
/-- `Φ(q) = 1 - 2q + q² - 2q⁴ + 3q⁵ - 3q⁸ + q⁹ + ⋯` -/
theorem tail85_expansion : (tail85 10).toList = [1, -2, 1, 0, -2, 3, 0, 0, -3, 1] := by
  native_decide

-- Paper: the q-Chu–Vandermonde step (Section 6) — p. 75, lines 10252–10255.
--   Checks the triple-sum form of Φ/(q;q)∞² through q^39.
/-- The q-Chu–Vandermonde form
`Φ/(q;q)²_∞ = Σ_{r,s,c} q^{(r+c)²+(r+c)+(s+c)²+(s+c)+rs}/((q)_r (q)_s (q)_c²)`,
verified through `q^59`. -/
theorem chu_vandermonde_form :
    (let M := 60
     let ip := Sec5.invPochs 1 M M
     let lhs := PS.mul (tail85 M) (PS.inv (PS.mul (eulerJ M) (eulerJ M) M) M) M
     let rhs := Id.run do
       let mut acc := PS.zero M
       for r in [0:M] do
         for s in [0:M] do
           for c in [0:M] do
             let e := (r + c) * (r + c) + (r + c) + (s + c) * (s + c) + (s + c) + r * s
             if e < M then
               acc := PS.add acc (PS.shiftUp (Sec5.mulL [ip[r]!, ip[s]!, ip[c]!, ip[c]!] M) e M) M
       return acc
     lhs == rhs) = true := by native_decide

/-! ### The saddle point (polynomial identities in `X`) -/

-- Paper: X = 0.5436... (Section 6.4), root of X³ + X² + X - 1 — p. 72, line 10031.
--   The minimal polynomial of X.
/-- the minimal polynomial `X³ + X² + X - 1` -/
def minpoly : Poly2 := X^3 + X^2 + X - 1

-- Paper: the critical equation (Section 6.4) — p. 72, lines 10018–10021.
--   Proves x²(1 + x) = 1 - x is minpoly(x) = 0.
/-- the critical equation `x²(1+x) = 1 - x` is `minpoly(x) = 0` -/
theorem critical_eq : X^2*(1+X) - (1-X) = minpoly := by decide

-- Paper: "The critical equation gives 1 - X² = (1 - X)²/X²" — p. 73, line 10087.
--   Proves that relation, cleared of denominators.
/-- `1 - X² = (1-X)²/X²`, cleared: `(1-X²)X² - (1-X)² = (1-X)·minpoly` -/
theorem one_sub_sq : (1 - X^2)*X^2 - (1-X)^2 = (1-X)*minpoly := by decide

-- Paper: Section 6.5, the Bloch element ξ = [X²] - 4[X] — p. 75, lines 10238–10285.
--   Proves (1 + X)/(1 - X) = X^{-2}, cleared.
/-- `(1+X)/(1-X) = X⁻²`, cleared: `(1+X)X² - (1-X) = minpoly`.  Hence in `∧²E^×`,
`X² ∧ (1-X²) - 4 X ∧ (1-X) = 2X ∧ (1+X)/(1-X) = 2X ∧ X⁻² = 0`: the element
`[X²] - 4[X]` lies in the Bloch group. -/
theorem bloch_relation : (1+X)*X^2 - (1-X) = minpoly := by decide

-- Paper: uniqueness of the real root (Section 6.4) — p. 72, line 10031.
--   Proves minpoly is strictly increasing on ℝ.
/-- `3·minpoly' = (3X+1)² + 2 > 0`: `minpoly` is strictly increasing, so it has one real root. -/
theorem derivative_pos : 3*(3*X^2 + 2*X + 1) = (3*X+1)^2 + 2 := by decide

-- Paper: X = 0.5436... — p. 72, line 10031.
--   b³ minpoly(a/b), for the rational enclosure.
/-- `b³·minpoly(a/b)` -/
def minpolyHom (a b : Int) : Int := a^3 + a^2*b + a*b^2 - b^3

-- Paper: "X = 0.543689012692..." — p. 72, line 10031.
--   Proves 0.543689012692 < X < 0.543689012693.
/-- `0.543689012692 < X < 0.543689012693` -/
theorem X_enclosure :
    minpolyHom 543689012692 (10^12) < 0 ∧ 0 < minpolyHom 543689012693 (10^12) := by decide

-- Paper: d₂ in Theorem 6.7 — p. 73, lines 10038–10077.
--   Encloses d₂ = 6309/85184 + ... using the enclosure of X.
/-- `d₂ = 6309/85184 + 2575/42592·X + 3819/85184·X²` (Theorem 6.7); with
`X ∈ (a/10¹², (a+1)/10¹²)`, `85184·d₂ = 6309 + 5150X + 3819X²` is enclosed below, so
`0.120185553 < d₂ < 0.120185554`.  In particular `d₂ > 0`. -/
theorem d2_enclosure :
    let a : Int := 543689012692
    let s : Int := 10^12
    -- 85184·d₂·s² at the two ends of the enclosure of X (d₂ is increasing in X > 0)
    let lo := 6309 * s^2 + 5150 * a * s + 3819 * a^2
    let hi := 6309 * s^2 + 5150 * (a+1) * s + 3819 * (a+1)^2
    120185553 * 85184 * s^2 < lo * 10^9 ∧ hi * 10^9 < 120185554 * 85184 * s^2 := by decide

/-! ### Proposition 6.6: the Hessian of `Q = -2Li₂(x) - 2Li₂(y) + Li₂(xy)` -/

-- Paper: the Hessian in Section 6.4 — p. 72, lines 9986–9991.
--   Proves an entry identity of the Hessian.
/-- with `a = 2x/(1-x)`, `c = xy/(1-xy)`: `c - a = x(y + xy - 2)/((1-x)(1-xy))` -/
theorem hessian_entry : X*Y*(1-X) - 2*X*(1-X*Y) = X*(Y + X*Y - 2) := by decide

-- Paper: the Hessian in Section 6.4 — p. 72, lines 9986–9991.
--   Proves the determinant identity of the Hessian.
/-- with also `b = 2y/(1-y)`: `ab - c(a+b) = ab(2-x-y)/(2-2xy)`, multiplied by
`(1-x)(1-y)(1-xy)` -/
theorem hessian_det :
    4*X*Y*(1 - X*Y) - X*Y*(2*X*(1-Y) + 2*Y*(1-X)) = 2*X*Y*(2 - X - Y) := by decide

end APT.Sec6
