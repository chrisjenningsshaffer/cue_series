/-
  APT.Eta — generalized Dedekind eta quotients (Robins).

  For `0 < g < δ`, the generalized eta function is
      η_{δ,g}(τ) = q^{δ P₂(g/δ)/2} (q^g, q^{δ-g}; q^δ)_∞,   P₂(x) = {x}² - {x} + 1/6,
  which is `q^{…}⟨g⟩_δ` in the paper's notation `⟨a⟩_N = (q^a, q^{N-a}; q^N)_∞`.
  For `g = δ/2` the two Pochhammer symbols coincide and `⟨g⟩_δ` is a square.
  We also allow ordinary factors `η(dτ) = q^{d/24} J_d`, `J_d = (q^d; q^d)_∞`.

  A `GEQ` is a finite product of such factors together with the power of `q`
  that the paper writes in front.  `GEQ.wellShifted` checks that this power is
  exactly the one forced by the eta functions, i.e. that the paper's function is
  a genuine eta quotient "with no extra power of q".
-/
import APT.Series

namespace APT

-- Paper: η_{δ,g} (Appendix A) and the notation ⟨a⟩_N, J_d — p. 1, lines 16–17; p. 104, lines
--   14710–14713.
--   One factor of a generalized eta quotient: `gen δ g r` is ⟨g⟩_δ^r = (q^g, q^{δ-g}; q^δ)∞^r and
--   `plain d r` is J_d^r = (q^d;q^d)∞^r.
inductive EtaFactor where
  /-- `⟨g⟩_δ ^ r`, `0 < g < δ`. -/
  | gen (δ g : Nat) (r : Int)
  /-- `J_d ^ r = (q^d;q^d)_∞ ^ r`. -/
  | plain (d : Nat) (r : Int)
  deriving Repr, DecidableEq, Inhabited

-- Paper: the eta-quotient functions t, x, y, z of Sections 2–5 — p. 1, lines 16–17; p. 104, lines
--   14710–14713.
--   A generalized eta quotient q^shift · ∏ factors, the form in which every function of the paper
--   (t, x_N, x, y, ...) is written.
structure GEQ where
  /-- the power of `q` written in front of the product -/
  shift : Int
  factors : List EtaFactor
  deriving Repr, DecidableEq, Inhabited

namespace EtaFactor

-- Paper: v = t(2τ), t(3τ), t(5τ) — p. 1, lines 43–49.
--   Replaces q by q^k in one factor (⟨g⟩_δ ↦ ⟨kg⟩_{kδ}).
def dilate (k : Nat) : EtaFactor → EtaFactor
  | gen δ g r => gen (k * δ) (k * g) r
  | plain d r => plain (k * d) r

-- Paper: no counterpart in the paper (supporting code).
--   Raises one factor to an integer power. Supports writing the paper's quotients.
def pow (e : Int) : EtaFactor → EtaFactor
  | gen δ g r => gen δ g (e * r)
  | plain d r => plain d (e * r)

-- Paper: the products in the notation paragraph — p. 1, lines 16–17.
--   Exponent of (1 - q^m) contributed by one factor; this is how ⟨g⟩_δ and J_d expand into
--   products of (1 - q^m).
/-- exponent of `(1 - q^m)` contributed by this factor -/
def expo (m : Nat) : EtaFactor → Int
  | gen δ g r =>
    (if m % δ == g % δ then r else 0) + (if m % δ == (δ - g) % δ then r else 0)
  | plain d r => if m % d == 0 then r else 0

-- Paper: the order formula used for the "ord u, ord v" rows of the Appendix A tables — p. 104,
--   lines 14710–14713; p. 104, lines 14718–14730.
--   Order of one factor at a cusp a/c (times 24N), from the generalized eta function
--   q^{δP₂(g/δ)/2}(q^g,q^{δ-g};q^δ)∞; feeds the "ord" rows of the Appendix A tables.
/-- `24 N ×` (q-order at the cusp `a/c` of this factor, before multiplying by the width).
    For `gen δ g r`: `r · gcd(c,δ)²/(2δ) · P₂(a g / gcd(c,δ))`;
    for `plain d r`: `r · gcd(c,d)²/(24 d)`.  (Ligozat; Robins; Yang 2004.) -/
def ordNum (N : Nat) (a : Int) (c : Nat) : EtaFactor → Int
  | gen δ g r =>
    let G := Nat.gcd c δ
    let y : Int := (a * g) % (G : Int)   -- in [0, G)
    2 * r * (6 * y * y - 6 * y * G + G * G) * ((N / δ : Nat) : Int)
  | plain d r =>
    let G := Nat.gcd c d
    r * (G * G : Nat) * ((N / d : Nat) : Int)

-- Paper: Robins' criterion (δ | N) — p. 59, lines 7625–7630.
--   Checks δ | N for one factor, a hypothesis of Robins' criterion.
def levelOk (N : Nat) : EtaFactor → Bool
  | gen δ g _ => δ > 0 && 0 < g && g < δ && N % δ == 0
  | plain d _ => d > 0 && N % d == 0

-- Paper: weight 0 in Robins' criterion — p. 59, lines 7625–7630.
--   Twice the weight of one factor (J_d has weight 1/2, ⟨g⟩_δ weight 0).
/-- weight contribution (times 2) -/
def wt2 : EtaFactor → Int
  | gen _ _ _ => 0
  | plain _ r => r

end EtaFactor

namespace GEQ

-- Paper: v = t(2τ), t(3τ), t(5τ) — p. 1, lines 43–49.
--   The quotient with q replaced by q^k: v = t(kτ) in every "Let u = t(τ) and v = t(kτ)".
def dilate (k : Nat) (f : GEQ) : GEQ := ⟨f.shift * k, f.factors.map (EtaFactor.dilate k)⟩
-- Paper: no counterpart in the paper (supporting code).
--   Product of two eta quotients. Supports writing the paper's quotients.
def mul (f g : GEQ) : GEQ := ⟨f.shift + g.shift, f.factors ++ g.factors⟩
-- Paper: no counterpart in the paper (supporting code).
--   Integer power of an eta quotient. Supports writing the paper's quotients.
def pow (f : GEQ) (e : Int) : GEQ := ⟨f.shift * e, f.factors.map (EtaFactor.pow e)⟩
-- Paper: no counterpart in the paper (supporting code).
--   Reciprocal of an eta quotient. Supports writing the paper's quotients.
def inv (f : GEQ) : GEQ := f.pow (-1)

-- Paper: no counterpart in the paper (supporting code).
--   Notation instance (*) for eta quotients.
instance : Mul GEQ := ⟨mul⟩

-- Paper: the products in the notation paragraph — p. 1, lines 16–17.
--   Total exponent of (1 - q^m) in the product part of the quotient.
def expo (f : GEQ) (m : Nat) : Int := f.factors.foldl (fun s x => s + x.expo m) 0

-- Paper: the printed q-expansions (e.g. of t in Section 2.1) — p. 1, line 41.
--   The product part ∏(1 - q^m)^{e(m)} modulo q^M; with the shift it gives the printed expansions.
/-- The product part `∏ (1 - q^m)^{e(m)}` modulo `q^M`. -/
def series (f : GEQ) (M : Nat) : PS := PS.prodExp f.expo M

-- Paper: the order formula (Appendix A tables, "ord u") — p. 104, lines 14710–14713; p. 104, lines
--   14718–14730.
--   Order of the quotient at the cusp a/c (times 24N, before the width), summed over factors.
/-- `24N ×` the q-order at `a/c` (no width). -/
def ordNum (N : Nat) (a : Int) (c : Nat) (f : GEQ) : Int :=
  f.factors.foldl (fun s x => s + x.ordNum N a c) 0

-- Paper: the power of q in front, e.g. q^-1 in t of Section 2.1 — p. 1, lines 23–30; p. 104, lines
--   14710–14713.
--   The power of q forced by the eta functions (order at ∞); the written q-power must equal it.
/-- The q-power forced by the eta functions, as a fraction `num / (24 N)`. -/
def shiftNum (N : Nat) (f : GEQ) : Int := f.ordNum N 1 N

-- Paper: Robins' criterion (δ | N) — p. 59, lines 7625–7630.
--   All δ divide N: hypothesis of Robins' criterion.
def levelOk (N : Nat) (f : GEQ) : Bool := f.factors.all (·.levelOk N)
-- Paper: weight 0 in Robins' criterion — p. 59, lines 7625–7630.
--   Twice the weight of the quotient; must be 0 for a modular function.
def weight2 (f : GEQ) : Int := f.factors.foldl (fun s x => s + x.wt2) 0

-- Paper: the q-power in front of each function — p. 1, lines 23–30.
--   Checks that the written power of q (q^-1 for t in Section 2.1) is the one the eta functions
--   force.
/-- the written power of `q` is the forced one -/
def wellShifted (N : Nat) (f : GEQ) : Bool := f.shiftNum N == f.shift * 24 * N

-- Paper: the printed q-expansions (e.g. t = q^-1 + 3 + 4q + ...) — p. 1, line 41.
--   First coefficients of the Laurent expansion; compared with each expansion printed in Section
--   2.
/-- First coefficients of the Laurent expansion, starting at `q^shift`. -/
def expansion (f : GEQ) (n : Nat) : List Int := (f.series n).take n

end GEQ

-- Paper: ⟨a⟩_N = (q^a, q^{N-a}; q^N)∞ — p. 1, lines 16–17.
--   The paper's ⟨g⟩_δ^r.
/-- `⟨g⟩_δ ^ r` -/
def br (δ g : Nat) (r : Int := 1) : EtaFactor := .gen δ g r
-- Paper: J_d = (q^d; q^d)∞ — p. 1, lines 16–17.
--   The paper's J_d^r.
/-- `J_d ^ r` -/
def J (d : Nat) (r : Int := 1) : EtaFactor := .plain d r

end APT
