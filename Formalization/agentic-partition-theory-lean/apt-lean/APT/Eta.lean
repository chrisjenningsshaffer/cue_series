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

inductive EtaFactor where
  /-- `⟨g⟩_δ ^ r`, `0 < g < δ`. -/
  | gen (δ g : Nat) (r : Int)
  /-- `J_d ^ r = (q^d;q^d)_∞ ^ r`. -/
  | plain (d : Nat) (r : Int)
  deriving Repr, DecidableEq, Inhabited

structure GEQ where
  /-- the power of `q` written in front of the product -/
  shift : Int
  factors : List EtaFactor
  deriving Repr, DecidableEq, Inhabited

namespace EtaFactor

def dilate (k : Nat) : EtaFactor → EtaFactor
  | gen δ g r => gen (k * δ) (k * g) r
  | plain d r => plain (k * d) r

def pow (e : Int) : EtaFactor → EtaFactor
  | gen δ g r => gen δ g (e * r)
  | plain d r => plain d (e * r)

/-- exponent of `(1 - q^m)` contributed by this factor -/
def expo (m : Nat) : EtaFactor → Int
  | gen δ g r =>
    (if m % δ == g % δ then r else 0) + (if m % δ == (δ - g) % δ then r else 0)
  | plain d r => if m % d == 0 then r else 0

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

def levelOk (N : Nat) : EtaFactor → Bool
  | gen δ g _ => δ > 0 && 0 < g && g < δ && N % δ == 0
  | plain d _ => d > 0 && N % d == 0

/-- weight contribution (times 2) -/
def wt2 : EtaFactor → Int
  | gen _ _ _ => 0
  | plain _ r => r

end EtaFactor

namespace GEQ

def dilate (k : Nat) (f : GEQ) : GEQ := ⟨f.shift * k, f.factors.map (EtaFactor.dilate k)⟩
def mul (f g : GEQ) : GEQ := ⟨f.shift + g.shift, f.factors ++ g.factors⟩
def pow (f : GEQ) (e : Int) : GEQ := ⟨f.shift * e, f.factors.map (EtaFactor.pow e)⟩
def inv (f : GEQ) : GEQ := f.pow (-1)

instance : Mul GEQ := ⟨mul⟩

def expo (f : GEQ) (m : Nat) : Int := f.factors.foldl (fun s x => s + x.expo m) 0

/-- The product part `∏ (1 - q^m)^{e(m)}` modulo `q^M`. -/
def series (f : GEQ) (M : Nat) : PS := PS.prodExp f.expo M

/-- `24N ×` the q-order at `a/c` (no width). -/
def ordNum (N : Nat) (a : Int) (c : Nat) (f : GEQ) : Int :=
  f.factors.foldl (fun s x => s + x.ordNum N a c) 0

/-- The q-power forced by the eta functions, as a fraction `num / (24 N)`. -/
def shiftNum (N : Nat) (f : GEQ) : Int := f.ordNum N 1 N

def levelOk (N : Nat) (f : GEQ) : Bool := f.factors.all (·.levelOk N)
def weight2 (f : GEQ) : Int := f.factors.foldl (fun s x => s + x.wt2) 0

/-- the written power of `q` is the forced one -/
def wellShifted (N : Nat) (f : GEQ) : Bool := f.shiftNum N == f.shift * 24 * N

/-- First coefficients of the Laurent expansion, starting at `q^shift`. -/
def expansion (f : GEQ) (n : Nat) : List Int := (f.series n).take n

end GEQ

/-- `⟨g⟩_δ ^ r` -/
def br (δ g : Nat) (r : Int := 1) : EtaFactor := .gen δ g r
/-- `J_d ^ r` -/
def J (d : Nat) (r : Int := 1) : EtaFactor := .plain d r

end APT
