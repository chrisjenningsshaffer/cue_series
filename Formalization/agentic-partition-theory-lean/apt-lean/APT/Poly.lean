/-
  APT.Poly — sparse bivariate integer polynomials.

  `Poly2` is a list of monomials `((i, j), c)` meaning `c * X^i * Y^j`, kept in a
  canonical form (sorted by exponent pair, no zero coefficients).  Because the
  representation is canonical, two polynomials are equal as polynomials iff the
  lists are equal, so polynomial identities can be decided by `decide` /
  `native_decide`.  We use `U`, `V` (or `X`, `Y`) as the two variables so that the
  paper's displayed equations can be typed verbatim.
-/
namespace APT

/-- Lexicographic comparison of exponent pairs. -/
def keyLt (a b : Nat × Nat) : Bool :=
  a.1 < b.1 || (a.1 == b.1 && a.2 < b.2)

/-- A bivariate polynomial with integer coefficients in canonical sparse form. -/
structure Poly2 where
  terms : List ((Nat × Nat) × Int)
  deriving DecidableEq, Repr, Inhabited

namespace Poly2

/-- Insert `c * X^k.1 * Y^k.2` into a canonical list, keeping it canonical. -/
def insertTerm (k : Nat × Nat) (c : Int) : List ((Nat × Nat) × Int) → List ((Nat × Nat) × Int)
  | [] => if c == 0 then [] else [(k, c)]
  | (k', c') :: rest =>
    if k == k' then
      let s := c + c'
      if s == 0 then rest else (k, s) :: rest
    else if keyLt k k' then
      (if c == 0 then [] else [(k, c)]) ++ (k', c') :: rest
    else (k', c') :: insertTerm k c rest

def ofList (l : List ((Nat × Nat) × Int)) : Poly2 :=
  ⟨l.foldl (fun acc t => insertTerm t.1 t.2 acc) []⟩

def zero : Poly2 := ⟨[]⟩
def const (c : Int) : Poly2 := ofList [((0, 0), c)]
def X : Poly2 := ⟨[((1, 0), 1)]⟩
def Y : Poly2 := ⟨[((0, 1), 1)]⟩

def add (p q : Poly2) : Poly2 :=
  ⟨q.terms.foldl (fun acc t => insertTerm t.1 t.2 acc) p.terms⟩

def neg (p : Poly2) : Poly2 := ⟨p.terms.map fun t => (t.1, -t.2)⟩

def mul (p q : Poly2) : Poly2 :=
  ⟨p.terms.foldl (fun acc a =>
    q.terms.foldl (fun acc' b => insertTerm (a.1.1 + b.1.1, a.1.2 + b.1.2) (a.2 * b.2) acc') acc) []⟩

def pow (p : Poly2) : Nat → Poly2
  | 0 => const 1
  | n + 1 => mul (pow p n) p

instance : Add Poly2 := ⟨add⟩
instance : Neg Poly2 := ⟨neg⟩
instance : Sub Poly2 := ⟨fun p q => add p (neg q)⟩
instance : Mul Poly2 := ⟨mul⟩
instance : HPow Poly2 Nat Poly2 := ⟨pow⟩
instance (n : Nat) : OfNat Poly2 n := ⟨const n⟩

/-- Number of monomials with nonzero coefficient. -/
def numTerms (p : Poly2) : Nat := p.terms.length

def degX (p : Poly2) : Nat := p.terms.foldl (fun m t => max m t.1.1) 0
def degY (p : Poly2) : Nat := p.terms.foldl (fun m t => max m t.1.2) 0

/-- Substitute `Y := c` (an integer), giving a polynomial in `X` alone (as a `Poly2`). -/
def evalY (p : Poly2) (c : Int) : Poly2 :=
  ofList (p.terms.map fun t => ((t.1.1, 0), t.2 * c ^ t.1.2))

/-- Swap the two variables. -/
def swap (p : Poly2) : Poly2 := ofList (p.terms.map fun t => ((t.1.2, t.1.1), t.2))

end Poly2

/-- The variables used when typing the paper's equations `P(u, v) = 0`. -/
abbrev U : Poly2 := Poly2.X
abbrev V : Poly2 := Poly2.Y

end APT
