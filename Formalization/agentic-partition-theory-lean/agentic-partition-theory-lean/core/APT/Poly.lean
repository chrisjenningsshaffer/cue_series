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

-- Paper: no counterpart in the paper (supporting code).
--   Ordering of exponent pairs used to keep polynomials canonical, so that two polynomials are
--   equal exactly when their term lists are. The polynomials P(u, v) of the theorems of Section 2
--   are stored in this form.
/-- Lexicographic comparison of exponent pairs. -/
def keyLt (a b : Nat × Nat) : Bool :=
  a.1 < b.1 || (a.1 == b.1 && a.2 < b.2)

-- Paper: the polynomials P(u, v) of Section 2 — p. 1, lines 6–18.
--   Bivariate integer polynomials in canonical sparse form: the type of the polynomial P in each
--   identity P(u, v) = 0 of Section 2.
/-- A bivariate polynomial with integer coefficients in canonical sparse form. -/
structure Poly2 where
  terms : List ((Nat × Nat) × Int)
  deriving DecidableEq, Repr, Inhabited

namespace Poly2

-- Paper: no counterpart in the paper (supporting code).
--   Inserts one monomial while keeping the canonical form. The polynomials P(u, v) of the theorems
--   of Section 2 are stored in this form.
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

-- Paper: no counterpart in the paper (supporting code).
--   Builds a canonical polynomial from a list of terms. The polynomials P(u, v) of the theorems of
--   Section 2 are stored in this form.
def ofList (l : List ((Nat × Nat) × Int)) : Poly2 :=
  ⟨l.foldl (fun acc t => insertTerm t.1 t.2 acc) []⟩

-- Paper: no counterpart in the paper (supporting code).
--   The zero polynomial. The polynomials P(u, v) of the theorems of Section 2 are stored in this
--   form.
def zero : Poly2 := ⟨[]⟩
-- Paper: no counterpart in the paper (supporting code).
--   Integer constants as polynomials. The polynomials P(u, v) of the theorems of Section 2 are
--   stored in this form.
def const (c : Int) : Poly2 := ofList [((0, 0), c)]
-- Paper: no counterpart in the paper (supporting code).
--   The first variable; written U when typing the paper's equations (u in the paper). The
--   polynomials P(u, v) of the theorems of Section 2 are stored in this form.
def X : Poly2 := ⟨[((1, 0), 1)]⟩
-- Paper: no counterpart in the paper (supporting code).
--   The second variable; written V when typing the paper's equations (v in the paper). The
--   polynomials P(u, v) of the theorems of Section 2 are stored in this form.
def Y : Poly2 := ⟨[((0, 1), 1)]⟩

-- Paper: no counterpart in the paper (supporting code).
--   Polynomial addition. The polynomials P(u, v) of the theorems of Section 2 are stored in this
--   form.
def add (p q : Poly2) : Poly2 :=
  ⟨q.terms.foldl (fun acc t => insertTerm t.1 t.2 acc) p.terms⟩

-- Paper: no counterpart in the paper (supporting code).
--   Polynomial negation. The polynomials P(u, v) of the theorems of Section 2 are stored in this
--   form.
def neg (p : Poly2) : Poly2 := ⟨p.terms.map fun t => (t.1, -t.2)⟩

-- Paper: no counterpart in the paper (supporting code).
--   Polynomial multiplication. The polynomials P(u, v) of the theorems of Section 2 are stored in
--   this form.
def mul (p q : Poly2) : Poly2 :=
  ⟨p.terms.foldl (fun acc a =>
    q.terms.foldl (fun acc' b => insertTerm (a.1.1 + b.1.1, a.1.2 + b.1.2) (a.2 * b.2) acc') acc) []⟩

-- Paper: no counterpart in the paper (supporting code).
--   Natural powers of polynomials. The polynomials P(u, v) of the theorems of Section 2 are stored
--   in this form.
def pow (p : Poly2) : Nat → Poly2
  | 0 => const 1
  | n + 1 => mul (pow p n) p

-- Paper: no counterpart in the paper (supporting code).
--   Notation instance so that the paper's polynomials can be typed as written (+, -, *, ^, integer
--   literals).
instance : Add Poly2 := ⟨add⟩
-- Paper: no counterpart in the paper (supporting code).
--   Notation instance so that the paper's polynomials can be typed as written (+, -, *, ^, integer
--   literals).
instance : Neg Poly2 := ⟨neg⟩
-- Paper: no counterpart in the paper (supporting code).
--   Notation instance so that the paper's polynomials can be typed as written (+, -, *, ^, integer
--   literals).
instance : Sub Poly2 := ⟨fun p q => add p (neg q)⟩
-- Paper: no counterpart in the paper (supporting code).
--   Notation instance so that the paper's polynomials can be typed as written (+, -, *, ^, integer
--   literals).
instance : Mul Poly2 := ⟨mul⟩
-- Paper: no counterpart in the paper (supporting code).
--   Notation instance so that the paper's polynomials can be typed as written (+, -, *, ^, integer
--   literals).
instance : HPow Poly2 Nat Poly2 := ⟨pow⟩
-- Paper: no counterpart in the paper (supporting code).
--   Notation instance so that the paper's polynomials can be typed as written (+, -, *, ^, integer
--   literals).
instance (n : Nat) : OfNat Poly2 n := ⟨const n⟩

-- Paper: the monomial counts printed in the proofs (e.g. "Each of the ten monomials") — p. 1,
--   lines 50–57.
--   Counts the monomials of P; it is compared with the count printed in each proof ("the ten
--   monomials" for Theorem 2.1).
/-- Number of monomials with nonzero coefficient. -/
def numTerms (p : Poly2) : Nat := p.terms.length

-- Paper: no counterpart in the paper (supporting code).
--   Degree in the first variable; used by the expansion code. The polynomials P(u, v) of the
--   theorems of Section 2 are stored in this form.
def degX (p : Poly2) : Nat := p.terms.foldl (fun m t => max m t.1.1) 0
-- Paper: no counterpart in the paper (supporting code).
--   Degree in the second variable; used by the expansion code. The polynomials P(u, v) of the
--   theorems of Section 2 are stored in this form.
def degY (p : Poly2) : Nat := p.terms.foldl (fun m t => max m t.1.2) 0

-- Paper: the cases a = 6, 4, 2 of the cubic after Theorem 2.11 — p. 3, lines 302–304.
--   Substitutes an integer for the second variable; used to specialise the one-parameter cubic of
--   the remark after Theorem 2.11.
/-- Substitute `Y := c` (an integer), giving a polynomial in `X` alone (as a `Poly2`). -/
def evalY (p : Poly2) (c : Int) : Poly2 :=
  ofList (p.terms.map fun t => ((t.1.1, 0), t.2 * c ^ t.1.2))

-- Paper: no counterpart in the paper (supporting code).
--   Swaps the two variables. The polynomials P(u, v) of the theorems of Section 2 are stored in
--   this form.
/-- Swap the two variables. -/
def swap (p : Poly2) : Poly2 := ofList (p.terms.map fun t => ((t.1.2, t.1.1), t.2))

end Poly2

-- Paper: u in "Let u = t(τ) and v = t(2τ)" — p. 1, lines 43–49.
--   The variable u of the paper's equations P(u, v) = 0.
/-- The variables used when typing the paper's equations `P(u, v) = 0`. -/
abbrev U : Poly2 := Poly2.X
-- Paper: v in "Let u = t(τ) and v = t(2τ)" — p. 1, lines 43–49.
--   The variable v of the paper's equations P(u, v) = 0.
abbrev V : Poly2 := Poly2.Y

end APT
