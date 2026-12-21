/-
  APT.Laurent — Laurent polynomials with integer coefficients, in canonical form
  (`lo` is the exponent of the first entry; no zero entries at either end), so
  that equality of Laurent polynomials is equality of the structures.
-/
namespace APT

structure LP where
  lo : Int
  c : List Int
  deriving DecidableEq, Repr, Inhabited

namespace LP

/-- drop zeros at both ends -/
def norm (p : LP) : LP :=
  let rec dropZ (lo : Int) : List Int → Int × List Int
    | [] => (0, [])
    | x :: xs => if x == 0 then dropZ (lo + 1) xs else (lo, x :: xs)
  let (lo', l) := dropZ p.lo p.c
  let l' := (l.reverse.dropWhile (· == 0)).reverse
  if l'.isEmpty then ⟨0, []⟩ else ⟨lo', l'⟩

def zero : LP := ⟨0, []⟩
def mono (c : Int) (e : Int) : LP := norm ⟨e, [c]⟩
def one : LP := mono 1 0

def coeff (p : LP) (e : Int) : Int :=
  if e < p.lo then 0 else p.c.getD (e - p.lo).toNat 0

def hi (p : LP) : Int := p.lo + p.c.length

def add (p q : LP) : LP :=
  if p.c.isEmpty then q else if q.c.isEmpty then p else
  let lo := min p.lo q.lo
  let hi := max p.hi q.hi
  norm ⟨lo, (List.range (hi - lo).toNat).map fun (i : Nat) => p.coeff (lo + (i : Int)) + q.coeff (lo + (i : Int))⟩

def neg (p : LP) : LP := ⟨p.lo, p.c.map (- ·)⟩

def mul (p q : LP) : LP :=
  if p.c.isEmpty || q.c.isEmpty then zero else
  let n := p.c.length + q.c.length - 1
  let arr := Id.run do
    let mut a := Array.mkArray n (0 : Int)
    for i in [0:p.c.length] do
      for j in [0:q.c.length] do
        a := a.set! (i + j) (a[i + j]! + p.c[i]! * q.c[j]!)
    return a
  norm ⟨p.lo + q.lo, arr.toList⟩

instance : Add LP := ⟨add⟩
instance : Neg LP := ⟨neg⟩
instance : Sub LP := ⟨fun p q => add p (neg q)⟩
instance : Mul LP := ⟨mul⟩

def sum (l : List LP) : LP := l.foldl add zero
def prod (l : List LP) : LP := l.foldl mul one

/-- substitute `x ↦ x^k` (k ≥ 1) -/
def dilate (p : LP) (k : Nat) : LP :=
  if p.c.isEmpty then p else
  norm ⟨p.lo * k, (List.range ((p.c.length - 1) * k + 1)).map fun i =>
    if i % k == 0 then p.c.getD (i / k) 0 else 0⟩

end LP
end APT
