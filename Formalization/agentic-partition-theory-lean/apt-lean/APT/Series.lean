/-
  APT.Series — truncated integer power series and q-products.

  A truncated power series of length `M` is an `Array Int` whose entry `i` is the
  coefficient of `q^i`, for `0 ≤ i < M`.  All operations below are *exact* on the
  coefficients they return: a product of two series known modulo `q^M` is known
  modulo `q^M`, and multiplying or dividing by a factor `(1 - q^m)` or
  `(1 + q^m)` only uses lower coefficients.  This is the standard fact that
  truncation `ℤ[[q]] → ℤ[[q]]/(q^M)` is a ring homomorphism.

  Laurent series are handled by carrying an explicit integer shift.
-/
namespace APT

abbrev PS := Array Int

namespace PS

def one (M : Nat) : PS := (Array.mkArray M (0 : Int)).set! 0 1

def zero (M : Nat) : PS := Array.mkArray M (0 : Int)

/-- Coefficient-wise sum, truncated to length `M`. -/
def add (a b : PS) (M : Nat) : PS := Id.run do
  let mut c := zero M
  for i in [0:M] do
    c := c.set! i (a.getD i 0 + b.getD i 0)
  return c

def smul (k : Int) (a : PS) : PS := a.map (k * ·)

/-- Product modulo `q^M`. -/
def mul (a b : PS) (M : Nat) : PS := Id.run do
  let mut c := zero M
  for i in [0:min a.size M] do
    let ai := a[i]!
    if ai != 0 then
      for j in [0:min b.size (M - i)] do
        let bj := b[j]!
        if bj != 0 then
          c := c.set! (i + j) (c[i + j]! + ai * bj)
  return c

def pow (a : PS) (M : Nat) : Nat → PS
  | 0 => one M
  | n + 1 => mul (pow a M n) a M

/-- Multiply by `(1 + s q^m)` (with `s = ±1`), `m ≥ 1`. -/
def mulBinom (a : PS) (s : Int) (m : Nat) : PS := Id.run do
  let mut c := a
  let n := a.size
  if m == 0 || m ≥ n then return c
  -- descending so that we read old values
  for k in [0:n - m] do
    let i := n - 1 - k
    c := c.set! i (c[i]! + s * c[i - m]!)
  return c

/-- Divide by `(1 + s q^m)` (with `s = ±1`), `m ≥ 1`. -/
def divBinom (a : PS) (s : Int) (m : Nat) : PS := Id.run do
  let mut c := a
  let n := a.size
  if m == 0 then return c
  for i in [m:n] do
    c := c.set! i (c[i]! - s * c[i - m]!)
  return c

/-- Multiply by `(1 + s q^m)^e`, `e ∈ ℤ`. -/
def mulBinomPow (a : PS) (s : Int) (m : Nat) (e : Int) : PS := Id.run do
  let mut c := a
  if e ≥ 0 then
    for _ in [0:e.toNat] do c := mulBinom c s m
  else
    for _ in [0:(-e).toNat] do c := divBinom c s m
  return c

/-- `∏_{m=1}^{M-1} (1 - q^m)^{e(m)}` modulo `q^M`. -/
def prodExp (e : Nat → Int) (M : Nat) : PS := Id.run do
  let mut c := one M
  for m in [1:M] do
    let k := e m
    if k != 0 then c := mulBinomPow c (-1) m k
  return c

/-- Substitute `q ↦ s q^k` (`s = ±1`) in a series of length `M`; result has length `M'`. -/
def subst (a : PS) (s : Int) (k : Nat) (M' : Nat) : PS := Id.run do
  let mut c := zero M'
  for i in [0:a.size] do
    if i * k < M' then c := c.set! (i * k) (a[i]! * s ^ i)
  return c

/-- Inverse of a series with constant term `1`, modulo `q^M`. -/
def inv (a : PS) (M : Nat) : PS := Id.run do
  let mut b := zero M
  if M == 0 then return b
  b := b.set! 0 1
  for n in [1:M] do
    let mut s : Int := 0
    for i in [1:min (n + 1) a.size] do
      s := s + a[i]! * b[n - i]!
    b := b.set! n (-s)
  return b

/-- Shift: multiply by `q^k` (k ≥ 0), truncating to length `M`. -/
def shiftUp (a : PS) (k : Nat) (M : Nat) : PS := Id.run do
  let mut c := zero M
  for i in [0:a.size] do
    if i + k < M then c := c.set! (i + k) a[i]!
  return c

def isZero (a : PS) : Bool := a.all (· == 0)

/-- First `n` coefficients as a list (for printing and checking printed expansions). -/
def take (a : PS) (n : Nat) : List Int := (a.toList.take n)

end PS

/-- Euler's pentagonal series `(q;q)_∞` modulo `q^M`, computed directly. -/
def eulerJ (M : Nat) : PS := PS.prodExp (fun _ => 1) M

/-- `σ(n)`, the sum of divisors (σ(0) = 0). -/
def sigma (n : Nat) : Int := Id.run do
  let mut s : Int := 0
  for d in [1:n + 1] do
    if n % d == 0 then s := s + d
  return s

/-- `p(n)` for `n < M`. -/
def partitions (M : Nat) : PS := PS.inv (eulerJ M) M

end APT

namespace APT.PS

/-- Product modulo `q^M` with coefficients reduced modulo `m` (`m > 0`). -/
def mulMod (a b : PS) (M : Nat) (m : Int) : PS := Id.run do
  let mut c := zero M
  for i in [0:min a.size M] do
    let ai := a[i]! % m
    if ai != 0 then
      for j in [0:min b.size (M - i)] do
        let bj := b[j]!
        if bj != 0 then
          c := c.set! (i + j) ((c[i + j]! + ai * bj) % m)
  return c

def reduce (a : PS) (m : Int) : PS := a.map (· % m)

/-- `a^n` modulo `q^M` and `m`, by repeated squaring. -/
def powMod (a : PS) (M : Nat) (m : Int) (n : Nat) : PS := Id.run do
  let mut result := one M
  let mut base := reduce a m
  let mut k := n
  while k > 0 do
    if k % 2 == 1 then result := mulMod result base M m
    k := k / 2
    if k > 0 then base := mulMod base base M m
  return result

/-- Inverse modulo `q^M` and `m` of a series with constant term 1. -/
def invMod (a : PS) (M : Nat) (m : Int) : PS := Id.run do
  let mut b := zero M
  if M == 0 then return b
  b := b.set! 0 1
  let nz := (List.range (min a.size M)).filter (fun i => i ≥ 1 && a[i]! % m != 0)
  for n in [1:M] do
    let mut s : Int := 0
    for i in nz do
      if i ≤ n then s := s + a[i]! * b[n - i]!
    b := b.set! n ((-s) % m)
  return b

end APT.PS

namespace APT
/-- `(q;q)_∞` modulo `q^M` from Euler's pentagonal number theorem. -/
def pentagonal (M : Nat) : PS := Id.run do
  let mut c := PS.zero M
  let mut k : Nat := 0
  let mut go := true
  while go do
    let n1 := k * (3 * k - 1) / 2   -- exponent for +k (k ≥ 1) / 0 for k = 0
    let n2 := k * (3 * k + 1) / 2   -- exponent for -k
    let s : Int := if k % 2 == 0 then 1 else -1
    if n1 ≥ M then go := false
    else
      c := c.set! n1 s
      if k > 0 && n2 < M then c := c.set! n2 s
      k := k + 1
  return c
end APT
