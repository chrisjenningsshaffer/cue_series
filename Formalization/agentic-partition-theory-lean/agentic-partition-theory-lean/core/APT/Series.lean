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

-- Paper: q-expansions such as "t(τ) = q^-1 + 3 + 4q + ..." in Section 2.1 — p. 1, line 41.
--   A truncated power series (array of integer coefficients). Truncated power-series arithmetic
--   used to compute the q-expansions the paper prints and checks.
abbrev PS := Array Int

namespace PS

-- Paper: no counterpart in the paper (supporting code).
--   The series 1 modulo q^M. Truncated power-series arithmetic used to compute the q-expansions
--   the paper prints and checks.
def one (M : Nat) : PS := (Array.mkArray M (0 : Int)).set! 0 1

-- Paper: no counterpart in the paper (supporting code).
--   The series 0 modulo q^M. Truncated power-series arithmetic used to compute the q-expansions
--   the paper prints and checks.
def zero (M : Nat) : PS := Array.mkArray M (0 : Int)

-- Paper: no counterpart in the paper (supporting code).
--   Sum of series. Truncated power-series arithmetic used to compute the q-expansions the paper
--   prints and checks.
/-- Coefficient-wise sum, truncated to length `M`. -/
def add (a b : PS) (M : Nat) : PS := Id.run do
  let mut c := zero M
  for i in [0:M] do
    c := c.set! i (a.getD i 0 + b.getD i 0)
  return c

-- Paper: no counterpart in the paper (supporting code).
--   Integer multiple of a series. Truncated power-series arithmetic used to compute the
--   q-expansions the paper prints and checks.
def smul (k : Int) (a : PS) : PS := a.map (k * ·)

-- Paper: no counterpart in the paper (supporting code).
--   Product of series modulo q^M. Truncated power-series arithmetic used to compute the
--   q-expansions the paper prints and checks.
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

-- Paper: no counterpart in the paper (supporting code).
--   Powers of a series. Truncated power-series arithmetic used to compute the q-expansions the
--   paper prints and checks.
def pow (a : PS) (M : Nat) : Nat → PS
  | 0 => one M
  | n + 1 => mul (pow a M n) a M

-- Paper: no counterpart in the paper (supporting code).
--   Multiplication by (1 ± q^m). Truncated power-series arithmetic used to compute the
--   q-expansions the paper prints and checks.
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

-- Paper: no counterpart in the paper (supporting code).
--   Division by (1 ± q^m). Truncated power-series arithmetic used to compute the q-expansions the
--   paper prints and checks.
/-- Divide by `(1 + s q^m)` (with `s = ±1`), `m ≥ 1`. -/
def divBinom (a : PS) (s : Int) (m : Nat) : PS := Id.run do
  let mut c := a
  let n := a.size
  if m == 0 then return c
  for i in [m:n] do
    c := c.set! i (c[i]! - s * c[i - m]!)
  return c

-- Paper: no counterpart in the paper (supporting code).
--   Multiplication by (1 ± q^m)^e for integer e. Truncated power-series arithmetic used to compute
--   the q-expansions the paper prints and checks.
/-- Multiply by `(1 + s q^m)^e`, `e ∈ ℤ`. -/
def mulBinomPow (a : PS) (s : Int) (m : Nat) (e : Int) : PS := Id.run do
  let mut c := a
  if e ≥ 0 then
    for _ in [0:e.toNat] do c := mulBinom c s m
  else
    for _ in [0:(-e).toNat] do c := divBinom c s m
  return c

-- Paper: the products (a;q)∞, ⟨a⟩_N and J_d of the notation paragraph — p. 1, lines 16–17.
--   Computes ∏ (1 - q^m)^{e(m)} modulo q^M; every product ⟨a⟩_N = (q^a, q^{N-a}; q^N)∞ and J_d =
--   (q^d; q^d)∞ of the paper is of this shape.
/-- `∏_{m=1}^{M-1} (1 - q^m)^{e(m)}` modulo `q^M`. -/
def prodExp (e : Nat → Int) (M : Nat) : PS := Id.run do
  let mut c := one M
  for m in [1:M] do
    let k := e m
    if k != 0 then c := mulBinomPow c (-1) m k
  return c

-- Paper: no counterpart in the paper (supporting code).
--   Substitution q ↦ ±q^k. Truncated power-series arithmetic used to compute the q-expansions the
--   paper prints and checks.
/-- Substitute `q ↦ s q^k` (`s = ±1`) in a series of length `M`; result has length `M'`. -/
def subst (a : PS) (s : Int) (k : Nat) (M' : Nat) : PS := Id.run do
  let mut c := zero M'
  for i in [0:a.size] do
    if i * k < M' then c := c.set! (i * k) (a[i]! * s ^ i)
  return c

-- Paper: no counterpart in the paper (supporting code).
--   Inverse of a series with constant term 1. Truncated power-series arithmetic used to compute
--   the q-expansions the paper prints and checks.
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

-- Paper: no counterpart in the paper (supporting code).
--   Multiplication by q^k. Truncated power-series arithmetic used to compute the q-expansions the
--   paper prints and checks.
/-- Shift: multiply by `q^k` (k ≥ 0), truncating to length `M`. -/
def shiftUp (a : PS) (k : Nat) (M : Nat) : PS := Id.run do
  let mut c := zero M
  for i in [0:a.size] do
    if i + k < M then c := c.set! (i + k) a[i]!
  return c

-- Paper: no counterpart in the paper (supporting code).
--   Tests whether all coefficients vanish. Truncated power-series arithmetic used to compute the
--   q-expansions the paper prints and checks.
def isZero (a : PS) : Bool := a.all (· == 0)

-- Paper: no counterpart in the paper (supporting code).
--   First coefficients as a list, for comparison with printed expansions. Truncated power-series
--   arithmetic used to compute the q-expansions the paper prints and checks.
/-- First `n` coefficients as a list (for printing and checking printed expansions). -/
def take (a : PS) (n : Nat) : List Int := (a.toList.take n)

end PS

-- Paper: J_1 = (q; q)∞ of the notation paragraph — p. 1, lines 16–17.
--   The product J_1 = (q;q)∞ computed directly as a product.
/-- Euler's pentagonal series `(q;q)_∞` modulo `q^M`, computed directly. -/
def eulerJ (M : Nat) : PS := PS.prodExp (fun _ => 1) M

-- Paper: σ(n) in Section 4.2.1 — p. 46, line 5431.
--   The divisor sum σ(n), used for σ(q) in the definition of a(n) (Section 4.2.1).
/-- `σ(n)`, the sum of divisors (σ(0) = 0). -/
def sigma (n : Nat) : Int := Id.run do
  let mut s : Int := 0
  for d in [1:n + 1] do
    if n % d == 0 then s := s + d
  return s

-- Paper: p(n) in Section 4.2.1 — p. 46, line 5419.
--   The partition function p(n) = coefficients of 1/(q;q)∞.
/-- `p(n)` for `n < M`. -/
def partitions (M : Nat) : PS := PS.inv (eulerJ M) M

end APT

namespace APT.PS

-- Paper: Section 3 (congruences modulo powers of 5 and 7) — pp. 33–37, lines 4023–4438.
--   Product modulo q^M with coefficients reduced modulo m, used to tabulate d_k(n) modulo 5^a and
--   7^a.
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

-- Paper: no counterpart in the paper (supporting code).
--   Reduces coefficients modulo m. Truncated power-series arithmetic used to compute the
--   q-expansions the paper prints and checks.
def reduce (a : PS) (m : Int) : PS := a.map (· % m)

-- Paper: Section 3 — pp. 33–37, lines 4023–4438.
--   Powers modulo q^M and m, used for J_2^k / J_1^{3k+1} in Section 3.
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

-- Paper: Section 3 — pp. 33–37, lines 4023–4438.
--   Inverse modulo q^M and m, used for 1/J_1^{3k+1} in Section 3.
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
-- Paper: Euler's pentagonal number theorem (Section 7 intro) — p. 75, lines 10287–10288.
--   J_1 from Euler's pentagonal number theorem; agrees with eulerJ and is the series truncated in
--   Section 7.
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
