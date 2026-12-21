/-
  Section 8 of the paper: the circle method.

  The exact formulas of Rademacher type (Theorems 8.1–8.4, 8.7, 8.8) are analytic
  and are not formalized.  What is formalized are their exact, finite inputs:
  * Theorem 8.6 (class-number formulas for the overpartition smallest-parts
    functions `spt̄`, `spt̄₁`, `spt̄₂` and `M2spt`), verified for `1 ≤ n ≤ 60`;
  * the generating function of Dyson's rank used in Theorem 8.5, against a direct
    count of ranks of partitions, for `n ≤ 16`, `0 ≤ m ≤ 16`;
  * Watson's relation in the form used for Theorem 8.8, `2F(-q) = ξ f + g₂`,
    through `q^199`.
-/
import APT.Sec5.Nahm

namespace APT.Sec8
open Sec5

/-! ### Theorem 8.6 -/

-- Paper: p̄(n), overpartitions (Section 8.5) — p. 91, lines 12449–12488.
--   p̄(n) from (-q;q)∞/(q;q)∞.
/-- `p̄(n)`: `P(q) = (-q;q)_∞/(q;q)_∞` -/
def pbar (M : Nat) : PS := PS.mul (qp 1 1 1 1 M) (qp (-1) 1 1 (-1) M) M

-- Paper: pdo(n) (Section 8.5) — p. 91, lines 12449–12488.
--   pdo(n) from (-q;q²)∞/(q²;q²)∞.
/-- `pdo(n)`: `(-q;q²)_∞/(q²;q²)_∞` -/
def pdo (M : Nat) : PS := PS.mul (qp 1 1 2 1 M) (qp (-1) 2 2 (-1) M) M

-- Paper: spt̄₁, spt̄₂ (Section 8.5) — p. 91, lines 12449–12488.
--   Generating functions of the overpartition smallest-parts functions by parity.
/-- `Σ_{n ≥ 1, n ≡ par} q^n/(1-q^n)² · (-q^{n+1};q)_∞/(q^{n+1};q)_∞`, i.e.
`P(q) Σ q^n (q)_n / ((1-q^n)²(-q)_n)`.  `par = 2` sums over all `n`. -/
def sptbarGen (par : Nat) (M : Nat) : PS := Id.run do
  let mut acc := PS.zero M
  for n in [1:M] do
    if par == 2 || n % 2 == par then
      -- q^n (q)_n / ((-q)_n (1-q^n)^2)
      let mut t := PS.shiftUp (PS.one M) n M
      for i in [1:n + 1] do
        t := PS.mulBinom t (-1) i
        t := PS.divBinom t 1 i
      t := PS.divBinom (PS.divBinom t (-1) n) (-1) n
      acc := PS.add acc t M
  return PS.mul (pbar M) acc M

-- Paper: M2spt(n) (Section 8.5) — p. 91, lines 12449–12488.
--   Generating function of M2spt.
/-- `Σ_{n ≥ 1} q^{2n}/(1-q^{2n})² (-q^{2n+1};q²)_∞/(q^{2n+2};q²)_∞` -/
def m2sptGen (M : Nat) : PS := Id.run do
  let mut acc := PS.zero M
  for n in [1:M] do
    if 2 * n < M then
      let mut t := PS.shiftUp (PS.one M) (2 * n) M
      for i in [1:n + 1] do
        t := PS.mulBinom t (-1) (2 * i)       -- (q²;q²)_n
        t := PS.divBinom t 1 (2 * i - 1)     -- 1/(-q;q²)_n
      t := PS.divBinom (PS.divBinom t (-1) (2 * n)) (-1) (2 * n)
      acc := PS.add acc t M
  return PS.mul (pdo M) acc M

-- Paper: Hurwitz class number H(n) (Theorem 8.6) — p. 91, lines 12488–12587.
--   6H(n) from reduced forms.
/-- `6 H(n)` for the Hurwitz class number `H` (`n ≥ 1`), from reduced forms. -/
def sixH (n : Nat) : Int := Id.run do
  if n % 4 == 1 || n % 4 == 2 then return 0
  let mut s : Int := 0
  -- forms (a, b, c), b² - 4ac = -n, |b| ≤ a ≤ c, b ≥ 0 if |b| = a or a = c
  for a in [1:n + 1] do
    if 3 * a * a ≤ n then
      for b' in [0:2 * a + 1] do
        let b : Int := (b' : Int) - a
        let num : Int := b * b + n
        if num % (4 * a) == 0 then
          let c := num / (4 * a)
          let ok := c ≥ a && (b ≥ 0 || (b.natAbs < a && (c : Int) > a))
          if ok then
            if b == 0 && c == a then s := s + 3
            else if b == a && c == a then s := s + 2
            else s := s + 6
  return s

-- Paper: no counterpart in the paper (supporting code).
--   Integer square root (helper for r₃).
/-- integer square root by search -/
def isqrt (n : Nat) : Nat := Id.run do
  let mut r := 0
  while (r + 1) * (r + 1) ≤ n do r := r + 1
  return r

-- Paper: r₃(n) (Theorem 8.6) — p. 91, lines 12488–12587.
--   Representations as a sum of three squares.
/-- `r₃(n)`, the number of representations as a sum of three squares -/
def r3 (n : Nat) : Int := Id.run do
  let mut s : Int := 0
  let r := isqrt n + 1
  for x in [0:2 * r + 1] do
    for y in [0:2 * r + 1] do
      let xi : Int := (x : Int) - r
      let yi : Int := (y : Int) - r
      let rest : Int := n - xi * xi - yi * yi
      if rest ≥ 0 then
        let z := isqrt rest.toNat
        if z * z == rest.toNat then s := s + (if z == 0 then 1 else 2)
  return s

-- Paper: ε(n) in Theorem 8.6 — p. 91, lines 12488–12587.
--   24ε(n) = (-1)^n(48H(n) + r₃(n)).
/-- `24 ε(n) = (-1)^n (48 H(n) + r₃(n))` -/
def eps24 (n : Nat) : Int := (if n % 2 == 0 then 1 else -1) * (8 * sixH n + r3 n)

-- Paper: no counterpart in the paper (supporting code).
--   Helper sum used in the formulas of Theorem 8.6.
def Msum (f : PS) (n : Nat) : Int := Id.run do
  let mut s : Int := 0
  for k in [1:n / 2 + 1] do s := s + sigma k * f[n - 2 * k]!
  return s

-- Paper: H(n) values (Theorem 8.6) — p. 91, lines 12488–12587.
--   Checks the first values of 6H(n).
example : (List.range 9).map sixH = [0, 0, 0, 2, 3, 0, 0, 6, 6] := by native_decide

-- Paper: Theorem 8.6 — p. 91, lines 12488–12587.
--   Checks all four formulas of Theorem 8.6 for 1 ≤ n ≤ 60 (finite range).
/-- **Theorem 8.6**, verified for `1 ≤ n ≤ 60` (all four formulas, multiplied by 24
resp. 6 to clear denominators). -/
theorem theorem_8_6_verified :
    (let M := 61
     let P := pbar M
     let D := pdo M
     let s2 := sptbarGen 0 M
     let s1 := sptbarGen 1 M
     let s := sptbarGen 2 M
     let m2 := m2sptGen M
     (List.range 60).all fun i =>
       let n := i + 1
       24 * s2[n]! == 3 * P[n]! + eps24 n &&
       24 * s1[n]! == eps24 n + (12 * n + 3) * P[n]! - 72 * Msum P n &&
       24 * s[n]! == 2 * eps24 n + (12 * n + 6) * P[n]! - 72 * Msum P n &&
       6 * m2[n]! == (if n % 2 == 0 then 1 else -1) * sixH (8 * n - 1) + 6 * n * D[n]! - 18 * Msum D n)
    = true := by native_decide

/-! ### Dyson's rank (input of Theorem 8.5) -/

-- Paper: no counterpart in the paper (supporting code).
--   Lists all partitions of n (helper for the direct count of N(m, n)).
/-- all partitions of `n` with parts `≤ m`, as lists in non-increasing order -/
def parts : Nat → Nat → List (List Nat)
  | 0, _ => [[]]
  | _, 0 => []
  | n + 1, m + 1 =>
    (parts (n + 1) m) ++
      (if m + 1 ≤ n + 1 then (parts (n + 1 - (m + 1)) (m + 1)).map ((m + 1) :: ·) else [])
termination_by n m => (n, m)

-- Paper: N(m, n) (Section 8.2) — p. 86, lines 11608–11611.
--   N(m, n) by direct count.
/-- `N(m, n)` by direct count: largest part minus number of parts equals `m`. -/
def Ncount (m : Int) (n : Nat) : Int :=
  ((parts n n).filter fun l => ((l.headD 0 : Int) - l.length) == m).length

-- Paper: the generating function of N(m, n) (Theorem 8.5) — pp. 90–91, lines 12277–12447.
--   N(m, n) from its generating function.
/-- `N(m, n)` from the generating function
`(1/(q;q)_∞) Σ_{k ≥ 1} (-1)^{k-1} q^{k(3k-1)/2 + mk}(1 - q^k)`, `m ≥ 0`. -/
def Ngen (m : Nat) (M : Nat) : PS := Id.run do
  let mut num := PS.zero M
  for k in [1:M] do
    let e := k * (3 * k - 1) / 2 + m * k
    let s : Int := if k % 2 == 1 then 1 else -1
    if e < M then num := num.set! e (num[e]! + s)
    if e + k < M then num := num.set! (e + k) (num[e + k]! - s)
  return PS.mul num (partitions M) M

-- Paper: the generating function used in Theorem 8.5 — pp. 90–91, lines 12277–12447.
--   Checks generating function against direct count.
/-- The generating function of `N(m, n)` used in Theorem 8.5, against a direct count. -/
theorem rank_generating_function :
    (List.range 17).all (fun m => (List.range 16).all fun i =>
      (Ngen m 17)[i + 1]! == Ncount m (i + 1)) = true := by native_decide

/-! ### Watson's relation (input of Theorem 8.8) -/

-- Paper: Ramanujan's third-order φ (Section 8.7) — p. 92, lines 12770–12772.
--   φ(q) = Σ q^{n²}/(-q²;q²)_n.
/-- Ramanujan's third-order `φ(q) = Σ q^{n²}/(-q²;q²)_n`, at `q ↦ s q` -/
def phi3 (s : Int) (M : Nat) : PS := Id.run do
  let mut acc := PS.zero M
  for n in [0:M] do
    if n * n < M then
      let mut t := PS.shiftUp (PS.one M) (n * n) M
      for i in [1:n + 1] do t := PS.divBinom t 1 (2 * i)
      acc := PS.add acc (PS.reduce (PS.subst t s 1 M) 0) M
  return acc

-- Paper: third-order f (Section 8.7) — p. 92, lines 12770–12772.
--   f(q) = Σ q^{n²}/(-q;q)_n².
/-- `f(q) = Σ q^{n²}/(-q;q)_n²` -/
def f3 (M : Nat) : PS := Id.run do
  let mut acc := PS.zero M
  for n in [0:M] do
    if n * n < M then
      let mut t := PS.shiftUp (PS.one M) (n * n) M
      for i in [1:n + 1] do t := PS.divBinom (PS.divBinom t 1 i) 1 i
      acc := PS.add acc t M
  return acc

-- Paper: "By Watson's ..." relation 2G = ξf + g₂ (Section 8.7) — pp. 92–93, lines 12797–12799.
--   Checks Watson's relation through q^199.
/-- `2F(-q) = ξ f + g₂` with `F(q) = P(q²) φ(q)`, `ξ = J₄/J₂²`, `g₂ = J₁³J₄/J₂⁴`,
through `q^199`. -/
theorem watson_relation :
    (let M := 200
     let F := PS.mul (PS.subst (pbar M) 1 2 M) (phi3 1 M) M
     let Fneg := PS.subst F (-1) 1 M
     let xi := PS.mul (qp (-1) 4 4 1 M) (qp (-1) 2 2 (-2) M) M
     let g2 := mulL [qp (-1) 1 1 3 M, qp (-1) 4 4 1 M, qp (-1) 2 2 (-4) M] M
     PS.smul 2 Fneg == PS.add (PS.mul xi (f3 M) M) g2 M) = true := by native_decide

end APT.Sec8
