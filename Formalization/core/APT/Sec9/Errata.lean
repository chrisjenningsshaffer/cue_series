/-
  The errata supplement of the paper ("The many errors of Chris Jennings-Shaffer",
  formerly Section 9 of the article): corrections to earlier papers of the first author.

  A selection of the corrections that are self-contained statements is checked
  here; for each, the corrected statement holds and (where meaningful) the printed
  one fails.  The item numbers are those of the errata supplement.  (The module keeps
  its old name `APT.Sec9`.)
-/
import APT.Sec8.Circle

namespace APT.Sec9
open Poly2 Sec5 Sec8

-- Paper: errata supplement, item 7 — p. 1 of the supplement.
--   Proves p̄(4) = 14, correcting the list of overpartitions of 4.
/-- **Item 7.** The overpartitions of 4 number 14, not the 10 listed. -/
theorem item_7 : (pbar 5)[4]! = 14 := by native_decide

-- Paper: errata supplement, item 8 — p. 1 of the supplement.
--   Checks M2spt(5n + 3) ≡ 0 (mod 5) and that the printed modulus 3 fails (M2spt(8) = 10).
/-- **Item 8.** `M2spt(5n+3) ≡ 0 (mod 5)` (checked for `5n+3 < 400`), while the printed
`M2spt(5n+3) ≡ 0 (mod 3)` fails at `n = 1` (`M2spt(8) = 10`). -/
theorem item_8 :
    (let m2 := m2sptGen 400
     (List.range 80).all (fun n => m2[5 * n + 3]! % 5 == 0) && m2[8]! == 10) = true := by
  native_decide

-- Paper: no counterpart in the paper (supporting code).
--   Derivative in X (helper for item 52).
/-- derivative in `X` -/
def derivX (p : Poly2) : Poly2 :=
  ofList (p.terms.filterMap fun t =>
    if t.1.1 == 0 then none else some ((t.1.1 - 1, t.1.2), t.2 * t.1.1))

-- Paper: errata supplement, item 52 — p. 6 of the supplement.
--   Proves the derivative of ES(p) = p - 4p² + 6p³ - 3p⁴ factors as stated.
/-- **Item 52.** For `ES(p) = p - 4p² + 6p³ - 3p⁴`, `ES'(p) = -(2p-1)(6p²-6p+1)` and
`2(6p²-6p+1) = 3(2p-1)² - 1`, so the interior critical points satisfy `(2p-1)² = 1/3`,
i.e. `p = 1/2 ± √3/6` (not `1/2 ± √2/4`, for which `(2p-1)² = 1/2`). -/
theorem item_52 :
    derivX (X - 4*X^2 + 6*X^3 - 3*X^4) = -((2*X-1)*(6*X^2-6*X+1)) ∧
    2*(6*X^2-6*X+1) = 3*(2*X-1)^2 - 1 := by decide

-- Paper: errata supplement, item 67 — p. 8 of the supplement.
--   Checks the corrected identity of item 67 through q^199.
/-- **Item 67.** `-1/2 + (q;q)_∞/(2(-q;q)_∞) = Σ_{n≥1} (-1)^n q^{n²}` (equivalently
`(q;q)_∞/(-q;q)_∞ = 1 + 2Σ_{n≥1}(-1)^n q^{n²}`), through `q^499`; the printed sign
`-1/2 - (q;q)_∞/(2(-q;q)_∞)` gives `-1` as constant term instead of `0`. -/
theorem item_67 :
    (let M := 500
     let lhs := PS.mul (eulerJ M) (qp 1 1 1 (-1) M) M
     lhs == phiT (-1) 1 M) = true := by native_decide

-- Paper: errata supplement, item 37 (Bailey pair) — p. 4 of the supplement.
--   Tests the Bailey-pair relation for the pair of item 37.
/-- **Item 37.** `β_n = 1/((-q;q²)_n (q²;q²)_n)` and `α_n = (-1)^n q^{2n²-n}(1+q^{2n})`
(`α₀ = 1`) form a Bailey pair relative to `(1, q²)`:
`β_n = Σ_{r=0}^n α_r/((q²;q²)_{n-r}(q²;q²)_{n+r})`, checked for `n ≤ 8` through `q^199`.
With the printed extra factor 2 in `α_n` the relation fails at `n = 1`. -/
def baileyCheck (two : Int) (n M : Nat) : Bool :=
  let ip := invPochs 2 (2 * n + 2) M
  let beta := Id.run do
    let mut t := ip[n]!
    for i in [0:n] do t := PS.divBinom t 1 (2 * i + 1)
    return t
  let rhs := Id.run do
    let mut acc := PS.mul ip[n]! ip[n]! M
    for r in [1:n + 1] do
      let e := 2 * r * r - r
      let s : Int := if r % 2 == 0 then 1 else -1
      let alpha := PS.smul (two * s) (PS.mulBinom (PS.shiftUp (PS.one M) e M) 1 (2 * r))
      acc := PS.add acc (PS.mul alpha (PS.mul ip[n - r]! ip[n + r]! M) M) M
    return acc
  beta == rhs

-- Paper: errata supplement, item 37 — p. 4 of the supplement.
--   Checks the corrected Bailey pair.
theorem item_37 :
    ((List.range 9).all fun n => baileyCheck 1 n 200) = true ∧ baileyCheck 2 1 200 = false := by
  native_decide

-- Paper: errata supplement, item 79 — p. 10 of the supplement.
--   The 5-fold sum of item 79.
/-- the 5-fold sum of item 79 -/
def fiveFold (M : Nat) : PS := Id.run do
  let ip := invPochs 1 M M
  let mut acc := PS.zero M
  for n1 in [0:M] do
   for n2 in [0:M] do
    for n3 in [0:M] do
     for n4 in [0:M] do
      for n5 in [0:M] do
        if n1 + 2 * n2 + n3 + n4 + 2 * n5 < M then
          let e := n1*n2 + n1*n5 + n2*n3 + n3*n4 + n4*n5 + n1 + 2*n2 + n3 + n4 + 2*n5
          if e < M then
            acc := PS.add acc (PS.shiftUp (mulL [ip[n1]!, ip[n2]!, ip[n3]!, ip[n4]!, ip[n5]!] M) e M) M
  return acc

-- Paper: errata supplement, item 79 — p. 10 of the supplement.
--   Checks the corrected identity of item 79.
/-- **Item 79.** The corrected identity
`Σ_{n ∈ ℕ⁵} q^{n₁n₂+n₁n₅+n₂n₃+n₃n₄+n₄n₅+n₁+2n₂+n₃+n₄+2n₅}/((q)_{n₁}⋯(q)_{n₅})
 = q⁻²/(q)²_∞ Σ_{n≥1} n q^{2n}/(1-q^n)`, through `q^13`; the printed right side
`q⁻²/(q)²_∞ Σ_{n≥2} n qⁿ/(1-qⁿ)` has constant term 2, not 1. -/
theorem item_79 :
    (let M := 14
     let S := Id.run do
       let mut c := PS.zero M
       for m in [0:M] do c := c.set! m (sigma (m + 2) - (m + 2))
       return c
     fiveFold M == PS.mul S (PS.mul (partitions M) (partitions M) M) M) = true := by
  native_decide

end APT.Sec9
