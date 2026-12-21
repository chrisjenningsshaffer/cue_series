/-
  APT.Cusps — cusps of Γ₁(N), their widths, orders of eta quotients there,
  and the valence bound used throughout the paper.

  * Two reduced fractions `a/c`, `a'/c'` are Γ₁(N)-equivalent iff
    `(a', c') ≡ ±(a + j c, c) (mod N)` for some `j` (Diamond–Shurman, Prop. 3.8.3),
    i.e. iff `c' ≡ ±c (mod N)` and `a' ≡ ±a (mod gcd(c, N))` with the same sign.
    We enumerate classes `±(c mod N, a mod gcd(c,N))` and pick an integer
    representative `a/c` with `gcd(a, c) = 1` and `1 ≤ c ≤ N` (`c = N` for `c ≡ 0`).
  * The width of `a/c` is the least `h ≥ 1` with `±γ T^h γ⁻¹ ∈ Γ₁(N)`, where
    `γ ∞ = a/c`; this is computed by brute force from
    `γ T^h γ⁻¹ = [[1 - a c h, a² h], [-c² h, 1 + a c h]]`.
  * The order of an eta quotient at `a/c`, in the local parameter, is the width
    times its q-order (see `EtaFactor.ordNum`).
-/
import APT.Eta
import APT.Poly

namespace APT

-- Paper: the "cusp" row of the Appendix A tables — p. 104, lines 14718–14730.
--   A cusp a/c of Γ₁(N), as listed in the first row of each Appendix A table.
structure Cusp where
  a : Int
  c : Nat
  deriving Repr, DecidableEq, Inhabited



-- Paper: the cusp lists of Appendix A — p. 104, lines 14718–14730.
--   Canonical key of a cusp class of Γ₁(N) (c mod N, a mod gcd(c, N), up to sign); used to list
--   each cusp once.
/-- canonical key of the class of `(c mod N, a mod gcd(c,N))` up to sign -/
def cuspKey (N : Nat) (c : Nat) (r : Nat) : Nat × Nat :=
  let c0 := c % N
  let G := Nat.gcd c0 N  -- gcd(0, N) = N
  let c1 := (N - c0) % N
  let r1 := (G - r % G) % G
  let k0 := (c0, r % G)
  let k1 := (c1, r1)
  if keyLt k1 k0 then k1 else k0

-- Paper: the "cusp" row of the Appendix A tables ("12 cusps" for Γ₁(14)) — p. 104, lines
--   14718–14730.
--   All cusps of Γ₁(N); the count matches the cusp numbers in the Appendix A captions (proved
--   correct in APTMathlib.CuspProof).
/-- all cusps of Γ₁(N), each with an integer representative `a/c`, `1 ≤ c ≤ N`. -/
def cuspsGamma1 (N : Nat) : List Cusp := Id.run do
  let mut keys : List (Nat × Nat) := []
  let mut out : List Cusp := []
  for c' in [1:N + 1] do
    let G := Nat.gcd (c' % N) N
    for r in [0:G] do
      if Nat.gcd r G == 1 then
        let k := cuspKey N c' r
        if !(keys.contains k) then
          keys := k :: keys
          -- find an integer a ≡ r (mod G) with gcd(a, c') = 1
          let mut a : Nat := r
          let mut found := false
          for t in [0:c' * G + 2] do
            if !found then
              let cand := r + t * G
              if Nat.gcd cand c' == 1 then
                a := cand
                found := true
          out := ⟨(a : Int), c'⟩ :: out
  return out.reverse

-- Paper: the cusp ∞ (last column of each table) — p. 104, lines 14718–14730.
--   Recognises the cusp ∞.
def Cusp.isInfty (N : Nat) (s : Cusp) : Bool :=
  s.c % N == 0 && ((s.a % N + N) % N == 1 % N || (s.a % N + N) % N == (N - 1) % N)

-- Paper: the "width" row of the Appendix A tables — p. 104, lines 14718–14730.
--   Width of a cusp of Γ₁(N); the widths sum to the index printed in each caption.
/-- width of the cusp in Γ₁(N) (as a subgroup of PSL₂(ℤ)) -/
def Cusp.width (N : Nat) (s : Cusp) : Nat := Id.run do
  let a := s.a
  let c : Int := s.c
  let n : Int := N
  for h in [1:N + 1] do
    let hh : Int := h
    if (c * c * hh) % n == 0 then
      let ach := a * c * hh
      if ach % n == 0 || (ach + 2) % n == 0 then return h
  return N

-- Paper: the "ord u", "ord v" rows of the Appendix A tables — p. 104, lines 14718–14730.
--   Order of an eta quotient at a cusp in the local parameter (as a fraction over 24N).
/-- order of `f` at the cusp, in the local parameter, as a fraction `num/(24N)` -/
def ordNumAt (N : Nat) (s : Cusp) (f : GEQ) : Int :=
  (s.width N : Int) * f.ordNum N s.a s.c

-- Paper: the "ord u", "ord v" rows of the Appendix A tables — p. 104, lines 14718–14730.
--   Integer order at a cusp, the entries of the ord rows.
/-- integer order (only meaningful when `ordNumAt` is divisible by `24N`) -/
def ordAt (N : Nat) (s : Cusp) (f : GEQ) : Int := ordNumAt N s f / (24 * N)

-- Paper: Robins' criterion; "is a modular function on Γ₁(14)" in the proof of Theorem 2.1 — p. 59,
--   lines 7625–7630; p. 1, lines 50–57.
--   Checks that a function is a modular function on Γ₁(N) by Robins' criterion (δ | N, weight 0,
--   orders at ∞ and 0 integral).
/-- Checks performed on every building block of an identity on Γ₁(N):
    * every `δ` divides `N`, and weight 0;
    * the written power of `q` is the one forced by the eta functions;
    * the orders at *all* cusps are integers (this contains Robins' two
      congruence conditions, which are integrality at `∞` and at `0`);
    * the orders over all cusps sum to `0` (a nonvanishing holomorphic modular
      function has as many zeros as poles), a strong consistency check on the
      cusp enumeration, the widths and the order formula. -/
def GEQ.admissible (N : Nat) (f : GEQ) : Bool :=
  let cs := cuspsGamma1 N
  f.levelOk N && f.weight2 == 0 && f.wellShifted N &&
  cs.all (fun s => ordNumAt N s f % (24 * N) == 0) &&
  (cs.foldl (fun t s => t + ordAt N s f) 0 == 0)

-- Paper: the index in each Appendix A caption ("index 72 in PSL2(Z)") — p. 104, lines 14718–14730.
--   Index of Γ₁(N) in PSL₂(ℤ) as the sum of the widths.
/-- Index of the image of Γ₁(N) in PSL₂(ℤ) equals the sum of the widths. -/
def indexGamma1 (N : Nat) : Nat := (cuspsGamma1 N).foldl (fun t s => t + s.width N) 0

end APT
