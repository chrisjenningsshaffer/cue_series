/-
  APT.Spec — a second, purely functional computation of the q-expansion of
  `P(u, v)`, written on lists so that its correctness can be *proved*
  (see `APTMathlib.Expansion`).  The fast imperative code in `APT.Series` /
  `APT.Valence` is still what the `certificate`s run; the analytic theorems use
  this one.

  A list `[a₀, a₁, …]` stands for `Σ aₖ q^k`.
-/
import APT.Valence

namespace APT.Spec

-- Paper: no counterpart in the paper (supporting code).
--   Coefficientwise sum of lists. Second, purely functional computation of q-expansions, written
--   so its correctness is proved in APTMathlib.Expansion.
/-- coefficientwise sum -/
def ladd : List Int → List Int → List Int
  | [], b => b
  | a, [] => a
  | x :: a, y :: b => (x + y) :: ladd a b

-- Paper: no counterpart in the paper (supporting code).
--   Integer multiple of a list. Second, purely functional computation of q-expansions, written so
--   its correctness is proved in APTMathlib.Expansion.
def lscale (c : Int) (a : List Int) : List Int := a.map (c * ·)

-- Paper: no counterpart in the paper (supporting code).
--   First n coefficients of a product. Second, purely functional computation of q-expansions,
--   written so its correctness is proved in APTMathlib.Expansion.
/-- the first `n` coefficients of a product (skipping zero coefficients of the first
factor, so sparse first factors are cheap) -/
def lmul : Nat → List Int → List Int → List Int
  | 0, _, _ => []
  | _, [], _ => []
  | n + 1, x :: a, b =>
    ladd (if x = 0 then [] else lscale x (b.take (n + 1))) (0 :: lmul n a b)

-- Paper: no counterpart in the paper (supporting code).
--   Powers modulo q^n. Second, purely functional computation of q-expansions, written so its
--   correctness is proved in APTMathlib.Expansion.
/-- `a^k` modulo `q^n` -/
def lpow (n : Nat) (a : List Int) : Nat → List Int
  | 0 => [1]
  | k + 1 => lmul n a (lpow n a k)

-- Paper: no counterpart in the paper (supporting code).
--   The list of 1 - q^m. Second, purely functional computation of q-expansions, written so its
--   correctness is proved in APTMathlib.Expansion.
/-- `1 - q^m` -/
def binom (m : Nat) : List Int := 1 :: (List.replicate (m - 1) 0 ++ [-1])

-- Paper: no counterpart in the paper (supporting code).
--   The list of Σ_{k<K} q^{mk} (approximates 1/(1 - q^m)). Second, purely functional computation
--   of q-expansions, written so its correctness is proved in APTMathlib.Expansion.
/-- `Σ_{k<K} q^{mk}` -/
def geom (m : Nat) : Nat → List Int
  | 0 => []
  | K + 1 => 1 :: (List.replicate (m - 1) 0 ++ geom m K)

-- Paper: the factors of ⟨a⟩_N and J_d — p. 1, lines 16–17.
--   (1 - q^m)^e modulo q^n. Second, purely functional computation of q-expansions, written so its
--   correctness is proved in APTMathlib.Expansion.
/-- `(1 - q^m)^e` modulo `q^n` -/
def factor (n m : Nat) (e : Int) : List Int :=
  if 0 ≤ e then lpow n (binom m) e.toNat else lpow n (geom m (n / m + 1)) (-e).toNat

-- Paper: the products of the notation paragraph — p. 1, lines 16–17.
--   ∏_{m≤K}(1 - q^m)^{e(m)} modulo q^n. Second, purely functional computation of q-expansions,
--   written so its correctness is proved in APTMathlib.Expansion.
/-- `∏_{m=1}^{K} (1 - q^m)^{e(m)}` modulo `q^n` -/
def prodL (e : Nat → Int) (n : Nat) : Nat → List Int
  | 0 => [1]
  | K + 1 => lmul n (factor n (K + 1) (e (K + 1))) (prodL e n K)

-- Paper: the printed q-expansions of the functions — p. 1, line 41.
--   Power-series part of an eta quotient modulo q^n. Second, purely functional computation of
--   q-expansions, written so its correctness is proved in APTMathlib.Expansion.
/-- the power-series part of an eta quotient, modulo `q^n` -/
def seriesL (f : GEQ) (n : Nat) : List Int := prodL f.expo n n

-- Paper: the q-expansion of P(u, v) checked in every proof — p. 1, lines 50–57; p. 104, lines
--   14718–14730.
--   Coefficients of P(u, v) from q^lowest up to q^P. Second, purely functional computation of
--   q-expansions, written so its correctness is proved in APTMathlib.Expansion.
/-- the q-expansion of `P(u, v)` from `q^lowest` up to (excluding) `q^P` -/
def expandL (d : ModId) (P : Int) : List Int :=
  let lo := d.lowest
  let M := (P - lo).toNat
  let A := seriesL d.u M
  let B := seriesL d.v M
  d.P.terms.foldr (fun t acc =>
    let off := (t.1.1 * d.u.shift + t.1.2 * d.v.shift - lo).toNat
    ladd (lscale t.2 (List.replicate off 0 ++
      lmul (M - off) (lpow M A t.1.1) (lpow M B t.1.2))) acc) []

-- Paper: "Every coefficient of its q-expansion through q^5 is 0" — p. 1, lines 50–57; p. 104,
--   lines 14718–14730.
--   The verified expansion vanishes through q^B; this is the hypothesis the analytic theorem uses.
/-- the expansion vanishes through `q^B` -/
def checkL (d : ModId) (B : Int) : Bool := (expandL d (B + 1)).all (· == 0)

end APT.Spec
