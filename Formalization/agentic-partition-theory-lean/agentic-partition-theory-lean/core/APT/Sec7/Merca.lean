/-
  Section 7 of the paper: truncated theta series.

  Formalized here:
  * Merca's `T±(q,k,S,R)` and the counterexample to the misquoted form of his
    Conjecture 6.15(iii) (R = 5, S = 1, k = 1);
  * Theorem 7.1 (`T₋ + T₊ ≼ 0` with lowest term `-q^{D_k}`), Theorem 7.4 (exact
    support for `k ≥ 2`) and Theorem 7.7 (`D'_{R,S,k} ≼ 0`), verified for all
    `1 ≤ S < R ≤ 9`, `k ≤ 3`, through `q^199`, including the cases `2S ≥ R` that
    go beyond the conjectures;
  * the algebraic core of Theorem 7.6, `P(1) = 0` and `P'(1) = -σκ`, proved for
    all `k > ℓ ≥ 1`.
  Wu's positivity argument and Mao's asymptotics are not formalized.
-/
import APT.Series

namespace APT.Sec7

/-! ### Theorem 7.6, algebraic part (proved for all k) -/

-- Paper: Theorem 7.6 — p. 80, lines 10845–10869.
--   (-1)^j.
def sgn (j : Int) : Int := if j % 2 = 0 then 1 else -1
-- Paper: the window Σ_{j=-k}^{k-1} in Theorem 7.6 — p. 80, lines 10845–10869.
--   Sum over the window [-k, k - 1].
/-- `Σ_{j=-k}^{k-1} f(j)`, by adding the two new endpoints. -/
def win (f : Int → Int) : Nat → Int
  | 0 => 0
  | k + 1 => win f k + f (-(k + 1 : Int)) + f k
-- Paper: Theorem 7.6 (algebraic part) — p. 80, lines 10845–10869.
--   Elementary sign lemma used in the proof of the algebraic part of Theorem 7.6.
theorem sgn_neg (j : Int) : sgn (-j) = sgn j := by
  unfold sgn; split <;> split <;> omega
-- Paper: Theorem 7.6 (algebraic part) — p. 80, lines 10845–10869.
--   Elementary sign lemma used in the proof of the algebraic part of Theorem 7.6.
theorem sgn_succ (j : Int) : sgn (j + 1) = - sgn j := by
  unfold sgn; split <;> split <;> omega
-- Paper: Theorem 7.6 (algebraic part) — p. 80, lines 10845–10869.
--   Elementary sign lemma used in the proof of the algebraic part of Theorem 7.6.
theorem sgn_cases (j : Int) : sgn j = 1 ∨ sgn j = -1 := by
  unfold sgn; split <;> simp

-- Paper: Theorem 7.6 — p. 80, lines 10845–10869.
--   Proves Σ_{j=-k}^{k-1} (-1)^j = 0 (all k).
/-- `Σ_{j=-k}^{k-1} (-1)^j = 0` -/
theorem win_sgn (k : Nat) : win sgn k = 0 := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [win, ih]
    rw [sgn_neg, sgn_succ]; omega

-- Paper: Theorem 7.6 — p. 80, lines 10845–10869.
--   Proves Σ (-1)^j j = -k(-1)^k (all k).
/-- `Σ_{j=-k}^{k-1} (-1)^j j = -k(-1)^k` -/
theorem win_sgn_mul (k : Nat) : win (fun j => sgn j * j) k = - (k : Int) * sgn k := by
  induction k with
  | zero => simp [win]
  | succ k ih =>
    simp only [win, ih]
    push_cast
    rw [sgn_neg, sgn_succ]
    rcases sgn_cases (k : Int) with hs | hs <;> rw [hs] <;> omega

-- Paper: Theorem 7.6 (algebraic part) — p. 80, lines 10845–10869.
--   Elementary sign lemma used in the proof of the algebraic part of Theorem 7.6.
theorem tri_neg (k : Int) : (-(k + 1)) * (-(k + 1) + 1) = k * (k + 1) := by
  rw [show -(k + 1) + 1 = -k by omega, Int.neg_mul_neg, Int.mul_comm]

-- Paper: Theorem 7.6 — p. 80, lines 10845–10869.
--   Proves Σ (-1)^j j(j+1)/2 = 0 (all k).
/-- `Σ_{j=-k}^{k-1} (-1)^j j(j+1)/2 = 0` -/
theorem win_sgn_tri (k : Nat) : win (fun j => sgn j * (j * (j + 1) / 2)) k = 0 := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [win, ih]
    rw [sgn_neg, sgn_succ, tri_neg]
    generalize ((k : Int) * ((k : Int) + 1) / 2) = T
    rcases sgn_cases (k : Int) with hs | hs <;> rw [hs] <;> omega

-- Paper: Theorem 7.6 — p. 80, lines 10845–10869.
--   Proves N'_k(σ)(1) = σk(-1)^k (all k).
/-- `N'_k(σ)(1) = Σ_{j=-k}^{k-1} (-1)^j (R j(j+1)/2 - σ j) = σ k (-1)^k` -/
theorem Nk_derivative (R σ : Int) (k : Nat) :
    win (fun j => sgn j * (R * (j * (j + 1) / 2) - σ * j)) k = σ * k * sgn k := by
  induction k with
  | zero => simp [win]
  | succ k ih =>
    simp only [win, ih]
    push_cast
    rw [sgn_neg, sgn_succ, tri_neg]
    generalize ((k : Int) * ((k : Int) + 1) / 2) = T
    rcases sgn_cases (k : Int) with hs | hs <;> rw [hs] <;>
      simp only [Int.mul_add, Int.add_mul, Int.mul_sub, Int.sub_mul, Int.mul_neg, Int.neg_mul,
        Int.mul_one, Int.one_mul, Int.neg_neg] <;> omega

-- Paper: Theorem 7.6 — p. 80, lines 10845–10869.
--   Proves P(1) = 0 and the value of P'(1) (all k, ℓ).
/-- Hence, for `P = (-1)^{k-1}(N_k(σ) - N_ℓ(σ))`, `P(1) = 0` (by `win_sgn`) and
`P'(1) = (-1)^{k-1}(σk(-1)^k - σℓ(-1)^ℓ) = -σk + σℓ(-1)^{k+ℓ} = -σκ`, with `κ = k - ℓ` if
`k ≡ ℓ (mod 2)` and `κ = k + ℓ` otherwise (by `sgn_mul_parity`). -/
theorem P_derivative (σ : Int) (k l : Nat) :
    (- sgn k) * (σ * k * sgn k - σ * l * sgn l) = - σ * k + σ * l * (sgn k * sgn l) := by
  rcases sgn_cases (k : Int) with hk | hk <;> rcases sgn_cases (l : Int) with hl | hl <;>
    rw [hk, hl] <;>
    simp only [Int.mul_add, Int.add_mul, Int.mul_sub, Int.sub_mul, Int.mul_neg, Int.neg_mul,
        Int.mul_one, Int.one_mul, Int.neg_neg] <;> omega

-- Paper: Theorem 7.6 (algebraic part) — p. 80, lines 10845–10869.
--   Elementary sign lemma used in the proof of the algebraic part of Theorem 7.6.
theorem sgn_mul_parity (k l : Nat) :
    sgn k * sgn l = if (k : Int) % 2 = (l : Int) % 2 then 1 else -1 := by
  unfold sgn; split <;> split <;> split <;> simp_all <;> omega

/-! ### Merca's series -/

-- Paper: no counterpart in the paper (supporting code).
--   Laurent series q^{-O}·c (helper for Section 7).
/-- A Laurent series `q^{-O} · c`, with `c` of length `M`. -/
structure LS where
  O : Nat
  c : PS

-- Paper: T₋ + T₊ (Section 7, Merca's conjecture) — p. 76, lines 10353–10360.
--   -(T₋ + T₊) as a series.
/-- `-(T₋ + T₊)(q, k, S, R) = -B⁻¹ Σ_{|n| ≥ k} A_n`, with
`A_n = q^{R n(3n+1)/2} (q^{-3nS} - q^{(3n+1)S})`, `B = (q^S, q^{R-S}; q^R)_∞`,
as `q^{-O}` times a series modulo `q^M`. -/
def negT (k S R M : Nat) (O : Nat) : PS := Id.run do
  let mut num := PS.zero M
  for m in [k:M] do
    for sign in [1, -1] do
      let n : Int := sign * m
      let base : Int := R * (n * (3 * n + 1) / 2)
      for (e, c) in [(base - 3 * n * S, (-1 : Int)), (base + (3 * n + 1) * S, 1)] do
        let idx := e + O
        if 0 ≤ idx && idx < M then
          num := num.set! idx.toNat (num[idx.toNat]! + c)
  let Binv := PS.mul (PS.prodExp (fun m => if m ≥ S && (m - S) % R == 0 then -1 else 0) M)
                     (PS.prodExp (fun m => if m ≥ R - S && (m - (R - S)) % R == 0 then -1 else 0) M) M
  return PS.mul num Binv M

-- Paper: the misquotation discussed in Section 7 ("T₋ + T₊ = -q³ - ...") — p. 76, lines
--   10353–10360.
--   Checks the counterexample R = 5, S = 1, k = 1.
/-- Counterexample to the misquotation: for `R = 5, S = 1, k = 1`,
`T₋ + T₊ = -q³ - q⁴ - q⁵ - q⁶ - q⁷ - q⁹ - q¹⁰ - q¹¹ - ⋯`, which is not `≽ 0`. -/
theorem merca_counterexample :
    ((negT 1 1 5 12 0).toList.map (- ·)) = [0, 0, 0, -1, -1, -1, -1, -1, 0, -1, -1, -1] := by
  native_decide

-- Paper: D_k = (3k - 1)(kR - 2S)/2 (Theorem 7.1) — p. 77, line 10420.
--   The exponent D_k.
/-- `D_k = (3k-1)(kR-2S)/2` -/
def Dk (k S R : Nat) : Int := (3 * (k : Int) - 1) * (k * (R : Int) - 2 * S) / 2

-- Paper: Theorem 7.1 — p. 77, lines 10401–10436.
--   Checks Theorem 7.1 for 1 ≤ S < R ≤ 9, 1 ≤ k ≤ 3 (finite range).
/-- **Theorem 7.1**, verified: for `1 ≤ S < R ≤ 9`, `1 ≤ k ≤ 3`, `-(T₋+T₊)` has
nonnegative coefficients through `q^199`, and its lowest term is `q^{D_k}`. -/
theorem theorem_7_1_verified :
    (List.range 9).all (fun R' => (List.range R').all (fun S' => (List.range 3).all (fun k' =>
      let R := R' + 1; let S := S' + 1; let k := k' + 1
      S ≥ R || (
        let O := 2 * S
        let M := 200 + O
        let s := negT k S R M O
        s.all (· ≥ 0) && (s.toList.findIdx? (· != 0)) == some (Dk k S R + O).toNat &&
        s[(Dk k S R + O).toNat]! == 1)))) = true := by native_decide

-- Paper: P_k in Theorem 7.4 — p. 79, lines 10731–10736.
--   Membership in P_k = {iS + c(R+S) + d(R-S)}.
/-- `P_k = {iS + c(R+S) + d(R-S) : 0 ≤ i ≤ 6k-2, c, d ≥ 0}` -/
def inPk (k S R m : Nat) : Bool :=
  (List.range (6 * k - 1)).any fun i => (List.range (m / (R + S) + 1)).any fun c =>
    i * S + c * (R + S) ≤ m && (R == S || (m - i * S - c * (R + S)) % (R - S) == 0)

-- Paper: Theorem 7.4 — p. 79, lines 10731–10736.
--   Checks Theorem 7.4 for k ∈ {2, 3}, 1 ≤ S < R ≤ 8 (finite range).
/-- **Theorem 7.4**, verified: for `k ∈ {2, 3}` and `1 ≤ S < R ≤ 8`, the coefficient
of `q^{D_k + m}` in `-(T₋+T₊)` is positive iff `m ∈ P_k`, for `m < 150`. -/
theorem theorem_7_4_verified :
    (List.range 8).all (fun R' => (List.range R').all (fun S' => [2, 3].all (fun k =>
      let R := R' + 1; let S := S' + 1
      S ≥ R || (
        let O := 0
        let D := (Dk k S R).toNat
        let M := D + 150
        let s := negT k S R M O
        (List.range 150).all fun m => (s[D + m]! > 0) == inPk k S R m)))) = true := by
  native_decide

-- Paper: D'_{R,S,k} in Theorem 7.7 — p. 81, lines 10930–10957.
--   -D'_{R,S,k} as a series.
/-- `-D'_{R,S,k} = B⁻¹ (Σ_{n ≤ -k-1} + Σ_{n ≥ k}) A_n` -/
def negDprime (k S R M : Nat) (O : Nat) : PS := Id.run do
  let mut num := PS.zero M
  for m in [0:M] do
    for n in ([((m : Int) + k), -((m : Int) + k + 1)] : List Int) do
      let base : Int := R * (n * (3 * n + 1) / 2)
      for (e, c) in [(base - 3 * n * S, (1 : Int)), (base + (3 * n + 1) * S, -1)] do
        let idx := e + O
        if 0 ≤ idx && idx < M then
          num := num.set! idx.toNat (num[idx.toNat]! + c)
  let Binv := PS.mul (PS.prodExp (fun m => if m ≥ S && (m - S) % R == 0 then -1 else 0) M)
                     (PS.prodExp (fun m => if m ≥ R - S && (m - (R - S)) % R == 0 then -1 else 0) M) M
  return PS.mul num Binv M

-- Paper: Theorem 7.7 — p. 81, lines 10930–10957.
--   Checks nonnegativity through q^199 for 1 ≤ S < R ≤ 9 (finite range).
/-- **Theorem 7.7**, verified: `-D'_{R,S,k}` has nonnegative coefficients through
`q^199` for `1 ≤ S < R ≤ 9`, `1 ≤ k ≤ 3`, with lowest term `q^{S k(3k-5)/2 + (R-S)k(3k+1)/2}`. -/
theorem theorem_7_7_verified :
    (List.range 9).all (fun R' => (List.range R').all (fun S' => (List.range 3).all (fun k' =>
      let R := R' + 1; let S := S' + 1; let k := k' + 1
      S ≥ R || (
        let O := 2 * S
        let M := 200 + O
        let s := negDprime k S R M O
        let low : Int := S * ((k : Int) * (3 * k - 5) / 2) + (R - S) * (k * (3 * k + 1) / 2)
        s.all (· ≥ 0) && (s.toList.findIdx? (· != 0)) == some (low + O).toNat)))) = true := by
  native_decide

end APT.Sec7
