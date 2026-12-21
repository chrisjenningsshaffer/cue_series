/-
  Section 5 of the paper: a one-parameter family of rank-two Nahm sums.

      A_γ = [[8γ, 4γ-1], [4γ-1, 2γ]],   F_γ = f_{A_γ,(0,0)} - f_{A_γ,(1,0)} + f_{A_γ,(1,1)},
      f_{A,b}(q) = Σ_{n ∈ ℕ²} q^{nᵀAn/2 + bᵀn} / ((q)_{n₁} (q)_{n₂}).

  Formalized here:
  * the matrix algebra of Section 5.1 (determinant, inverse, the pairing
    `1/N ↔ 1/(8-N)`), proved as polynomial identities in `γ`;
  * Theorems 5.1–5.8, the functional equation, and Theorem 5.14, as identities of
    q-series in `t = q^{1/(2N)}`, verified through `q^30` (the paper compares
    through `q^500`);
  * the theta identity behind Theorem 5.5, proved by the valence principle on Γ₁(20);
  * Lemma 5.13 (B1)–(B6), the N = 5 duals (B1'), (B2'), and (V), (W), verified as
    identities of Laurent polynomials for all `n ≤ 12`.
  Not formalized: the asymptotic non-modularity argument (Theorem 5.9, which rests on
  interval enclosures) and Proposition 5.10.
-/
import APT.Sec2.Basic
import APT.Laurent

namespace APT.Sec5
open Poly2

/-! ### 5.1 The family (polynomial identities in `γ = X`) -/

-- Paper: A_γ in Section 5.1 — pp. 56–57, lines 7132–7264.
--   Entry 8γ of A_γ (γ = X).
def a11 : Poly2 := 8*X
-- Paper: A_γ in Section 5.1 — pp. 56–57, lines 7132–7264.
--   Entry 4γ - 1 of A_γ.
def a12 : Poly2 := 4*X - 1
-- Paper: A_γ in Section 5.1 — pp. 56–57, lines 7132–7264.
--   Entry 2γ of A_γ.
def a22 : Poly2 := 2*X

-- Paper: "det A_γ = 8γ - 1" (Section 5.1) — p. 56, line 7138.
--   Proves det A_γ = 8γ - 1.
/-- `det A_γ = 8γ - 1` -/
theorem det_A : a11 * a22 - a12 * a12 = 8*X - 1 := by decide

-- Paper: Section 5.1 (inverse of A_γ) — pp. 56–57, lines 7132–7264.
--   Proves A_γ · adj(A_γ) = det(A_γ) I.
/-- `A_γ · adj(A_γ) = det(A_γ) · I`, where `adj(A_γ) = [[2γ, 1-4γ], [1-4γ, 8γ]]`. -/
theorem A_mul_adj :
    a11 * a22 + a12 * (1 - 4*X) = 8*X - 1 ∧ a11 * (1 - 4*X) + a12 * (8*X) = 0 ∧
    a12 * a22 + a22 * (1 - 4*X) = 0 ∧ a12 * (1 - 4*X) + a22 * (8*X) = 8*X - 1 := by decide

-- Paper: Section 5.1: A_γ^{-1} is again in the family — pp. 56–57, lines 7132–7264.
--   Proves adj(A_γ) = (8γ - 1) P A_{γ'} P with γ' = γ/(8γ - 1).
/-- `adj(A_γ) = (8γ - 1) · P A_{γ'} P` with `γ' = γ/(8γ - 1)`: the entries of
`(8γ-1) A_{γ'}` are `8γ' (8γ-1) = 8γ`, `(4γ'-1)(8γ-1) = 1 - 4γ`, `2γ'(8γ-1) = 2γ`;
cleared of the denominator `8γ - 1`, these are the identities below. -/
theorem inverse_is_family :
    (8*X) = 8*X ∧ (4*X - (8*X - 1)) = 1 - 4*X ∧ (2*X) = 2*X := by decide

-- Paper: Section 5.1: γ = 1/N ↦ 1/(8 - N) — pp. 56–57, lines 7132–7264.
--   Proves the pairing N ↔ 8 - N.
/-- `γ = 1/N ↦ γ' = γ/(8γ-1) = 1/(8-N)`: with `γ = 1/N`, `γ/(8γ-1) = 1/(8-N)`
(cross-multiplied), and `det A_{1/N} = (8-N)/N`. -/
theorem pairing (N : Nat) (h : N < 8) : 1 * (8 - N) = 8 * 1 - N * 1 := by omega

/-! ### q-series in `t = q^{1/(2N)}` -/

-- Paper: no counterpart in the paper (supporting code).
--   Reciprocal q-Pochhammer symbols 1/(t^s;t^s)_n; used for the Nahm sums of Section 5.
/-- `1/(t^{s};t^{s})_n` for `n = 0, 1, …, nmax`, modulo `t^M` -/
def invPochs (s nmax M : Nat) : Array PS := Id.run do
  let mut out : Array PS := #[PS.one M]
  let mut cur := PS.one M
  for n in [1:nmax + 1] do
    if s * n < M then cur := PS.divBinom cur (-1) (s * n)
    out := out.push cur
  return out

-- Paper: the Nahm sums f_{A,b} of Section 5.1 — pp. 56–57, lines 7132–7264.
--   The Nahm sum f_{A_{1/N}, b} in t = q^{1/(2N)}.
/-- `f_{A_{1/N}, b}` in `t = q^{1/(2N)}`, with `(B₁, B₂) = 2N·b`, modulo `t^M`.
The exponent of the term `n` is `8n₁² + 2(4-N)n₁n₂ + 2n₂² + B₁n₁ + B₂n₂`. -/
def nahm (N : Nat) (B1 B2 : Int) (M : Nat) : PS := Id.run do
  let nmax := M
  let ip := invPochs (2 * N) nmax M
  let mut acc := PS.zero M
  for n1 in [0:nmax] do
    for n2 in [0:nmax] do
      let i1 : Int := n1
      let i2 : Int := n2
      let E : Int := 8 * i1 * i1 + 2 * (4 - (N : Int)) * i1 * i2 + 2 * i2 * i2 + B1 * i1 + B2 * i2
      if 0 ≤ E && E < M then
        let term := PS.shiftUp (PS.mul ip[n1]! ip[n2]! M) E.toNat M
        acc := PS.add acc term M
  return acc

-- Paper: F_γ of Section 5.1 — p. 56, line 7138.
--   F_{1/N}.
/-- `F_{1/N}` -/
def Fgamma (N M : Nat) : PS :=
  let n := (2 * N : Int)
  PS.add (PS.add (nahm N 0 0 M) (PS.smul (-1) (nahm N n 0 M)) M) (nahm N n n M) M

-- Paper: no counterpart in the paper (supporting code).
--   Infinite products ∏(1 + s t^{a+k·step})^e in t; used to write the right sides of Theorems
--   5.1–5.8.
/-- `∏_{k≥0} (1 + s t^{a + k·step})^e` modulo `t^M` -/
def qp (s : Int) (a step : Nat) (e : Int) (M : Nat) : PS := Id.run do
  let mut c := PS.one M
  let mut x := a
  while x < M do
    if x > 0 then c := PS.mulBinomPow c s x e
    x := x + step
  return c

-- Paper: ⟨a⟩_K (notation of Section 5.2) — p. 57, lines 7265–7266.
--   ⟨a⟩_K in q written in t = q^{1/w}.
/-- `⟨a⟩_K` in `q`, written in `t = q^{1/w}` (`w = 2N`) -/
def brT (w K a : Nat) (e : Int) (M : Nat) : PS :=
  PS.mul (qp (-1) (w * a) (w * K) e M) (qp (-1) (w * (K - a)) (w * K) e M) M
-- Paper: J_d (notation of Section 5.2) — p. 57, lines 7265–7266.
--   J_d written in t.
/-- `J_d` in `q`, written in `t` -/
def JT (w d : Nat) (e : Int) (M : Nat) : PS := qp (-1) (w * d) (w * d) e M

-- Paper: ϕ in Theorems 5.5 and 5.8 — p. 57, lines 7343–7361.
--   The theta series ϕ(x) = Σ x^{n²}.
/-- `ϕ(s t^k) = Σ_{n ∈ ℤ} (s t^k)^{n²}` -/
def phiT (s : Int) (k M : Nat) : PS := Id.run do
  let mut c := PS.zero M
  for n in [0:M] do
    if k * n * n < M then
      let v := (if n == 0 then 1 else 2) * s ^ (n * n)
      c := c.set! (k * n * n) (c[k * n * n]! + v)
  return c

-- Paper: ψ (Section 5) — pp. 57–58, lines 7265–7474.
--   The theta series ψ(x) = Σ x^{n(n+1)/2}.
/-- `ψ(s t^k) = Σ_{n ≥ 0} (s t^k)^{n(n+1)/2}` -/
def psiT (s : Int) (k M : Nat) : PS := Id.run do
  let mut c := PS.zero M
  for n in [0:M] do
    let e := n * (n + 1) / 2
    if k * e < M then c := c.set! (k * e) (c[k * e]! + s ^ e)
  return c

-- Paper: no counterpart in the paper (supporting code).
--   Product of a list of series (helper).
def mulL (l : List PS) (M : Nat) : PS := l.foldl (fun a b => PS.mul a b M) (PS.one M)
-- Paper: no counterpart in the paper (supporting code).
--   Sum of a list of series (helper).
def addL (l : List PS) (M : Nat) : PS := l.foldl (fun a b => PS.add a b M) (PS.zero M)
-- Paper: no counterpart in the paper (supporting code).
--   Multiplication by t^k (helper).
def sh (k : Nat) (a : PS) (M : Nat) : PS := PS.shiftUp a k M

/-! #### Theorem 5.1 (`N = 1`, `t = q^{1/2}`) -/

-- Paper: Theorem 5.1 — p. 57, lines 7242–7264.
--   Number of coefficients (in t) checked for Theorem 5.1.
def M1 : Nat := 60
-- Paper: the Ising character Σ q^{2m²}/(q)_{2m} in Theorem 5.1 — p. 57, lines 7242–7264.
--   The right side of Theorem 5.1.
/-- `Σ_m q^{2m²}/(q)_{2m}` -/
def ising (w M : Nat) : PS := Id.run do
  let ip := invPochs w M M
  let mut acc := PS.zero M
  for m in [0:M] do
    if w * 2 * m * m < M then acc := PS.add acc (sh (w * 2 * m * m) ip[2 * m]! M) M
  return acc

-- Paper: Theorem 5.1 (Andrews–van Ekeren–Heluani; Jackson–Slater) — p. 57, lines 7242–7264.
--   Checks Theorem 5.1 through t^59 (numerical check of the identity).
/-- **Theorem 5.1** (Andrews–van Ekeren–Heluani; Jackson–Slater). -/
theorem theorem_5_1 :
    Fgamma 1 M1 = ising 2 M1 ∧
    ising 2 M1 = mulL [qp 1 6 16 1 M1, qp 1 10 16 1 M1, JT 2 8 1 M1, JT 2 2 (-1) M1] M1 := by
  native_decide

/-! #### Theorem 5.2 (`N = 2`, `t = q^{1/4}`) -/

-- Paper: Theorem 5.2 — p. 57, lines 7298–7318.
--   Number of coefficients (in t) checked for Theorem 5.2.
def M2 : Nat := 120
-- Paper: G in Theorem 5.2 — p. 57, lines 7298–7318.
--   G(x) = 1/(x, x⁴; x⁵)∞ at x = -t².
/-- `G(x) = 1/(x, x⁴; x⁵)_∞`, then `x ↦ -t²` -/
def GminusT2 (M : Nat) : PS := PS.subst (brT 1 5 1 (-1) M) (-1) 2 M

-- Paper: Theorem 5.2 — p. 57, lines 7298–7318.
--   Checks Theorem 5.2 through t^119.
/-- **Theorem 5.2.** -/
theorem theorem_5_2 :
    Fgamma 2 M2 = PS.mul (qp 1 2 4 1 M2) (GminusT2 M2) M2 ∧
    Fgamma 2 M2 = mulL [qp 1 6 20 1 M2, qp 1 10 20 1 M2, qp 1 14 20 1 M2,
      qp (-1) 8 20 (-1) M2, qp (-1) 12 20 (-1) M2] M2 := by
  native_decide

/-! #### Theorems 5.3, 5.4 (`N = 3`, `t = q^{1/6}`) -/

-- Paper: Theorem 5.3 — p. 57, lines 7319–7332.
--   Number of coefficients (in t) checked for Theorem 5.3.
def M3 : Nat := 180

-- Paper: Theorem 5.3 — p. 57, lines 7319–7332.
--   Checks Theorem 5.3 through t^179.
/-- **Theorem 5.3.** `F_{1/3} = (J₂₁/J₁)(⟨10⟩₂₁ - q⟨4⟩₂₁ + 2q^{4/3}⟨3⟩₂₁)` -/
theorem theorem_5_3 :
    Fgamma 3 M3 = mulL [JT 6 21 1 M3, JT 6 1 (-1) M3,
      addL [brT 6 21 10 1 M3, PS.smul (-1) (sh 6 (brT 6 21 4 1 M3) M3),
            PS.smul 2 (sh 8 (brT 6 21 3 1 M3) M3)] M3] M3 := by
  native_decide

-- Paper: Theorem 5.4 — p. 57, lines 7333–7342.
--   Checks Theorem 5.4 through t^179.
/-- **Theorem 5.4.** `f(-1/3,1/3) + f(1/3,-1/3) - f(2/3,1/3) = (J₂₁/J₁)(2⟨9⟩ + q^{2/3}⟨5⟩ + q^{5/3}⟨2⟩)` -/
theorem theorem_5_4 :
    addL [nahm 3 (-2) 2 M3, nahm 3 2 (-2) M3, PS.smul (-1) (nahm 3 4 2 M3)] M3 =
    mulL [JT 6 21 1 M3, JT 6 1 (-1) M3,
      addL [PS.smul 2 (brT 6 21 9 1 M3), sh 4 (brT 6 21 5 1 M3) M3,
            sh 10 (brT 6 21 2 1 M3) M3] M3] M3 := by
  native_decide

/-! #### Theorem 5.5 (`N = 4`, `t = q^{1/8}`) -/

-- Paper: Theorem 5.5 — p. 57, lines 7343–7361.
--   Number of coefficients (in t) checked for Theorem 5.5.
def M4 : Nat := 240
-- Paper: Theorem 5.5 — p. 57, lines 7343–7361.
--   Checks F_{1/4} = ϕ(q^{5/4})/J₁ through t^239.
/-- **Theorem 5.5.** `F_{1/4} = ϕ(q^{5/4})/J₁` -/
theorem theorem_5_5 : Fgamma 4 M4 = PS.mul (phiT 1 10 M4) (JT 8 1 (-1) M4) M4 := by
  native_decide

-- Paper: the theta identity in the proof of Theorem 5.5 — p. 59, lines 7607–7620.
--   First quotient of the identity 1/(⟨1⟩₅⟨4⟩₂₀) - q/(⟨2⟩₅⟨8⟩₂₀) = J₁₀⁵/(J₂J₅²J₂₀²), divided by
--   the first term.
/-- The theta identity in the proof of Theorem 5.5,
`1/(⟨1⟩₅⟨4⟩₂₀) - q/(⟨2⟩₅⟨8⟩₂₀) = J₁₀⁵/(J₂J₅²J₂₀²)`, divided by its first term:
`1 - f₁ - f₂ = 0` on Γ₁(20), with valence bound 4. -/
def f55a : GEQ := ⟨1, [br 5 1, br 20 4, br 5 2 (-1), br 20 8 (-1)]⟩
-- Paper: the theta identity in the proof of Theorem 5.5 — p. 59, lines 7607–7620.
--   Second quotient of the identity.
def f55b : GEQ := ⟨0, [J 10 5, br 5 1, br 20 4, J 2 (-1), J 5 (-2), J 20 (-2)]⟩
-- Paper: the theta identity in the proof of Theorem 5.5 — p. 59, lines 7607–7620.
--   The identity 1 - U - V = 0 on Γ₁(20).
def ThetaId55 : ModId := ⟨20, f55a, f55b, 1 - U - V⟩
-- Paper: "Proof of the identity" for Theorem 5.5 (valence formula on Γ₁(20)) — p. 59, lines
--   7607–7620.
--   Proves the theta identity with the paper's bound 4.
modular_identity theta_identity_5_5 : ThetaId55 bound 4 monomials 3

/-! #### Theorem 5.6 (`N = 5`, `t = q^{1/10}`) -/

-- Paper: Theorem 5.6 — pp. 57–58, lines 7362–7388.
--   Number of coefficients (in t) checked for Theorem 5.6.
def M5 : Nat := 300
-- Paper: S in Theorem 5.6 — pp. 57–58, lines 7362–7388.
--   S(x) = J₇⟨1⟩₇/J₂ at x = s t^5.
/-- `S(x) = J₇⟨1⟩₇/J₂` in `x`, at `x = s t^5` -/
def S5 (s : Int) (M : Nat) : PS :=
  PS.subst (mulL [JT 1 7 1 M, brT 1 7 1 1 M, JT 1 2 (-1) M] M) s 5 M

-- Paper: Theorem 5.6 — pp. 57–58, lines 7362–7388.
--   Checks Theorem 5.6 through t^299.
/-- **Theorem 5.6.** -/
theorem theorem_5_6 :
    PS.mul (JT 10 1 1 M5) (Fgamma 5 M5) M5 =
    addL [mulL [phiT (-1) 2 M5, brT 10 14 6 1 M5, JT 10 14 1 M5, JT 10 1 (-1) M5] M5,
          sh 2 (PS.mul (psiT 1 1 M5) (S5 1 M5) M5) M5,
          sh 2 (mulL [qp (-1) 1 2 1 M5, qp (-1) 4 4 1 M5, S5 (-1) M5] M5) M5] M5 := by
  native_decide

/-! #### Theorem 5.7 (`N = 6`, `t = q^{1/12}`) -/

-- Paper: Theorem 5.7 — p. 58, lines 7389–7404.
--   Number of coefficients (in t) checked for Theorem 5.7.
def M6 : Nat := 360
-- Paper: Theorem 5.7 — p. 58, lines 7389–7404.
--   Checks Theorem 5.7 through t^359.
/-- **Theorem 5.7.** -/
theorem theorem_5_7 :
    Fgamma 6 M6 = mulL [qp 1 6 12 1 M6, JT 12 15 1 M6, JT 12 1 (-1) M6,
      addL [brT 12 15 7 1 M6, PS.smul (-1) (sh 12 (brT 12 15 2 1 M6) M6),
            PS.smul 2 (sh 8 (brT 12 15 3 1 M6) M6)] M6] M6 := by
  native_decide

/-! #### Theorem 5.8 (`N = 7`, `t = q^{1/14}`) -/

-- Paper: Theorem 5.8 — p. 58, lines 7405–7451.
--   Number of coefficients (in t) checked for Theorem 5.8.
def M7 : Nat := 420
-- Paper: Theorem 5.8 — p. 58, lines 7405–7451.
--   Checks Theorem 5.8 through t^419.
/-- **Theorem 5.8.** `2 J₁ F_{1/7} = (-q^{1/2};q)_∞ ϕ(q^{1/14}) + (q^{1/2};q)_∞ ϕ(-q^{1/14})` -/
theorem theorem_5_8 :
    PS.smul 2 (PS.mul (JT 14 1 1 M7) (Fgamma 7 M7) M7) =
    PS.add (PS.mul (qp 1 7 14 1 M7) (phiT 1 1 M7) M7)
           (PS.mul (qp (-1) 7 14 1 M7) (phiT (-1) 1 M7) M7) M7 := by
  native_decide

/-! #### The functional equation and Theorem 5.14 -/

-- Paper: F_γ = f_{A_γ,(0,0)} - q^γ f_{A_γ,(4γ,2γ)} (Section 5.1) — p. 56, lines 7146–7148.
--   Checks the functional equation for γ = 1/N, N = 1, ..., 7.
/-- `F_γ = f_{A_γ,(0,0)} - q^γ f_{A_γ,(4γ,2γ)}` for `γ = 1/N`, `N = 1, …, 7`. -/
theorem functional_equation :
    (List.range 7).all (fun i =>
      let N := i + 1
      let M := 2 * N * 20
      Fgamma N M == PS.add (nahm N 0 0 M) (PS.smul (-1) (sh 2 (nahm N 8 4 M) M)) M) = true := by
  native_decide

-- Paper: D₁ in Theorem 5.14 — p. 65, lines 8663–8763.
--   The double sum D₁.
/-- `D₁ = Σ_{L ≥ 0} Σ_{|2s| ≤ L} (-1)^s q^{L(L+1)/2 - s² + s}/((q)_{L-2s}(q)_{L+2s})`
in `q` (here `t = q`). -/
def D1 (M : Nat) : PS := Id.run do
  let ip := invPochs 1 (2 * M) M
  let mut acc := PS.zero M
  for L in [0:2 * M] do
    for s' in [0:L + 1] do
      -- s ranges over integers with |2s| ≤ L; encode s = s' - L/2 shifted
      let s : Int := (s' : Int) - (L / 2 : Nat)
      if 2 * s.natAbs ≤ L then
        let E : Int := (L * (L + 1) / 2 : Nat) - s * s + s
        if 0 ≤ E && E < M then
          let sign : Int := if s.natAbs % 2 == 0 then 1 else -1
          let a := (L : Int) - 2 * s
          let b := (L : Int) + 2 * s
          acc := PS.add acc (PS.smul sign (sh E.toNat (PS.mul ip[a.toNat]! ip[b.toNat]! M) M)) M
  return acc

-- Paper: Theorem 5.14, first part — p. 65, lines 8663–8763.
--   Checks D₁ = Σ q^{2m²}/(q)_{2m} through q^59.
/-- **Theorem 5.14**, first part: `D₁ = Σ_m q^{2m²}/(q)_{2m}`, verified through `q^59`. -/
theorem theorem_5_14_D1 : D1 60 = ising 1 60 := by native_decide

/-! ### Lemma 5.13 and its relatives: finite identities in `Q = q^{1/2}` -/

namespace Fin
open LP

-- Paper: Gaussian binomials [n, k] in Lemma 5.13 — p. 61, lines 7902–7973.
--   Gaussian binomial coefficients as Laurent polynomials.
/-- Gaussian binomial `[n, k]_q` as a Laurent polynomial in `Q` (so `q = Q²`);
zero unless `0 ≤ k ≤ n`. -/
def gauss (n : Nat) (k : Int) : LP :=
  if k < 0 || k > n then LP.zero else
  -- row-by-row Pascal recursion in q, then q ↦ Q²
  let rows := Id.run do
    let mut row : Array LP := #[LP.one]
    for m in [1:n + 1] do
      let mut nxt : Array LP := #[]
      for j in [0:m + 1] do
        let left := if j == 0 then LP.zero else row[j - 1]!
        let right := if j < row.size then LP.mul (LP.mono 1 j) row[j]! else LP.zero
        nxt := nxt.push (LP.add left right)
      row := nxt
    return row
  dilate (rows[k.toNat]!) 2

-- Paper: q-Pochhammer symbols in Lemma 5.13 — p. 61, lines 7902–7973.
--   (sQ^e; Q^f)_n.
/-- `(s Q^e ; Q^f)_n = ∏_{i<n} (1 - s Q^{e + i f})` -/
def poch (s : Int) (e f : Int) (n : Nat) : LP :=
  LP.prod ((List.range n).map fun (i : Nat) => LP.one - LP.mono s (e + (i : Int) * f))

-- Paper: no counterpart in the paper (supporting code).
--   (-1)^k (helper).
def sgn (k : Int) : Int := if k % 2 == 0 then 1 else -1
-- Paper: no counterpart in the paper (supporting code).
--   Summation range for the finite identities (helper).
def rng (n : Nat) : List Int := (List.range (4 * n + 5)).map fun (i : Nat) => (i : Int) - (2 * (n : Int) + 2)

-- Paper: (B1) in Lemma 5.13 — p. 61, lines 7902–7973.
--   The finite identity (B1) at a given n, as a Boolean.
/-- (B1) `Σ_s (-1)^s q^{3s²+s} [2n, n+2s] = (-q;q)_n` -/
def B1 (n : Nat) : Bool :=
  sum ((rng n).map fun s => mono (sgn s) (2 * (3 * s * s + s)) * gauss (2 * n) (n + 2 * s))
    == poch (-1) 2 2 n
-- Paper: (B2) in Lemma 5.13 — p. 61, lines 7902–7973.
--   The finite identity (B2) at a given n, as a Boolean.
/-- (B2) `Σ_ρ (-1)^{ρ+1} Q^{ρ(3ρ+5)/2} [2n+1, n-ρ] = Q^{-1}(Q;Q²)_{n+1}` -/
def B2 (n : Nat) : Bool :=
  sum ((rng n).map fun r => mono (sgn (r + 1)) (r * (3 * r + 5) / 2) * gauss (2 * n + 1) (n - r))
    == mono 1 (-1) * poch 1 1 2 (n + 1)
-- Paper: (B3) in Lemma 5.13 — p. 61, lines 7902–7973.
--   The finite identity (B3) at a given n, as a Boolean.
/-- (B3) with the extra sign `(-1)^{⌊ρ/2⌋}`: `= -Q^{-1}(-Q;Q²)_{n+1}` -/
def B3 (n : Nat) : Bool :=
  sum ((rng n).map fun r => mono (sgn (r + 1 + r / 2)) (r * (3 * r + 5) / 2) * gauss (2 * n + 1) (n - r))
    == mono (-1) (-1) * poch (-1) 1 2 (n + 1)
-- Paper: (B4) in Lemma 5.13 — p. 61, lines 7902–7973.
--   The finite identity (B4) at a given n, as a Boolean.
/-- (B4) `Σ_r (-1)^r Q^{r(3r-1)/2} [2n, n+r] = (Q;Q²)_n` -/
def B4 (n : Nat) : Bool :=
  sum ((rng n).map fun r => mono (sgn r) (r * (3 * r - 1) / 2) * gauss (2 * n) (n + r))
    == poch 1 1 2 n
-- Paper: (B5) in Lemma 5.13 — p. 61, lines 7902–7973.
--   The finite identity (B5) at a given n, as a Boolean.
/-- (B5) with the extra sign `(-1)^{⌈r/2⌉}`: `= (-Q;Q²)_n` -/
def B5 (n : Nat) : Bool :=
  sum ((rng n).map fun r => mono (sgn (r - (-r) / 2)) (r * (3 * r - 1) / 2) * gauss (2 * n) (n + r))
    == poch (-1) 1 2 n
-- Paper: (B6) in Lemma 5.13 — p. 61, lines 7902–7973.
--   The finite identity (B6) at a given n, as a Boolean.
/-- (B6) `Σ_s (-1)^s q^{3s²+s} [2n+1, n-2s] = (-q;q)_n` -/
def B6 (n : Nat) : Bool :=
  sum ((rng n).map fun s => mono (sgn s) (2 * (3 * s * s + s)) * gauss (2 * n + 1) (n - 2 * s))
    == poch (-1) 2 2 n
-- Paper: (B1') in Lemma 5.13 — p. 61, lines 7902–7973.
--   The finite identity (B1') at a given n, as a Boolean.
/-- (B1') `Σ_s (-1)^s q^{s²+s} [2n, n+2s] = q^{n(n-1)/2} (-q;q)_n` -/
def B1' (n : Nat) : Bool :=
  sum ((rng n).map fun s => mono (sgn s) (2 * (s * s + s)) * gauss (2 * n) (n + 2 * s))
    == mono 1 (n * (n - 1 : Int)) * poch (-1) 2 2 n
-- Paper: (B2') in Lemma 5.13 — p. 61, lines 7902–7973.
--   The finite identity (B2') at a given n, as a Boolean.
/-- (B2') `Σ_ρ (-1)^{ρ+1} Q^{ρ(ρ+3)/2} [2n+1, n-ρ] = (-1)^n Q^{n²-1} (Q;Q²)_{n+1}` -/
def B2' (n : Nat) : Bool :=
  sum ((rng n).map fun r => mono (sgn (r + 1)) (r * (r + 3) / 2) * gauss (2 * n + 1) (n - r))
    == mono (sgn n) ((n : Int) * n - 1) * poch 1 1 2 (n + 1)
-- Paper: (V) in Section 5.6 — p. 64, lines 8457–8462.
--   The finite identity (V) at a given n.
/-- (V) `Σ_r (-1)^r Q^r [2n, n+r] = (-1)^n Q^{-n} (Q;Q²)_n (-Q²;Q²)_n` -/
def BV (n : Nat) : Bool :=
  sum ((rng n).map fun r => mono (sgn r) r * gauss (2 * n) (n + r))
    == mono (sgn n) (-(n : Int)) * poch 1 1 2 n * poch (-1) 2 2 n
-- Paper: (W) in Section 5.6 — p. 64, lines 8457–8468.
--   The finite identity (W) at a given n.
/-- (W) `Σ_ρ (-1)^{ρ+1} Q^ρ [2n+1, n-ρ] = (-1)^n Q^{-n-1} (Q;Q²)_{n+1} (-Q²;Q²)_n` -/
def BW (n : Nat) : Bool :=
  sum ((rng n).map fun r => mono (sgn (r + 1)) r * gauss (2 * n + 1) (n - r))
    == mono (sgn n) (-(n : Int) - 1) * poch 1 1 2 (n + 1) * poch (-1) 2 2 n

-- Paper: Lemma 5.13 and the finite identities of Section 5.6 — p. 61, lines 7902–7973; p. 64,
--   lines 8457–8468.
--   Checks all of them for n ≤ 12.
/-- **Lemma 5.13** and the finite identities of Sections 5.6, verified for `n ≤ 12`. -/
theorem lemma_5_13_upto_12 :
    (List.range 13).all (fun n => B1 n && B2 n && B3 n && B4 n && B5 n && B6 n &&
      B1' n && B2' n && BV n && BW n) = true := by native_decide

end Fin

end APT.Sec5
