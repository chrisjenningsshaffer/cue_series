/-
  Section 3 of the paper: congruences for `k`-elongated plane partition diamonds.

      Σ d_k(n) q^n = D_k(q) = J₂^k / J₁^{3k+1}.

  Formalized here:
  * the statements of Theorems 3.1, 3.8, 3.15, 3.16, 3.17 (as `Prop`s);
  * their arithmetic skeleton, fully proved: the recursions for `λ_a` and the
    identities `12 λ_a - 1 = 7·5^a, 11·5^a` (resp. `5·7^a, 11·7^a`), and
    `0 < λ_a < 5^a` (resp. `7^a`), for every `a`;
  * the setup identities on X₀(10) proved by the valence principle:
    `z = 1 + 5x` and the degree-5 modular equation for `x`;
  * the setup on X₀(14): `x = (z-1)/7`, `y = (y₀-1)/8` have integer coefficients
    (checked to a finite order);
  * every displayed congruence, verified for all arguments in a finite range.
  The inductive "localization" argument itself (Theorems 3.2–3.7, 3.9–3.14,
  3.18–3.23) is not formalized.
-/
import APT.Sec2.Basic

namespace APT.Sec3

/-! ### The generating function -/

-- Paper: D_k(q) = (q²;q²)∞^k / (q;q)∞^{3k+1} (start of Section 3) — p. 33, lines 3983–3992.
--   The generating function D_k(q) modulo q^M (optionally with coefficients mod m).
/-- `D_k(q) = J₂^k / J₁^{3k+1}` modulo `q^M`, with coefficients reduced modulo `m`
(`m = 0` gives the exact coefficients). -/
def Dk (k M : Nat) (m : Int) : PS :=
  let J1 := pentagonal M
  let J2 := PS.subst J1 1 2 M
  PS.mulMod (PS.powMod J2 M m k) (PS.powMod (PS.invMod J1 M m) M m (3 * k + 1)) M m

-- Paper: d_k(n), the k-elongated plane partition diamonds — p. 33, lines 3983–3992.
--   The numbers d_k(n), exactly.
/-- `d_k(n)`, exactly. -/
def dk (k n : Nat) : Int := (Dk k (n + 1) 0)[n]!

-- Paper: Section 3 (values of d_1) — p. 33, lines 3983–3992.
--   Checks the first values 1, 4, 13, 36, 90, 208, 455, 948 of d_1(n).
example : (List.range 8).map (dk 1) = [1, 4, 13, 36, 90, 208, 455, 948] := by native_decide

-- Paper: "T0 begins 248030x⁴" (Section 3.3.2) — p. 41, line 4865.
--   Checks that d_15(4) = 248030, the leading coefficient quoted in Section 3.3.2.
/-- The paper notes that the fundamental relation `T₀` for `k = 15` begins with
`248030 x⁴`, whose coefficient is `d₁₅(4)`. -/
example : dk 15 4 = 248030 := by native_decide

/-! ### Statements -/

-- Paper: Theorem 3.1 — pp. 33–34, lines 4024–4043.
--   The statement of Theorem 3.1 as a Lean proposition (all a, n).
/-- **Theorem 3.1.** If `12 n ≡ 1 (mod 5^a)` then `5^⌊a/2⌋ ∣ d₁(n)`. -/
def Theorem_3_1 : Prop :=
  ∀ a n : Nat, 1 ≤ a → 1 ≤ n → (12 * n) % 5 ^ a = 1 → (5 : Int) ^ (a / 2) ∣ dk 1 n

-- Paper: Theorem 3.8 — p. 37, lines 4440–4450.
--   The statement of Theorem 3.8 as a Lean proposition.
/-- **Theorem 3.8.** If `12 n ≡ 1 (mod 7^a)` then `7^⌊a/2⌋ ∣ d₁(n)`. -/
def Theorem_3_8 : Prop :=
  ∀ a n : Nat, 1 ≤ a → 1 ≤ n → (12 * n) % 7 ^ a = 1 → (7 : Int) ^ (a / 2) ∣ dk 1 n

-- Paper: Theorem 3.15 — p. 39, lines 4769–4773.
--   The statement of Theorem 3.15 as a Lean proposition.
/-- **Theorem 3.15.** If `24 n ≡ 16 (mod 5^a)` then `5^⌊(a+1)/2⌋ ∣ d₁₅(n)`. -/
def Theorem_3_15 : Prop :=
  ∀ a n : Nat, 1 ≤ a → (24 * n) % 5 ^ a = 16 % 5 ^ a → (5 : Int) ^ ((a + 1) / 2) ∣ dk 15 n

-- Paper: Theorem 3.16 — p. 39, lines 4774–4777.
--   The statement of Theorem 3.16 as a Lean proposition.
/-- **Theorem 3.16.** If `24 n ≡ 20 (mod 5^a)` then `5^⌊(a-1)/2⌋ ∣ d₁₉(n)`. -/
def Theorem_3_16 : Prop :=
  ∀ a n : Nat, 1 ≤ a → (24 * n) % 5 ^ a = 20 % 5 ^ a → (5 : Int) ^ ((a - 1) / 2) ∣ dk 19 n

-- Paper: Theorem 3.17 — pp. 39–40, lines 4778–4813.
--   The statement of Theorem 3.17 as a Lean proposition.
/-- **Theorem 3.17.** If `24 n ≡ 26 (mod 5^a)` then `5^(⌊a/2⌋+1) ∣ d₂₅(n)`. -/
def Theorem_3_17 : Prop :=
  ∀ a n : Nat, 1 ≤ a → (24 * n) % 5 ^ a = 26 % 5 ^ a → (5 : Int) ^ (a / 2 + 1) ∣ dk 25 n

/-! ### The progressions `λ_a` (fully proved) -/

-- Paper: λ_a in Section 3.1.1 — p. 34, lines 4085–4088.
--   The recursion λ₁ = 3, λ_{2b} = λ_{2b-1} + 4·5^{2b-1}, λ_{2b+1} = λ_{2b} + 2·5^{2b}.
/-- `λ₁ = 3`, `λ_{2b} = λ_{2b-1} + 4·5^{2b-1}`, `λ_{2b+1} = λ_{2b} + 2·5^{2b}`. -/
def lam5 : Nat → Nat
  | 0 => 0
  | 1 => 3
  | a + 2 => lam5 (a + 1) + (if (a + 2) % 2 == 0 then 4 else 2) * 5 ^ (a + 1)

-- Paper: λ_a in Section 3.1.1 — p. 34, lines 4085–4088.
--   Proves 12λ_a ≡ 1 (mod 5^a) for the recursion (all a).
theorem lam5_spec (a : Nat) (ha : 1 ≤ a) :
    12 * lam5 a = (if a % 2 == 1 then 7 else 11) * 5 ^ a + 1 := by
  induction a with
  | zero => omega
  | succ n ih =>
    cases n with
    | zero => simp [lam5]
    | succ n =>
      have ih := ih (by omega)
      simp only [lam5] at ih ⊢
      rw [Nat.pow_succ 5 (n + 1)]
      by_cases h : n % 2 = 0
      · have h1 : (n + 1) % 2 = 1 := by omega
        have h2 : (n + 2) % 2 = 0 := by omega
        simp [h1, h2] at ih ⊢
        omega
      · have h1 : (n + 1) % 2 = 0 := by omega
        have h2 : (n + 2) % 2 = 1 := by omega
        simp [h1, h2] at ih ⊢
        omega

-- Paper: "Let λ_a be the integer in (0, 5^a) with 12λ_a ≡ 1" — p. 34, lines 4085–4088.
--   Proves λ_a is the least positive solution, as the paper defines it (all a).
/-- `12 λ_a ≡ 1 (mod 5^a)` and `0 < λ_a < 5^a`: `λ_a` is the least positive solution. -/
theorem lam5_progression (a : Nat) (ha : 1 ≤ a) :
    (12 * lam5 a) % 5 ^ a = 1 ∧ 0 < lam5 a ∧ lam5 a < 5 ^ a := by
  have h := lam5_spec a ha
  have hp : 5 ≤ 5 ^ a := by
    have := Nat.pow_le_pow_right (show 0 < 5 by decide) ha
    simpa using this
  split at h
  all_goals
    refine ⟨?_, by omega, by omega⟩
    rw [h, Nat.add_comm, Nat.add_mul_mod_self_right]
    exact Nat.mod_eq_of_lt (by omega)

-- Paper: λ_a in Section 3.2.1 — p. 37, lines 4489–4491.
--   The recursion for λ_a modulo powers of 7.
/-- `λ₁ = 3`, `λ_{2b} = λ_{2b-1} + 6·7^{2b-1}`, `λ_{2b+1} = λ_{2b} + 2·7^{2b}`. -/
def lam7 : Nat → Nat
  | 0 => 0
  | 1 => 3
  | a + 2 => lam7 (a + 1) + (if (a + 2) % 2 == 0 then 6 else 2) * 7 ^ (a + 1)

-- Paper: λ_a in Section 3.2.1 — p. 37, lines 4489–4491.
--   Proves 12λ_a ≡ 1 (mod 7^a) (all a).
theorem lam7_spec (a : Nat) (ha : 1 ≤ a) :
    12 * lam7 a = (if a % 2 == 1 then 5 else 11) * 7 ^ a + 1 := by
  induction a with
  | zero => omega
  | succ n ih =>
    cases n with
    | zero => simp [lam7]
    | succ n =>
      have ih := ih (by omega)
      simp only [lam7] at ih ⊢
      rw [Nat.pow_succ 7 (n + 1)]
      by_cases h : n % 2 = 0
      · have h1 : (n + 1) % 2 = 1 := by omega
        have h2 : (n + 2) % 2 = 0 := by omega
        simp [h1, h2] at ih ⊢
        omega
      · have h1 : (n + 1) % 2 = 0 := by omega
        have h2 : (n + 2) % 2 = 1 := by omega
        simp [h1, h2] at ih ⊢
        omega

-- Paper: λ_a in Section 3.2.1 — p. 37, lines 4489–4491.
--   Proves λ_a is the least positive solution (all a).
theorem lam7_progression (a : Nat) (ha : 1 ≤ a) :
    (12 * lam7 a) % 7 ^ a = 1 ∧ 0 < lam7 a ∧ lam7 a < 7 ^ a := by
  have h := lam7_spec a ha
  have hp : 7 ≤ 7 ^ a := by
    have := Nat.pow_le_pow_right (show 0 < 7 by decide) ha
    simpa using this
  split at h
  all_goals
    refine ⟨?_, by omega, by omega⟩
    rw [h, Nat.add_comm, Nat.add_mul_mod_self_right]
    exact Nat.mod_eq_of_lt (by omega)

-- Paper: Table B.1 (the progressions n = 5^a N + λ_a) — pp. 143–145, lines 16553–16688.
--   Checks the first values of λ_a against Table B.1.
example : (List.range 9).map lam5 = [0, 3, 23, 73, 573, 1823, 14323, 45573, 358073] := by decide

/-! ### Setup identities on X₀(10) (valence principle) -/

-- Paper: x = η(2τ)η(10τ)³/(η(τ)³η(5τ)) in Section 3.1.1 — p. 34, lines 4044–4073.
--   The Hauptmodul x of X₀(10).
/-- `x = η(2τ)η(10τ)³/(η(τ)³η(5τ))` -/
def x10 : GEQ := ⟨1, [J 2, J 10 3, J 1 (-3), J 5 (-1)]⟩
-- Paper: z = η(2τ)⁵η(5τ)/(η(τ)⁵η(10τ)) in Section 3.1.1 — p. 34, lines 4044–4073.
--   The function z.
/-- `z = η(2τ)⁵η(5τ)/(η(τ)⁵η(10τ))` -/
def z10 : GEQ := ⟨0, [J 2 5, J 5, J 1 (-5), J 10 (-1)]⟩

-- Paper: "z = 1 + 5x" (Section 3.1.1) — p. 34, line 4077.
--   The identity z = 1 + 5x as an instance of the valence method.
/-- `z = 1 + 5x` -/
def Z10 : ModId := ⟨10, z10, x10, U - 1 - 5*V⟩
-- Paper: "z = 1 + 5x" (Section 3.1.1) — p. 34, line 4077.
--   Proves z = 1 + 5x (all coefficients vanish).
modular_identity_auto z_eq_one_add_five_x : Z10 monomials 3

-- Paper: the modular equation x⁵ + Σ a_j(x(5τ)) x^j = 0 with a_0, ..., a_4 (Section 3.1.1) — p.
--   34, lines 4117–4139.
--   The modular equation of X₀(10) of degree 5 with the printed a_j.
/-- The modular equation `x⁵ + Σ_{j=0}^{4} a_j(x(5τ)) x^j = 0` of Section 3.1.1. -/
def ModEq10 : ModId := ⟨50, x10, x10.dilate 5,
  U^5 - (V + 20*V^2 + 150*V^3 + 500*V^4 + 625*V^5)
      - U*(15*V + 305*V^2 + 2325*V^3 + 7875*V^4 + 10000*V^5)
      - U^2*(85*V + 1750*V^2 + 13525*V^3 + 46500*V^4 + 60000*V^5)
      - U^3*(215*V + 4475*V^2 + 35000*V^3 + 122000*V^4 + 160000*V^5)
      - U^4*(205*V + 4300*V^2 + 34000*V^3 + 120000*V^4 + 160000*V^5)⟩
-- Paper: the modular equation of Section 3.1.1 ("proved by the valence formula") — p. 34, lines
--   4117–4139.
--   Proves the modular equation (every coefficient of the expansion vanishes; bound computed:
--   405).
modular_identity_auto modular_equation_X0_10 : ModEq10 monomials 26

-- Paper: A = η(2τ)η(25τ)⁴/(η(τ)⁴η(50τ)) = q² D₁(q)/D₁(q²⁵) — p. 34, lines 4044–4073.
--   Checks that A is an eta quotient whose written q-power is the forced one.
/-- `A = η(2τ)η(25τ)⁴/(η(τ)⁴η(50τ)) = q² D₁(q)/D₁(q²⁵)` is an eta quotient with no
extra power of `q`. -/
example : (GEQ.mk 2 [J 2, J 25 4, J 1 (-4), J 50 (-1)]).wellShifted 50 = true := by native_decide

/-! ### Setup on X₀(14) -/

-- Paper: the functions of Section 3.2.1 (X₀(14)) — p. 37, lines 4451–4485.
--   z = η(2τ)⁷η(7τ)/(η(τ)⁷η(14τ)).
def z14 : GEQ := ⟨0, [J 2 7, J 7, J 1 (-7), J 14 (-1)]⟩
-- Paper: the functions of Section 3.2.1 (X₀(14)) — p. 37, lines 4451–4485.
--   y₀ = η(2τ)⁴η(7τ)⁸/(η(τ)⁸η(14τ)⁴).
def y0_14 : GEQ := ⟨0, [J 2 4, J 7 8, J 1 (-8), J 14 (-4)]⟩

-- Paper: "x, y ∈ qZ[[q]]" (Section 3.2.1) — p. 37, line 4470.
--   Checks x = (z - 1)/7 and y = (y₀ - 1)/8 have integer coefficients and no constant term
--   (through q^399).
/-- `x = (z - 1)/7` and `y = (y₀ - 1)/8` lie in `q ℤ[[q]]` (checked through `q^399`). -/
theorem x14_y14_integral :
    ((z14.series 400).toList.drop 1).all (· % 7 == 0) = true ∧ (z14.series 400)[0]! = 1 ∧
    ((y0_14.series 400).toList.drop 1).all (· % 8 == 0) = true ∧ (y0_14.series 400)[0]! = 1 := by
  native_decide

-- Paper: A₁ = η(2τ)η(49τ)⁴/(η(τ)⁴η(98τ)) (Section 3.2.1) — p. 37, lines 4477–4482.
--   Checks A₁ is an eta quotient with the forced q-power.
/-- `A₁ = η(2τ)η(49τ)⁴/(η(τ)⁴η(98τ)) = q⁴ D₁(q)/D₁(q⁴⁹)` -/
example : (GEQ.mk 4 [J 2, J 49 4, J 1 (-4), J 98 (-1)]).wellShifted 98 = true := by native_decide

/-! ### Verified instances of the congruences

Each table holds the coefficients of `D_k` modulo `q^M`, reduced modulo the
modulus in question. -/

-- Paper: Table B.1 — pp. 143–145, lines 16553–16688.
--   Table of d_1(n) modulo 125, n < 15000.
def tab1_125 : PS := Dk 1 15000 125
-- Paper: Theorem 3.8 — p. 37, lines 4440–4450.
--   Table of d_1(n) modulo 49, n < 5000.
def tab1_49 : PS := Dk 1 5000 49

-- Paper: Theorem 3.1 ("In particular, for all n ≥ 0, d_1(25n + 23) ≡ 0 (mod 5), ...") — pp. 33–34,
--   lines 4024–4043.
--   Checks the three displayed congruences of Theorem 3.1 for n in the table range.
/-- Theorem 3.1, first cases: `d₁(25n+23) ≡ 0 (5)` for `n < 599`, `d₁(625n+573) ≡ 0 (25)`
for `n < 23`, and `d₁(15625n+14323) ≡ 0 (125)` for `n = 0`. -/
theorem thm_3_1_instances :
    (List.range 599).all (fun n => tab1_125[25*n+23]! % 5 == 0) = true ∧
    (List.range 23).all (fun n => tab1_125[625*n+573]! % 25 == 0) = true ∧
    tab1_125[14323]! % 125 = 0 := by native_decide

-- Paper: Theorem 3.1 — pp. 33–34, lines 4024–4043.
--   Checks Theorem 3.1 for every a and every n < 15000 (numerical check, not a proof for all n).
/-- Theorem 3.1 in full, for every `a` and every `n < 15000`. -/
theorem thm_3_1_below_15000 :
    (List.range 15000).all (fun n =>
      (List.range 7).all (fun a => a == 0 || n == 0 ||
        (12 * n) % 5 ^ a != 1 || tab1_125[n]! % (5 : Int) ^ (min (a / 2) 3) == 0)) = true := by
  native_decide

-- Paper: Theorem 3.8 ("In particular ...") — p. 37, lines 4440–4450.
--   Checks the displayed congruences of Theorem 3.8 in the table range.
/-- Theorem 3.8, first cases: `d₁(49n+45) ≡ 0 (7)` for `n < 101` and
`d₁(2401n+2201) ≡ 0 (49)` for `n < 2`. -/
theorem thm_3_8_instances :
    (List.range 101).all (fun n => tab1_49[49*n+45]! % 7 == 0) = true ∧
    (List.range 2).all (fun n => tab1_49[2401*n+2201]! % 49 == 0) = true := by native_decide

-- Paper: Theorem 3.15 — p. 39, lines 4769–4773.
--   Table of d_15(n) modulo 125.
def tab15 : PS := Dk 15 5300 125
-- Paper: Theorem 3.16 — p. 39, lines 4774–4777.
--   Table of d_19(n) modulo 25.
def tab19 : PS := Dk 19 2700 25
-- Paper: Theorem 3.17 — pp. 39–40, lines 4778–4813.
--   Table of d_25(n) modulo 125.
def tab25 : PS := Dk 25 1200 125

-- Paper: Theorem 3.15 — p. 39, lines 4769–4773.
--   Checks the first cases of Theorem 3.15 in the table range.
/-- Theorem 3.15, first cases. -/
theorem thm_3_15_instances :
    (List.range 1059).all (fun n => tab15[5*n+4]! % 5 == 0) = true ∧
    (List.range 42).all (fun n => tab15[125*n+84]! % 25 == 0) = true ∧
    (List.range 2).all (fun n => tab15[3125*n+2084]! % 125 == 0) = true := by native_decide

-- Paper: Theorem 3.16 — p. 39, lines 4774–4777.
--   Checks the first cases of Theorem 3.16 in the table range.
/-- Theorem 3.16, first cases. -/
theorem thm_3_16_instances :
    (List.range 21).all (fun n => tab19[125*n+105]! % 5 == 0) = true ∧
    tab19[2605]! % 25 = 0 := by native_decide

-- Paper: Theorem 3.17 — pp. 39–40, lines 4778–4813.
--   Checks the first cases of Theorem 3.17 in the table range.
/-- Theorem 3.17, first cases. -/
theorem thm_3_17_instances :
    (List.range 47).all (fun n => tab25[25*n+24]! % 25 == 0) = true ∧
    (List.range 2).all (fun n => tab25[625*n+574]! % 125 == 0) = true := by native_decide

end APT.Sec3
