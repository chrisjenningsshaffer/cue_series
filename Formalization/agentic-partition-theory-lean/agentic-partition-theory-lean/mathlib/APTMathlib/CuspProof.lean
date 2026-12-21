/-
  APTMathlib.CuspProof — the cusp table is proved correct (replacing the former axiom
  `cusp_table_correct`).

  * `sameCusp_iff_relDec`: classification of the cusps of Γ₁(N) (Diamond–Shurman,
    Prop. 3.8.3): `γ∞ ~ γ'∞` iff `c' ≡ ±c (mod N)` and `a' ≡ ±a (mod gcd(c, N))` (same sign).
    The hard direction builds an explicit element of Γ₁(N) from a Bézout relation.
  * `stabIn_iff`: `±γTʰγ⁻¹ ∈ Γ₁(N)` iff `N ∣ c²h` and (`N ∣ ach` or `N ∣ ach + 2`).
  * `isCuspSystem_of_check`: a finite, decidable check on the table implies
    `IsCuspSystem N (cuspEntries N)`.
-/
import APTMathlib.Lemmas
open Matrix CongruenceSubgroup
open scoped MatrixGroups

namespace APT.Analytic

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem mul_apply' (A B : SL(2, ℤ)) (i j : Fin 2) :
    (A * B) i j = A i 0 * B 0 j + A i 1 * B 1 j := by
  simp [Matrix.SpecialLinearGroup.coe_mul, Matrix.mul_apply, Fin.sum_univ_two]

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem det_SL (A : SL(2, ℤ)) : A 0 0 * A 1 1 - A 0 1 * A 1 0 = 1 := by
  have := A.2; rw [Matrix.det_fin_two] at this; exact this

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem inv_apply (A : SL(2, ℤ)) :
    A⁻¹ 0 0 = A 1 1 ∧ A⁻¹ 0 1 = -A 0 1 ∧ A⁻¹ 1 0 = -A 1 0 ∧ A⁻¹ 1 1 = A 0 0 := by
  have := Matrix.SpecialLinearGroup.SL2_inv_expl A
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp [this]

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem T_zpow_apply (j : ℤ) :
    (ModularGroup.T ^ j) 0 0 = 1 ∧ (ModularGroup.T ^ j) 0 1 = j ∧
    (ModularGroup.T ^ j) 1 0 = 0 ∧ (ModularGroup.T ^ j) 1 1 = 1 := by
  have := ModularGroup.coe_T_zpow j
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp [this]

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
/-- the entries of `γ T^h γ⁻¹` -/
theorem conj_T_apply (γ : SL(2, ℤ)) (h : ℤ) :
    (γ * ModularGroup.T ^ h * γ⁻¹) 0 0 = 1 - γ 0 0 * γ 1 0 * h ∧
    (γ * ModularGroup.T ^ h * γ⁻¹) 1 1 = 1 + γ 0 0 * γ 1 0 * h ∧
    (γ * ModularGroup.T ^ h * γ⁻¹) 1 0 = - (γ 1 0 * γ 1 0 * h) := by
  obtain ⟨t1, t2, t3, t4⟩ := T_zpow_apply h
  obtain ⟨i1, i2, i3, i4⟩ := inv_apply γ
  have hd := det_SL γ
  simp only [mul_apply', t1, t2, t3, t4, i1, i2, i3, i4]
  refine ⟨?_, ?_, ?_⟩ <;> first | linear_combination hd | ring

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem zmod_one_iff (x : ℤ) (N : ℕ) : (x : ZMod N) = 1 ↔ (N : ℤ) ∣ x - 1 := by
  rw [← Int.cast_one, ZMod.intCast_eq_intCast_iff_dvd_sub]
  constructor <;> intro h
  · have := dvd_neg.mpr h; simpa using this
  · have := dvd_neg.mpr h; simpa using this

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem zmod_zero_iff (x : ℤ) (N : ℕ) : (x : ZMod N) = 0 ↔ (N : ℤ) ∣ x :=
  ZMod.intCast_zmod_eq_zero_iff_dvd x N

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem mem_Gamma1_iff (N : ℕ) (g : SL(2, ℤ)) :
    g ∈ Gamma1 N ↔ (N : ℤ) ∣ g 0 0 - 1 ∧ (N : ℤ) ∣ g 1 1 - 1 ∧ (N : ℤ) ∣ g 1 0 := by
  rw [Gamma1_mem, zmod_one_iff, zmod_one_iff, zmod_zero_iff]

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem mem_Gamma_iff (N : ℕ) (g : SL(2, ℤ)) :
    g ∈ Gamma N ↔ (N : ℤ) ∣ g 0 0 - 1 ∧ (N : ℤ) ∣ g 0 1 ∧ (N : ℤ) ∣ g 1 0 ∧ (N : ℤ) ∣ g 1 1 - 1 := by
  rw [Gamma_mem, zmod_one_iff, zmod_one_iff, zmod_zero_iff, zmod_zero_iff]

-- Paper: the cusp lists of Appendix A — p. 104, lines 14703–14713.
--   Decision procedure for equivalence of cusps of Γ₁(N).
/-- decision procedure for `SameCusp` on first columns -/
def relDec (N : ℕ) (a c a' c' : ℤ) : Bool :=
  [(1 : ℤ), -1].any fun s => (s * c' - c) % (N : ℤ) == 0 && (s * a' - a) % ((Int.gcd c N : ℕ) : ℤ) == 0

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem relDec_iff (N : ℕ) (a c a' c' : ℤ) :
    relDec N a c a' c' = true ↔ ∃ s : ℤ, (s = 1 ∨ s = -1) ∧
      (N : ℤ) ∣ s * c' - c ∧ ((Int.gcd c N : ℕ) : ℤ) ∣ s * a' - a := by
  simp only [relDec, List.any_cons, List.any_nil, Bool.or_false, Bool.or_eq_true,
    Bool.and_eq_true, beq_iff_eq, ← Int.dvd_iff_emod_eq_zero]
  constructor
  · rintro (h | h)
    · exact ⟨1, Or.inl rfl, h⟩
    · exact ⟨-1, Or.inr rfl, h⟩
  · rintro ⟨s, (rfl | rfl), h⟩
    · exact Or.inl h
    · exact Or.inr h

-- Paper: the cusp lists of Appendix A — p. 104, lines 14703–14713.
--   Classification of cusps of Γ₁(N), one direction.
/-- **Classification, (⇒).** -/
theorem relDec_of_sameCusp (N : ℕ) (γ γ' : SL(2, ℤ)) (h : SameCusp N γ γ') :
    relDec N (γ 0 0) (γ 1 0) (γ' 0 0) (γ' 1 0) = true := by
  obtain ⟨g, hg, s, hs, h0, h1⟩ := h
  rw [mem_Gamma1_iff] at hg
  obtain ⟨g00, g11, g10⟩ := hg
  rw [mul_apply'] at h0 h1
  rw [relDec_iff]
  refine ⟨s, hs, ?_, ?_⟩
  · have e : s * γ' 1 0 - γ 1 0 = g 1 0 * γ 0 0 + (g 1 1 - 1) * γ 1 0 := by
      linear_combination -h1
    rw [e]
    exact dvd_add (dvd_mul_of_dvd_left g10 _) (dvd_mul_of_dvd_left g11 _)
  · have e : s * γ' 0 0 - γ 0 0 = (g 0 0 - 1) * γ 0 0 + g 0 1 * γ 1 0 := by
      linear_combination -h0
    rw [e]
    have hGN : ((Int.gcd (γ 1 0) N : ℕ) : ℤ) ∣ (N : ℤ) := Int.gcd_dvd_right
    have hGc : ((Int.gcd (γ 1 0) N : ℕ) : ℤ) ∣ γ 1 0 := Int.gcd_dvd_left
    exact dvd_add (dvd_mul_of_dvd_left (dvd_trans hGN g00) _) (dvd_mul_of_dvd_right hGc _)

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
/-- `SameCusp` composes. -/
theorem sameCusp_trans (N : ℕ) {γ₁ γ₂ γ : SL(2, ℤ)} (h₁ : SameCusp N γ₁ γ) (h₂ : SameCusp N γ₂ γ) :
    SameCusp N γ₁ γ₂ := by
  obtain ⟨g₁, hg₁, s₁, hs₁, a₁, c₁⟩ := h₁
  obtain ⟨g₂, hg₂, s₂, hs₂, a₂, c₂⟩ := h₂
  refine ⟨g₂⁻¹ * g₁, mul_mem (inv_mem hg₂) hg₁, s₁ * s₂, ?_, ?_, ?_⟩
  · rcases hs₁ with rfl | rfl <;> rcases hs₂ with rfl | rfl <;> norm_num
  all_goals
    have e₁ : γ₂ = g₂⁻¹ * (g₂ * γ₂) := by group
    have hss : s₂ * s₂ = 1 := by rcases hs₂ with rfl | rfl <;> norm_num
  · have k := congrArg (fun M : SL(2, ℤ) => M 0 0) e₁
    simp only [mul_apply' g₂⁻¹ (g₂ * γ₂), a₂, c₂] at k
    rw [mul_assoc, mul_apply' g₂⁻¹ (g₁ * γ₁), a₁, c₁]
    linear_combination (-(s₁ * s₂)) * k - (s₁ * (g₂⁻¹ 0 0 * γ 0 0 + g₂⁻¹ 0 1 * γ 1 0)) * hss
  · have k := congrArg (fun M : SL(2, ℤ) => M 1 0) e₁
    simp only [mul_apply' g₂⁻¹ (g₂ * γ₂), a₂, c₂] at k
    rw [mul_assoc, mul_apply' g₂⁻¹ (g₁ * γ₁), a₁, c₁]
    linear_combination (-(s₁ * s₂)) * k - (s₁ * (g₂⁻¹ 1 0 * γ 0 0 + g₂⁻¹ 1 1 * γ 1 0)) * hss


-- Paper: the cusp lists of Appendix A — p. 104, lines 14703–14713.
--   Classification of cusps of Γ₁(N), other direction (explicit matrix).
/-- **Classification, (⇐).**  Given the congruences, an explicit `g ∈ Γ₁(N)`:
`g = M H M⁻¹ T^j` with `M = T^j γ` and `H ∈ Γ(N)` built from a Bézout relation. -/
theorem sameCusp_of_relDec (N : ℕ) (γ γ' : SL(2, ℤ))
    (h : relDec N (γ 0 0) (γ 1 0) (γ' 0 0) (γ' 1 0) = true) : SameCusp N γ γ' := by
  rw [relDec_iff] at h
  obtain ⟨s, hs, h1, k, hk⟩ := h
  have hss : s * s = 1 := by rcases hs with rfl | rfl <;> norm_num
  have hbez := Int.gcd_eq_gcd_ab (γ 1 0) (N : ℤ)
  obtain ⟨u, hu⟩ : ∃ u, u = Int.gcdA (γ 1 0) N := ⟨_, rfl⟩
  obtain ⟨v, hv⟩ : ∃ v, v = Int.gcdB (γ 1 0) N := ⟨_, rfl⟩
  rw [← hu, ← hv] at hbez
  obtain ⟨M, hM⟩ : ∃ M : SL(2, ℤ), M = ModularGroup.T ^ (u * k) * γ := ⟨_, rfl⟩
  obtain ⟨t1, t2, t3, t4⟩ := T_zpow_apply (u * k)
  have M00 : M 0 0 = γ 0 0 + u * k * γ 1 0 := by rw [hM, mul_apply', t1, t2]; ring
  have M10 : M 1 0 = γ 1 0 := by rw [hM, mul_apply', t3, t4]; ring
  have hdM := det_SL M
  have hdγ' := det_SL γ'
  -- `w = s · (first column of γ')` is congruent to the first column of `M` mod `N`
  obtain ⟨e1, he1⟩ : (N : ℤ) ∣ s * γ' 1 0 - M 1 0 := by rw [M10]; exact h1
  obtain ⟨e0, he0⟩ : (N : ℤ) ∣ s * γ' 0 0 - M 0 0 := ⟨v * k, by
    rw [M00]; linear_combination hk + k * hbez⟩
  -- `(x, y) = M⁻¹ w`
  obtain ⟨x, hx⟩ : ∃ x, x = M 1 1 * (s * γ' 0 0) - M 0 1 * (s * γ' 1 0) := ⟨_, rfl⟩
  obtain ⟨y, hy⟩ : ∃ y, y = -(M 1 0 * (s * γ' 0 0)) + M 0 0 * (s * γ' 1 0) := ⟨_, rfl⟩
  obtain ⟨P, hP⟩ : ∃ P, P = s * (M 0 0 * γ' 1 1 - M 1 0 * γ' 0 1) := ⟨_, rfl⟩
  obtain ⟨Q, hQ⟩ : ∃ Q, Q = s * (M 0 1 * γ' 1 1 - M 1 1 * γ' 0 1) := ⟨_, rfl⟩
  have hPQ : x * P + y * Q = 1 := by
    rw [hx, hy, hP, hQ]
    linear_combination (s * s * (γ' 0 0 * γ' 1 1 - γ' 0 1 * γ' 1 0)) * hdM + (s * s) * hdγ' + hss
  have hx1 : (N : ℤ) ∣ x - 1 := ⟨M 1 1 * e0 - M 0 1 * e1, by
    rw [hx]; linear_combination M 1 1 * he0 - M 0 1 * he1 + hdM⟩
  have hy0 : (N : ℤ) ∣ y := ⟨-(M 1 0 * e0) + M 0 0 * e1, by
    rw [hy]; linear_combination -(M 1 0 * he0) + M 0 0 * he1⟩
  -- `H ∈ Γ(N)` with first column `(x, y)`
  let H : SL(2, ℤ) := ⟨!![x, -Q * (1 - x); y, P + Q * y], by
    rw [Matrix.det_fin_two_of]; linear_combination hPQ⟩
  have H00 : H 0 0 = x := by simp [H]
  have H01 : H 0 1 = -Q * (1 - x) := by simp [H]
  have H10 : H 1 0 = y := by simp [H]
  have H11 : H 1 1 = P + Q * y := by simp [H]
  have hH : H ∈ Gamma N := by
    rw [mem_Gamma_iff, H00, H01, H10, H11]
    refine ⟨hx1, ?_, hy0, ?_⟩
    · have : -Q * (1 - x) = Q * (x - 1) := by ring
      rw [this]; exact dvd_mul_of_dvd_right hx1 _
    · have : P + Q * y - 1 = -P * (x - 1) := by linear_combination hPQ
      rw [this]; exact dvd_mul_of_dvd_right hx1 _
  have hconj : M * H * M⁻¹ ∈ Gamma N := (Gamma_normal N).conj_mem H hH M
  have hG1 : M * H * M⁻¹ ∈ Gamma1 N := by
    rw [mem_Gamma_iff] at hconj; rw [mem_Gamma1_iff]
    exact ⟨hconj.1, hconj.2.2.2, hconj.2.2.1⟩
  have hT : ModularGroup.T ^ (u * k) ∈ Gamma1 N := by
    rw [mem_Gamma1_iff, t1, t3, t4]; simp
  refine ⟨M * H * M⁻¹ * ModularGroup.T ^ (u * k), mul_mem hG1 hT, s, hs, ?_, ?_⟩
  all_goals
    have hg : M * H * M⁻¹ * ModularGroup.T ^ (u * k) * γ = M * H := by rw [hM]; group
    rw [hg, mul_apply', H00, H10, hx, hy]
  · linear_combination (s * γ' 0 0) * hdM
  · linear_combination (s * γ' 1 0) * hdM


-- Paper: the cusp lists of Appendix A — p. 104, lines 14703–14713.
--   Classification of cusps of Γ₁(N).
theorem sameCusp_iff_relDec (N : ℕ) (γ γ' : SL(2, ℤ)) :
    SameCusp N γ γ' ↔ relDec N (γ 0 0) (γ 1 0) (γ' 0 0) (γ' 1 0) = true :=
  ⟨relDec_of_sameCusp N γ γ', sameCusp_of_relDec N γ γ'⟩

/-! ### Widths -/

-- Paper: the "width" rows — p. 104, lines 14718–14730.
--   Width condition as computed in APT.Cusps.
/-- the width condition on the first column, as computed in `APT.Cusps` -/
def wcondB (N : ℕ) (a c h : ℤ) : Bool :=
  (c * c * h) % (N : ℤ) == 0 && ((a * c * h) % (N : ℤ) == 0 || (a * c * h + 2) % (N : ℤ) == 0)

-- Paper: the "width" rows — p. 104, lines 14718–14730.
--   The width condition is the stabiliser condition.
theorem stabIn_iff (N : ℕ) (γ : SL(2, ℤ)) (h : ℕ) :
    StabIn N γ h ↔ wcondB N (γ 0 0) (γ 1 0) h = true := by
  obtain ⟨e00, e11, e10⟩ := conj_T_apply γ h
  simp only [StabIn, e00, e11, e10, wcondB, Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq,
    ← Int.dvd_iff_emod_eq_zero, dvd_neg]
  constructor
  · rintro ⟨s, (rfl | rfl), h0, h1, h2⟩
    · refine ⟨h2, Or.inl ?_⟩
      have : γ 0 0 * γ 1 0 * h = 1 * (1 + γ 0 0 * γ 1 0 * ↑h) - 1 := by ring
      rw [this]; exact h1
    · refine ⟨h2, Or.inr ?_⟩
      have : γ 0 0 * γ 1 0 * h + 2 = -(-1 * (1 + γ 0 0 * γ 1 0 * ↑h) - 1) := by ring
      rw [this]; exact dvd_neg.mpr h1
  · rintro ⟨h2, h1 | h1⟩
    · refine ⟨1, Or.inl rfl, ?_, ?_, h2⟩
      · have : 1 * (1 - γ 0 0 * γ 1 0 * ↑h) - 1 = -(γ 0 0 * γ 1 0 * h) := by ring
        rw [this]; exact dvd_neg.mpr h1
      · have : 1 * (1 + γ 0 0 * γ 1 0 * ↑h) - 1 = γ 0 0 * γ 1 0 * h := by ring
        rw [this]; exact h1
    · -- `N ∣ (ach)²` and `N ∣ ach + 2` give `N ∣ 4`, hence `N ∣ ach - 2`
      have hsq : (N : ℤ) ∣ (γ 0 0 * γ 1 0 * h) * (γ 0 0 * γ 1 0 * h) := by
        have : (γ 0 0 * γ 1 0 * h) * (γ 0 0 * γ 1 0 * h) = (γ 1 0 * γ 1 0 * h) * (γ 0 0 * γ 0 0 * h) := by
          ring
        rw [this]; exact dvd_mul_of_dvd_left h2 _
      have h4 : (N : ℤ) ∣ 4 := by
        have e : (4 : ℤ) = (γ 0 0 * γ 1 0 * h) * (γ 0 0 * γ 1 0 * h) -
            (γ 0 0 * γ 1 0 * h + 2) * (γ 0 0 * γ 1 0 * h - 2) := by ring
        rw [e]; exact dvd_sub hsq (dvd_mul_of_dvd_left h1 _)
      refine ⟨-1, Or.inr rfl, ?_, ?_, h2⟩
      · have : -1 * (1 - γ 0 0 * γ 1 0 * ↑h) - 1 = (γ 0 0 * γ 1 0 * h + 2) - 4 := by ring
        rw [this]; exact dvd_sub h1 h4
      · have : -1 * (1 + γ 0 0 * γ 1 0 * ↑h) - 1 = -(γ 0 0 * γ 1 0 * h + 2) := by ring
        rw [this]; exact dvd_neg.mpr h1

/-! ### Reduction modulo `N` -/

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem relDec_mod (N : ℕ) (a' c' a c : ℤ) :
    relDec N a' c' (a % N) (c % N) = relDec N a' c' a c := by
  have hG : ((Int.gcd c' N : ℕ) : ℤ) ∣ (N : ℤ) := Int.gcd_dvd_right
  apply Bool.eq_iff_iff.mpr
  rw [relDec_iff, relDec_iff]
  have ec : ∀ s : ℤ, s * c - c' = (s * (c % N) - c') + N * (s * (c / N)) := by
    intro s; have := Int.emod_add_ediv c N; linear_combination (-s) * this
  have ea : ∀ s : ℤ, s * a - a' = (s * (a % N) - a') + N * (s * (a / N)) := by
    intro s; have := Int.emod_add_ediv a N; linear_combination (-s) * this
  constructor
  · rintro ⟨s, hs, h1, h2⟩
    refine ⟨s, hs, ?_, ?_⟩
    · rw [ec]; exact dvd_add h1 (dvd_mul_right _ _)
    · rw [ea]; exact dvd_add h2 (dvd_mul_of_dvd_left hG _)
  · rintro ⟨s, hs, h1, h2⟩
    refine ⟨s, hs, ?_, ?_⟩
    · rw [ec] at h1; exact (dvd_add_left (dvd_mul_right _ _)).mp h1
    · rw [ea] at h2; exact (dvd_add_left (dvd_mul_of_dvd_left hG _)).mp h2

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem coprime_red (N : ℕ) (γ : SL(2, ℤ)) :
    Int.gcd (γ 0 0 % N) ((Int.gcd (γ 1 0 % N) N : ℕ) : ℤ) = 1 := by
  have hda : ((Int.gcd (γ 0 0 % N) ((Int.gcd (γ 1 0 % N) N : ℕ) : ℤ) : ℕ) : ℤ) ∣ γ 0 0 % N :=
    Int.gcd_dvd_left
  have hdG : ((Int.gcd (γ 0 0 % N) ((Int.gcd (γ 1 0 % N) N : ℕ) : ℤ) : ℕ) : ℤ) ∣
      ((Int.gcd (γ 1 0 % N) N : ℕ) : ℤ) := Int.gcd_dvd_right
  have hGc : ((Int.gcd (γ 1 0 % N) N : ℕ) : ℤ) ∣ γ 1 0 % N := Int.gcd_dvd_left
  have hGN : ((Int.gcd (γ 1 0 % N) N : ℕ) : ℤ) ∣ N := Int.gcd_dvd_right
  set d := Int.gcd (γ 0 0 % N) ((Int.gcd (γ 1 0 % N) N : ℕ) : ℤ)
  have hdN : (d : ℤ) ∣ N := dvd_trans hdG hGN
  have hdA : (d : ℤ) ∣ γ 0 0 := by
    rw [← Int.emod_add_ediv (γ 0 0) N]; exact dvd_add hda (dvd_mul_of_dvd_left hdN _)
  have hdC : (d : ℤ) ∣ γ 1 0 := by
    rw [← Int.emod_add_ediv (γ 1 0) N]
    exact dvd_add (dvd_trans hdG hGc) (dvd_mul_of_dvd_left hdN _)
  have h1 : (d : ℤ) ∣ 1 := by
    rw [← det_SL γ]
    exact dvd_sub (dvd_mul_of_dvd_left hdA _) (dvd_mul_of_dvd_right hdC _)
  have : d ∣ 1 := by exact_mod_cast h1
  exact Nat.dvd_one.mp this

/-! ### The finite check and the cusp system -/

-- Paper: the cusp/width rows and captions of the Appendix A tables — p. 104, lines 14718–14730.
--   Finite check of a level's cusp table.
/-- All the facts about the table `cuspsGamma1 N` that the proof needs, as one boolean. -/
def cuspCheck (N : ℕ) : Bool :=
  let L := cuspsGamma1 N
  toSLok N &&
  decide (L.Pairwise fun s t => relDec N s.a s.c t.a t.c = false ∧ relDec N t.a t.c s.a s.c = false) &&
  (List.range N).all (fun c0 => (List.range N).all fun a0 =>
    Int.gcd (a0 : ℤ) ((Int.gcd (c0 : ℤ) (N : ℤ) : ℕ) : ℤ) != 1 ||
      L.any fun s => relDec N s.a s.c a0 c0) &&
  L.all (fun s => s.isInfty N == relDec N s.a s.c 1 0) &&
  L.all (fun s => 0 < s.width N && wcondB N s.a s.c (s.width N) &&
    (List.range (s.width N)).all fun h' => h' == 0 || !wcondB N s.a s.c h')

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem toSL_col {N : ℕ} (hsl : toSLok N = true) {s : Cusp} (hs : s ∈ cuspsGamma1 N) :
    toSL s.a s.c 0 0 = s.a ∧ toSL s.a s.c 1 0 = s.c := by
  unfold toSLok at hsl
  rw [List.all_eq_true] at hsl
  have h := hsl s hs
  simp only [Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at h
  exact toSL_apply s.a s.c h.1

-- Paper: no counterpart in the paper (supporting code).
--   Matrix or congruence lemma used to prove the cusp tables correct; the paper takes the cusp
--   lists of Γ₁(N) as known (Diamond–Shurman 3.8).
theorem one_col : (1 : SL(2, ℤ)) 0 0 = 1 ∧ (1 : SL(2, ℤ)) 1 0 = 0 := by simp

-- Paper: the cusp/width rows and captions of the Appendix A tables ("12 cusps", "the widths sum to
--   72") — p. 104, lines 14718–14730.
--   Proves the computed cusp table is a complete, irredundant system of cusps with correct widths.
/-- **The cusp table is correct** (proved): for every level `N` passing the finite check,
`cuspEntries N` is a complete, irredundant system of cusps of Γ₁(N) with their widths. -/
theorem isCuspSystem_of_check (N : ℕ) (hN : 0 < N) (hc : cuspCheck N = true) :
    IsCuspSystem N (cuspEntries N) := by
  unfold cuspCheck at hc
  simp only [Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true, List.mem_range] at hc
  obtain ⟨⟨⟨⟨hsl, hpw⟩, hcov⟩, hinf⟩, hwid⟩ := hc
  refine ⟨?_, ?_, ?_⟩
  · intro γ
    -- existence
    have hNz : (0 : ℤ) < N := by exact_mod_cast hN
    have hc0 : 0 ≤ γ 1 0 % N := Int.emod_nonneg _ (ne_of_gt hNz)
    have ha0 : 0 ≤ γ 0 0 % N := Int.emod_nonneg _ (ne_of_gt hNz)
    have hcov' := hcov (γ 1 0 % N).toNat (by
      have := Int.emod_lt_of_pos (γ 1 0) hNz; omega) (γ 0 0 % N).toNat (by
      have := Int.emod_lt_of_pos (γ 0 0) hNz; omega)
    rw [Int.toNat_of_nonneg hc0, Int.toNat_of_nonneg ha0, coprime_red] at hcov'
    simp only [bne_self_eq_false, Bool.false_or, List.any_eq_true] at hcov'
    obtain ⟨s, hs, hrel⟩ := hcov'
    rw [relDec_mod] at hrel
    obtain ⟨hca, hcc⟩ := toSL_col hsl hs
    have hsame : SameCusp N (toSL s.a s.c) γ := by
      rw [sameCusp_iff_relDec, hca, hcc]; exact hrel
    obtain ⟨n, hn⟩ := List.mem_iff_get.mp hs
    have hlen : (cuspEntries N).length = (cuspsGamma1 N).length := by simp [cuspEntries]
    refine ⟨Fin.cast hlen.symm n, ?_, ?_⟩
    · simp only [cuspEntries, List.get_eq_getElem, List.getElem_map, Fin.coe_cast]
      rw [List.get_eq_getElem] at hn
      rw [hn]; exact hsame
    · -- uniqueness
      intro j hj
      simp only [cuspEntries, List.get_eq_getElem, List.getElem_map] at hj
      set t := (cuspsGamma1 N)[(j : ℕ)]'(by simpa [cuspEntries] using j.2)
      have ht : t ∈ cuspsGamma1 N := List.getElem_mem _
      obtain ⟨tca, tcc⟩ := toSL_col hsl ht
      have hst := sameCusp_trans N hj hsame
      rw [sameCusp_iff_relDec, tca, tcc, hca, hcc] at hst
      by_contra hne
      have hne' : (j : ℕ) ≠ (n : ℕ) := by
        intro e; apply hne; ext; simp [e]
      rw [List.pairwise_iff_get] at hpw
      rcases Nat.lt_or_gt_of_ne hne' with hlt | hlt
      · have := (hpw ⟨j, by simpa [cuspEntries] using j.2⟩ n hlt).1
        simp only [List.get_eq_getElem] at this hn
        rw [hn] at this
        exact absurd hst (by simpa [t] using this)
      · have := (hpw n ⟨j, by simpa [cuspEntries] using j.2⟩ hlt).2
        simp only [List.get_eq_getElem] at this hn
        rw [hn] at this
        exact absurd hst (by simpa [t] using this)
  · intro e he
    unfold cuspEntries at he
    obtain ⟨s, hs, rfl⟩ := List.mem_map.mp he
    obtain ⟨hca, hcc⟩ := toSL_col hsl hs
    obtain ⟨⟨hpos, hw⟩, hmin⟩ := hwid s hs
    refine ⟨by simpa using hpos, ?_, ?_⟩
    · rw [stabIn_iff, hca, hcc]; exact hw
    · intro h' h'pos h'lt hst
      rw [stabIn_iff, hca, hcc] at hst
      have := hmin h' h'lt
      simp only [Bool.or_eq_true, beq_iff_eq, Bool.not_eq_true'] at this
      rcases this with h0 | h0
      · omega
      · rw [hst] at h0; exact Bool.noConfusion h0
  · intro e he
    unfold cuspEntries at he
    obtain ⟨s, hs, rfl⟩ := List.mem_map.mp he
    obtain ⟨hca, hcc⟩ := toSL_col hsl hs
    have := hinf s hs
    simp only [beq_iff_eq] at this
    simp only
    rw [sameCusp_iff_relDec, hca, hcc, one_col.1, one_col.2, this]

end APT.Analytic
