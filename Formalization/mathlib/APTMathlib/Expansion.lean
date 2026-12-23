/-
  APTMathlib.Expansion — the q-expansion computed by `APT.Spec.expandL` is the
  q-expansion of the actual function `τ ↦ P(u(τ), v(τ))` (theorem `expandL_correct`).
  This replaces the former implementation axiom `expand_correct`.
-/
import APTMathlib.Lemmas
import APT.Spec
import Mathlib.Analysis.SpecialFunctions.Complex.Log
import Mathlib.Analysis.SpecificLimits.Normed

open Complex UpperHalfPlane Filter APT.Spec
noncomputable section
namespace APT.Analytic

/-! ### Integer lists as truncated q-expansions -/

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
/-- `Σ_k a_k q^{lo+k}` -/
def polyQ : ℤ → List ℤ → ℍ → ℂ
  | _, [], _ => 0
  | lo, c :: a, τ => (c : ℂ) * qpow lo τ + polyQ (lo + 1) a τ

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
@[simp] theorem polyQ_nil (lo : ℤ) (τ : ℍ) : polyQ lo [] τ = 0 := rfl
-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
@[simp] theorem polyQ_cons (lo : ℤ) (c : ℤ) (a : List ℤ) (τ : ℍ) :
    polyQ lo (c :: a) τ = (c : ℂ) * qpow lo τ + polyQ (lo + 1) a τ := rfl

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem qpow_int_add (a b : ℤ) (τ : ℍ) : qpow ((a + b : ℤ) : ℝ) τ = qpow a τ * qpow b τ := by
  rw [← qpow_add]; push_cast; rfl

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem polyQ_ladd (lo : ℤ) (a b : List ℤ) (τ : ℍ) :
    polyQ lo (ladd a b) τ = polyQ lo a τ + polyQ lo b τ := by
  induction a generalizing lo b with
  | nil => simp [ladd]
  | cons x a ih =>
    cases b with
    | nil => simp [ladd]
    | cons y b => simp only [ladd, polyQ_cons, ih]; push_cast; ring

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem polyQ_lscale (lo : ℤ) (c : ℤ) (a : List ℤ) (τ : ℍ) :
    polyQ lo (lscale c a) τ = c * polyQ lo a τ := by
  induction a generalizing lo with
  | nil => simp [lscale]
  | cons x a ih =>
    simp only [lscale, List.map_cons, polyQ_cons] at ih ⊢
    rw [ih]; push_cast; ring

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem qpow_mul_polyQ (s lo : ℤ) (a : List ℤ) (τ : ℍ) :
    qpow s τ * polyQ lo a τ = polyQ (lo + s) a τ := by
  induction a generalizing lo with
  | nil => simp
  | cons x a ih =>
    simp only [polyQ_cons, mul_add, ih]
    rw [show lo + 1 + s = lo + s + 1 by ring, qpow_int_add]
    ring

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem polyQ_take_drop (lo : ℤ) (a : List ℤ) (n : ℕ) (τ : ℍ) :
    polyQ lo a τ = polyQ lo (a.take n) τ + polyQ (lo + n) (a.drop n) τ := by
  induction n generalizing lo a with
  | zero => simp
  | succ n ih =>
    cases a with
    | nil => simp
    | cons x a =>
      simp only [List.take_succ_cons, List.drop_succ_cons, polyQ_cons]
      rw [ih (lo + 1) a]; push_cast; ring_nf

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem polyQ_replicate (lo : ℤ) (k : ℕ) (a : List ℤ) (τ : ℍ) :
    polyQ lo (List.replicate k 0 ++ a) τ = polyQ (lo + k) a τ := by
  induction k generalizing lo with
  | zero => simp
  | succ k ih =>
    simp only [List.replicate_succ, List.cons_append, polyQ_cons, Int.cast_zero, zero_mul,
      zero_add, ih]
    push_cast; ring_nf

/-! ### `O(q^r)` facts for polynomials -/

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem OB_qpow (s : ℝ) : OB (qpow s) s := by
  unfold OB IsBoundedAtImInfty
  have : (fun τ => qpow s τ * qpow (-s) τ) = fun _ => (1 : ℂ) := by
    funext τ; rw [← qpow_add]; simp [qpow_zero]
  rw [this]; exact const_boundedAtFilter _ _

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem OB_neg {G : ℍ → ℂ} {r : ℝ} (h : OB G r) : OB (fun τ => -G τ) r := by
  unfold OB IsBoundedAtImInfty at *
  have := BoundedAtFilter.neg h
  convert this using 1; funext τ; simp

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem OB_sub {G H : ℍ → ℂ} {r : ℝ} (hG : OB G r) (hH : OB H r) : OB (fun τ => G τ - H τ) r := by
  have := OB_add hG (OB_neg hH)
  exact OB_congr (by funext τ; ring) rfl this

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem OB_smul {G : ℍ → ℂ} {r : ℝ} (c : ℂ) (h : OB G r) : OB (fun τ => c * G τ) r :=
  OB_congr rfl (by ring) (OB_mul (OB_const c) h)

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem polyQ_OB (lo : ℤ) (a : List ℤ) : OB (polyQ lo a) lo := by
  induction a generalizing lo with
  | nil => exact OB_congr (by funext τ; simp) rfl (OB_zero (lo : ℝ))
  | cons x a ih =>
    have h1 : OB (fun τ => (x : ℂ) * qpow lo τ) lo := OB_smul _ (OB_qpow _)
    have h2 : OB (polyQ (lo + 1) a) lo := OB_mono (ih (lo + 1)) (by push_cast; linarith)
    exact OB_congr (by funext τ; simp) rfl (OB_add h1 h2)

/-! ### Approximation by a truncated expansion -/

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
/-- `F = Σ_k a_k q^{lo+k} + O(q^P)` -/
def Apx (F : ℍ → ℂ) (lo : ℤ) (a : List ℤ) (P : ℤ) : Prop :=
  OB (fun τ => F τ - polyQ lo a τ) P

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem Apx.mono {F : ℍ → ℂ} {lo P P' : ℤ} {a : List ℤ} (h : Apx F lo a P) (hP : P' ≤ P) :
    Apx F lo a P' := OB_mono h (by exact_mod_cast hP)

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem Apx_exact {F : ℍ → ℂ} {lo : ℤ} {a : List ℤ} (h : ∀ τ, F τ = polyQ lo a τ) (P : ℤ) :
    Apx F lo a P := OB_congr (by funext τ; simp [h τ]) rfl (OB_zero _)

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem Apx.add {F G : ℍ → ℂ} {lo P : ℤ} {a b : List ℤ} (hF : Apx F lo a P) (hG : Apx G lo b P) :
    Apx (fun τ => F τ + G τ) lo (ladd a b) P :=
  OB_congr (by funext τ; rw [polyQ_ladd]; ring) rfl (OB_add hF hG)

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem Apx.smul {F : ℍ → ℂ} {lo P : ℤ} {a : List ℤ} (c : ℤ) (hF : Apx F lo a P) :
    Apx (fun τ => (c : ℂ) * F τ) lo (lscale c a) P :=
  OB_congr (by funext τ; rw [polyQ_lscale]; ring) rfl (OB_smul (c : ℂ) hF)

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem Apx.pad {F : ℍ → ℂ} {lo P : ℤ} {a : List ℤ} (hF : Apx F lo a P) (k : ℕ) :
    Apx F (lo - k) (List.replicate k 0 ++ a) P := by
  unfold Apx at *
  refine OB_congr ?_ rfl hF
  funext τ; rw [polyQ_replicate]; simp

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem Apx.truncate {F : ℍ → ℂ} {lo P : ℤ} {a : List ℤ} (hF : Apx F lo a P) (n : ℕ)
    (hn : lo + n ≤ P) : Apx F lo (a.take n) (lo + n) := by
  have h1 : OB (fun τ => F τ - polyQ lo a τ) (lo + n : ℤ) := OB_mono hF (by exact_mod_cast hn)
  have h2 := polyQ_OB (lo + n) (a.drop n)
  exact OB_congr (by funext τ; rw [polyQ_take_drop lo a n]; ring) rfl (OB_add h1 h2)

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem Apx.qmul {F : ℍ → ℂ} {lo P : ℤ} {a : List ℤ} (hF : Apx F lo a P) (s : ℤ) :
    Apx (fun τ => qpow s τ * F τ) (lo + s) a (P + s) := by
  have := OB_mul (OB_qpow (s : ℝ)) hF
  refine OB_congr ?_ (by push_cast; ring) this
  funext τ; rw [← qpow_mul_polyQ]; ring


/-! ### Truncated products -/

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem lmul_rem (n : ℕ) (lo lo' : ℤ) (a b : List ℤ) :
    OB (fun τ => polyQ lo a τ * polyQ lo' b τ - polyQ (lo + lo') (lmul n a b) τ)
      (lo + lo' + n : ℤ) := by
  induction n generalizing lo a with
  | zero =>
    have := OB_mul (polyQ_OB lo a) (polyQ_OB lo' b)
    refine OB_congr ?_ (by push_cast; ring) this
    funext τ; cases a <;> simp [lmul]
  | succ n ih =>
    cases a with
    | nil => exact OB_congr (by funext τ; simp [lmul]) rfl (OB_zero _)
    | cons x a =>
      have h1 : OB _ ((lo + lo' + (n + 1 : ℕ) : ℤ) : ℝ) :=
        OB_congr rfl (by push_cast; ring) (OB_smul (x : ℂ) (OB_mul (OB_qpow (lo : ℝ))
          (polyQ_OB (lo' + (n + 1 : ℕ)) (b.drop (n + 1)))))
      have h2 : OB _ ((lo + lo' + (n + 1 : ℕ) : ℤ) : ℝ) :=
        OB_congr rfl (by push_cast; ring) (ih (lo + 1) a)
      have hX : ∀ τ, polyQ (lo + lo') (if x = 0 then [] else lscale x (b.take (n + 1))) τ =
          x * polyQ (lo + lo') (b.take (n + 1)) τ := by
        intro τ; split_ifs with hx
        · simp [hx]
        · exact polyQ_lscale _ _ _ _
      refine OB_congr ?_ rfl (OB_add h1 h2)
      funext τ
      simp only [lmul, polyQ_ladd, hX, polyQ_cons, Int.cast_zero, zero_mul, zero_add]
      have e1 := polyQ_take_drop lo' b (n + 1) τ
      have e2 := qpow_mul_polyQ lo lo' (b.take (n + 1)) τ
      have e3 := qpow_mul_polyQ lo (lo' + (n + 1 : ℕ)) (b.drop (n + 1)) τ
      rw [show lo + lo' + 1 = lo + 1 + lo' by ring]
      rw [show lo' + (n + 1 : ℕ) + lo = lo + lo' + (n + 1 : ℕ) by ring] at e3
      rw [add_comm lo' lo] at e2
      linear_combination -((x : ℂ) * qpow lo τ * e1) - (x : ℂ) * e2

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem Apx.lmul {F G : ℍ → ℂ} {lo lo' P P' : ℤ} {a b : List ℤ}
    (hF : Apx F lo a P) (hG : Apx G lo' b P') (hP' : lo' ≤ P') (n : ℕ)
    (hn1 : lo + lo' + n ≤ P + lo') (hn2 : lo + lo' + n ≤ P' + lo) :
    Apx (fun τ => F τ * G τ) (lo + lo') (APT.Spec.lmul n a b) (lo + lo' + n) := by
  have hGo : OB G lo' := by
    have := OB_add (OB_mono hG (by exact_mod_cast hP')) (polyQ_OB lo' b)
    exact OB_congr (by funext τ; ring) rfl this
  have t1 : OB (fun τ => (F τ - polyQ lo a τ) * G τ) (lo + lo' + n : ℤ) :=
    OB_mono (OB_mul hF hGo) (by
      have : ((lo + lo' + n : ℤ) : ℝ) ≤ ((P + lo' : ℤ) : ℝ) := by exact_mod_cast hn1
      push_cast at this ⊢; linarith)
  have t2 : OB (fun τ => polyQ lo a τ * (G τ - polyQ lo' b τ)) (lo + lo' + n : ℤ) :=
    OB_mono (OB_mul (polyQ_OB lo a) hG) (by
      have : ((lo + lo' + n : ℤ) : ℝ) ≤ ((P' + lo : ℤ) : ℝ) := by exact_mod_cast hn2
      push_cast at this ⊢; linarith)
  have t3 := lmul_rem n lo lo' a b
  refine OB_congr ?_ rfl (OB_add (OB_add t1 t2) t3)
  funext τ; ring

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
/-- power-series version (`lo = 0`, fixed precision `n`) -/
theorem Apx.lmul0 {F G : ℍ → ℂ} {n : ℕ} {a b : List ℤ}
    (hF : Apx F 0 a n) (hG : Apx G 0 b n) :
    Apx (fun τ => F τ * G τ) 0 (APT.Spec.lmul n a b) n := by
  have := Apx.lmul hF hG (by positivity) n (by simp) (by simp)
  simpa using this

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem Apx.lpow {F : ℍ → ℂ} {n : ℕ} {a : List ℤ} (hF : Apx F 0 a n) (k : ℕ) :
    Apx (fun τ => F τ ^ k) 0 (APT.Spec.lpow n a k) n := by
  induction k with
  | zero => exact Apx_exact (fun τ => by simp [APT.Spec.lpow, qpow_zero]) _
  | succ k ih =>
    have := Apx.lmul0 hF ih
    simpa [APT.Spec.lpow, pow_succ'] using this


/-! ### Size of `q` -/

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem qpow_nat (k : ℕ) (τ : ℍ) : qpow (k : ℝ) τ = qpow 1 τ ^ k := by
  induction k with
  | zero => simp [qpow_zero]
  | succ k ih => rw [Nat.cast_succ, qpow_add, ih, pow_succ]

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem qpow_intCast_nat (k : ℕ) (τ : ℍ) : qpow ((k : ℤ) : ℝ) τ = qpow 1 τ ^ k := by
  rw [Int.cast_natCast, qpow_nat]

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem norm_qpow_one_le (τ : ℍ) : ‖qpow 1 τ‖ ≤ 1 / τ.im := by
  rw [norm_qpow]
  have him := τ.im_pos
  have h1 := Real.add_one_le_exp (2 * Real.pi * 1 * τ.im)
  have hpi : 1 ≤ 2 * Real.pi := by linarith [Real.two_le_pi]
  rw [Real.exp_neg, le_div_iff₀ him]
  have hpos := Real.exp_pos (2 * Real.pi * 1 * τ.im)
  rw [inv_mul_le_iff₀ hpos]
  nlinarith

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem norm_qpow_one_lt (τ : ℍ) : ‖qpow 1 τ‖ < 1 := by
  rw [norm_qpow]
  have := τ.im_pos; have := Real.pi_pos
  have : 0 < 2 * Real.pi * 1 * τ.im := by positivity
  calc Real.exp (-(2 * Real.pi * 1 * τ.im)) < Real.exp 0 := Real.exp_lt_exp.mpr (by linarith)
    _ = 1 := Real.exp_zero

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem one_sub_qpow_ne (τ : ℍ) {m : ℕ} (hm : 0 < m) : 1 - qpow 1 τ ^ m ≠ 0 := by
  intro h
  have h0 : qpow 1 τ ^ m = 1 := by linear_combination -h
  have h1 : ‖qpow 1 τ ^ m‖ = 1 := by rw [h0, norm_one]
  rw [norm_pow] at h1
  have := pow_lt_one₀ (norm_nonneg _) (norm_qpow_one_lt τ) hm.ne'
  linarith

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
/-- an eventual bound gives `O(q^k)` -/
theorem OB_of_bound {G : ℍ → ℂ} (k : ℕ) (C A : ℝ)
    (h : ∀ τ : ℍ, A ≤ τ.im → ‖G τ‖ ≤ C * ‖qpow 1 τ‖ ^ k) : OB G k := by
  unfold OB
  rw [isBoundedAtImInfty_iff]
  refine ⟨C, A, fun τ hτ => ?_⟩
  have hq : ‖qpow (-(k : ℝ)) τ‖ * ‖qpow 1 τ‖ ^ k = 1 := by
    rw [← norm_pow, ← qpow_nat, ← norm_mul, ← qpow_add]; simp [qpow_zero]
  rw [norm_mul]
  have := h τ hτ
  have hn : 0 ≤ ‖qpow (-(k : ℝ)) τ‖ := norm_nonneg _
  calc ‖G τ‖ * ‖qpow (-(k : ℝ)) τ‖ ≤ C * ‖qpow 1 τ‖ ^ k * ‖qpow (-(k : ℝ)) τ‖ :=
        mul_le_mul_of_nonneg_right this hn
    _ = C := by rw [mul_assoc, mul_comm (‖qpow 1 τ‖ ^ k), hq, mul_one]

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
/-- `O(q^r)` only depends on the function far up -/
theorem OB_ev {G H : ℍ → ℂ} {r : ℝ} (A : ℝ) (hGH : ∀ τ : ℍ, A ≤ τ.im → G τ = H τ)
    (h : OB G r) : OB H r := by
  unfold OB at *
  rw [isBoundedAtImInfty_iff] at *
  obtain ⟨C, A', hC⟩ := h
  refine ⟨C, max A A', fun τ hτ => ?_⟩
  rw [← hGH τ (le_trans (le_max_left _ _) hτ)]
  exact hC τ (le_trans (le_max_right _ _) hτ)

/-! ### The factors `(1 - q^m)^e` -/

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem polyQ_binom (m : ℕ) (hm : 0 < m) (τ : ℍ) :
    polyQ 0 (binom m) τ = 1 - qpow 1 τ ^ m := by
  unfold binom
  rw [polyQ_cons, polyQ_replicate]
  simp only [polyQ_cons, polyQ_nil, Int.cast_one, Int.cast_neg, qpow_zero, Int.cast_zero]
  have : ((0 : ℤ) + 1 + ((m - 1 : ℕ) : ℤ)) = ((m : ℕ) : ℤ) := by omega
  rw [this, qpow_intCast_nat]; ring

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem polyQ_geom (m : ℕ) (hm : 0 < m) (K : ℕ) (lo : ℤ) (τ : ℍ) :
    (1 - qpow 1 τ ^ m) * polyQ lo (geom m K) τ = qpow lo τ - qpow ((lo + (m * K : ℕ) : ℤ)) τ := by
  induction K generalizing lo with
  | zero => simp [geom]
  | succ K ih =>
    simp only [geom]
    rw [polyQ_cons, polyQ_replicate]
    have e : lo + 1 + ((m - 1 : ℕ) : ℤ) = lo + (m : ℕ) := by omega
    rw [e, mul_add, ih, show lo + (m : ℕ) + ((m * K : ℕ) : ℤ) = lo + ((m * (K + 1) : ℕ) : ℤ) by
      push_cast; ring]
    rw [qpow_int_add lo m, qpow_intCast_nat]
    simp; ring

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem norm_inv_one_sub_le (τ : ℍ) {m : ℕ} (hm : 0 < m) (hτ : 2 ≤ τ.im) :
    ‖(1 - qpow 1 τ ^ m)⁻¹‖ ≤ 2 := by
  have hx : ‖qpow 1 τ‖ ≤ 1 / 2 := by
    have := norm_qpow_one_le τ
    have : 1 / τ.im ≤ 1 / 2 := one_div_le_one_div_of_le (by norm_num) hτ
    linarith
  have hxm : ‖qpow 1 τ ^ m‖ ≤ 1 / 2 := by
    rw [norm_pow]
    calc ‖qpow 1 τ‖ ^ m ≤ ‖qpow 1 τ‖ ^ 1 :=
          pow_le_pow_of_le_one (norm_nonneg _) (by linarith) hm
      _ ≤ 1 / 2 := by simpa using hx
  have hlo : 1 / 2 ≤ ‖1 - qpow 1 τ ^ m‖ := by
    have := norm_sub_norm_le (1 : ℂ) (qpow 1 τ ^ m); rw [norm_one] at this; linarith
  rw [norm_inv]
  calc ‖1 - qpow 1 τ ^ m‖⁻¹ ≤ (1 / 2)⁻¹ := inv_anti₀ (by norm_num) hlo
    _ = 2 := by norm_num

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem Apx_inv (m : ℕ) (hm : 0 < m) (n : ℕ) :
    Apx (fun τ => (1 - qpow 1 τ ^ m)⁻¹) 0 (geom m (n / m + 1)) n := by
  have hK : n ≤ m * (n / m + 1) := by
    have h1 := Nat.div_add_mod n m
    have h2 := Nat.mod_lt n hm
    have : m * (n / m + 1) = m * (n / m) + m := by rw [mul_add, mul_one]
    omega
  have hF : OB (fun τ => (1 - qpow 1 τ ^ m)⁻¹) ((0 : ℕ) : ℝ) :=
    OB_of_bound 0 2 2 (fun τ hτ => by simpa using norm_inv_one_sub_le τ hm hτ)
  have h := OB_mul (OB_qpow (((m * (n / m + 1) : ℕ) : ℤ) : ℝ)) hF
  refine OB_mono (OB_congr ?_ rfl h)
    (by rw [Int.cast_natCast, Int.cast_natCast, Nat.cast_zero, add_zero]; exact_mod_cast hK)
  funext τ
  have hg := polyQ_geom m hm (n / m + 1) 0 τ
  have hne := one_sub_qpow_ne τ hm
  simp only [Int.cast_zero, qpow_zero, zero_add] at hg
  have : polyQ 0 (geom m (n / m + 1)) τ =
      (1 - qpow 1 τ ^ m)⁻¹ * (1 - qpow (((m * (n / m + 1) : ℕ) : ℤ) : ℝ) τ) := by
    rw [← hg, ← mul_assoc, inv_mul_cancel₀ hne, one_mul]
  dsimp only
  rw [this]
  ring

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem Apx_factor (n m : ℕ) (hm : 0 < m) (e : ℤ) :
    Apx (fun τ => (1 - qpow 1 τ ^ m) ^ e) 0 (factor n m e) n := by
  unfold factor
  split_ifs with he
  · have hb : Apx (fun τ => 1 - qpow 1 τ ^ m) 0 (binom m) n :=
      Apx_exact (fun τ => (polyQ_binom m hm τ).symm) _
    have := Apx.lpow hb e.toNat
    refine OB_congr ?_ rfl this
    funext τ
    dsimp only
    rw [← zpow_natCast, Int.toNat_of_nonneg he]
  · have := Apx.lpow (Apx_inv m hm n) (-e).toNat
    refine OB_congr ?_ rfl this
    funext τ
    dsimp only
    rw [inv_pow, ← zpow_natCast, ← zpow_neg, Int.toNat_of_nonneg (by omega), neg_neg]

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
/-- the finite product `∏_{j<K} (1 - q^{j+1})^{e(j+1)}` -/
def finProd (e : ℕ → ℤ) (K : ℕ) (τ : ℍ) : ℂ :=
  ∏ j ∈ Finset.range K, (1 - qpow 1 τ ^ (j + 1)) ^ e (j + 1)

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem Apx_prodL (e : ℕ → ℤ) (n K : ℕ) : Apx (finProd e K) 0 (prodL e n K) n := by
  induction K with
  | zero => exact Apx_exact (fun τ => by simp [finProd, prodL, qpow_zero]) _
  | succ K ih =>
    have := Apx.lmul0 (Apx_factor n (K + 1) (Nat.succ_pos K) (e (K + 1))) ih
    refine OB_congr ?_ rfl this
    funext τ
    simp only [finProd, Finset.prod_range_succ, prodL]
    ring

/-! ### `log(1 - x)` is `O(x)` -/

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem abs_le_four_abs_sin {θ : ℝ} (h : |θ| ≤ Real.pi / 2) : |θ| ≤ 4 * |Real.sin θ| := by
  -- reduce to `θ ≥ 0`
  wlog hθ : 0 ≤ θ generalizing θ
  · have := this (θ := -θ) (by rwa [abs_neg]) (by linarith)
    rwa [abs_neg, Real.sin_neg, abs_neg] at this
  have hpi := Real.pi_le_four
  rw [_root_.abs_of_nonneg hθ] at h ⊢
  by_cases h1 : θ ≤ 1
  · have hb := Real.sin_bound (x := θ) (by rw [_root_.abs_of_nonneg hθ]; exact h1)
    rw [_root_.abs_of_nonneg hθ] at hb
    have hs : θ - θ ^ 3 / 6 - θ ^ 4 * (5 / 96) ≤ Real.sin θ := by
      have := (abs_le.mp hb).1; linarith
    have h3 : θ ^ 3 ≤ θ := by nlinarith [pow_le_one₀ hθ h1 (n := 2)]
    have h4 : θ ^ 4 ≤ θ := by nlinarith [pow_le_one₀ hθ h1 (n := 3)]
    have : 0 ≤ Real.sin θ := by nlinarith
    rw [_root_.abs_of_nonneg this]; nlinarith
  · push_neg at h1
    have hb := Real.sin_bound (x := 1) (by norm_num)
    have hs1 : (1 : ℝ) / 2 ≤ Real.sin 1 := by
      have := (abs_le.mp hb).1; norm_num at this ⊢; linarith
    have hmono : Real.sin 1 ≤ Real.sin θ :=
      Real.sin_le_sin_of_le_of_le_pi_div_two (by linarith [Real.pi_pos]) h h1.le
    rw [_root_.abs_of_nonneg (by linarith)]; linarith

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem norm_log_one_sub_le {x : ℂ} (hx : ‖x‖ ≤ 1 / 2) : ‖Complex.log (1 - x)‖ ≤ 10 * ‖x‖ := by
  have hsn : 1 - ‖x‖ ≤ ‖(1 : ℂ) - x‖ := by
    have := norm_sub_norm_le (1 : ℂ) x; rw [norm_one] at this; exact this
  have hylo : 1 / 2 ≤ ‖(1 : ℂ) - x‖ := by linarith
  have hyhi : ‖(1 : ℂ) - x‖ ≤ 1 + ‖x‖ := by
    have := norm_sub_le (1 : ℂ) x; rw [norm_one] at this; exact this
  have hypos : 0 < ‖(1 : ℂ) - x‖ := by linarith
  -- real part: `|log |y|| ≤ 2|x|`
  have hre : |(Complex.log (1 - x)).re| ≤ 2 * ‖x‖ := by
    rw [Complex.log_re, ← Complex.norm_eq_abs]
    rw [abs_le]; constructor
    · have h := Real.log_le_sub_one_of_pos (inv_pos.mpr hypos)
      rw [Real.log_inv] at h
      have : ‖(1 : ℂ) - x‖⁻¹ - 1 ≤ 2 * ‖x‖ := by
        rw [inv_eq_one_div, div_sub_one hypos.ne', div_le_iff₀ hypos]
        nlinarith [norm_nonneg x]
      linarith
    · have h := Real.log_le_sub_one_of_pos hypos
      linarith [norm_nonneg x]
  -- imaginary part: `|arg y| ≤ 8|x|`
  have him : |(Complex.log (1 - x)).im| ≤ 8 * ‖x‖ := by
    rw [Complex.log_im]
    have hre0 : 0 ≤ (1 - x).re := by
      have := Complex.abs_re_le_abs x
      rw [← Complex.norm_eq_abs] at this
      simp only [Complex.sub_re, Complex.one_re]
      have := (abs_le.mp this).2; linarith
    have harg := Complex.abs_arg_le_pi_div_two_iff.mpr hre0
    have h4 := abs_le_four_abs_sin harg
    rw [Complex.sin_arg, abs_div, Complex.abs_abs, ← Complex.norm_eq_abs] at h4
    have hi : |(1 - x).im| ≤ ‖x‖ := by
      simp only [Complex.sub_im, Complex.one_im, zero_sub, abs_neg]
      rw [Complex.norm_eq_abs]; exact Complex.abs_im_le_abs x
    have : |(1 - x).im| / ‖(1 : ℂ) - x‖ ≤ 2 * ‖x‖ := by
      rw [div_le_iff₀ hypos]; nlinarith [abs_nonneg (1 - x).im, norm_nonneg x]
    linarith
  calc ‖Complex.log (1 - x)‖ ≤ |(Complex.log (1 - x)).re| + |(Complex.log (1 - x)).im| := by
        rw [Complex.norm_eq_abs]; exact Complex.abs_le_abs_re_add_abs_im _
    _ ≤ 10 * ‖x‖ := by linarith


/-! ### The infinite product -/

-- Paper: the infinite products ⟨a⟩_N, J_d (notation paragraph) — p. 4.
--   The product ∏_{m≥1}(1 - q^m)^{e(m)} as a function on ℍ. Part of the proof that the computed
--   q-expansion is the q-expansion of the actual function P(u(τ), v(τ)); the paper takes this for
--   granted when it says "Every coefficient of its q-expansion through q^5 is 0".
/-- the power-series part of an eta quotient, `∏_{m ≥ 1} (1 - q^m)^{e(m)}` -/
def prodFun (e : ℕ → ℤ) (τ : ℍ) : ℂ := ∏' m : ℕ, (1 - qpow 1 τ ^ (m + 1)) ^ e (m + 1)

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
/-- its logarithm, summand by summand -/
def logTerm (e : ℕ → ℤ) (τ : ℍ) (m : ℕ) : ℂ :=
  (e (m + 1) : ℂ) * Complex.log (1 - qpow 1 τ ^ (m + 1))

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
/-- the tail `Σ_{m ≥ n} log((1 - q^{m+1})^{e(m+1)})` -/
def tailLog (e : ℕ → ℤ) (n : ℕ) (τ : ℍ) : ℂ := ∑' m : ℕ, logTerm e τ (m + n)

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem hasSum_geom_shift (r : ℝ) (hr0 : 0 ≤ r) (hr : r < 1) (c : ℝ) (k : ℕ) :
    HasSum (fun m : ℕ => c * r ^ (m + k)) (c * r ^ k * (1 - r)⁻¹) := by
  have := (hasSum_geometric_of_lt_one hr0 hr).mul_left (c * r ^ k)
  convert this using 1
  funext m; rw [pow_add]; ring

section
variable {e : ℕ → ℤ} {E : ℝ} (hE : ∀ m, |(e m : ℝ)| ≤ E)
include hE

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem norm_logTerm_le (τ : ℍ) (hx : ‖qpow 1 τ‖ ≤ 1 / 2) (m : ℕ) :
    ‖logTerm e τ m‖ ≤ 10 * E * ‖qpow 1 τ‖ ^ (m + 1) := by
  unfold logTerm
  have h1 : ‖qpow 1 τ ^ (m + 1)‖ ≤ 1 / 2 := by
    rw [norm_pow]
    calc ‖qpow 1 τ‖ ^ (m + 1) ≤ ‖qpow 1 τ‖ ^ 1 :=
          pow_le_pow_of_le_one (norm_nonneg _) (by linarith) (by omega)
      _ ≤ 1 / 2 := by simpa using hx
  have hl := norm_log_one_sub_le h1
  rw [norm_mul, norm_pow] at *
  have he : ‖(e (m + 1) : ℂ)‖ ≤ E := by
    rw [Complex.norm_intCast]; exact_mod_cast hE (m + 1)
  have hE0 : 0 ≤ E := le_trans (abs_nonneg _) (hE 0)
  calc ‖(e (m + 1) : ℂ)‖ * ‖Complex.log (1 - qpow 1 τ ^ (m + 1))‖
      ≤ E * (10 * ‖qpow 1 τ‖ ^ (m + 1)) :=
        mul_le_mul he hl (norm_nonneg _) hE0
    _ = 10 * E * ‖qpow 1 τ‖ ^ (m + 1) := by ring

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem summable_logTerm (τ : ℍ) (hx : ‖qpow 1 τ‖ ≤ 1 / 2) : Summable (logTerm e τ) := by
  refine Summable.of_norm_bounded _ (hasSum_geom_shift ‖qpow 1 τ‖ (norm_nonneg _)
    (by linarith) (10 * E) 1).summable (fun m => ?_)
  exact norm_logTerm_le hE τ hx m

-- Paper: the infinite products of the notation paragraph — p. 4.
--   The infinite product converges and splits into a finite product times exp(tail). Part of the
--   proof that the computed q-expansion is the q-expansion of the actual function P(u(τ), v(τ));
--   the paper takes this for granted when it says "Every coefficient of its q-expansion through
--   q^5 is 0".
theorem prodFun_eq (τ : ℍ) (hx : ‖qpow 1 τ‖ ≤ 1 / 2) (n : ℕ) :
    prodFun e τ = finProd e n τ * cexp (tailLog e n τ) := by
  have hs := (summable_logTerm hE τ hx).hasSum
  have hp : HasProd (fun m : ℕ => (1 - qpow 1 τ ^ (m + 1)) ^ e (m + 1))
      (cexp (∑' m, logTerm e τ m)) := by
    have hexp : ∀ m, cexp (logTerm e τ m) = (1 - qpow 1 τ ^ (m + 1)) ^ e (m + 1) := by
      intro m
      unfold logTerm
      rw [Complex.exp_int_mul, Complex.exp_log (one_sub_qpow_ne τ (Nat.succ_pos m))]
    unfold HasProd
    have := ((Complex.continuous_exp.tendsto _).comp hs)
    convert this using 1
    funext s
    simp only [Function.comp, Complex.exp_sum, hexp]
  unfold prodFun
  rw [hp.tprod_eq, ← sum_add_tsum_nat_add n (summable_logTerm hE τ hx), Complex.exp_add,
    Complex.exp_sum]
  unfold finProd tailLog
  congr 1
  refine Finset.prod_congr rfl (fun m _ => ?_)
  unfold logTerm
  rw [Complex.exp_int_mul, Complex.exp_log (one_sub_qpow_ne τ (Nat.succ_pos m))]

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem norm_tailLog_le (τ : ℍ) (hx : ‖qpow 1 τ‖ ≤ 1 / 2) (n : ℕ) :
    ‖tailLog e n τ‖ ≤ 20 * E * ‖qpow 1 τ‖ ^ (n + 1) := by
  have hE0 : 0 ≤ E := le_trans (abs_nonneg _) (hE 0)
  have hg := hasSum_geom_shift ‖qpow 1 τ‖ (norm_nonneg _) (by linarith) (10 * E) (n + 1)
  have h := tsum_of_norm_bounded hg (fun m => by
    have := norm_logTerm_le hE τ hx (m + n)
    rwa [show m + n + 1 = m + (n + 1) by ring] at this)
  unfold tailLog
  refine le_trans h ?_
  have h2 : (1 - ‖qpow 1 τ‖)⁻¹ ≤ 2 := by
    rw [inv_le_comm₀ (by linarith) (by norm_num)]; linarith
  have : 0 ≤ 10 * E * ‖qpow 1 τ‖ ^ (n + 1) := by positivity
  nlinarith

end

-- Paper: the printed expansions (e.g. t in Section 2.1) — p. 4.
--   The computed series is the q-expansion of the product. Part of the proof that the computed
--   q-expansion is the q-expansion of the actual function P(u(τ), v(τ)); the paper takes this for
--   granted when it says "Every coefficient of its q-expansion through q^5 is 0".
theorem Apx_prodFun (e : ℕ → ℤ) (E : ℝ) (hE : ∀ m, |(e m : ℝ)| ≤ E) (n : ℕ) :
    Apx (prodFun e) 0 (prodL e n n) n := by
  have hE0 : 0 ≤ E := le_trans (abs_nonneg _) (hE 0)
  set A : ℝ := 20 * E + 2 with hA
  have hreg : ∀ τ : ℍ, A ≤ τ.im → ‖qpow 1 τ‖ ≤ 1 / 2 ∧ 20 * E * ‖qpow 1 τ‖ ≤ 1 := by
    intro τ hτ
    have h1 := norm_qpow_one_le τ
    have hpos : 0 < A := by linarith
    have h2 : 1 / τ.im ≤ 1 / A := one_div_le_one_div_of_le hpos hτ
    have h4 : ‖qpow 1 τ‖ ≤ 1 / A := le_trans h1 h2
    have h3 : ‖qpow 1 τ‖ * A ≤ 1 := (le_div_iff₀ hpos).mp h4
    constructor <;> nlinarith [norm_nonneg (qpow 1 τ)]
  have hT : ∀ τ : ℍ, A ≤ τ.im → ‖tailLog e n τ‖ ≤ 1 ∧
      ‖tailLog e n τ‖ ≤ 20 * E * ‖qpow 1 τ‖ ^ (n + 1) := by
    intro τ hτ
    obtain ⟨hx, hx2⟩ := hreg τ hτ
    have h := norm_tailLog_le hE τ hx n
    refine ⟨le_trans h ?_, h⟩
    have : ‖qpow 1 τ‖ ^ (n + 1) ≤ ‖qpow 1 τ‖ ^ 1 :=
      pow_le_pow_of_le_one (norm_nonneg _) (by linarith) (by omega)
    rw [pow_one] at this
    nlinarith
  -- `exp T - 1 = O(q^{n+1})`
  have hE1 : OB (fun τ => cexp (tailLog e n τ) - 1) ((n + 1 : ℕ) : ℝ) :=
    OB_of_bound (n + 1) (40 * E) A (fun τ hτ => by
      obtain ⟨h1, h2⟩ := hT τ hτ
      have := Complex.abs_exp_sub_one_le (x := tailLog e n τ) (by rwa [← Complex.norm_eq_abs])
      rw [← Complex.norm_eq_abs, ← Complex.norm_eq_abs] at this
      linarith)
  -- `exp T = O(1)`
  have hE2 : OB (fun τ => cexp (tailLog e n τ)) ((0 : ℕ) : ℝ) :=
    OB_of_bound 0 3 A (fun τ hτ => by
      obtain ⟨h1, _⟩ := hT τ hτ
      have := Complex.abs_exp_sub_one_le (x := tailLog e n τ) (by rwa [← Complex.norm_eq_abs])
      rw [← Complex.norm_eq_abs, ← Complex.norm_eq_abs] at this
      have h3 := norm_sub_norm_le (cexp (tailLog e n τ)) 1
      rw [norm_one] at h3
      simp only [pow_zero, mul_one]
      linarith)
  have t1 := OB_mul (Apx_prodL e n n) hE2
  have t2 := OB_mul (polyQ_OB 0 (prodL e n n)) (OB_mono hE1 (show ((n : ℕ) : ℝ) ≤ ((n + 1 : ℕ) : ℝ) by push_cast; linarith))
  have t := OB_add (OB_congr rfl (by push_cast; ring) t1 : OB _ ((n : ℤ) : ℝ))
    (OB_congr rfl (by push_cast; ring) t2)
  refine OB_ev A (fun τ hτ => ?_) t
  rw [prodFun_eq hE τ (hreg τ hτ).1 n]
  ring


/-! ### Eta quotients -/

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
/-- a bound for the exponents contributed by one factor -/
def fbound : EtaFactor → ℤ
  | .gen _ _ r => 2 * |r|
  | .plain _ r => 2 * |r|

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem abs_expo_le (x : EtaFactor) (m : ℕ) : |x.expo m| ≤ fbound x := by
  cases x with
  | gen δ g r =>
    simp only [EtaFactor.expo, fbound]
    have := abs_add (if m % δ == g % δ then r else 0) (if m % δ == (δ - g) % δ then r else 0)
    have h1 : |(if m % δ == g % δ then r else 0)| ≤ |r| := by split_ifs <;> simp
    have h2 : |(if m % δ == (δ - g) % δ then r else 0)| ≤ |r| := by split_ifs <;> simp
    linarith
  | plain d r =>
    simp only [EtaFactor.expo, fbound]
    have := abs_nonneg r
    split_ifs <;> (try rw [abs_zero]) <;> linarith

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem abs_foldl_expo_le (m : ℕ) (l : List EtaFactor) (acc : ℤ) :
    |l.foldl (fun s x => s + x.expo m) acc| ≤ |acc| + (l.map fbound).sum := by
  induction l generalizing acc with
  | nil => simp
  | cons x l ih =>
    simp only [List.foldl_cons, List.map_cons, List.sum_cons]
    have := ih (acc + x.expo m)
    have h2 := abs_add acc (x.expo m)
    have h3 := abs_expo_le x m
    linarith

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem _root_.APT.GEQ.expo_bound (f : GEQ) (m : ℕ) :
    |(f.expo m : ℝ)| ≤ (((f.factors.map fbound).sum : ℤ) : ℝ) := by
  have := abs_foldl_expo_le m f.factors 0
  simp only [abs_zero, zero_add] at this
  unfold GEQ.expo
  rw [← Int.cast_abs]; exact_mod_cast this

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem _root_.APT.GEQ.toFun_eq (f : GEQ) (τ : ℍ) : f.toFun τ = qpow f.shift τ * prodFun f.expo τ := rfl

-- Paper: the printed expansions (e.g. t = q^-1 + 3 + 4q + ...) — p. 4.
--   Proves the computed expansion of an eta quotient is its true q-expansion.
/-- **The q-expansion of an eta quotient.**  `seriesL f n` gives the coefficients of
`q^shift, …, q^(shift + n - 1)` of the actual function `f.toFun`. -/
theorem Apx_GEQ (f : GEQ) (n : ℕ) : Apx f.toFun f.shift (seriesL f n) (f.shift + n) := by
  have := Apx.qmul (Apx_prodFun f.expo _ f.expo_bound n) f.shift
  rw [show (n : ℤ) + f.shift = f.shift + n by ring, zero_add] at this
  exact this

/-! ### `P(u, v)` -/

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem qpow_pow (r : ℝ) (k : ℕ) (τ : ℍ) : qpow r τ ^ k = qpow (k * r) τ := by
  induction k with
  | zero => simp [qpow_zero]
  | succ k ih => rw [pow_succ, ih, ← qpow_add]; push_cast; ring_nf

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem lowest_le (d : ModId) :
    ∀ t ∈ d.P.terms, d.lowest ≤ t.1.1 * d.u.shift + t.1.2 * d.v.shift := by
  intro t ht
  unfold ModId.lowest ModId.monos
  match hl : d.P.terms, ht with
  | a :: l, ht =>
    have := foldl_min_le (fun t' : (ℕ × ℕ) × ℤ => t'.1.1 * d.u.shift + t'.1.2 * d.v.shift) l
      (a.1.1 * d.u.shift + a.1.2 * d.v.shift)
    rcases List.mem_cons.mp ht with rfl | ht'
    · exact this.1
    · exact this.2 t ht'

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
/-- one monomial `c u^i v^j`, aligned to start at `q^lo` and correct below `q^P` -/
theorem Apx_term (d : ModId) (P : ℤ) (t : (ℕ × ℕ) × ℤ)
    (ht : d.lowest ≤ t.1.1 * d.u.shift + t.1.2 * d.v.shift) :
    Apx (fun τ => (t.2 : ℂ) * d.u.toFun τ ^ t.1.1 * d.v.toFun τ ^ t.1.2) d.lowest
      (lscale t.2 (List.replicate (t.1.1 * d.u.shift + t.1.2 * d.v.shift - d.lowest).toNat 0 ++
        lmul ((P - d.lowest).toNat - (t.1.1 * d.u.shift + t.1.2 * d.v.shift - d.lowest).toNat)
          (lpow (P - d.lowest).toNat (seriesL d.u (P - d.lowest).toNat) t.1.1)
          (lpow (P - d.lowest).toNat (seriesL d.v (P - d.lowest).toNat) t.1.2))) P := by
  set lo := d.lowest
  set s := t.1.1 * d.u.shift + t.1.2 * d.v.shift
  set M := (P - lo).toNat
  set off := (s - lo).toNat
  set K := M - off
  have hoff : (off : ℤ) = s - lo := Int.toNat_of_nonneg (by omega)
  have hM : P - lo ≤ (M : ℤ) := Int.self_le_toNat _
  have hKM : (K : ℤ) ≤ M := by omega
  have hKP : P ≤ K + s := by omega
  have AU := ((Apx_prodFun _ _ d.u.expo_bound M).lpow t.1.1).mono hKM
  have AV := ((Apx_prodFun _ _ d.v.expo_bound M).lpow t.1.2).mono hKM
  have h := ((Apx.lmul0 AU AV).qmul s).pad off
  have h' := (h.mono (by simpa using hKP)).smul t.2
  rw [show (0 : ℤ) + s - off = lo by omega] at h'
  refine OB_congr ?_ rfl h'
  funext τ
  simp only [GEQ.toFun_eq, mul_pow, qpow_pow]
  rw [show (s : ℝ) = (t.1.1 : ℕ) * (d.u.shift : ℝ) + (t.1.2 : ℕ) * (d.v.shift : ℝ) by
    simp [s]]
  rw [qpow_add]
  simp only [seriesL]
  ring

-- Paper: "its q-expansion" in the proof of Theorem 2.1 — p. 5.
--   Proves the computed expansion of P(u, v) is its true q-expansion. Part of the proof that the
--   computed q-expansion is the q-expansion of the actual function P(u(τ), v(τ)); the paper takes
--   this for granted when it says "Every coefficient of its q-expansion through q^5 is 0".
/-- **The q-expansion of `P(u, v)`.** -/
theorem Apx_expandL (d : ModId) (P : ℤ) : Apx d.evalFun d.lowest (expandL d P) P := by
  have key : ∀ l : List ((ℕ × ℕ) × ℤ), (∀ t ∈ l, t ∈ d.P.terms) →
      Apx (fun τ => (l.map fun t => (t.2 : ℂ) * d.u.toFun τ ^ t.1.1 * d.v.toFun τ ^ t.1.2).sum)
        d.lowest
        (l.foldr (fun t acc =>
          ladd (lscale t.2 (List.replicate (t.1.1 * d.u.shift + t.1.2 * d.v.shift - d.lowest).toNat 0 ++
            lmul ((P - d.lowest).toNat - (t.1.1 * d.u.shift + t.1.2 * d.v.shift - d.lowest).toNat)
              (lpow (P - d.lowest).toNat (seriesL d.u (P - d.lowest).toNat) t.1.1)
              (lpow (P - d.lowest).toNat (seriesL d.v (P - d.lowest).toNat) t.1.2))) acc) []) P := by
    intro l hl
    induction l with
    | nil => exact Apx_exact (fun τ => by simp) _
    | cons t l ih =>
      have h1 := Apx_term d P t (lowest_le d t (hl t (by simp)))
      have h2 := ih (fun t' ht' => hl t' (by simp [ht']))
      have := h1.add h2
      simpa using this
  have := key d.P.terms (fun t ht => ht)
  exact this

-- Paper: no counterpart in the paper (supporting code).
--   Part of the proof that the computed q-expansion is the q-expansion of the actual function
--   P(u(τ), v(τ)); the paper takes this for granted when it says "Every coefficient of its
--   q-expansion through q^5 is 0".
theorem polyQ_zero_list (lo : ℤ) (a : List ℤ) (h : a.all (· == 0) = true) (τ : ℍ) :
    polyQ lo a τ = 0 := by
  induction a generalizing lo with
  | nil => rfl
  | cons x a ih =>
    simp only [List.all_cons, Bool.and_eq_true, beq_iff_eq] at h
    simp [h.1, ih _ h.2]

-- Paper: "Every coefficient of its q-expansion through q^5 is 0" (proof of Theorem 2.1); the
--   technique box "Modular function identities by the valence formula" (Introduction) — p. 5; p. 3.
--   If the verified expansion vanishes through q^B then P(u(τ), v(τ)) = O(q^{B+1}) at ∞ (formerly
--   the axiom expand_correct).
/-- **The former axiom `expand_correct`, now a theorem** (for the verified expansion
`expandL`): if `checkL d B` passes, `P(u, v) = O(q^{B+1})` at `i∞`. -/
theorem OB_of_checkL (d : ModId) (B : ℤ) (h : checkL d B = true) :
    OB d.evalFun ((B + 1 : ℤ) : ℝ) := by
  have := Apx_expandL d (B + 1)
  unfold Apx at this
  unfold checkL at h
  refine OB_congr ?_ rfl this
  funext τ
  rw [polyQ_zero_list _ _ h τ, sub_zero]

end APT.Analytic
