/-
  APTMathlib.Lemmas — proved facts (no new axioms): the algebra of `O(q^r)` at `i∞`,
  closure of modular functions under polynomial operations, and the bound for
  `P(u, v)` at a cusp from the bounds for `u` and `v`.
-/
import APTMathlib.Defs
import Mathlib.Geometry.Manifold.MFDeriv.SpecificFunctions

open UpperHalfPlane Complex CongruenceSubgroup Filter
open scoped MatrixGroups Manifold Real

noncomputable section

namespace APT.Analytic

/-! ### `qpow` -/

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
theorem qpow_add (a b : ℝ) (τ : ℍ) : qpow (a + b) τ = qpow a τ * qpow b τ := by
  unfold qpow; rw [← Complex.exp_add]; congr 1; push_cast; ring

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
theorem qpow_zero (τ : ℍ) : qpow 0 τ = 1 := by simp [qpow]

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
theorem norm_qpow (s : ℝ) (τ : ℍ) : ‖qpow s τ‖ = Real.exp (-(2 * Real.pi * s * τ.im)) := by
  unfold qpow
  rw [Complex.norm_eq_abs, Complex.abs_exp]
  congr 1
  have : (2 * ↑Real.pi * Complex.I * ↑s * (τ : ℂ)) = ((2 * Real.pi * s : ℝ) : ℂ) * (Complex.I * (τ : ℂ)) := by push_cast; ring
  rw [this, Complex.re_ofReal_mul]
  simp [Complex.mul_re, Complex.I_re, Complex.I_im, UpperHalfPlane.coe_im]

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
/-- for `s ≥ 0`, `q^s` is bounded at `i∞` -/
theorem qpow_bdd {s : ℝ} (hs : 0 ≤ s) : IsBoundedAtImInfty (qpow s) := by
  rw [isBoundedAtImInfty_iff]
  refine ⟨1, 0, fun z _ => ?_⟩
  rw [norm_qpow, Real.exp_le_one_iff]
  have := z.im_pos
  have : 0 ≤ 2 * Real.pi * s * z.im := by positivity
  linarith

/-! ### The algebra of `O(q^r)` -/

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
theorem OB_congr {G H : ℍ → ℂ} {r s : ℝ} (hGH : G = H) (hrs : r = s) (h : OB G r) : OB H s := by
  subst hGH; subst hrs; exact h

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
theorem OB_const (c : ℂ) : OB (fun _ => c) 0 := by
  unfold OB IsBoundedAtImInfty
  simp only [neg_zero, qpow_zero, mul_one]
  exact const_boundedAtFilter _ c

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
theorem OB_zero (r : ℝ) : OB (fun _ => 0) r := by
  unfold OB IsBoundedAtImInfty
  simp only [zero_mul]
  exact const_boundedAtFilter _ (0 : ℂ)

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
theorem OB_mul {G H : ℍ → ℂ} {r s : ℝ} (hG : OB G r) (hH : OB H s) :
    OB (fun τ => G τ * H τ) (r + s) := by
  unfold OB IsBoundedAtImInfty at *
  have h := BoundedAtFilter.mul hG hH
  convert h using 1
  funext τ
  simp only [Pi.mul_apply]
  rw [show -(r + s) = -r + -s by ring, qpow_add]
  ring

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
theorem OB_add {G H : ℍ → ℂ} {r : ℝ} (hG : OB G r) (hH : OB H r) :
    OB (fun τ => G τ + H τ) r := by
  unfold OB IsBoundedAtImInfty at *
  have h := BoundedAtFilter.add hG hH
  convert h using 1
  funext τ
  simp only [Pi.add_apply]
  ring

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
/-- `O(q^r)` implies `O(q^s)` for `s ≤ r` -/
theorem OB_mono {G : ℍ → ℂ} {r s : ℝ} (hG : OB G r) (hsr : s ≤ r) : OB G s := by
  unfold OB IsBoundedAtImInfty at *
  have h := BoundedAtFilter.mul hG (qpow_bdd (s := r - s) (by linarith))
  convert h using 1
  funext τ
  simp only [Pi.mul_apply]
  rw [mul_assoc, ← qpow_add]
  congr 2
  ring

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
theorem OB_pow {G : ℍ → ℂ} {r : ℝ} (hG : OB G r) (n : ℕ) :
    OB (fun τ => G τ ^ n) (n * r) := by
  induction n with
  | zero => simpa using OB_const 1
  | succ n ih =>
    have := OB_mul ih hG
    refine OB_congr ?_ ?_ this
    · funext τ; ring
    · push_cast; ring

/-! ### Polynomials in two functions -/

-- Paper: Appendix A: order of a monomial = i·ord u + j·ord v — p. 104, lines 14704–14708.
--   Order of c u^i v^j from those of u and v.
/-- the order of the monomial `c u^i v^j` from those of `u` and `v` -/
theorem OB_term {Gu Gv : ℍ → ℂ} {ru rv : ℝ} (hu : OB Gu ru) (hv : OB Gv rv)
    (c : ℤ) (i j : ℕ) :
    OB (fun τ => (c : ℂ) * Gu τ ^ i * Gv τ ^ j) (i * ru + j * rv) := by
  have h := OB_mul (OB_mul (OB_const (c : ℂ)) (OB_pow hu i)) (OB_pow hv j)
  exact OB_congr rfl (by ring) h

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
theorem OB_listSum {α : Type*} (l : List α) (f : α → ℍ → ℂ) {r : ℝ}
    (h : ∀ a ∈ l, OB (f a) r) : OB (fun τ => (l.map fun a => f a τ).sum) r := by
  induction l with
  | nil => simpa using OB_zero r
  | cons a l ih =>
    simp only [List.map_cons, List.sum_cons]
    exact OB_add (h a (by simp)) (ih fun b hb => h b (by simp [hb]))

-- Paper: "The lower bound for the order of a combination at a cusp is the least order among its
--   monomials" — p. 104, lines 14704–14708.
--   Bound for P(u, v) from bounds on its monomials.
/-- the bound for `P(u, v)` from bounds on the monomials -/
theorem OB_poly (p : Poly2) {Gu Gv : ℍ → ℂ} (ou ov : ℤ) (h : ℕ) (hh : 0 < h)
    (hu : OB Gu ((ou : ℝ) / h)) (hv : OB Gv ((ov : ℝ) / h)) (m : ℤ)
    (hm : ∀ t ∈ p.terms, m ≤ t.1.1 * ou + t.1.2 * ov) :
    OB (fun τ => p.evalC (Gu τ) (Gv τ)) ((m : ℝ) / h) := by
  unfold Poly2.evalC
  apply OB_listSum
  intro t ht
  have h1 := OB_term hu hv t.2 t.1.1 t.1.2
  apply OB_mono h1
  have hhr : (0 : ℝ) < h := by exact_mod_cast hh
  have := hm t ht
  have hc : (m : ℝ) ≤ (t.1.1 : ℝ) * ou + (t.1.2 : ℝ) * ov := by exact_mod_cast this
  rw [div_le_iff₀ hhr]
  calc (m : ℝ) ≤ (t.1.1 : ℝ) * ou + (t.1.2 : ℝ) * ov := hc
    _ = ((t.1.1 : ℝ) * ((ou : ℝ) / h) + (t.1.2 : ℝ) * ((ov : ℝ) / h)) * h := by
      field_simp

/-! ### Modular functions are closed under polynomial operations -/

-- Paper: "Each of the ten monomials u^i v^j is a modular function on Γ₁(14)" ⇒ so is P(u, v) — p.
--   1, lines 50–57.
--   Modular functions are closed under polynomial operations.
theorem IsModFun.poly {N : ℕ} {u v : ℍ → ℂ} (hu : IsModFun N u) (hv : IsModFun N v)
    (p : Poly2) : IsModFun N (fun τ => p.evalC (u τ) (v τ)) := by
  constructor
  · unfold Poly2.evalC
    induction p.terms with
    | nil => simpa using (mdifferentiable_const : MDifferentiable 𝓘(ℂ) 𝓘(ℂ) fun _ : ℍ => (0 : ℂ))
    | cons t ts ih =>
      simp only [List.map_cons, List.sum_cons]
      have hpu : ∀ n : ℕ, MDifferentiable 𝓘(ℂ) 𝓘(ℂ) (fun τ => u τ ^ n) := by
        intro n
        induction n with
        | zero => simpa using (mdifferentiable_const : MDifferentiable 𝓘(ℂ) 𝓘(ℂ) fun _ : ℍ => (1 : ℂ))
        | succ n ihn => simpa [pow_succ] using ihn.mul hu.1
      have hpv : ∀ n : ℕ, MDifferentiable 𝓘(ℂ) 𝓘(ℂ) (fun τ => v τ ^ n) := by
        intro n
        induction n with
        | zero => simpa using (mdifferentiable_const : MDifferentiable 𝓘(ℂ) 𝓘(ℂ) fun _ : ℍ => (1 : ℂ))
        | succ n ihn => simpa [pow_succ] using ihn.mul hv.1
      have hterm : MDifferentiable 𝓘(ℂ) 𝓘(ℂ) (fun τ => (t.2 : ℂ) * u τ ^ t.1.1 * v τ ^ t.1.2) :=
        ((mdifferentiable_const : MDifferentiable 𝓘(ℂ) 𝓘(ℂ) fun _ : ℍ => (t.2 : ℂ)).mul
          (hpu t.1.1)).mul (hpv t.1.2)
      exact hterm.add ih
  · intro γ hγ τ
    simp only [hu.2 γ hγ τ, hv.2 γ hγ τ]

/-! ### Small lemmas about the data -/

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
/-- the least of a `foldl min` is below every element -/
theorem foldl_min_le {α : Type*} (f : α → ℤ) (l : List α) (init : ℤ) :
    l.foldl (fun m t => min m (f t)) init ≤ init ∧
    ∀ t ∈ l, l.foldl (fun m t => min m (f t)) init ≤ f t := by
  induction l generalizing init with
  | nil => simp
  | cons a l ih =>
    simp only [List.foldl_cons, List.mem_cons]
    obtain ⟨h1, h2⟩ := ih (min init (f a))
    refine ⟨le_trans h1 (min_le_left _ _), ?_⟩
    rintro t (rfl | ht)
    · exact le_trans h1 (min_le_right _ _)
    · exact h2 t ht

-- Paper: the "ord P(u, v) ≥" row of the Appendix A tables — p. 104, lines 14704–14708.
--   The computed minimum is below each monomial order.
theorem minOrd_le (d : ModId) (s : Cusp) : ∀ t ∈ d.P.terms, d.minOrd s ≤ d.monoOrd s t.1 := by
  intro t ht
  unfold ModId.minOrd ModId.monos
  match hl : d.P.terms, ht with
  | a :: l, ht =>
    have := foldl_min_le (fun t' : (ℕ × ℕ) × ℤ => d.monoOrd s t'.1) l (d.monoOrd s a.1)
    rcases List.mem_cons.mp ht with rfl | ht'
    · exact this.1
    · exact this.2 t ht'

-- Paper: no counterpart in the paper (supporting code).
--   Basic lemma about q^r, O(q^r) or lists, used in the formal version of the valence argument;
--   the paper uses these facts without comment.
theorem toSL_apply (a : ℤ) (c : ℕ) (h : a * Int.gcdA a c + (c : ℤ) * Int.gcdB a c = 1) :
    toSL a c 0 0 = a ∧ toSL a c 1 0 = c := by
  unfold toSL
  rw [dif_pos h]
  simp

end APT.Analytic
