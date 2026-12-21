/-
  Section 2.5 of the paper, algebraic part (no axioms):
  * the denominators of Theorems 2.9–2.11 are `t³ - (a+2)t² + (a-1)t + 1` for
    `a = 2r - 2 = 6, 4, 2`;
  * this cubic is Shanks' simplest cubic `X³ - mX² - (m+3)X - 1` in `X = -t`,
    up to `m ↦ -m - 3`, with `m = a - 1`;
  * `x = t(t-1)/(t³-(a+2)t²+(a-1)t+1)` is invariant under `t ↦ 1/(1-t)`;
  * the degree-2 modular equations of Theorems 2.1, 2.4, 2.8 are the cases
    `a = 6, 4, 2` of one family.
  Everything is an identity of polynomials, checked in canonical form.
-/
import APT.Sec2.Hauptmoduln

namespace APT.Sec2.Algebra
open Poly2

-- Paper: the map t ↦ 1/(1 - t) in the remark after Theorem 2.11 — pp. 3–4, lines 302–315.
--   Computes (1 - X)^n P(1/(1 - X)), the substitution t ↦ 1/(1 - t) cleared of denominators.
/-- `(1 - X)^n · P(1/(1 - X))`, for `P` of degree `≤ n` in `X` (the variable `Y`
is a parameter). -/
def homogSubst (P : Poly2) (n : Nat) : Poly2 :=
  P.terms.foldl (fun acc t =>
    acc + (Poly2.const t.2) * Y ^ t.1.2 * (1 - X) ^ (n - t.1.1)) 0

-- Paper: X = -t in the remark after Theorem 2.11 — pp. 3–4, lines 302–315.
--   Computes P(-X).
/-- `P(-X)`. -/
def negX (P : Poly2) : Poly2 :=
  ofList (P.terms.map fun t => (t.1, t.2 * (-1) ^ t.1.1))

-- Paper: the denominator t³ - (a + 2)t² + (a - 1)t + 1 — pp. 3–4, lines 302–315.
--   The cubic of the remark, with a as the second variable.
/-- the cubic `t³ - (a+2)t² + (a-1)t + 1`, with `t = X`, `a = Y`. -/
def cubic : Poly2 := X^3 - (Y+2)*X^2 + (Y-1)*X + 1

-- Paper: the numerator t(t - 1) of Theorems 2.9–2.11 — p. 3, lines 274–279.
--   The numerator t(t - 1).
/-- the numerator `t(t-1)` -/
def numer : Poly2 := X*(X-1)

-- Paper: Theorem 2.9 (denominator t³ - 8t² + 5t + 1) — p. 3, lines 274–279.
--   The cubic at a = 6 is the denominator of Theorem 2.9.
theorem cubic_a6 : cubic.evalY 6 = X^3 - 8*X^2 + 5*X + 1 := by decide
-- Paper: Theorem 2.10 (denominator t³ - 6t² + 3t + 1) — p. 3, lines 283–288.
--   The cubic at a = 4 is the denominator of Theorem 2.10.
theorem cubic_a4 : cubic.evalY 4 = X^3 - 6*X^2 + 3*X + 1 := by decide
-- Paper: Theorem 2.11 (denominator t³ - 4t² + t + 1) — p. 3, lines 292–297.
--   The cubic at a = 2 is the denominator of Theorem 2.11.
theorem cubic_a2 : cubic.evalY 2 = X^3 - 4*X^2 + X + 1 := by decide

-- Paper: remark after Theorem 2.11 ("the denominator is t³ - (a + 2)t² + (a - 1)t + 1") — pp. 3–4,
--   lines 302–315.
--   The three denominators are the cases a = 6, 4, 2.
/-- The denominators in Theorems 2.9, 2.10 and 2.11 are the cases `a = 6, 4, 2`. -/
theorem denominators :
    T2_9.P = Y * cubic.evalY 6 - numer ∧
    T2_10.P = Y * cubic.evalY 4 - numer ∧
    T2_11.P = Y * cubic.evalY 2 - numer := by
  -- In `T2_*`, `U = X = t` and `V = Y = x`.
  refine ⟨?_, ?_, ?_⟩ <;> decide

-- Paper: "It is Shanks' simplest cubic X³ - mX² - (m + 3)X - 1 in X = -t" — pp. 3–4, lines
--   302–315.
--   Proves the Shanks form claimed in the remark.
/-- Shanks: `cubic(-X) = -(X³ - mX² - (m+3)X - 1)` with `m = -(a+2)`, i.e. the image of
`m = a - 1` under `m ↦ -m - 3`. -/
theorem shanks : negX cubic = -(X^3 - (-(Y+2))*X^2 - (-(Y+2)+3)*X - 1) := by decide

-- Paper: "x_N is invariant under the map t ↦ 1/(1 - t)" — pp. 3–4, lines 302–315.
--   The denominator transforms into minus itself under t ↦ 1/(1 - t).
/-- `(1-t)³ · D(1/(1-t)) = -D(t)` -/
theorem cubic_subst : homogSubst cubic 3 = -cubic := by decide

-- Paper: "x_N is invariant under the map t ↦ 1/(1 - t)" — pp. 3–4, lines 302–315.
--   The numerator transforms correspondingly.
/-- `(1-t)² · s(s-1) = t` for `s = 1/(1-t)` -/
theorem numer_subst : homogSubst numer 2 = X := by decide

-- Paper: "x_N is invariant under the map t ↦ 1/(1 - t) of order 3" — pp. 3–4, lines 302–315.
--   Proves the invariance claimed in the remark (cross-multiplied).
/-- Hence `x(1/(1-t)) = [t/(1-t)²] / [-D(t)/(1-t)³] = t(t-1)/D(t) = x(t)`:
the cross-multiplied form of the invariance, as a polynomial identity. -/
theorem invariance :
    (homogSubst numer 2) * (1 - X) * cubic = numer * (homogSubst cubic 3) := by decide

-- Paper: the displayed one-parameter equation after Theorem 2.11 — pp. 3–4, lines 302–315.
--   The one-parameter family u³(v-1)² - u²(av² - av + 1) - uv(v² - av + a - 3) - v.
/-- The one-parameter family of degree-2 modular equations. -/
def family (a : Int) : Poly2 :=
  U^3*(V-1)^2 - U^2*(const a*V^2 - const a*V + 1) - U*V*(V^2 - const a*V + const a - 3) - V

-- Paper: "The equations of degree 2 of Theorems 2.1, 2.4 and 2.8 are the cases a = 6, 4, 2" — pp.
--   3–4, lines 302–315; p. 1, lines 43–49.
--   a = 6 gives the polynomial of Theorem 2.1.
theorem family_6 : family 6 = T2_1.P := by decide
-- Paper: as above — pp. 3–4, lines 302–315; p. 2, lines 124–130.
--   a = 4 gives the polynomial of Theorem 2.4.
theorem family_4 : family 4 = T2_4.P := by decide
-- Paper: as above — pp. 3–4, lines 302–315; p. 3, lines 226–232.
--   a = 2 gives the polynomial of Theorem 2.8.
theorem family_2 : family 2 = T2_8.P := by decide

end APT.Sec2.Algebra
