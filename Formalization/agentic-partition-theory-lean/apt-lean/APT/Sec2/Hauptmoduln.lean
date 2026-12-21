/-
  Section 2.1–2.7 of the paper: modular equations for Hauptmoduln of Γ₁(7),
  Γ₁(9), Γ₁(11), Γ_H(13), the triple covers of X₀(7), X₀(9), X₀(13), the groups
  strictly between Γ₁(N) and Γ₀(N), and the genus-2 models (Theorems 2.1–2.28).

  Every function is entered as the eta quotient printed in the paper, and its
  printed q-expansion is re-checked (`*_exp` examples) as a guard against
  transcription errors.  Each theorem then states that every coefficient of the
  q-expansion of `P(u, v)` is zero.
-/
import APT.Sec2.Basic

namespace APT.Sec2

/-! ### 2.1 Level 7 -/

/-- `t = q⁻¹ (q²,q⁵;q⁷)²(q³,q⁴;q⁷)/(q,q⁶;q⁷)³`, the Hauptmodul of Γ₁(7) (Duke's `h`). -/
def t7 : GEQ := ⟨-1, [br 7 2 2, br 7 3 1, br 7 1 (-3)]⟩
example : t7.expansion 9 = [1, 3, 4, 3, 0, -5, -7, -2, 8] := by native_decide

def T2_1 : ModId := ⟨14, t7, t7.dilate 2,
  U^3*(V-1)^2 + U^2*(-6*V^2+6*V-1) - U*V*(V^2-6*V+3) - V⟩
/-- **Theorem 2.1.** `u = t(τ)`, `v = t(2τ)`. -/
modular_identity theorem_2_1 : T2_1 bound 5 monomials 10

def T2_2 : ModId := ⟨21, t7, t7.dilate 3,
  U^4*V^3 + U^3*(-10*V^3+6*V+1) + 3*U^2*V^2*(8*V-7) - U*V*(V^3+12*V^2-18*V+6) + V*(V-1)^3⟩
/-- **Theorem 2.2.** `u = t(τ)`, `v = t(3τ)`. -/
modular_identity theorem_2_2 : T2_2 bound 33 monomials 14

def T2_3 : ModId := ⟨35, t7, t7.dilate 5,
  U^6*(V-1)^5 + U^5*(-15*V^5+110*V^4-185*V^3+115*V^2-25*V+1)
  + 5*U^4*V*(14*V^4-132*V^3+201*V^2-83*V-1) - 5*U^3*V*(21*V^4-187*V^3+269*V^2-96*V-9)
  + 5*U^2*V*(7*V^4-62*V^3+82*V^2-27*V-2) - U*V*(V^5-15*V^4+70*V^3-105*V^2+35*V+9) - V⟩
/-- **Theorem 2.3.** `u = t(τ)`, `v = t(5τ)`. -/
modular_identity theorem_2_3 : T2_3 bound 197 monomials 34

/-! ### 2.2 Level 9 -/

def t9 : GEQ := ⟨-1, [br 9 2, br 9 4, br 9 1 (-2)]⟩
example : t9.expansion 9 = [1, 2, 2, 2, 1, -1, -2, -3, -2] := by native_decide

def T2_4 : ModId := ⟨18, t9, t9.dilate 2,
  U^3*(V-1)^2 - U^2*(2*V-1)^2 - U*V*(V^2-4*V+1) - V⟩
/-- **Theorem 2.4.** -/
modular_identity theorem_2_4 : T2_4 bound 5 monomials 10

def T2_5 : ModId := ⟨27, t9, t9.dilate 3,
  U^3*(V^2-V+1) - 3*U^2*V*(2*V-1) + 3*U*V*(2*V-1) - V*(V^2-V+1)⟩
/-- **Theorem 2.5.** -/
modular_identity theorem_2_5 : T2_5 bound 27 monomials 10

def T2_6 : ModId := ⟨45, t9, t9.dilate 5,
  U^6*V^5 + U^5*(-11*V^5+10*V^4-10*V^3+5*V+1) + 5*U^4*V*(8*V^4-15*V^3+16*V^2-5*V-2)
  - 10*U^3*V*(6*V^4-12*V^3+11*V^2-3*V-1) + 5*U^2*V^2*(9*V^3-17*V^2+14*V-5)
  - U*V*(V^5+10*V^4-20*V^3+20*V^2-15*V+5) + V*(V-1)^5⟩
/-- **Theorem 2.6.** -/
modular_identity theorem_2_6 : T2_6 bound 197 monomials 32

/-! ### 2.3 Level 11 -/

def t11 : GEQ := ⟨-1, [br 11 2, br 11 3, br 11 1 (-2)]⟩
example : t11.expansion 9 = [1, 2, 2, 1, 0, 0, 0, 0, -1] := by native_decide

def T2_7 : ModId := ⟨22, t11, t11.dilate 2,
  U^6*V^2 - U^5*(V+1)*(V^3-V^2+3*V-1) + U^4*(4*V^4+2*V^3-5*V^2+6*V-1)
  + 2*U^3*V*(V^3-6*V^2+5*V-2) + U^2*V^2*(V-2)*(4*V^2-7*V+2)
  + U*V^2*(V-1)*(V^3-5*V^2+5*V+1) + V^2*(V-1)^2⟩
/-- **Theorem 2.7.** -/
modular_identity theorem_2_7 : T2_7 bound 33 monomials 26

/-! ### 2.4 Level 13, Γ_H(13) with H = {±1, ±5} -/

def t13 : GEQ := ⟨-1, [br 13 4, br 13 6, br 13 1 (-1), br 13 5 (-1)]⟩
example : t13.expansion 8 = [1, 1, 1, 1, 0, 1, 0, -1] := by native_decide

def T2_8 : ModId := ⟨26, t13, t13.dilate 2,
  U^3*(V-1)^2 + U^2*(-2*V^2+2*V-1) - U*V*(V^2-2*V-1) - V⟩
/-- **Theorem 2.8.** -/
modular_identity theorem_2_8 : T2_8 bound 17 monomials 10

/-! ### 2.5 Triple covers of X₀(7), X₀(9), X₀(13) -/

def x7 : GEQ := ⟨1, [J 7 4, J 1 (-4)]⟩
example : x7.expansion 9 = [1, 4, 14, 40, 105, 252, 574, 1236, 2564] := by native_decide
def x9 : GEQ := ⟨1, [J 9 3, J 1 (-3)]⟩
example : x9.expansion 9 = [1, 3, 9, 22, 51, 108, 221, 429, 810] := by native_decide
def x13 : GEQ := ⟨1, [J 13 2, J 1 (-2)]⟩
example : x13.expansion 9 = [1, 2, 5, 10, 20, 36, 65, 110, 185] := by native_decide

/-- `x₇ = t(t-1)/(t³ - 8t² + 5t + 1)`, cleared of denominators, with `U = t`, `V = x₇`. -/
def T2_9 : ModId := ⟨7, t7, x7, V*(U^3-8*U^2+5*U+1) - U*(U-1)⟩
/-- **Theorem 2.9.** -/
modular_identity theorem_2_9 : T2_9 bound 2 monomials 6

def T2_10 : ModId := ⟨9, t9, x9, V*(U^3-6*U^2+3*U+1) - U*(U-1)⟩
/-- **Theorem 2.10.** -/
modular_identity theorem_2_10 : T2_10 bound 2 monomials 6

def T2_11 : ModId := ⟨13, t13, x13, V*(U^3-4*U^2+U+1) - U*(U-1)⟩
/-- **Theorem 2.11.** -/
modular_identity theorem_2_11 : T2_11 bound 6 monomials 6

/-! ### 2.6 Groups strictly between Γ₁(N) and Γ₀(N) -/

/-- **Theorem 2.12** (Γ_H(13), H = {±1,±5}, degree 3). -/
def T2_12 : ModId := ⟨39, t13, t13.dilate 3,
  U^4*(V-1)^3 + U^3*(-3*V^3+9*V^2-6*V+1) - 3*U^2*V*(2*V-1) - U*V*(V^3-3*V^2-1) - V⟩
modular_identity theorem_2_12 : T2_12 bound 79 monomials 14

/-- Γ_H(13), H = {±1, ±3, ±4}: `t = 1/R` with Cooper–Ye's `R`. -/
def t13b : GEQ := ⟨-1, [br 13 2, br 13 5, br 13 6, br 13 1 (-1), br 13 3 (-1), br 13 4 (-1)]⟩
example : t13b.expansion 9 = [1, 1, 0, 1, 2, 0, -1, 0, -1] := by native_decide

def T2_13 : ModId := ⟨26, t13b, t13b.dilate 2,
  U^3*V^2 + U^2*(-2*V^2-2*V-1) - U*V*(V^2-2*V+2) - V⟩
/-- **Theorem 2.13.** -/
modular_identity theorem_2_13 : T2_13 bound 23 monomials 8

def T2_14 : ModId := ⟨39, t13b, t13b.dilate 3,
  U^4 - U^3*V*(V^2-3*V+3) + 3*U^2*V*(V^2-V-1) - U*V*(3*V^2+3*V+1) + V^4⟩
/-- **Theorem 2.14.** -/
modular_identity theorem_2_14 : T2_14 bound 84 monomials 11

/-- Γ_H(17), H = {±1, ±4} -/
def t17 : GEQ := ⟨-1, [br 17 2, br 17 8, br 17 1 (-1), br 17 4 (-1)]⟩
example : t17.expansion 6 = [1, 1, 0, 0, 1, 1] := by native_decide
def y17 : GEQ := ⟨-1, [br 17 6, br 17 7, br 17 2 (-1), br 17 8 (-1)]⟩
example : y17.expansion 9 = [1, 0, 1, 0, 1, 0, 0, -1, 1] := by native_decide

def T2_15 : ModId := ⟨17, t17, y17, U^2*V - U*V*(V+1) + V + 1⟩
/-- **Theorem 2.15.** -/
modular_identity theorem_2_15 : T2_15 bound 5 monomials 5

def T2_16 : ModId := ⟨34, t17, t17.dilate 2,
  U^6*V^4 - 2*U^5*V^3*(V+1) + U^4*(2*V^4+2*V^3-2*V^2-2*V-1)
  - 2*U^3*V*(V^4-V^3+4*V^2+V+1) - U^2*V^2*(V^4-2*V^3+2*V^2+2*V-2) - 2*U*V^2*(V-1) + V^2⟩
/-- **Theorem 2.16.** -/
modular_identity theorem_2_16 : T2_16 bound 66 monomials 21

/-- Γ_H(17), H = {±1, ±2, ±4, ±8} -/
def t17b : GEQ := ⟨-2, [br 17 3, br 17 5, br 17 6, br 17 7,
  br 17 1 (-1), br 17 2 (-1), br 17 4 (-1), br 17 8 (-1)]⟩
example : t17b.expansion 9 = [1, 1, 2, 1, 3, 1, 2, -2, 2] := by native_decide

def T2_17 : ModId := ⟨34, t17b, t17b.dilate 2,
  U^6 - 2*U^5*V*(V-1) + U^4*V*(V^3-6*V^2+14*V+2) - 2*U^3*V^2*(3*V^2-14*V-3)
  - U^2*V^2*(2*V^3-14*V^2-6*V-1) + 2*U*V^4*(V+1) + V^6⟩
/-- **Theorem 2.17.** -/
modular_identity theorem_2_17 : T2_17 bound 72 monomials 17

/-- Γ_H(19), H = {±1, ±7, ±8} -/
def t19 : GEQ := ⟨-1, [br 19 1, br 19 7, br 19 8, br 19 2 (-1), br 19 3 (-1), br 19 5 (-1)]⟩
example : t19.expansion 9 = [1, -1, 1, 0, 0, 1, 0, -1, 1] := by native_decide
def y19 : GEQ := ⟨-1, [br 19 4, br 19 6, br 19 9, br 19 1 (-1), br 19 7 (-1), br 19 8 (-1)]⟩
example : y19.expansion 9 = [1, 1, 1, 1, 0, 0, -1, 0, 1] := by native_decide

def T2_18 : ModId := ⟨19, t19, y19, U^2*V - U*V*(V-2) + 1⟩
/-- **Theorem 2.18.** -/
modular_identity theorem_2_18 : T2_18 bound 6 monomials 4

def T2_19 : ModId := ⟨38, t19, t19.dilate 2,
  U^6*V^2 + U^5*V*(V^3+2*V^2+4*V-2) + U^4*(4*V^4+6*V^3-2*V^2-4*V+1)
  + 2*U^3*V*(V+2)*(V^2-3*V+1) - U^2*V*(3*V^3+10*V^2-8*V+2)
  - U*V^2*(V^4+4*V^3+2*V^2+4) + V^2⟩
/-- **Theorem 2.19.** -/
modular_identity theorem_2_19 : T2_19 bound 113 monomials 23

/-- Γ_H(21), H = {±1, ±4, ±5} -/
def t21 : GEQ := ⟨-2, [br 21 2, br 21 8, br 21 10, br 21 1 (-1), br 21 4 (-1), br 21 5 (-1)]⟩
example : t21.expansion 7 = [1, 1, 0, 0, 1, 2, 1] := by native_decide

def T2_20 : ModId := ⟨42, t21, t21.dilate 2,
  U^6*V^4 + 2*U^5*V^2*(V^2-3*V-1) + U^4*(-2*V^5-2*V^4-18*V^3-2*V^2+2*V+1)
  - 2*U^3*V*(3*V^4+9*V^3+22*V^2+9*V+3) + U^2*V*(V^5+2*V^4-2*V^3-18*V^2-2*V-2)
  - 2*U*V^2*(V^2+3*V-1) + V^2⟩
/-- **Theorem 2.20.** -/
modular_identity theorem_2_20 : T2_20 bound 92 monomials 25

/-! ### 2.7 Groups of genus 2 -/

/-- Γ₁(13) -/
def x1_13 : GEQ := ⟨-1, [br 13 4, br 13 6, br 13 2 (-1), br 13 3 (-1)]⟩
example : x1_13.expansion 8 = [1, 0, 1, 1, 0, 1, 0, -1] := by native_decide
def y1_13 : GEQ := ⟨-1, [br 13 5 2, br 13 1 (-1), br 13 6 (-1)]⟩
example : y1_13.expansion 9 = [1, 1, 1, 1, 1, -1, 0, 1, -1] := by native_decide

def T2_21 : ModId := ⟨13, x1_13, y1_13, U^3*V - U^2*V*(V-2) + U*(-V^2+V-1) + V⟩
/-- **Theorem 2.21.** -/
modular_identity theorem_2_21 : T2_21 bound 3 monomials 7

/-- Γ₁(16) -/
def x1_16 : GEQ := ⟨-1, [br 16 6, br 16 2 (-1)]⟩
example : x1_16.expansion 5 = [1, 0, 1, 0, 1] := by native_decide
def y1_16 : GEQ := ⟨-1, [br 16 5 2, br 16 1 (-1), br 16 7 (-1)]⟩
example : y1_16.expansion 7 = [1, 1, 1, 1, 1, -1, -1] := by native_decide

def T2_22 : ModId := ⟨16, x1_16, y1_16, U^3*(V+1) + U^2*(-V^2-V+1) + U*V*(V-1) + V⟩
/-- **Theorem 2.22.** -/
modular_identity theorem_2_22 : T2_22 bound 4 monomials 8

/-- Γ₁(18) -/
def x1_18 : GEQ := ⟨-1, [br 18 7, br 18 8, br 18 4 (-1), br 18 5 (-1)]⟩
example : x1_18.expansion 8 = [1, 0, 0, 0, 1, 1, 0, -1] := by native_decide
def y1_18 : GEQ := ⟨-1, [br 18 4, br 18 7, br 18 1 (-1), br 18 8 (-1)]⟩
example : y1_18.expansion 8 = [1, 1, 1, 1, 0, 0, 0, -1] := by native_decide
def z1_18 : GEQ := ⟨-1, [br 18 2, br 18 7, br 18 1 (-1), br 18 4 (-1)]⟩
example : z1_18.expansion 8 = [1, 1, 0, 0, 1, 1, 0, -1] := by native_decide

def T2_23 : ModId := ⟨18, x1_18, y1_18, U^3*(V-1) + U^2*(-V^2+3*V-1) - U*V*(V-2) + V⟩
/-- **Theorem 2.23.** -/
modular_identity theorem_2_23 : T2_23 bound 4 monomials 8

def T2_24 : ModId := ⟨36, z1_18, z1_18.dilate 2,
  U^4*V^2*(V-1) + U^3*(-3*V^3+2*V^2-V+1) + U^2*(-V^4+5*V^3-3*V^2+2*V-1)
  + U*V*(V^3-2*V^2-V+1) - V*(V-1)^2⟩
/-- **Theorem 2.24.** -/
modular_identity theorem_2_24 : T2_24 bound 40 monomials 18

/-- Γ₀(22) -/
def x0_22 : GEQ := ⟨-1, [J 1 2, J 11 2, J 2 (-2), J 22 (-2)]⟩
example : x0_22.expansion 9 = [1, -2, 1, -2, 4, -4, 5, -6, 9] := by native_decide

def T2_25 : ModId := ⟨44, x0_22, x0_22.dilate 2, U^2*V + 4*U*(V+1) - V^2⟩
/-- **Theorem 2.25.** -/
modular_identity theorem_2_25 : T2_25 bound 56 monomials 4

/-- Γ₀(26) -/
def x0_26 : GEQ := ⟨-1, [J 2 2, J 13 2, J 1 (-2), J 26 (-2)]⟩
example : x0_26.expansion 9 = [1, 2, 3, 6, 9, 14, 22, 32, 46] := by native_decide
def y0_26 : GEQ := ⟨-2, [J 2 2, J 26 (-2)]⟩
example : y0_26.expansion 9 = [1, 0, -2, 0, -1, 0, 2, 0, 1] := by native_decide

def T2_26 : ModId := ⟨26, x0_26, y0_26, U^3*V + U^2*(-4*V-13) - U*V*(V+4) + V⟩
/-- **Theorem 2.26.** -/
modular_identity theorem_2_26 : T2_26 bound 31 monomials 6

/-- Γ₀(28) -/
def x0_28 : GEQ := ⟨-1, [J 1, J 7, J 4 (-1), J 28 (-1)]⟩
example : x0_28.expansion 9 = [1, -1, -1, 0, 1, 0, -1, 0, 3] := by native_decide
def y0_28 : GEQ := ⟨-1, [J 2 2, J 14 (-2)]⟩
example : y0_28.expansion 9 = [1, 0, -2, 0, -1, 0, 2, 0, 1] := by native_decide

def T2_27 : ModId := ⟨28, x0_28, y0_28, U^3*V + U^2*(-V^2+3*V+7) - 2*U*(V^2+3*V-7) - 8*V⟩
/-- **Theorem 2.27.** -/
modular_identity theorem_2_27 : T2_27 bound 44 monomials 8

/-- Γ₀(50) -/
def x0_50 : GEQ := ⟨-1, [J 2, J 25, J 1 (-1), J 50 (-1)]⟩
example : x0_50.expansion 9 = [1, 1, 1, 2, 2, 3, 4, 5, 6] := by native_decide
def y0_50 : GEQ := ⟨-2, [J 2, J 50 (-1)]⟩
example : y0_50.expansion 5 = [1, 0, -1, 0, -1] := by native_decide

def T2_28 : ModId := ⟨50, x0_50, y0_50, U^3*V + U^2*(-2*V-5) - U*V*(V+2) + V⟩
/-- **Theorem 2.28.** -/
modular_identity theorem_2_28 : T2_28 bound 55 monomials 6

end APT.Sec2
