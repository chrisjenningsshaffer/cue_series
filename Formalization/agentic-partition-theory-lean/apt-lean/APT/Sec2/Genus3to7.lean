/-
  Section 2.8 of the paper: models and modular equations for groups Γ_H(N) of
  genus 3 to 7 (Theorems 2.29–2.64).
-/
import APT.Sec2.Basic

namespace APT.Sec2

/-! ### 2.8.1 Γ_H(24), H = {±1, ±5} -/
def x24a : GEQ := ⟨-3, [br 24 7, br 24 11, br 24 1 (-1), br 24 5 (-1)]⟩
example : x24a.expansion 9 = [1, 1, 1, 1, 1, 2, 2, 1, 1] := by native_decide
def y24a : GEQ := ⟨-1, [br 24 2, br 24 3, br 24 9, br 24 10, br 24 1 (-1), br 24 5 (-1), br 24 6 (-2)]⟩
example : y24a.expansion 9 = [1, 1, 0, -1, -1, 1, 3, 2, -1] := by native_decide

def T2_29 : ModId := ⟨24, x24a, y24a, U^3 + U^2*(-V^3+2*V^2-2*V-1) - 2*U*V^2*(V+1) - V^3⟩
/-- **Theorem 2.29.** -/
modular_identity theorem_2_29 : T2_29 bound 9 monomials 8

def T2_30 : ModId := ⟨48, x24a, x24a.dilate 2,
  U^6*(V-1)^3 - 4*U^5*V*(V^2+1) - U^4*V*(V-1)*(V+3)*(3*V+1) + 16*U^3*V^3
  + U^2*V^2*(V-1)*(V+3)*(3*V+1) - 4*U*V^3*(V^2+1) - V^3*(V-1)^3⟩
/-- **Theorem 2.30.** -/
modular_identity theorem_2_30 : T2_30 bound 108 monomials 21

/-! ### 2.8.2 Γ_H(25), H = {±1, ±7} -/
def x25 : GEQ := ⟨-1, [br 25 6, br 25 8, br 25 2 (-1), br 25 11 (-1)]⟩
example : x25.expansion 9 = [1, 0, 1, 0, 1, 0, 0, 0, -1] := by native_decide
def y25 : GEQ := ⟨-1, [br 25 2, br 25 11, br 25 3 (-1), br 25 4 (-1)]⟩
example : y25.expansion 8 = [1, 0, -1, 1, 1, -1, 0, 1] := by native_decide

def T2_31 : ModId := ⟨25, x25, y25,
  U^4*V^3 - U^3*V^4 + U^2*(-2*V^3+V^2-1) + U*(-2*V^2+V-1) - V^2⟩
/-- **Theorem 2.31.** -/
modular_identity theorem_2_31 : T2_31 bound 27 monomials 9

def T2_32 : ModId := ⟨50, x25, x25.dilate 2,
  U^12*V^6 + U^11*V^3*(7*V^3+3*V-2) + U^10*(2*V^7+15*V^6-8*V^4-6*V^3+3*V^2+6*V+1)
  - U^9*V*(V^7-6*V^6+30*V^4+44*V^3+2*V^2-18*V-2)
  - U^8*V*(7*V^7+16*V^6+60*V^5+90*V^4+19*V^3-30*V^2-16*V-4)
  - 2*U^7*V^2*(V+1)^2*(V^5+11*V^4+16*V^3+3*V^2-14*V-5)
  - 2*U^6*V^2*(5*V^7+23*V^6+25*V^5-29*V^4-76*V^3-54*V^2-18*V-3)
  - 2*U^5*V^3*(4*V^6-9*V^5-73*V^4-126*V^3-100*V^2-42*V-7)
  + U^4*V^3*(5*V^7+44*V^6+166*V^5+278*V^4+250*V^3+122*V^2+32*V+4)
  + U^3*V^4*(2*V^7+27*V^6+110*V^5+209*V^4+202*V^3+116*V^2+40*V+6)
  + U^2*V^4*(8*V^7+47*V^6+98*V^5+110*V^4+70*V^3+25*V^2+6*V+1)
  + U*V^6*(V^6+10*V^5+30*V^4+36*V^3+24*V^2+10*V+2) + V^8*(V+1)^4⟩
/-- **Theorem 2.32.** -/
modular_identity theorem_2_32 : T2_32 bound 291 monomials 85

/-! ### 2.8.3 Γ_H(21), H = {±1, ±8} -/
def x21b : GEQ := ⟨-1, [br 21 1, br 21 6, br 21 8, br 21 2 (-1), br 21 3 (-1), br 21 5 (-1)]⟩
example : x21b.expansion 9 = [1, -1, 1, 0, 0, 1, -1, 1, -1] := by native_decide
def y21b : GEQ := ⟨-1, [br 21 3, br 21 7 2, br 21 2 (-1), br 21 5 (-1), br 21 6 (-1)]⟩
example : y21b.expansion 9 = [1, 0, 1, -1, 1, 0, 2, -2, 1] := by native_decide

def T2_33 : ModId := ⟨21, x21b, y21b,
  U^4*V - U^3*(V-3)*(V-1) - 3*U^2*(V-2)*(V-1) - 3*U*(V-1)^2 - V*(V-1)⟩
/-- **Theorem 2.33.** -/
modular_identity theorem_2_33 : T2_33 bound 21 monomials 12

def T2_34 : ModId := ⟨42, x21b, x21b.dilate 2, U^3*V^2 + U^2*(3*V^2-1) - U*V^3 - V*(V+1)^2⟩
/-- **Theorem 2.34.** -/
modular_identity theorem_2_34 : T2_34 bound 41 monomials 7

/-! ### 2.8.4 Γ_H(24), H = {±1, ±7} -/
def x24b : GEQ := ⟨-2, [br 24 5, br 24 11, br 24 1 (-1), br 24 7 (-1)]⟩
example : x24b.expansion 9 = [1, 1, 1, 1, 1, 0, 0, 1, 1] := by native_decide
def y24b : GEQ := ⟨-2, [br 24 2, br 24 9, br 24 10, br 24 3 (-1), br 24 4 (-2)]⟩
example : y24b.expansion 9 = [1, 0, -1, 1, 2, -1, -1, 2, 2] := by native_decide

def T2_35 : ModId := ⟨24, x24b, y24b,
  U^3*V + U^2*(-2*V^2-3*V+1) + U*(V^3+V^2-1) + V^2*(V+1)⟩
/-- **Theorem 2.35.** -/
modular_identity theorem_2_35 : T2_35 bound 14 monomials 9

def T2_36 : ModId := ⟨48, x24b, x24b.dilate 2,
  U^6*(V-1)^2*(V+1) - 4*U^5*V*(V^2+1) - U^4*V*(V-1)^2*(V+1) + 16*U^3*V^3
  - U^2*V^2*(V-1)^2*(V+1) - 4*U*V^3*(V^2+1) + V^3*(V-1)^2*(V+1)⟩
/-- **Theorem 2.36.** -/
modular_identity theorem_2_36 : T2_36 bound 120 monomials 21

/-! ### 2.8.5 Γ_H(26), H = {±1, ±3, ±9} -/
def x26a : GEQ := ⟨-2, [br 26 4, br 26 10, br 26 12, br 26 2 (-1), br 26 6 (-1), br 26 8 (-1)]⟩
example : x26a.expansion 9 = [1, 0, 1, 0, 0, 0, 1, 0, 2] := by native_decide
def y26a : GEQ := ⟨-1, [br 26 2, br 26 5, br 26 6, br 26 7, br 26 8, br 26 11,
  br 26 1 (-1), br 26 3 (-1), br 26 4 (-1), br 26 9 (-1), br 26 10 (-1), br 26 12 (-1)]⟩
example : y26a.expansion 9 = [1, 1, 0, 1, 2, 0, -1, 0, -1] := by native_decide

def T2_37 : ModId := ⟨26, x26a, y26a,
  U^3*V - U^2*V*(V^2-2*V+2) + U*(2*V^2+2*V+1) + V^2⟩
/-- **Theorem 2.37.** -/
modular_identity theorem_2_37 : T2_37 bound 23 monomials 8

/-! ### 2.8.6 Γ_H(26), H = {±1, ±5} -/
def x26b : GEQ := ⟨-2, [br 26 8, br 26 12, br 26 4 (-1), br 26 6 (-1)]⟩
example : x26b.expansion 7 = [1, 0, 0, 0, 1, 0, 1] := by native_decide
def y26b : GEQ := ⟨-1, [br 26 4, br 26 6, br 26 7, br 26 9,
  br 26 2 (-1), br 26 3 (-1), br 26 10 (-1), br 26 11 (-1)]⟩
example : y26b.expansion 8 = [1, 0, 1, 1, 0, 1, 0, -1] := by native_decide

def T2_38 : ModId := ⟨26, x26b, y26b,
  U^3*(V+1) - U^2*(V+1)*(V^2-2) + U*(2*V^2+2*V+1) + V^2⟩
/-- **Theorem 2.38.** -/
modular_identity theorem_2_38 : T2_38 bound 17 monomials 10

/-! ### 2.8.7 Γ_H(28), H = {±1, ±13} -/
def x28 : GEQ := ⟨-4, [br 28 10, br 28 12, br 28 2 (-1), br 28 4 (-1)]⟩
example : x28.expansion 9 = [1, 0, 1, 0, 2, 0, 2, 0, 3] := by native_decide
def y28 : GEQ := ⟨-1, [br 28 4, br 28 12, br 28 2 (-1), br 28 10 (-1)]⟩
example : y28.expansion 3 = [1, 0, 1] := by native_decide

def T2_39 : ModId := ⟨28, x28, y28,
  U^4 - U^3*(V-1)*(V+1)*(V^2-2) + U^2*(-V^2-1) - U*(V-1)*(V+1) + V^2⟩
/-- **Theorem 2.39.** -/
modular_identity theorem_2_39 : T2_39 bound 24 monomials 9

/-! ### 2.8.8 Γ_H(30), H = {±1, ±11} -/
def x30 : GEQ := ⟨-3, [br 30 9, br 30 12, br 30 3 (-1), br 30 6 (-1)]⟩
example : x30.expansion 7 = [1, 0, 0, 1, 0, 0, 2] := by native_decide
def y30 : GEQ := ⟨-1, [br 30 3, br 30 4, br 30 6, br 30 7, br 30 13, br 30 14,
  br 30 1 (-1), br 30 2 (-1), br 30 8 (-1), br 30 9 (-1), br 30 11 (-1), br 30 12 (-1)]⟩
example : y30.expansion 9 = [1, 1, 2, 1, 1, 0, -1, -2, -2] := by native_decide

def T2_40 : ModId := ⟨30, x30, y30,
  U^4*V - U^3*V*(V^3-3*V^2-3*V+3) + 3*U^2*V*(V-1)*(V+1) + U*(-3*V^3-3*V^2+3*V+1) - V^3⟩
/-- **Theorem 2.40.** -/
modular_identity theorem_2_40 : T2_40 bound 27 monomials 12

/-! ### 2.8.9 Γ_H(32), H = {±1, ±15} -/
def x32 : GEQ := ⟨-1, [br 32 10, br 32 6 (-1)]⟩
example : x32.expansion 7 = [1, 0, 0, 0, 0, 0, 1] := by native_decide
def y32 : GEQ := ⟨-2, [br 32 12, br 32 4 (-1)]⟩
example : y32.expansion 9 = [1, 0, 0, 0, 1, 0, 0, 0, 1] := by native_decide

def T2_41 : ModId := ⟨32, x32, y32, U^4*V^3 + U^2*(-V^4-2*V+1) + V^3⟩
/-- **Theorem 2.41.** -/
modular_identity theorem_2_41 : T2_41 bound 22 monomials 5

/-! ### 2.8.10 Γ_H(34), H = {±1, ±9, ±13, ±15} -/
def x34 : GEQ := ⟨-2, [br 34 1, br 34 9, br 34 13, br 34 15,
  br 34 3 (-1), br 34 5 (-1), br 34 7 (-1), br 34 11 (-1)]⟩
example : x34.expansion 6 = [1, -1, 0, 1, -1, 1] := by native_decide
def y34 : GEQ := ⟨-2, [J 2 2, J 17, J 1 (-1), J 34 (-2)]⟩
example : y34.expansion 7 = [1, 1, 0, 1, 0, 0, 1] := by native_decide

def T2_42 : ModId := ⟨34, x34, y34,
  U^4*(V+1)^2 - 2*U^3*(V^3+3*V^2+2*V+2) + U^2*(V-1)*(V+1)*(V^2-6)
  + 2*U*(V^3-3*V^2+2*V-2) + (V-1)^2⟩
/-- **Theorem 2.42.** -/
modular_identity theorem_2_42 : T2_42 bound 84 monomials 17

/-! ### 2.8.11 Γ_H(35), H = {±1, ±4, ±6, ±9, ±11, ±16} -/
def x35 : GEQ := ⟨-3, [br 35 2, br 35 3, br 35 8, br 35 12, br 35 13, br 35 14, br 35 17,
  br 35 1 (-1), br 35 4 (-1), br 35 6 (-1), br 35 7 (-1), br 35 9 (-1), br 35 11 (-1), br 35 16 (-1)]⟩
example : x35.expansion 8 = [1, 1, 0, -1, 0, 1, 1, 1] := by native_decide
def y35 : GEQ := ⟨-1, [br 35 1 2, br 35 4 2, br 35 6 2, br 35 9 2, br 35 11 2, br 35 14 3, br 35 16 2,
  br 35 2 (-2), br 35 3 (-2), br 35 7 (-3), br 35 8 (-2), br 35 12 (-2), br 35 13 (-2), br 35 17 (-2)]⟩
example : y35.expansion 9 = [1, -2, 3, -2, -1, 4, -6, 7, -5] := by native_decide

def T2_43 : ModId := ⟨35, x35, y35,
  U^4*V - U^3*V*(V^3+7*V^2+7*V-7) - 7*U^2*V*(V^2+5*V-1) + U*(7*V^3+7*V^2-7*V+1) - V^3⟩
/-- **Theorem 2.43.** -/
modular_identity theorem_2_43 : T2_43 bound 107 monomials 13

/-! ### 2.8.12 Γ_H(36), H = {±1, ±11, ±13} -/
def x36 : GEQ := ⟨-3, [br 36 15, br 36 3 (-1)]⟩
example : x36.expansion 7 = [1, 0, 0, 1, 0, 0, 1] := by native_decide
def y36 : GEQ := ⟨-2, [br 36 9, br 36 3 (-1)]⟩
example : y36.expansion 7 = [1, 0, 0, 1, 0, 0, 1] := by native_decide

def T2_44 : ModId := ⟨36, x36, y36, U^3 - U*(V-1)*(V^2+V+1) + V^3⟩
/-- **Theorem 2.44.** -/
modular_identity theorem_2_44 : T2_44 bound 18 monomials 4

/-! ### 2.8.14 Γ_H(48), H = {±1, ±7, ±17, ±23} -/
def x48a : GEQ := ⟨-3, [br 48 18, br 48 6 (-1)]⟩
example : x48a.expansion 7 = [1, 0, 0, 0, 0, 0, 1] := by native_decide
def y48a : GEQ := ⟨-1, [br 48 6, br 48 10, br 48 22, br 48 2 (-1), br 48 14 (-1), br 48 18 (-1)]⟩
example : y48a.expansion 5 = [1, 0, 1, 0, 1] := by native_decide

def T2_46 : ModId := ⟨48, x48a, y48a,
  U^4*V - U^3*V^2*(V^2-3) + 3*U^2*V*(V-1)*(V+1) + U*(1-3*V^2) - V^3⟩
/-- **Theorem 2.46.** -/
modular_identity theorem_2_46 : T2_46 bound 67 monomials 8

/-! ### 2.8.15 Γ_H(49) -/
def x49 : GEQ := ⟨-3, [br 49 21, br 49 7 (-1)]⟩
example : x49.expansion 8 = [1, 0, 0, 0, 0, 0, 0, 1] := by native_decide
def y49 : GEQ := ⟨-1, [br 49 21, br 49 14 (-1)]⟩

def T2_47 : ModId := ⟨49, x49, y49, U^3 - U^2*V^3 - V^2⟩
/-- **Theorem 2.47.** -/
modular_identity theorem_2_47 : T2_47 bound 40 monomials 3

/-! ### 2.8.16 Γ_H(50) -/
def x50 : GEQ := ⟨-2, [br 50 20, br 50 10 (-1)]⟩
def y50 : GEQ := ⟨-1, [br 50 10, br 50 15, br 50 5 (-1), br 50 20 (-1)]⟩
example : y50.expansion 6 = [1, 0, 0, 0, 0, 1] := by native_decide

def T2_48 : ModId := ⟨50, x50, y50, U^3*V - U^2*V^3 + U + V^2⟩
/-- **Theorem 2.48.** -/
modular_identity theorem_2_48 : T2_48 bound 43 monomials 4

/-! ### 2.8.17 Γ₁(17) -/
def x1_17 : GEQ := ⟨-2, [br 17 6, br 17 7, br 17 1 (-1), br 17 4 (-1)]⟩
example : x1_17.expansion 9 = [1, 1, 1, 1, 2, 2, 1, 0, 1] := by native_decide
def y1_17 : GEQ := ⟨-1, [br 17 5, br 17 6, br 17 8, br 17 3 (-1), br 17 4 (-1), br 17 7 (-1)]⟩
example : y1_17.expansion 9 = [1, 0, 0, 1, 1, -1, 0, 2, -1] := by native_decide

def T2_49 : ModId := ⟨17, x1_17, y1_17,
  U^4*(V+1)^2 + U^3*(-V^4-3*V^3-4*V^2-2*V-1) + U^2*V*(3*V+1) + U*V*(2*V^2-1) - V^2*(V+1)⟩
/-- **Theorem 2.49.** -/
modular_identity theorem_2_49 : T2_49 bound 12 monomials 14

def T2_50 : ModId := ⟨34, x1_17, x1_17.dilate 2,
  U^6*(V-1)^4 - 2*U^5*V*(V-1)^2*(2*V-1) - U^4*V^2*(2*V^3-5*V^2+4*V-2)
  + 2*U^3*V^2*(V+1)*(V^2-3*V+1) + U^2*V^2*(V^4+2*V^3+2*V^2+2*V-1) - 2*U*V^5*(V+1) + V^6⟩
/-- **Theorem 2.50.** -/
modular_identity theorem_2_50 : T2_50 bound 52 monomials 25

/-! ### 2.8.18 Γ₁(20) -/
def x1_20 : GEQ := ⟨-1, [br 20 7, br 20 3 (-1)]⟩
example : x1_20.expansion 8 = [1, 0, 0, 1, 0, 0, 1, -1] := by native_decide
def y1_20 : GEQ := ⟨-2, [br 20 9, br 20 1 (-1)]⟩
example : y1_20.expansion 9 = [1, 1, 1, 1, 1, 1, 1, 1, 1] := by native_decide

def T2_51 : ModId := ⟨20, x1_20, y1_20,
  U^3*V^2 + U^2*(V^2-V+1) - U*V*(V^2-V+1) - V⟩
/-- **Theorem 2.51.** -/
modular_identity theorem_2_51 : T2_51 bound 3 monomials 8

def T2_52 : ModId := ⟨40, x1_20, x1_20.dilate 2,
  U^6*(V-1)*(V+1)^2 + 2*U^5*V*(V-1)^2 + U^4*V*(V-1)^3 - 4*U^3*V^2*(V^2+1)
  - U^2*V^2*(V-1)^3 + 2*U*V^3*(V-1)^2 - V^3*(V-1)*(V+1)^2⟩
/-- **Theorem 2.52.** -/
modular_identity theorem_2_52 : T2_52 bound 60 monomials 24

/-! ### 2.8.19 Γ₁(21) -/
def x1_21 : GEQ := ⟨-1, [br 21 8, br 21 9, br 21 5 (-1), br 21 6 (-1)]⟩
example : x1_21.expansion 9 = [1, 0, 0, 0, 0, 1, 1, 0, -1] := by native_decide
def y1_21 : GEQ := ⟨-2, [br 21 9, br 21 10, br 21 3 (-1), br 21 5 (-1)]⟩
example : y1_21.expansion 9 = [1, 0, 0, 1, 0, 1, 1, 0, 1] := by native_decide

def T2_53 : ModId := ⟨21, x1_21, y1_21,
  U^4*(V+1)^3 + U^3*(2*V^3+5*V^2+5*V+1) - U^2*V*(V-1)*(V+1)*(V+2)
  - 2*U*V^2*(V+1)^2 - V^2*(V+1)^2⟩
/-- **Theorem 2.53.** -/
modular_identity theorem_2_53 : T2_53 bound 14 monomials 18

def T2_54 : ModId := ⟨42, x1_21, x1_21.dilate 2,
  U^12*V^2*(V+1)^6 + U^11*V*(11*V^7+46*V^6+85*V^5+74*V^4+21*V^3-12*V^2-10*V-2)
  + U^10*(2*V^9+40*V^8+116*V^7+140*V^6+14*V^5-103*V^4-84*V^3-20*V^2+2*V+1)
  + 2*U^9*(2*V^9+33*V^8+74*V^7+42*V^6-86*V^5-107*V^4-30*V^3+13*V^2+8*V+1)
  + U^8*(8*V^9+102*V^8+198*V^7+40*V^6-270*V^5-157*V^4+38*V^3+60*V^2+16*V+1)
  - 2*U^7*V*(V^9+V^8-39*V^7-34*V^6+153*V^5+298*V^4+134*V^3+11*V^2-10*V-2)
  - 2*U^6*V^2*(V^9+16*V^8+62*V^7+113*V^6+263*V^5+524*V^4+520*V^3+213*V^2+53*V+5)
  - 2*U^5*V^2*(6*V^9+49*V^8+146*V^7+262*V^6+456*V^5+618*V^4+448*V^3+149*V^2+40*V+4)
  - U^4*V^2*(V^10+22*V^9+109*V^8+234*V^7+359*V^6+592*V^5+685*V^4+370*V^3+82*V^2+28*V+2)
  - U^3*V^3*(V^9+12*V^8+35*V^7+38*V^6+67*V^5+184*V^4+194*V^3+48*V^2-12*V+4)
  + U^2*V^4*(V+1)^2*(6*V^4+4*V^3-23*V^2-10*V+17)
  - 2*U*V^4*(V-1)*(V+1)^3*(2*V+3) + V^4*(V+1)^4⟩
/-- **Theorem 2.54.** -/
modular_identity theorem_2_54 : T2_54 bound 180 monomials 114

/-! ### 2.8.20 Γ₁(22) -/
def x1_22 : GEQ := ⟨-2, [br 22 7, br 22 9, br 22 10, br 22 3 (-1), br 22 5 (-1), br 22 8 (-1)]⟩
example : x1_22.expansion 9 = [1, 0, 0, 1, 0, 1, 1, -1, 2] := by native_decide

def T2_55 : ModId := ⟨44, x1_22, x1_22.dilate 2,
  U^8*V^2*(V+1)^4 + U^7*(V^2+V+1)*(2*V^4-7*V^2-5*V-1)
  + U^6*(-2*V^7-7*V^6-31*V^5-56*V^4-46*V^3-32*V^2-13*V-2)
  + U^5*(-4*V^7-10*V^6-34*V^5-41*V^4-6*V^3-9*V^2-7*V-1)
  + U^4*V^2*(V^6+2*V^5+12*V^4+23*V^3+46*V^2+63*V+19)
  + U^3*V^2*(2*V^6+4*V^5+11*V^4+32*V^3+63*V^2+60*V+15)
  + U^2*V^2*(V^6-3*V^5-10*V^4+2*V^3+28*V^2+27*V+6)
  - U*V^2*(V+1)*(4*V^4+7*V^3+V^2-4*V-1) - V^4*(V+1)^3⟩
/-- **Theorem 2.55.** -/
modular_identity theorem_2_55 : T2_55 bound 164 monomials 59

/-! ### 2.8.21 Γ₁(24) -/
def x1_24 : GEQ := ⟨-2, [br 24 10, br 24 2 (-1)]⟩
example : x1_24.expansion 9 = [1, 0, 1, 0, 1, 0, 1, 0, 1] := by native_decide
def y1_24 : GEQ := ⟨-3, [br 24 6, br 24 11, br 24 2 (-1), br 24 3 (-1)]⟩
example : y1_24.expansion 9 = [1, 0, 1, 1, 1, 1, 1, 1, 1] := by native_decide

def T2_56 : ModId := ⟨24, x1_24, y1_24,
  U^4*V^2 + U^3*(-2*V^2+2*V-1) - U*(V-1)^2*(V^2+1) + V^2*(V-1)^2⟩
/-- **Theorem 2.56.** -/
modular_identity theorem_2_56 : T2_56 bound 8 monomials 12

def T2_57 : ModId := ⟨48, x1_24, x1_24.dilate 2, U^2*(V-1) - 2*U*V - V*(V-1)⟩
/-- **Theorem 2.57.** -/
modular_identity theorem_2_57 : T2_57 bound 24 monomials 5

/-! ### 2.8.22–2.8.28 Γ₀(N) -/
def x0_30 : GEQ := ⟨-1, [J 1, J 6 2, J 10 2, J 15, J 2 (-2), J 3 (-1), J 5 (-1), J 30 (-2)]⟩
example : x0_30.expansion 9 = [1, -1, 1, -1, 2, -2, 2, -3, 5] := by native_decide
def y0_30 : GEQ := ⟨-2, [J 1, J 6, J 10 5, J 15 5, J 2 (-1), J 3 (-1), J 5 (-5), J 30 (-5)]⟩
example : y0_30.expansion 9 = [1, -1, 0, 0, 0, 4, -4, -1, 1] := by native_decide

def T2_58 : ModId := ⟨30, x0_30, y0_30,
  U^4*(V-1) + U^3*(3*V+2) - U^2*(V-1)^2 - U*V*(2*V+3) - V*(V-1)⟩
/-- **Theorem 2.58.** -/
modular_identity theorem_2_58 : T2_58 bound 42 monomials 11

def x0_34 : GEQ := ⟨-2, [J 2 3, J 17 3, J 1 (-3), J 34 (-3)]⟩
example : x0_34.expansion 9 = [1, 3, 6, 13, 24, 42, 73, 120, 192] := by native_decide
def y0_34 : GEQ := ⟨-2, [J 1, J 2, J 17 (-1), J 34 (-1)]⟩
example : y0_34.expansion 7 = [1, -1, -2, 1, 0, 2, 1] := by native_decide

def T2_59 : ModId := ⟨34, x0_34, y0_34,
  U^4*V^2 - 2*U^3*V*(V^2+10*V+17) + U^2*(V^4+4*V^3+4*V^2+68*V+289)
  - 2*U*V*(V^2+10*V+17) + V^2⟩
/-- **Theorem 2.59.** -/
modular_identity theorem_2_59 : T2_59 bound 116 monomials 13

def x0_39 : GEQ := ⟨-1, [J 3, J 13, J 1 (-1), J 39 (-1)]⟩
example : x0_39.expansion 9 = [1, 1, 2, 2, 4, 5, 7, 9, 13] := by native_decide
def y0_39 : GEQ := ⟨-3, [J 3 2, J 39 (-2)]⟩
example : y0_39.expansion 7 = [1, 0, 0, -2, 0, 0, -1] := by native_decide

def T2_60 : ModId := ⟨39, x0_39, y0_39, U^4*V + U^3*(-3*V-13) - 3*U^2*V - U*V*(V+3) + V⟩
/-- **Theorem 2.60.** -/
modular_identity theorem_2_60 : T2_60 bound 89 monomials 7

def x0_40 : GEQ := ⟨-1, [J 2, J 8 2, J 20 3, J 4 (-3), J 10 (-1), J 40 (-2)]⟩
example : x0_40.expansion 9 = [1, 0, -1, 0, 2, 0, -3, 0, 4] := by native_decide
def y0_40 : GEQ := ⟨-4, [J 8 4, J 20 2, J 4 (-2), J 40 (-4)]⟩
example : y0_40.expansion 9 = [1, 0, 0, 0, 2, 0, 0, 0, 1] := by native_decide

def T2_61 : ModId := ⟨40, x0_40, y0_40, U^4*(V-5) + 4*U^2*V - V*(V-1)⟩
/-- **Theorem 2.61.** -/
modular_identity theorem_2_61 : T2_61 bound 56 monomials 5

def x0_42 : GEQ := ⟨-2, [J 1, J 6 3, J 14, J 21 3, J 2 (-1), J 3 (-3), J 7 (-1), J 42 (-3)]⟩
example : x0_42.expansion 9 = [1, -1, 0, 2, -2, -1, 4, -3, -2] := by native_decide
def y0_42 : GEQ := ⟨-2, [J 2 2, J 3, J 14 2, J 21, J 1 (-1), J 6 (-2), J 7 (-1), J 42 (-2)]⟩
example : y0_42.expansion 9 = [1, 1, 0, 0, -1, 0, 1, 2, 1] := by native_decide

def T2_62 : ModId := ⟨42, x0_42, y0_42,
  U^4*(V+1)^2 - 2*U^3*(V^3+3*V^2+2*V+2) + U^2*(V^4+V^2+6) + 2*U*(V^3-3*V^2+2*V-2) + (V-1)^2⟩
/-- **Theorem 2.62.** -/
modular_identity theorem_2_62 : T2_62 bound 132 monomials 17

def x0_45 : GEQ := ⟨-4, [J 9 3, J 15, J 3 (-1), J 45 (-3)]⟩
example : x0_45.expansion 7 = [1, 0, 0, 1, 0, 0, 2] := by native_decide
def y0_45 : GEQ := ⟨-1, [J 1, J 9 2, J 15, J 3 (-1), J 5 (-2), J 45 (-1)]⟩
example : y0_45.expansion 9 = [1, -1, -1, 1, -1, 2, 0, -3, 1] := by native_decide

def T2_63 : ModId := ⟨45, x0_45, y0_45,
  U^4 + U^3*(-V^4-4*V^3-10*V^2-9*V-5) - U^2*V^2*(3*V^2+5*V+4) - U*V^3*(3*V-8) - V^4⟩
/-- **Theorem 2.63.** -/
modular_identity theorem_2_63 : T2_63 bound 176 monomials 12

def x0_48 : GEQ := ⟨-1, [J 4, J 16 2, J 24 3, J 8 (-3), J 12 (-1), J 48 (-2)]⟩
example : x0_48.expansion 9 = [1, 0, 0, 0, -1, 0, 0, 0, 2] := by native_decide
def y0_48 : GEQ := ⟨-4, [J 16 4, J 24 2, J 8 (-2), J 48 (-4)]⟩
example : y0_48.expansion 9 = [1, 0, 0, 0, 0, 0, 0, 0, 2] := by native_decide

def T2_64 : ModId := ⟨48, x0_48, y0_48, U^4*(V+3) - V*(V-1)⟩
/-- **Theorem 2.64.** -/
modular_identity theorem_2_64 : T2_64 bound 56 monomials 4

end APT.Sec2
