/-
  Sections 2.8.13, 2.9, 2.10 and 2.11 of the paper: Theorem 2.45, the models on
  primitive and non-primitive intermediate groups of genus ≥ 8 (Theorems
  2.65–2.94), and known identities reproduced (Theorems 2.95–2.98).
-/
import APT.Sec2.Basic

namespace APT.Sec2

/-! ### 2.8.13 Γ_H(39), H = {±1, ±4, ±10, ±14, ±16, ±17} -/
def x39a : GEQ := ⟨-3, [br 39 6, br 39 15, br 39 18, br 39 3 (-1), br 39 9 (-1), br 39 12 (-1)]⟩
/-- In the extracted text of the paper the twelve factors of `y` appear without a
fraction bar.  A search over all 4096 sign patterns shows that the printed
expansion and the forced power `q⁻²` are matched only when all twelve factors are
in the numerator. -/
def y39a : GEQ := ⟨-2, [br 39 1, br 39 3, br 39 4, br 39 6, br 39 9, br 39 10, br 39 12,
  br 39 14, br 39 15, br 39 16, br 39 17, br 39 18]⟩
example : y39a.expansion 9 = [1, -1, 0, -1, 0, 1, -1, 2, -1] := by native_decide

def T2_45 : ModId := ⟨39, x39a, y39a,
  U^4*(V+1) - 3*U^3*(V+1)*(V+2) + U^2*(-V^4-V^3+6*V^2+14*V+7) + 3*U*(V+1)^2*(V+2) + (V+1)^3⟩
/-- **Theorem 2.45.** -/
modular_identity theorem_2_45 : T2_45 bound 130 monomials 18

/-! ### 2.9 Primitive groups of genus ≥ 4 -/

def x29 : GEQ := ⟨-1, [br 29 1, br 29 12, br 29 2 (-1), br 29 5 (-1)]⟩
example : x29.expansion 5 = [1, -1, 1, -1, 1] := by native_decide
def y29 : GEQ := ⟨-2, [br 29 4, br 29 10, br 29 2 (-1), br 29 5 (-1)]⟩
example : y29.expansion 8 = [1, 0, 1, 0, 0, 1, 0, 1] := by native_decide
def T2_65 : ModId := ⟨29, x29, y29,
  U^6*V^2 + U^5*(V^2+3*V+1) + U^4*V*(V^4-V^2-3*V-2) + U^3*V^2*(2*V+1)*(V^2+V+1)
  - U^2*V*(V^5-V^3-2*V-1) - U*V^2*(V^3-V^2+V+2) + V^3⟩
/-- **Theorem 2.65** (Γ_H(29), H = ±⟨12⟩). -/
modular_identity theorem_2_65 : T2_65 bound 70 monomials 21

def x31a : GEQ := ⟨-3, [br 31 2, br 31 10, br 31 12, br 31 1 (-1), br 31 5 (-1), br 31 6 (-1)]⟩
example : x31a.expansion 8 = [1, 1, 0, 0, 0, 1, 2, 1] := by native_decide
def y31a : GEQ := ⟨-4, [br 31 3, br 31 13, br 31 15, br 31 1 (-1), br 31 5 (-1), br 31 6 (-1)]⟩
example : y31a.expansion 9 = [1, 1, 1, 0, 0, 1, 2, 2, 1] := by native_decide
def T2_66 : ModId := ⟨31, x31a, y31a,
  U^5*(V+1)^2 - U^4*(V+1)*(V+3) + U^3*(3*V^3+4*V^2+3*V+3) + U^2*(-V^4-5*V^3-9*V^2-3*V-1)
  - U*V*(V^4+V^3+V^2-4*V-3) - V⟩
/-- **Theorem 2.66** (Γ_H(31), H = ±⟨5⟩). -/
modular_identity theorem_2_66 : T2_66 bound 73 monomials 21

def x31b : GEQ := ⟨-4, [br 31 3, br 31 6, br 31 7, br 31 12, br 31 14,
  br 31 1 (-1), br 31 2 (-1), br 31 4 (-1), br 31 8 (-1), br 31 15 (-1)]⟩
example : x31b.expansion 9 = [1, 1, 2, 1, 3, 2, 3, 0, 3] := by native_decide
def y31b : GEQ := ⟨-2, [br 31 5, br 31 9, br 31 10, br 31 11, br 31 13,
  br 31 3 (-1), br 31 6 (-1), br 31 7 (-1), br 31 12 (-1), br 31 14 (-1)]⟩
example : y31b.expansion 9 = [1, 0, 0, 1, 0, -1, 2, 1, -1] := by native_decide
def T2_67 : ModId := ⟨31, x31b, y31b,
  U^6*V^2 - U^5*V^2*(2*V^2+4*V+3) + U^4*V^2*(V^4+3*V^3+9*V^2+V+9)
  + U^3*V*(V+1)*(4*V^2-3*V+2) + U^2*V*(2*V^2+9*V-4) + 3*U*V + 1⟩
/-- **Theorem 2.67** (Γ_H(31), H = ±⟨2⟩). -/
modular_identity theorem_2_67 : T2_67 bound 112 monomials 18

def x33a : GEQ := ⟨-1, [J 1, J 11, J 3 (-1), J 33 (-1)]⟩
example : x33a.expansion 9 = [1, -1, -1, 1, -1, 0, 2, -1, -1] := by native_decide
def y33a : GEQ := ⟨-6, [br 33 5, br 33 7, br 33 10, br 33 13, br 33 14,
  br 33 1 (-1), br 33 2 (-1), br 33 4 (-1), br 33 8 (-1), br 33 16 (-1)]⟩
example : y33a.expansion 9 = [1, 1, 2, 2, 4, 3, 5, 3, 7] := by native_decide
def T2_68 : ModId := ⟨33, x33a, y33a,
  U^6*V*(V-1)^2 + 7*U^5*V*(V-1)^2 + U^4*V*(28*V^2-45*V+28) + U^3*V*(63*V^2-104*V+63)
  + U^2*V*(98*V^2-141*V+98) + U*V*(89*V^2-134*V+89) - (V^2-46*V+1)*(V^2-V+1)⟩
/-- **Theorem 2.68** (Γ_H(33), H = ±⟨2⟩). -/
modular_identity theorem_2_68 : T2_68 bound 156 monomials 23

def x35a : GEQ := ⟨-1, [br 35 2, br 35 5, br 35 9, br 35 12, br 35 16,
  br 35 1 (-1), br 35 6 (-1), br 35 8 (-1), br 35 10 (-1), br 35 13 (-1)]⟩
example : x35a.expansion 9 = [1, 1, 0, 0, 0, -1, 0, 1, 1] := by native_decide
def y35a : GEQ := ⟨-3, [br 35 3, br 35 15, br 35 17, br 35 2 (-1), br 35 5 (-1), br 35 12 (-1)]⟩
example : y35a.expansion 7 = [1, 0, 1, -1, 1, 0, 1] := by native_decide
def T2_69 : ModId := ⟨35, x35a, y35a,
  U^9*V^3*(V+1)^3 - 2*U^8*V^2*(V+1)^2*(2*V+1)^2
  + U^7*V*(V+1)*(29*V^4+58*V^3+40*V^2+11*V+1)
  - U^6*V*(V+1)*(V^5+61*V^4+120*V^3+89*V^2+29*V+3)
  + 2*U^5*V*(V+1)*(3*V^5+42*V^4+78*V^3+58*V^2+20*V+3)
  - U^4*(V+1)*(13*V^6+74*V^5+116*V^4+84*V^3+28*V^2+4*V+1)
  + U^3*V*(10*V^6+40*V^5+56*V^4+38*V^3+19*V^2+14*V+6)
  - U^2*V*(V+1)^2*(V^5+2*V^4-9*V^3-10*V^2+5*V-2)
  + U*V^2*(V+1)^2*(2*V^2+2*V-5) - V^2*(V+1)^2⟩
/-- **Theorem 2.69** (Γ_H(35), H = ±⟨6⟩). -/
modular_identity theorem_2_69 : T2_69 bound 181 monomials 60

def x35b : GEQ := ⟨-1, [br 35 1, br 35 11, br 35 16, br 35 4 (-1), br 35 6 (-1), br 35 9 (-1)]⟩
example : x35b.expansion 9 = [1, -1, 0, 0, 1, -1, 1, -1, 1] := by native_decide
def y35b : GEQ := ⟨-5, [br 35 8, br 35 12, br 35 17, br 35 2 (-1), br 35 3 (-1), br 35 13 (-1)]⟩
example : y35b.expansion 9 = [1, 0, 1, 1, 1, 1, 2, 1, 1] := by native_decide
def T2_70 : ModId := ⟨35, x35b, y35b,
  U^6*V^5 + U^5*(5*V^5-6*V^4+14*V^3-11*V^2+5*V-1) + U^4*V*(11*V^4-17*V^3+32*V^2-17*V+6)
  + 2*U^3*V*(7*V^4-16*V^3+28*V^2-16*V+7) + U^2*V*(6*V^4-17*V^3+32*V^2-17*V+11)
  - U*V*(V^5-5*V^4+11*V^3-14*V^2+6*V-5) + V⟩
/-- **Theorem 2.70** (Γ_H(35), H = ±⟨11⟩). -/
modular_identity theorem_2_70 : T2_70 bound 125 monomials 29

def x37a : GEQ := ⟨0, [br 37 6, br 37 8, br 37 14, br 37 2 (-1), br 37 15 (-1), br 37 17 (-1)]⟩
example : x37a.expansion 9 = [1, 0, 1, 0, 1, 0, 0, 0, -1] := by native_decide
def y37a : GEQ := ⟨-1, [br 37 5, br 37 13, br 37 18, br 37 2 (-1), br 37 15 (-1), br 37 17 (-1)]⟩
example : y37a.expansion 9 = [1, 0, 1, 0, 1, -1, 1, -1, 1] := by native_decide
def T2_71 : ModId := ⟨37, x37a, y37a,
  U^7*(V-1) - U^6*V*(V-1)*(2*V^2+9*V-1) + U^5*V^2*(V^5-V^4+5*V^3-20*V^2+21*V-5)
  - U^4*V^2*(V^5-10*V^4+21*V^3-24*V^2+20*V+2) - U^3*V^3*(7*V^3-20*V^2+21*V-7)
  - U^2*V^4*(2*V^2+5*V-10) + U*V^4*(V-1) - V^5⟩
/-- **Theorem 2.71** (Γ_H(37), H = ±⟨10⟩). -/
modular_identity theorem_2_71 : T2_71 bound 128 monomials 28

def x37b : GEQ := ⟨-2, [1, 3, 4, 5, 6, 7, 8, 10, 11, 13, 14, 18].map (fun a => br 37 a (-1))⟩
example : x37b.expansion 9 = [1, 1, 1, 2, 3, 4, 6, 8, 11] := by native_decide
def y37b : GEQ := ⟨-4, [br 37 2, br 37 9, br 37 12, br 37 15, br 37 16, br 37 17,
  br 37 1 (-1), br 37 6 (-1), br 37 8 (-1), br 37 10 (-1), br 37 11 (-1), br 37 14 (-1)]⟩
example : y37b.expansion 9 = [1, 1, 0, 0, 0, 0, 1, 1, 1] := by native_decide
def T2_72 : ModId := ⟨37, x37b, y37b,
  U^5*(V^3-7*V^2+4*V+1) - U^4*V*(4*V^2+6*V-7) - 2*U^3*V^2*(V^2-V+1)
  + U^2*V^2*(3*V^2+4*V-5) + U*V^4*(V+2) + V^3⟩
/-- **Theorem 2.72** (Γ_H(37), H = ±⟨8⟩). -/
modular_identity theorem_2_72 : T2_72 bound 128 monomials 16

def x37c : GEQ := ⟨-5, [br 37 2, br 37 5, br 37 6, br 37 8, br 37 13, br 37 14, br 37 15, br 37 17,
  br 37 18, br 37 1 (-1), br 37 3 (-1), br 37 4 (-1), br 37 7 (-1), br 37 9 (-1), br 37 10 (-1),
  br 37 11 (-1), br 37 12 (-1), br 37 16 (-1)]⟩
example : x37c.expansion 9 = [1, 1, 0, 1, 2, 0, -1, 2, 1] := by native_decide
def y37c : GEQ := ⟨-3, [J 1 2, J 37 (-2)]⟩
example : y37c.expansion 9 = [1, -2, -1, 2, 1, 2, -2, 0, -2] := by native_decide
def T2_73 : ModId := ⟨37, x37c, y37c,
  U^6 - 3*U^5*(11*V+12) + U^4*(-13*V^3+51*V^2-466*V+429)
  + U^3*(-V^5+5*V^4-63*V^3+91*V^2-542*V-1656) + U^2*(13*V^3-51*V^2+466*V-429)
  - 3*U*(11*V+12) - 1⟩
/-- **Theorem 2.73** (Γ_H(37), H = ±⟨3⟩). -/
modular_identity theorem_2_73 : T2_73 bound 240 monomials 20

def x39b : GEQ := ⟨0, [br 39 8, br 39 11, br 39 19, br 39 6 (-1), br 39 15 (-1), br 39 18 (-1)]⟩
example : x39b.expansion 9 = [1, 0, 0, 0, 0, 0, 1, 0, -1] := by native_decide
def y39b : GEQ := ⟨-1, [br 39 1, br 39 16, br 39 17, br 39 3 (-1), br 39 9 (-1), br 39 12 (-1)]⟩
example : y39b.expansion 8 = [1, -1, 0, 1, -1, 0, 1, -1] := by native_decide
def T2_74 : ModId := ⟨39, x39b, y39b,
  U^6*V*(V+1) - 6*U^5*V*(V+1)^2 + U^4*V*(V+1)*(V+2)*(7*V+8)
  + U^3*V*(V+1)*(6*V^3-5*V^2-23*V-18) + U^2*V*(V+1)*(V^4-7*V^3+11*V+10)
  - U*V*(V+1)*(V^4-V^3+2*V^2+4*V+3) - 1⟩
/-- **Theorem 2.74** (Γ_H(39), H = ±⟨16⟩). -/
modular_identity theorem_2_74 : T2_74 bound 126 monomials 26

def x40a : GEQ := ⟨0, [br 40 1, br 40 9, br 40 11, br 40 19,
  br 40 4 (-1), br 40 8 (-1), br 40 10 (-1), br 40 12 (-1)]⟩
example : x40a.expansion 9 = [1, -1, 0, 0, 1, -1, 0, 0, 2] := by native_decide
def y40a : GEQ := ⟨-1, [br 40 4, br 40 10, br 40 12, br 40 16,
  br 40 3 (-1), br 40 7 (-1), br 40 13 (-1), br 40 17 (-1)]⟩
example : y40a.expansion 7 = [1, 0, 0, 1, -1, 0, 1] := by native_decide
def T2_75 : ModId := ⟨40, x40a, y40a,
  2*U^7*V^4*(V^2+2) + U^6*V^3*(V^4+10*V^2+8) + U^5*V^2*(V^4+6*V^2-4) - U^4*V*(V^6+V^4+8)
  + 2*U^3*(5*V^4+3*V^2+2) + U^2*V*(V^2-10) + U*(-V^6+V^2+2) + V*(V-1)*(V+1)⟩
/-- **Theorem 2.75** (Γ_H(40), H = ±⟨11⟩). -/
modular_identity theorem_2_75 : T2_75 bound 137 monomials 21

def x40b : GEQ := ⟨-2, [br 40 8, br 40 11, br 40 12, br 40 19,
  br 40 4 (-1), br 40 7 (-1), br 40 16 (-1), br 40 17 (-1)]⟩
example : x40b.expansion 8 = [1, 0, 0, 0, 1, 0, 0, 1] := by native_decide
def y40b : GEQ := ⟨-2, [J 8 2, J 20, J 4 (-1), J 40 (-2)]⟩
example : y40b.expansion 5 = [1, 0, 0, 0, 1] := by native_decide
def T2_76 : ModId := ⟨40, x40b, y40b,
  U^8*V^2*(V-1)*(V+1)^2 - 2*U^7*V^2*(V-1)*(V+1)*(V^2+2*V+3)
  + U^6*V*(V-1)*(V^5+7*V^4+18*V^3+16*V^2+13*V+5)
  - 2*U^5*V^2*(V-1)*(2*V^4+5*V^3+9*V^2+13*V+3) + U^4*(V^2+1)*(V^6+10*V^4-20*V^2+5)
  - 2*U^3*V^2*(V+1)*(2*V^4-5*V^3+9*V^2-13*V+3)
  - U^2*V*(V+1)*(V^5-7*V^4+18*V^3-16*V^2+13*V-5)
  + 2*U*V^2*(V-1)*(V+1)*(V^2-2*V+3) - V^2*(V-1)^2*(V+1)⟩
/-- **Theorem 2.76** (Γ_H(40), H = ±⟨9⟩). -/
modular_identity theorem_2_76 : T2_76 bound 158 monomials 49

def x40c : GEQ := ⟨0, [J 2, J 5, J 8, J 20 3, J 1 (-1), J 4 (-1), J 10 (-3), J 40 (-1)]⟩
example : x40c.expansion 9 = [1, 1, 1, 2, 3, 3, 4, 6, 7] := by native_decide
def y40c : GEQ := ⟨0, [J 2, J 8 2, J 10 2, J 4 (-2), J 5 (-2), J 20 (-1)]⟩
example : y40c.expansion 9 = [1, 0, -1, 0, 1, 2, -2, -2, 1] := by native_decide
def T2_77 : ModId := ⟨40, x40c, y40c,
  8*U^6*V^2*(8*V^2-5) - 2*U^5*(8*V^2-5)*(12*V^2-1) + U^4*(224*V^4-168*V^2+5)
  - 16*U^3*V^2*(8*V^2-7) + 4*U^2*V^2*(9*V^2-11) - 2*U*V^2*(2*V^2-5) - V^2⟩
/-- **Theorem 2.77** (Γ_H(40), H = ±⟨3⟩). -/
modular_identity theorem_2_77 : T2_77 bound 144 monomials 15

def x41a : GEQ := ⟨0, [br 41 4, br 41 5, br 41 12, br 41 15,
  br 41 2 (-1), br 41 6 (-1), br 41 13 (-1), br 41 18 (-1)]⟩
example : x41a.expansion 9 = [1, 0, 1, 0, 0, -1, 1, -1, 1] := by native_decide
def y41a : GEQ := ⟨-8, [br 41 7, br 41 16, br 41 19, br 41 20,
  br 41 1 (-1), br 41 3 (-1), br 41 9 (-1), br 41 14 (-1)]⟩
example : y41a.expansion 9 = [1, 1, 1, 2, 2, 2, 3, 2, 2] := by native_decide
def T2_78 : ModId := ⟨41, x41a, y41a,
  U^8*V^6*(V+1)^2 - U^7*V^5*(V+1)*(8*V^2+11*V+5)
  + U^6*V^3*(28*V^5+72*V^4+75*V^3+39*V^2+8*V-1)
  - U^5*V^2*(56*V^6+147*V^5+171*V^4+108*V^3+32*V^2-3)
  + U^4*V*(70*V^7+178*V^6+216*V^5+147*V^4+48*V^3-3*V^2-7*V-3)
  + U^3*(-56*V^8-129*V^7-143*V^6-77*V^5-9*V^4+10*V^3+12*V^2+4*V+1)
  + U^2*V^3*(28*V^5+52*V^4+36*V^3-V-3) - U*V^6*(8*V^2+9*V-3) + V^8⟩
/-- **Theorem 2.78** (Γ_H(41), H = ±⟨3⟩). -/
modular_identity theorem_2_78 : T2_78 bound 244 monomials 45

def x41b : GEQ := ⟨-1, [br 41 1, br 41 4, br 41 10, br 41 16, br 41 18,
  br 41 2 (-1), br 41 5 (-1), br 41 8 (-1), br 41 9 (-1), br 41 20 (-1)]⟩
example : x41b.expansion 8 = [1, -1, 1, -1, 0, 1, -1, 1] := by native_decide
def y41b : GEQ := ⟨-5, [br 41 6, br 41 14, br 41 15, br 41 17, br 41 19,
  br 41 3 (-1), br 41 7 (-1), br 41 11 (-1), br 41 12 (-1), br 41 13 (-1)]⟩
example : y41b.expansion 8 = [1, 0, 0, 1, 0, 0, 0, 1] := by native_decide
def T2_79 : ModId := ⟨41, x41b, y41b,
  U^6*V^5 + U^5*(5*V^5+7*V^4-V^3+5*V^2-5*V+1) + U^4*V*(5*V^4+18*V^3+6*V^2+18*V-7)
  + U^3*V*(V^4-6*V^3+6*V+1) + U^2*V*(7*V^4+18*V^3-6*V^2+18*V-5)
  - U*V*(V^5+5*V^4+5*V^3+V^2+7*V-5) - V⟩
/-- **Theorem 2.79** (Γ_H(41), H = ±⟨4⟩). -/
modular_identity theorem_2_79 : T2_79 bound 229 monomials 28

def x41c : GEQ := ⟨-8, [br 41 1 (-1), br 41 2 (-1), br 41 3, br 41 4 (-1), br 41 5 (-1), br 41 6,
  br 41 7, br 41 8 (-1), br 41 9 (-1), br 41 10 (-1), br 41 11, br 41 12, br 41 13, br 41 14,
  br 41 15, br 41 16 (-1), br 41 17, br 41 18 (-1), br 41 19, br 41 20 (-1)]⟩
example : x41c.expansion 9 = [1, 1, 2, 1, 3, 3, 4, 2, 4] := by native_decide
def y41c : GEQ := ⟨-5, [J 1 3, J 41 (-3)]⟩
example : y41c.expansion 7 = [1, -3, 0, 5, 0, 0, -7] := by native_decide
def T2_80 : ModId := ⟨41, x41c, y41c,
  U^10 - 40*U^9*(7*V+8) + U^8*(-29*V^3+13620*V^2-148329*V+40955)
  - 4*U^7*(454*V^4-5958*V^3+220384*V^2+318697*V+655040)
  + U^6*(58*V^6-1777*V^5-2169*V^4-77656*V^3-3748542*V^2+73516505*V+83763210)
  + U^5*(-V^8-5*V^6+49863*V^4-9728957*V^2-1068500864)
  + U^4*(-58*V^6-1777*V^5+2169*V^4-77656*V^3+3748542*V^2+73516505*V-83763210)
  - 4*U^3*(454*V^4+5958*V^3+220384*V^2-318697*V+655040)
  + U^2*(-29*V^3-13620*V^2-148329*V-40955) + 40*U*(7*V-8) - 1⟩
/-- **Theorem 2.80** (Γ_H(41), H = ±⟨2⟩). -/
modular_identity theorem_2_80 : T2_80 bound 720 monomials 43

def x44a : GEQ := ⟨0, [J 2 5, J 11 2, J 44 2, J 1 (-2), J 4 (-2), J 22 (-5)]⟩
example : x44a.expansion 5 = [1, 2, 0, 0, 2] := by native_decide
def y44a : GEQ := ⟨-7, [br 44 3, br 44 13, br 44 15, br 44 17, br 44 21,
  br 44 1 (-1), br 44 5 (-1), br 44 7 (-1), br 44 9 (-1), br 44 19 (-1)]⟩
example : y44a.expansion 9 = [1, 1, 1, 0, 0, 1, 1, 2, 1] := by native_decide
def T2_81 : ModId := ⟨44, x44a, y44a,
  U^7*(V-1)^5 - U^6*(V+1)*(7*V^4-40*V^3+82*V^2-40*V+7)
  + 3*U^5*(V-1)*(7*V^4-32*V^3+2*V^2-32*V+7) - 7*U^4*(V+1)*(5*V^4-36*V^3+78*V^2-36*V+5)
  + 5*U^3*(V-1)*(7*V^4-52*V^3+58*V^2-52*V+7) - U^2*(V+1)*(21*V^4-352*V^3+1542*V^2-352*V+21)
  + U*(V-1)*(7*V^4-280*V^3+1362*V^2-280*V+7) - (V+1)^5⟩
/-- **Theorem 2.81** (Γ_H(44), H = ±⟨5⟩). -/
modular_identity theorem_2_81 : T2_81 bound 315 monomials 48

def x48b : GEQ := ⟨0, [J 2, J 3, J 16, J 24 2, J 1 (-1), J 6 (-2), J 8 (-1), J 48 (-1)]⟩
example : x48b.expansion 9 = [1, 1, 1, 1, 1, 2, 3, 4, 5] := by native_decide
def y48b : GEQ := ⟨-8, [br 48 17, br 48 23, br 48 1 (-1), br 48 7 (-1)]⟩
example : y48b.expansion 9 = [1, 1, 1, 1, 1, 1, 1, 2, 2] := by native_decide
def T2_82 : ModId := ⟨48, x48b, y48b,
  U^11*(V-1)^4*(V^4-28*V^3-90*V^2-28*V+1)
  - U^10*(V-1)^2*(11*V^6-226*V^5-395*V^4+68*V^3-395*V^2-226*V+11)
  + U^9*(55*V^8-876*V^7-300*V^6+1100*V^5-1110*V^4+1100*V^3-300*V^2-876*V+55)
  + U^8*(-165*V^8+1840*V^7+1684*V^6-496*V^5+1186*V^4-496*V^3+1684*V^2+1840*V-165)
  + 2*U^7*(165*V^8-1259*V^7-1844*V^6-925*V^5-1346*V^4-925*V^3-1844*V^2-1259*V+165)
  - 2*U^6*(231*V^8-1155*V^7-2372*V^6-2245*V^5-2598*V^4-2245*V^3-2372*V^2-1155*V+231)
  + 2*U^5*(231*V^8-697*V^7-1974*V^6-2559*V^5-3034*V^4-2559*V^3-1974*V^2-697*V+231)
  - U^4*(V+1)^2*(330*V^6-1157*V^5-178*V^4-2022*V^3-178*V^2-1157*V+330)
  + 11*U^3*(V+1)^2*(V^2+V+1)*(15*V^4-50*V^3+22*V^2-50*V+15)
  - U^2*(V+1)^2*(V^2+V+1)*(55*V^4-132*V^3+34*V^2-132*V+55)
  + U*(V+1)^2*(V^2+V+1)*(11*V^4-18*V^3+2*V^2-18*V+11)
  - (V-1)^2*(V+1)^2*(V^2+V+1)^2⟩
/-- **Theorem 2.82** (Γ_H(48), H = ±⟨7⟩). -/
modular_identity theorem_2_82 : T2_82 bound 288 monomials 108

/-! ### 2.10 Non-primitive groups of genus ≥ 8 -/

def x33b : GEQ := ⟨-2, [br 33 3, br 33 8, br 33 14, br 33 1 (-1), br 33 6 (-1), br 33 10 (-1)]⟩
example : x33b.expansion 8 = [1, 1, 1, 0, 0, 0, 1, 1] := by native_decide
def y33b : GEQ := ⟨0, [br 33 1, br 33 10, br 33 12, br 33 4 (-1), br 33 7 (-1), br 33 9 (-1)]⟩
example : y33b.expansion 8 = [1, -1, 0, 0, 1, -1, 0, 1] := by native_decide
def T2_83 : ModId := ⟨33, x33b, y33b,
  U^6*V^3*(V-1)^3 - U^5*V*(V-1)*(3*V^4-8*V^3+6*V^2+V-1) + U^4*V*(V-1)^3*(3*V^2-5*V-5)
  + U^3*(-V^6+7*V^5-8*V^4-9*V^3+20*V^2-7*V-1) - U^2*(V-1)^2*(V^3+2*V^2-7*V-3)
  - U*(V-1)^2*(2*V+3) + (V-1)^2⟩
/-- **Theorem 2.83** (Γ_H(33), H = ±⟨10⟩). -/
modular_identity theorem_2_83 : T2_83 bound 98 monomials 35

def x34b : GEQ := ⟨-1, [br 34 1, br 34 13, br 34 3 (-1), br 34 5 (-1)]⟩
example : x34b.expansion 9 = [1, -1, 0, 1, -1, 1, 0, -1, 1] := by native_decide
def y34b : GEQ := ⟨-1, [br 34 9, br 34 15, br 34 7 (-1), br 34 11 (-1)]⟩
example : y34b.expansion 8 = [1, 0, 0, 0, 0, 0, 0, 1] := by native_decide
def T2_84 : ModId := ⟨34, x34b, y34b,
  U^6*V^2*(V+1)^2 - 2*U^5*V^2*(V+1)*(V^2-2) + U^4*V*(V^2+V-1)*(V^3-3*V^2-7*V-2)
  + 2*U^3*V^2*(V^4+2*V^3-3*V^2-8*V-2) + U^2*(V^6+4*V^5+5*V^4-4*V^3-V^2+1)
  + 2*U*V*(V-1)*(V^2+V+1) + V^2⟩
/-- **Theorem 2.84** (Γ_H(34), H = ±⟨13⟩). -/
modular_identity theorem_2_84 : T2_84 bound 86 monomials 27

def x38 : GEQ := ⟨-1, [br 38 1, br 38 7, br 38 8, br 38 11, br 38 12, br 38 18,
  br 38 2 (-1), br 38 3 (-1), br 38 5 (-1), br 38 14 (-1), br 38 16 (-1), br 38 17 (-1)]⟩
example : x38.expansion 9 = [1, -1, 1, 0, 0, 1, 0, -1, 1] := by native_decide
def y38 : GEQ := ⟨-2, [br 38 2, br 38 14, br 38 16, br 38 4 (-1), br 38 6 (-1), br 38 10 (-1)]⟩
example : y38.expansion 5 = [1, 0, -1, 0, 1] := by native_decide
def T2_85 : ModId := ⟨38, x38, y38,
  U^6*V^2 + U^5*V*(V^3+2*V^2+4*V-2) + U^4*(4*V^4+6*V^3-2*V^2-4*V+1)
  + 2*U^3*V*(V+2)*(V^2-3*V+1) - U^2*V*(3*V^3+10*V^2-8*V+2)
  - U*V^2*(V^4+4*V^3+2*V^2+4) + V^2⟩
/-- **Theorem 2.85** (Γ_H(38), H = ±⟨7⟩). -/
modular_identity theorem_2_85 : T2_85 bound 113 monomials 23

def x39c : GEQ := ⟨-3, [br 39 10, br 39 16, br 39 18, br 39 6 (-1), br 39 7 (-1), br 39 19 (-1)]⟩
example : x39c.expansion 8 = [1, 0, 0, 0, 0, 0, 1, 1] := by native_decide
def y39c : GEQ := ⟨-3, [br 39 12, br 39 18, br 39 3 (-1), br 39 15 (-1)]⟩
example : y39c.expansion 7 = [1, 0, 0, 1, 0, 0, 1] := by native_decide
def T2_86 : ModId := ⟨39, x39c, y39c,
  U^8*V^3*(V-1) - U^7*(V-1)*(4*V^4-3*V^3+3*V^2-1) + U^6*V*(V-1)*(6*V^4-8*V^3+15*V^2-6*V-4)
  - U^5*V^2*(4*V^5-10*V^4+27*V^3-37*V^2+12*V+3)
  + U^4*V*(V^7-V^6+9*V^5-16*V^4-V^3+7*V^2-3*V+1)
  - U^3*V^2*(V^6-V^5+6*V^4-23*V^3+22*V^2-12*V+4) + U^2*V^3*(3*V^4-13*V^3+15*V^2-9*V+3)
  + U*V^3*(V-1)*(V^3+V^2-2*V+1) - V^4*(V-1)^3⟩
/-- **Theorem 2.86** (Γ_H(39), H = ±⟨14⟩). -/
modular_identity theorem_2_86 : T2_86 bound 132 monomials 48

def x39d : GEQ := ⟨-1, [br 39 4, br 39 6, br 39 7, br 39 9, br 39 17, br 39 19,
  br 39 2 (-1), br 39 3 (-1), br 39 10 (-1), br 39 11 (-1), br 39 15 (-1), br 39 16 (-1)]⟩
example : x39d.expansion 8 = [1, 0, 1, 1, 0, 1, 0, -1] := by native_decide
def y39d : GEQ := ⟨0, [br 39 6, br 39 9, br 39 3 (-1), br 39 15 (-1)]⟩
example : y39d.expansion 4 = [1, 0, 0, 1] := by native_decide
def T2_87 : ModId := ⟨39, x39d, y39d,
  U^4*(V-1) + U^3*(V-1)*(V^3-3*V+3) - 3*U^2*(V-1)*(2*V-1) + U*(-3*V^3+3*V-1) - V^3⟩
/-- **Theorem 2.87** (Γ_H(39), H = ±⟨5⟩). -/
modular_identity theorem_2_87 : T2_87 bound 88 monomials 14

def x40d : GEQ := ⟨-2, [br 40 9, br 40 11, br 40 1 (-1), br 40 19 (-1)]⟩
example : x40d.expansion 9 = [1, 1, 1, 1, 1, 1, 1, 1, 1] := by native_decide
def y40d : GEQ := ⟨-4, [br 40 18, br 40 2 (-1)]⟩
example : y40d.expansion 9 = [1, 0, 1, 0, 1, 0, 1, 0, 1] := by native_decide
def T2_88 : ModId := ⟨40, x40d, y40d,
  U^6*(V-1)^2*(V+1) - 2*U^5*V*(V+1)^2 - U^4*V*(V+1)^3 - 4*U^3*V^2*(V^2+1)
  - U^2*V^2*(V+1)^3 - 2*U*V^3*(V+1)^2 + V^3*(V-1)^2*(V+1)⟩
/-- **Theorem 2.88** (Γ_H(40), H = ±⟨19⟩). -/
modular_identity theorem_2_88 : T2_88 bound 48 monomials 24

def x42a : GEQ := ⟨-1, [br 42 4, br 42 6, br 42 10, br 42 11, br 42 15, br 42 17,
  br 42 2 (-1), br 42 5 (-1), br 42 9 (-1), br 42 12 (-1), br 42 16 (-1), br 42 19 (-1)]⟩
example : x42a.expansion 9 = [1, 0, 1, 0, 0, 1, -1, 1, -1] := by native_decide
def y42a : GEQ := ⟨-3, [br 42 9, br 42 18, br 42 3 (-1), br 42 12 (-1)]⟩
example : y42a.expansion 7 = [1, 0, 0, 1, 0, 0, 1] := by native_decide
def T2_89 : ModId := ⟨42, x42a, y42a,
  U^8*V*(V-1)^4 - U^7*V*(V-1)^2*(V^2-2*V+5) - U^6*(V-1)^2*(3*V^3-5*V^2-11*V+1)
  - U^5*(V-3)*(V-1)^2*(V+1)*(V^2-4*V+2) + U^4*(V+1)*(V^5-6*V^4+9*V^3-15*V^2+34*V-15)
  - 2*U^3*(V+1)*(V^4-9*V^3+11*V^2+19*V-10) + U^2*(V+1)^2*(4*V^3-23*V^2+46*V-15)
  - U*(V-3)*(V+1)^2*(V^2-5*V+2) - (V-1)^2*(V+1)^2⟩
/-- **Theorem 2.89** (Γ_H(42), H = ±⟨13⟩). -/
modular_identity theorem_2_89 : T2_89 bound 147 monomials 51

def x42b : GEQ := ⟨-2, [br 42 3, br 42 9, br 42 15, br 42 1 (-1), br 42 5 (-1), br 42 17 (-1)]⟩
example : x42b.expansion 8 = [1, 1, 1, 0, 0, 1, 1, 1] := by native_decide
def y42b : GEQ := ⟨-4, [br 42 11, br 42 13, br 42 19, br 42 3 (-1), br 42 9 (-1), br 42 15 (-1)]⟩
example : y42b.expansion 7 = [1, 0, 0, 1, 0, 0, 1] := by native_decide
def T2_90 : ModId := ⟨42, x42b, y42b,
  U^6*V^2*(V-1)^2 - 2*U^5*V*(V-1)*(2*V^2-1) + U^4*(-2*V^5+13*V^4-10*V^3-3*V^2+2*V+1)
  - 2*U^3*(6*V^4-8*V^3+5*V^2-2*V+1) + U^2*(V^6+7*V^4-12*V^3+13*V^2-4*V+1)
  - 2*U*V^2*(V+1)*(V^2-V+1) + V^4⟩
/-- **Theorem 2.90** (Γ_H(42), H = ±⟨5⟩). -/
modular_identity theorem_2_90 : T2_90 bound 116 monomials 27

def x44b : GEQ := ⟨-1, [br 44 5, br 44 12, br 44 14, br 44 17,
  br 44 6 (-1), br 44 7 (-1), br 44 15 (-1), br 44 16 (-1)]⟩
example : x44b.expansion 8 = [1, 0, 0, 0, 0, -1, 1, 1] := by native_decide
def y44b : GEQ := ⟨-2, [br 44 2, br 44 20, br 44 4 (-1), br 44 6 (-1)]⟩
example : y44b.expansion 5 = [1, 0, -1, 0, 1] := by native_decide
def T2_91 : ModId := ⟨44, x44b, y44b,
  U^8*V^2*(V+1)^2 - U^7*V*(V+1)*(V^4+4*V^3+6*V^2-1)
  + U^6*V*(V^6+8*V^5+19*V^4+14*V^3-6*V^2-9*V-2)
  - U^5*(V+1)*(2*V^6+8*V^5-17*V^3-10*V^2+1)
  - U^4*(V+1)*(V^7+5*V^6+10*V^5+22*V^4+18*V^3+2*V^2-4*V-1)
  + U^3*V*(V+1)*(3*V^6+15*V^5+19*V^4+13*V^3-6*V-4)
  - U^2*V*(V+1)*(3*V^6+12*V^5+5*V^4-6*V^3-7*V^2-5*V-1)
  + U*V^2*(V+1)^2*(V^4+2*V^3-5*V^2-V-1) + V^4*(V+1)^2⟩
/-- **Theorem 2.91** (Γ_H(44), H = ±⟨21⟩). -/
modular_identity theorem_2_91 : T2_91 bound 178 monomials 58

def x45a : GEQ := ⟨-1, [br 45 4, br 45 11, br 45 19, br 45 1 (-1), br 45 14 (-1), br 45 16 (-1)]⟩
example : x45a.expansion 4 = [1, 1, 1, 1] := by native_decide
def y45a : GEQ := ⟨-1, [br 45 9, br 45 6 (-1)]⟩
example : y45a.expansion 7 = [1, 0, 0, 0, 0, 0, 1] := by native_decide
def T2_92 : ModId := ⟨45, x45a, y45a,
  U^6*(V-1)^2*(V^2+V+1) - U^5*(V-1)^2*(2*V^3+3*V^2+6*V+1)
  + U^4*(V-1)*(V^5+V^4+4*V^3-10*V^2-4*V-1) - U^3*(V-1)*(V^4-11*V^3-9*V^2-7*V-1)
  - U^2*(V^2+V+1)*(4*V^3-3*V^2-3*V-1) - 3*U*V*(V+1)*(V^2+V+1) + V*(V^2+V+1)^2⟩
/-- **Theorem 2.92** (Γ_H(45), H = ±⟨14⟩). -/
modular_identity theorem_2_92 : T2_92 bound 176 monomials 37

def x45b : GEQ := ⟨-3, [br 45 1, br 45 8, br 45 10, br 45 17, br 45 19,
  br 45 2 (-1), br 45 5 (-1), br 45 7 (-1), br 45 11 (-1), br 45 16 (-1)]⟩
example : x45b.expansion 9 = [1, -1, 1, -1, 1, 0, 0, 1, -2] := by native_decide
def y45b : GEQ := ⟨-5, [br 45 20 2, br 45 5 (-1), br 45 10 (-1)]⟩
example : y45b.expansion 6 = [1, 0, 0, 0, 0, 1] := by native_decide
def T2_93 : ModId := ⟨45, x45b, y45b,
  U^6*V^3 + U^5*(V+1)^2*(5*V+1) + 5*U^4*V^2*(V-1)*(V+1) + 10*U^3*V^2*(V+1)
  - 5*U^2*V^2*(V+1)*(V+2) - U*V^2*(V+1)*(V^3-5*V-5) - V^2*(V+1)^3⟩
/-- **Theorem 2.93** (Γ_H(45), H = ±⟨8⟩). -/
modular_identity theorem_2_93 : T2_93 bound 139 monomials 21

def x48c : GEQ := ⟨0, [J 1, J 6 2, J 8, J 48, J 2 (-1), J 3 (-1), J 16 (-1), J 24 (-2)]⟩
example : x48c.expansion 6 = [1, -1, 0, 0, 0, -1] := by native_decide
def y48c : GEQ := ⟨0, [br 48 1, br 48 17, br 48 21, br 48 3 (-1), br 48 13 (-1), br 48 19 (-1)]⟩
example : y48c.expansion 8 = [1, -1, 0, 1, -1, 0, 1, -1] := by native_decide
def T2_94 : ModId := ⟨48, x48c, y48c,
  U^10*V^4*(V-1) - U^9*V^3*(V-1)*(2*V^2+11*V-3) + U^8*V^2*(V-1)*(V^4+20*V^3+49*V^2-29*V+3)
  - U^7*V*(8*V^6+79*V^5+25*V^4-231*V^3+142*V^2-25*V+1)
  + U^6*V*(28*V^6+187*V^5-82*V^4-413*V^3+356*V^2-89*V+6)
  - U^5*V*(53*V^6+284*V^5-283*V^4-492*V^3+595*V^2-196*V+19)
  + U^4*(-V^8+58*V^7+299*V^6-420*V^5-426*V^4+726*V^3-309*V^2+44*V-1)
  + 2*U^3*(2*V^8-19*V^7-113*V^6+183*V^5+146*V^4-329*V^3+175*V^2-35*V+2)
  - 2*U^2*(3*V^8-8*V^7-59*V^6+94*V^5+84*V^4-212*V^3+133*V^2-34*V+3)
  + 4*U*(V-1)^2*(V^2-3*V+1)*(V^2+2*V-1)^2 - (V-1)^4*(V^2+2*V-1)^2⟩
/-- **Theorem 2.94** (Γ_H(48), H = ±⟨17⟩). -/
modular_identity theorem_2_94 : T2_94 bound 260 monomials 77

/-! ### 2.11 Known identities reproduced -/

/-- **Theorem 2.95** (Alladi), `G(-q²) - q H(-q²) = (q;q²)_∞/(-q²;q²)_∞`, after division
by the right-hand side: `f₁ - f₂ - 1 = 0`. -/
def f95a : GEQ := ⟨0, [1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15].map (fun a => br 32 a (-1))⟩
def f95b : GEQ := ⟨1, [1, 2, 3, 5, 7, 8, 9, 11, 12, 13, 14, 15].map (fun a => br 32 a (-1))⟩
def T2_95 : ModId := ⟨32, f95a, f95b, U - V - 1⟩
modular_identity theorem_2_95 : T2_95 bound 8 monomials 3

/-- **Theorem 2.96**, `1/H(-q²) - q/G(-q²) = J₁J₄J₈/(J₂J₁₆²)`, divided by the right side. -/
def f96a : GEQ := ⟨0, [J 2, J 16 2, br 32 8, br 32 12, J 1 (-1), J 4 (-1), J 8 (-1),
  br 32 6 (-1), br 32 10 (-1)]⟩
def f96b : GEQ := ⟨1, [J 2, J 16 2, br 32 4, br 32 8, J 1 (-1), J 4 (-1), J 8 (-1),
  br 32 2 (-1), br 32 14 (-1)]⟩
def T2_96 : ModId := ⟨32, f96a, f96b, U - V - 1⟩
modular_identity theorem_2_96 : T2_96 bound 8 monomials 3

/-- **Theorem 2.97**, `G(-q²) + q H(-q²) = J₂³/(J₁J₄²)`, divided by the right side. -/
def f97a : GEQ := ⟨0, [J 1, J 4 2, br 32 2, br 32 14, J 2 (-3), br 32 4 (-1), br 32 8 (-1)]⟩
def f97b : GEQ := ⟨1, [J 1, J 4 2, br 32 6, br 32 10, J 2 (-3), br 32 8 (-1), br 32 12 (-1)]⟩
def T2_97 : ModId := ⟨32, f97a, f97b, U + V - 1⟩
modular_identity theorem_2_97 : T2_97 bound 8 monomials 3

/-- **Theorem 2.98** (Chan–Huang): with `R(q) = q^{1/2}(q,q⁷;q⁸)_∞/(q³,q⁵;q⁸)_∞`,
`R(q)²(1 + R(q²)) = R(q²)(1 - R(q²))`; here `u = R(q)²`, `v = R(q²)`. -/
def R2 : GEQ := ⟨1, [br 8 1 2, br 8 3 (-2)]⟩
def Rq2 : GEQ := ⟨1, [br 16 2, br 16 6 (-1)]⟩
def T2_98 : ModId := ⟨16, R2, Rq2, U*(1+V) - V*(1-V)⟩
modular_identity theorem_2_98 : T2_98 bound 5 monomials 4

end APT.Sec2
