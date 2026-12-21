/-
  Section 2.8 of the paper: models and modular equations for groups Γ_H(N) of
  genus 3 to 7 (Theorems 2.29–2.64).
-/
import APT.Sec2.Basic

namespace APT.Sec2

/-! ### 2.8.1 Γ_H(24), H = {±1, ±5} -/
-- Paper: the definition of `x24a` before Theorem 2.29 — p. 9, lines 875–900.
--   The eta quotient `x24a` as defined in the paper (used in Theorem 2.29).
def x24a : GEQ := ⟨-3, [br 24 7, br 24 11, br 24 1 (-1), br 24 5 (-1)]⟩
-- Paper: the printed q-expansion of `x24a` before Theorem 2.29 — p. 9, lines 875–900.
--   Checks the q-expansion printed in the paper for `x24a` (guards against transcription errors).
example : x24a.expansion 9 = [1, 1, 1, 1, 1, 2, 2, 1, 1] := by native_decide
-- Paper: the definition of `y24a` before Theorem 2.29 — p. 9, lines 875–900.
--   The eta quotient `y24a` as defined in the paper (used in Theorem 2.29).
def y24a : GEQ := ⟨-1, [br 24 2, br 24 3, br 24 9, br 24 10, br 24 1 (-1), br 24 5 (-1), br 24 6 (-2)]⟩
-- Paper: the printed q-expansion of `y24a` before Theorem 2.29 — p. 9, lines 875–900.
--   Checks the q-expansion printed in the paper for `y24a` (guards against transcription errors).
example : y24a.expansion 9 = [1, 1, 0, -1, -1, 1, 3, 2, -1] := by native_decide

-- Paper: Theorem 2.29 (statement) — p. 9, lines 901–907.
--   The data of Theorem 2.29: the level of the group Γ₁(L) of Table A.29, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_29 : ModId := ⟨24, x24a, y24a, U^3 + U^2*(-V^3+2*V^2-2*V-1) - 2*U*V^2*(V+1) - V^3⟩
-- Paper: Theorem 2.29; its proof; Table A.29 — p. 9, lines 901–907; p. 9, lines 908–910; pp.
--   113–114, lines 15174–15192.
--   Proves Theorem 2.29: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 9 (matches Table A.29) and 8 monomials (as in the proof).
/-- **Theorem 2.29.** -/
modular_identity theorem_2_29 : T2_29 bound 9 monomials 8

-- Paper: Theorem 2.30 (statement) — p. 9, lines 911–927.
--   The data of Theorem 2.30: the level of the group Γ₁(L) of Table A.30, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_30 : ModId := ⟨48, x24a, x24a.dilate 2,
  U^6*(V-1)^3 - 4*U^5*V*(V^2+1) - U^4*V*(V-1)*(V+3)*(3*V+1) + 16*U^3*V^3
  + U^2*V^2*(V-1)*(V+3)*(3*V+1) - 4*U*V^3*(V^2+1) - V^3*(V-1)^3⟩
-- Paper: Theorem 2.30; its proof; Table A.30 — p. 9, lines 911–927; p. 9, lines 928–930; p. 114,
--   lines 15193–15215.
--   Proves Theorem 2.30: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 108 (matches Table A.30) and 21 monomials (as in the proof).
/-- **Theorem 2.30.** -/
modular_identity theorem_2_30 : T2_30 bound 108 monomials 21

/-! ### 2.8.2 Γ_H(25), H = {±1, ±7} -/
-- Paper: the definition of `x25` before Theorem 2.31 — p. 9, lines 931–954.
--   The eta quotient `x25` as defined in the paper (used in Theorem 2.31).
def x25 : GEQ := ⟨-1, [br 25 6, br 25 8, br 25 2 (-1), br 25 11 (-1)]⟩
-- Paper: the printed q-expansion of `x25` before Theorem 2.31 — p. 9, lines 931–954.
--   Checks the q-expansion printed in the paper for `x25` (guards against transcription errors).
example : x25.expansion 9 = [1, 0, 1, 0, 1, 0, 0, 0, -1] := by native_decide
-- Paper: the definition of `y25` before Theorem 2.31 — p. 9, lines 931–954.
--   The eta quotient `y25` as defined in the paper (used in Theorem 2.31).
def y25 : GEQ := ⟨-1, [br 25 2, br 25 11, br 25 3 (-1), br 25 4 (-1)]⟩
-- Paper: the printed q-expansion of `y25` before Theorem 2.31 — p. 9, lines 931–954.
--   Checks the q-expansion printed in the paper for `y25` (guards against transcription errors).
example : y25.expansion 8 = [1, 0, -1, 1, 1, -1, 0, 1] := by native_decide

-- Paper: Theorem 2.31 (statement) — p. 9, lines 955–963.
--   The data of Theorem 2.31: the level of the group Γ₁(L) of Table A.31, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_31 : ModId := ⟨25, x25, y25,
  U^4*V^3 - U^3*V^4 + U^2*(-2*V^3+V^2-1) + U*(-2*V^2+V-1) - V^2⟩
-- Paper: Theorem 2.31; its proof; Table A.31 — p. 9, lines 955–963; p. 9, lines 964–966; pp.
--   114–115, lines 15216–15232.
--   Proves Theorem 2.31: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 27 (matches Table A.31) and 9 monomials (as in the proof).
/-- **Theorem 2.31.** -/
modular_identity theorem_2_31 : T2_31 bound 27 monomials 9

-- Paper: Theorem 2.32 (statement) — pp. 9–10, lines 967–1016.
--   The data of Theorem 2.32: the level of the group Γ₁(L) of Table A.32, the functions u and v,
--   and the polynomial P exactly as printed.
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
-- Paper: Theorem 2.32; its proof; Table A.32 — pp. 9–10, lines 967–1016; p. 10, lines 1017–1019;
--   p. 115, lines 15233–15255.
--   Proves Theorem 2.32: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 291 (matches Table A.32) and 85 monomials (as in the proof).
/-- **Theorem 2.32.** -/
modular_identity theorem_2_32 : T2_32 bound 291 monomials 85

/-! ### 2.8.3 Γ_H(21), H = {±1, ±8} -/
-- Paper: the definition of `x21b` before Theorem 2.33 — p. 10, lines 1020–1047.
--   The eta quotient `x21b` as defined in the paper (used in Theorem 2.33).
def x21b : GEQ := ⟨-1, [br 21 1, br 21 6, br 21 8, br 21 2 (-1), br 21 3 (-1), br 21 5 (-1)]⟩
-- Paper: the printed q-expansion of `x21b` before Theorem 2.33 — p. 10, lines 1020–1047.
--   Checks the q-expansion printed in the paper for `x21b` (guards against transcription errors).
example : x21b.expansion 9 = [1, -1, 1, 0, 0, 1, -1, 1, -1] := by native_decide
-- Paper: the definition of `y21b` before Theorem 2.33 — p. 10, lines 1020–1047.
--   The eta quotient `y21b` as defined in the paper (used in Theorem 2.33).
def y21b : GEQ := ⟨-1, [br 21 3, br 21 7 2, br 21 2 (-1), br 21 5 (-1), br 21 6 (-1)]⟩
-- Paper: the printed q-expansion of `y21b` before Theorem 2.33 — p. 10, lines 1020–1047.
--   Checks the q-expansion printed in the paper for `y21b` (guards against transcription errors).
example : y21b.expansion 9 = [1, 0, 1, -1, 1, 0, 2, -2, 1] := by native_decide

-- Paper: Theorem 2.33 (statement) — p. 10, lines 1048–1055.
--   The data of Theorem 2.33: the level of the group Γ₁(L) of Table A.33, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_33 : ModId := ⟨21, x21b, y21b,
  U^4*V - U^3*(V-3)*(V-1) - 3*U^2*(V-2)*(V-1) - 3*U*(V-1)^2 - V*(V-1)⟩
-- Paper: Theorem 2.33; its proof; Table A.33 — p. 10, lines 1048–1055; p. 10, lines 1056–1058; p.
--   115, lines 15256–15270.
--   Proves Theorem 2.33: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 21 (matches Table A.33) and 12 monomials (as in the proof).
/-- **Theorem 2.33.** -/
modular_identity theorem_2_33 : T2_33 bound 21 monomials 12

-- Paper: Theorem 2.34 (statement) — p. 10, lines 1059–1065.
--   The data of Theorem 2.34: the level of the group Γ₁(L) of Table A.34, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_34 : ModId := ⟨42, x21b, x21b.dilate 2, U^3*V^2 + U^2*(3*V^2-1) - U*V^3 - V*(V+1)^2⟩
-- Paper: Theorem 2.34; its proof; Table A.34 — p. 10, lines 1059–1065; p. 10, lines 1066–1068; pp.
--   115–116, lines 15271–15294.
--   Proves Theorem 2.34: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 41 (matches Table A.34) and 7 monomials (as in the proof).
/-- **Theorem 2.34.** -/
modular_identity theorem_2_34 : T2_34 bound 41 monomials 7

/-! ### 2.8.4 Γ_H(24), H = {±1, ±7} -/
-- Paper: the definition of `x24b` before Theorem 2.35 — p. 10, lines 1069–1092.
--   The eta quotient `x24b` as defined in the paper (used in Theorem 2.35).
def x24b : GEQ := ⟨-2, [br 24 5, br 24 11, br 24 1 (-1), br 24 7 (-1)]⟩
-- Paper: the printed q-expansion of `x24b` before Theorem 2.35 — p. 10, lines 1069–1092.
--   Checks the q-expansion printed in the paper for `x24b` (guards against transcription errors).
example : x24b.expansion 9 = [1, 1, 1, 1, 1, 0, 0, 1, 1] := by native_decide
-- Paper: the definition of `y24b` before Theorem 2.35 — p. 10, lines 1069–1092.
--   The eta quotient `y24b` as defined in the paper (used in Theorem 2.35).
def y24b : GEQ := ⟨-2, [br 24 2, br 24 9, br 24 10, br 24 3 (-1), br 24 4 (-2)]⟩
-- Paper: the printed q-expansion of `y24b` before Theorem 2.35 — p. 10, lines 1069–1092.
--   Checks the q-expansion printed in the paper for `y24b` (guards against transcription errors).
example : y24b.expansion 9 = [1, 0, -1, 1, 2, -1, -1, 2, 2] := by native_decide

-- Paper: Theorem 2.35 (statement) — p. 10, lines 1093–1100.
--   The data of Theorem 2.35: the level of the group Γ₁(L) of Table A.35, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_35 : ModId := ⟨24, x24b, y24b,
  U^3*V + U^2*(-2*V^2-3*V+1) + U*(V^3+V^2-1) + V^2*(V+1)⟩
-- Paper: Theorem 2.35; its proof; Table A.35 — p. 10, lines 1093–1100; p. 10, lines 1101–1103; p.
--   116, lines 15295–15309.
--   Proves Theorem 2.35: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 14 (matches Table A.35) and 9 monomials (as in the proof).
/-- **Theorem 2.35.** -/
modular_identity theorem_2_35 : T2_35 bound 14 monomials 9

-- Paper: Theorem 2.36 (statement) — p. 10, lines 1104–1120.
--   The data of Theorem 2.36: the level of the group Γ₁(L) of Table A.36, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_36 : ModId := ⟨48, x24b, x24b.dilate 2,
  U^6*(V-1)^2*(V+1) - 4*U^5*V*(V^2+1) - U^4*V*(V-1)^2*(V+1) + 16*U^3*V^3
  - U^2*V^2*(V-1)^2*(V+1) - 4*U*V^3*(V^2+1) + V^3*(V-1)^2*(V+1)⟩
-- Paper: Theorem 2.36; its proof; Table A.36 — p. 10, lines 1104–1120; pp. 10–11, lines 1121–1125;
--   pp. 116–117, lines 15310–15336.
--   Proves Theorem 2.36: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 120 (matches Table A.36) and 21 monomials (as in the proof).
/-- **Theorem 2.36.** -/
modular_identity theorem_2_36 : T2_36 bound 120 monomials 21

/-! ### 2.8.5 Γ_H(26), H = {±1, ±3, ±9} -/
-- Paper: the definition of `x26a` before Theorem 2.37 — p. 11, lines 1127–1144.
--   The eta quotient `x26a` as defined in the paper (used in Theorem 2.37).
def x26a : GEQ := ⟨-2, [br 26 4, br 26 10, br 26 12, br 26 2 (-1), br 26 6 (-1), br 26 8 (-1)]⟩
-- Paper: the printed q-expansion of `x26a` before Theorem 2.37 — p. 11, lines 1127–1144.
--   Checks the q-expansion printed in the paper for `x26a` (guards against transcription errors).
example : x26a.expansion 9 = [1, 0, 1, 0, 0, 0, 1, 0, 2] := by native_decide
-- Paper: the definition of `y26a` before Theorem 2.37 — p. 11, lines 1127–1144.
--   The eta quotient `y26a` as defined in the paper (used in Theorem 2.37).
def y26a : GEQ := ⟨-1, [br 26 2, br 26 5, br 26 6, br 26 7, br 26 8, br 26 11,
  br 26 1 (-1), br 26 3 (-1), br 26 4 (-1), br 26 9 (-1), br 26 10 (-1), br 26 12 (-1)]⟩
-- Paper: the printed q-expansion of `y26a` before Theorem 2.37 — p. 11, lines 1127–1144.
--   Checks the q-expansion printed in the paper for `y26a` (guards against transcription errors).
example : y26a.expansion 9 = [1, 1, 0, 1, 2, 0, -1, 0, -1] := by native_decide

-- Paper: Theorem 2.37 (statement) — p. 11, lines 1145–1151.
--   The data of Theorem 2.37: the level of the group Γ₁(L) of Table A.37, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_37 : ModId := ⟨26, x26a, y26a,
  U^3*V - U^2*V*(V^2-2*V+2) + U*(2*V^2+2*V+1) + V^2⟩
-- Paper: Theorem 2.37; its proof; Table A.37 — p. 11, lines 1145–1151; p. 11, lines 1152–1154; p.
--   117, lines 15337–15351.
--   Proves Theorem 2.37: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 23 (matches Table A.37) and 8 monomials (as in the proof).
/-- **Theorem 2.37.** -/
modular_identity theorem_2_37 : T2_37 bound 23 monomials 8

/-! ### 2.8.6 Γ_H(26), H = {±1, ±5} -/
-- Paper: the definition of `x26b` before Theorem 2.38 — p. 11, lines 1155–1182.
--   The eta quotient `x26b` as defined in the paper (used in Theorem 2.38).
def x26b : GEQ := ⟨-2, [br 26 8, br 26 12, br 26 4 (-1), br 26 6 (-1)]⟩
-- Paper: the printed q-expansion of `x26b` before Theorem 2.38 — p. 11, lines 1155–1182.
--   Checks the q-expansion printed in the paper for `x26b` (guards against transcription errors).
example : x26b.expansion 7 = [1, 0, 0, 0, 1, 0, 1] := by native_decide
-- Paper: the definition of `y26b` before Theorem 2.38 — p. 11, lines 1155–1182.
--   The eta quotient `y26b` as defined in the paper (used in Theorem 2.38).
def y26b : GEQ := ⟨-1, [br 26 4, br 26 6, br 26 7, br 26 9,
  br 26 2 (-1), br 26 3 (-1), br 26 10 (-1), br 26 11 (-1)]⟩
-- Paper: the printed q-expansion of `y26b` before Theorem 2.38 — p. 11, lines 1155–1182.
--   Checks the q-expansion printed in the paper for `y26b` (guards against transcription errors).
example : y26b.expansion 8 = [1, 0, 1, 1, 0, 1, 0, -1] := by native_decide

-- Paper: Theorem 2.38 (statement) — p. 11, lines 1183–1189.
--   The data of Theorem 2.38: the level of the group Γ₁(L) of Table A.38, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_38 : ModId := ⟨26, x26b, y26b,
  U^3*(V+1) - U^2*(V+1)*(V^2-2) + U*(2*V^2+2*V+1) + V^2⟩
-- Paper: Theorem 2.38; its proof; Table A.38 — p. 11, lines 1183–1189; p. 11, lines 1190–1192; p.
--   117, lines 15352–15366.
--   Proves Theorem 2.38: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 17 (matches Table A.38) and 10 monomials (as in the proof).
/-- **Theorem 2.38.** -/
modular_identity theorem_2_38 : T2_38 bound 17 monomials 10

/-! ### 2.8.7 Γ_H(28), H = {±1, ±13} -/
-- Paper: the definition of `x28` before Theorem 2.39 — p. 11, lines 1193–1212.
--   The eta quotient `x28` as defined in the paper (used in Theorem 2.39).
def x28 : GEQ := ⟨-4, [br 28 10, br 28 12, br 28 2 (-1), br 28 4 (-1)]⟩
-- Paper: the printed q-expansion of `x28` before Theorem 2.39 — p. 11, lines 1193–1212.
--   Checks the q-expansion printed in the paper for `x28` (guards against transcription errors).
example : x28.expansion 9 = [1, 0, 1, 0, 2, 0, 2, 0, 3] := by native_decide
-- Paper: the definition of `y28` before Theorem 2.39 — p. 11, lines 1193–1212.
--   The eta quotient `y28` as defined in the paper (used in Theorem 2.39).
def y28 : GEQ := ⟨-1, [br 28 4, br 28 12, br 28 2 (-1), br 28 10 (-1)]⟩
-- Paper: the printed q-expansion of `y28` before Theorem 2.39 — p. 11, lines 1193–1212.
--   Checks the q-expansion printed in the paper for `y28` (guards against transcription errors).
example : y28.expansion 3 = [1, 0, 1] := by native_decide

-- Paper: Theorem 2.39 (statement) — p. 11, lines 1213–1219.
--   The data of Theorem 2.39: the level of the group Γ₁(L) of Table A.39, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_39 : ModId := ⟨28, x28, y28,
  U^4 - U^3*(V-1)*(V+1)*(V^2-2) + U^2*(-V^2-1) - U*(V-1)*(V+1) + V^2⟩
-- Paper: Theorem 2.39; its proof; Table A.39 — p. 11, lines 1213–1219; p. 11, lines 1220–1222; pp.
--   117–118, lines 15367–15383.
--   Proves Theorem 2.39: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 24 (matches Table A.39) and 9 monomials (as in the proof).
/-- **Theorem 2.39.** -/
modular_identity theorem_2_39 : T2_39 bound 24 monomials 9

/-! ### 2.8.8 Γ_H(30), H = {±1, ±11} -/
-- Paper: the definition of `x30` before Theorem 2.40 — pp. 11–12, lines 1223–1242.
--   The eta quotient `x30` as defined in the paper (used in Theorem 2.40).
def x30 : GEQ := ⟨-3, [br 30 9, br 30 12, br 30 3 (-1), br 30 6 (-1)]⟩
-- Paper: the printed q-expansion of `x30` before Theorem 2.40 — pp. 11–12, lines 1223–1242.
--   Checks the q-expansion printed in the paper for `x30` (guards against transcription errors).
example : x30.expansion 7 = [1, 0, 0, 1, 0, 0, 2] := by native_decide
-- Paper: the definition of `y30` before Theorem 2.40 — pp. 11–12, lines 1223–1242.
--   The eta quotient `y30` as defined in the paper (used in Theorem 2.40).
def y30 : GEQ := ⟨-1, [br 30 3, br 30 4, br 30 6, br 30 7, br 30 13, br 30 14,
  br 30 1 (-1), br 30 2 (-1), br 30 8 (-1), br 30 9 (-1), br 30 11 (-1), br 30 12 (-1)]⟩
-- Paper: the printed q-expansion of `y30` before Theorem 2.40 — pp. 11–12, lines 1223–1242.
--   Checks the q-expansion printed in the paper for `y30` (guards against transcription errors).
example : y30.expansion 9 = [1, 1, 2, 1, 1, 0, -1, -2, -2] := by native_decide

-- Paper: Theorem 2.40 (statement) — p. 12, lines 1243–1251.
--   The data of Theorem 2.40: the level of the group Γ₁(L) of Table A.40, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_40 : ModId := ⟨30, x30, y30,
  U^4*V - U^3*V*(V^3-3*V^2-3*V+3) + 3*U^2*V*(V-1)*(V+1) + U*(-3*V^3-3*V^2+3*V+1) - V^3⟩
-- Paper: Theorem 2.40; its proof; Table A.40 — p. 12, lines 1243–1251; p. 12, lines 1252–1254; p.
--   118, lines 15384–15396.
--   Proves Theorem 2.40: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 27 (matches Table A.40) and 12 monomials (as in the proof).
/-- **Theorem 2.40.** -/
modular_identity theorem_2_40 : T2_40 bound 27 monomials 12

/-! ### 2.8.9 Γ_H(32), H = {±1, ±15} -/
-- Paper: the definition of `x32` before Theorem 2.41 — p. 12, lines 1255–1270.
--   The eta quotient `x32` as defined in the paper (used in Theorem 2.41).
def x32 : GEQ := ⟨-1, [br 32 10, br 32 6 (-1)]⟩
-- Paper: the printed q-expansion of `x32` before Theorem 2.41 — p. 12, lines 1255–1270.
--   Checks the q-expansion printed in the paper for `x32` (guards against transcription errors).
example : x32.expansion 7 = [1, 0, 0, 0, 0, 0, 1] := by native_decide
-- Paper: the definition of `y32` before Theorem 2.41 — p. 12, lines 1255–1270.
--   The eta quotient `y32` as defined in the paper (used in Theorem 2.41).
def y32 : GEQ := ⟨-2, [br 32 12, br 32 4 (-1)]⟩
-- Paper: the printed q-expansion of `y32` before Theorem 2.41 — p. 12, lines 1255–1270.
--   Checks the q-expansion printed in the paper for `y32` (guards against transcription errors).
example : y32.expansion 9 = [1, 0, 0, 0, 1, 0, 0, 0, 1] := by native_decide

-- Paper: Theorem 2.41 (statement) — p. 12, lines 1271–1277.
--   The data of Theorem 2.41: the level of the group Γ₁(L) of Table A.41, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_41 : ModId := ⟨32, x32, y32, U^4*V^3 + U^2*(-V^4-2*V+1) + V^3⟩
-- Paper: Theorem 2.41; its proof; Table A.41 — p. 12, lines 1271–1277; p. 12, lines 1278–1280; p.
--   118, lines 15397–15409.
--   Proves Theorem 2.41: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 22 (matches Table A.41) and 5 monomials (as in the proof).
/-- **Theorem 2.41.** -/
modular_identity theorem_2_41 : T2_41 bound 22 monomials 5

/-! ### 2.8.10 Γ_H(34), H = {±1, ±9, ±13, ±15} -/
-- Paper: the definition of `x34` before Theorem 2.42 — p. 12, lines 1282–1308.
--   The eta quotient `x34` as defined in the paper (used in Theorem 2.42).
def x34 : GEQ := ⟨-2, [br 34 1, br 34 9, br 34 13, br 34 15,
  br 34 3 (-1), br 34 5 (-1), br 34 7 (-1), br 34 11 (-1)]⟩
-- Paper: the printed q-expansion of `x34` before Theorem 2.42 — p. 12, lines 1282–1308.
--   Checks the q-expansion printed in the paper for `x34` (guards against transcription errors).
example : x34.expansion 6 = [1, -1, 0, 1, -1, 1] := by native_decide
-- Paper: the definition of `y34` before Theorem 2.42 — p. 12, lines 1282–1308.
--   The eta quotient `y34` as defined in the paper (used in Theorem 2.42).
def y34 : GEQ := ⟨-2, [J 2 2, J 17, J 1 (-1), J 34 (-2)]⟩
-- Paper: the printed q-expansion of `y34` before Theorem 2.42 — p. 12, lines 1282–1308.
--   Checks the q-expansion printed in the paper for `y34` (guards against transcription errors).
example : y34.expansion 7 = [1, 1, 0, 1, 0, 0, 1] := by native_decide

-- Paper: Theorem 2.42 (statement) — p. 12, lines 1309–1318.
--   The data of Theorem 2.42: the level of the group Γ₁(L) of Table A.42, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_42 : ModId := ⟨34, x34, y34,
  U^4*(V+1)^2 - 2*U^3*(V^3+3*V^2+2*V+2) + U^2*(V-1)*(V+1)*(V^2-6)
  + 2*U*(V^3-3*V^2+2*V-2) + (V-1)^2⟩
-- Paper: Theorem 2.42; its proof; Table A.42 — p. 12, lines 1309–1318; p. 12, lines 1319–1321; pp.
--   118–119, lines 15410–15426.
--   Proves Theorem 2.42: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 84 (matches Table A.42) and 17 monomials (as in the proof).
/-- **Theorem 2.42.** -/
modular_identity theorem_2_42 : T2_42 bound 84 monomials 17

/-! ### 2.8.11 Γ_H(35), H = {±1, ±4, ±6, ±9, ±11, ±16} -/
-- Paper: the definition of `x35` before Theorem 2.43 — p. 12, lines 1323–1364.
--   The eta quotient `x35` as defined in the paper (used in Theorem 2.43).
def x35 : GEQ := ⟨-3, [br 35 2, br 35 3, br 35 8, br 35 12, br 35 13, br 35 14, br 35 17,
  br 35 1 (-1), br 35 4 (-1), br 35 6 (-1), br 35 7 (-1), br 35 9 (-1), br 35 11 (-1), br 35 16 (-1)]⟩
-- Paper: the printed q-expansion of `x35` before Theorem 2.43 — p. 12, lines 1323–1364.
--   Checks the q-expansion printed in the paper for `x35` (guards against transcription errors).
example : x35.expansion 8 = [1, 1, 0, -1, 0, 1, 1, 1] := by native_decide
-- Paper: the definition of `y35` before Theorem 2.43 — p. 12, lines 1323–1364.
--   The eta quotient `y35` as defined in the paper (used in Theorem 2.43).
def y35 : GEQ := ⟨-1, [br 35 1 2, br 35 4 2, br 35 6 2, br 35 9 2, br 35 11 2, br 35 14 3, br 35 16 2,
  br 35 2 (-2), br 35 3 (-2), br 35 7 (-3), br 35 8 (-2), br 35 12 (-2), br 35 13 (-2), br 35 17 (-2)]⟩
-- Paper: the printed q-expansion of `y35` before Theorem 2.43 — p. 12, lines 1323–1364.
--   Checks the q-expansion printed in the paper for `y35` (guards against transcription errors).
example : y35.expansion 9 = [1, -2, 3, -2, -1, 4, -6, 7, -5] := by native_decide

-- Paper: Theorem 2.43 (statement) — p. 12, lines 1365–1373.
--   The data of Theorem 2.43: the level of the group Γ₁(L) of Table A.43, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_43 : ModId := ⟨35, x35, y35,
  U^4*V - U^3*V*(V^3+7*V^2+7*V-7) - 7*U^2*V*(V^2+5*V-1) + U*(7*V^3+7*V^2-7*V+1) - V^3⟩
-- Paper: Theorem 2.43; its proof; Table A.43 — p. 12, lines 1365–1373; pp. 12–13, lines 1374–1378;
--   p. 119, lines 15427–15444.
--   Proves Theorem 2.43: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 107 (matches Table A.43) and 13 monomials (as in the proof).
/-- **Theorem 2.43.** -/
modular_identity theorem_2_43 : T2_43 bound 107 monomials 13

/-! ### 2.8.12 Γ_H(36), H = {±1, ±11, ±13} -/
-- Paper: the definition of `x36` before Theorem 2.44 — p. 13, lines 1379–1396.
--   The eta quotient `x36` as defined in the paper (used in Theorem 2.44).
def x36 : GEQ := ⟨-3, [br 36 15, br 36 3 (-1)]⟩
-- Paper: the printed q-expansion of `x36` before Theorem 2.44 — p. 13, lines 1379–1396.
--   Checks the q-expansion printed in the paper for `x36` (guards against transcription errors).
example : x36.expansion 7 = [1, 0, 0, 1, 0, 0, 1] := by native_decide
-- Paper: the definition of `y36` before Theorem 2.44 — p. 13, lines 1379–1396.
--   The eta quotient `y36` as defined in the paper (used in Theorem 2.44).
def y36 : GEQ := ⟨-2, [br 36 9, br 36 3 (-1)]⟩
-- Paper: the printed q-expansion of `y36` before Theorem 2.44 — p. 13, lines 1379–1396.
--   Checks the q-expansion printed in the paper for `y36` (guards against transcription errors).
example : y36.expansion 7 = [1, 0, 0, 1, 0, 0, 1] := by native_decide

-- Paper: Theorem 2.44 (statement) — p. 13, lines 1397–1399.
--   The data of Theorem 2.44: the level of the group Γ₁(L) of Table A.44, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_44 : ModId := ⟨36, x36, y36, U^3 - U*(V-1)*(V^2+V+1) + V^3⟩
-- Paper: Theorem 2.44; its proof; Table A.44 — p. 13, lines 1397–1399; p. 13, lines 1400–1402; pp.
--   119–120, lines 15445–15466.
--   Proves Theorem 2.44: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 18 (matches Table A.44) and 4 monomials (as in the proof).
/-- **Theorem 2.44.** -/
modular_identity theorem_2_44 : T2_44 bound 18 monomials 4

/-! ### 2.8.14 Γ_H(48), H = {±1, ±7, ±17, ±23} -/
-- Paper: the definition of `x48a` before Theorem 2.46 — p. 13, lines 1434–1453.
--   The eta quotient `x48a` as defined in the paper (used in Theorem 2.46).
def x48a : GEQ := ⟨-3, [br 48 18, br 48 6 (-1)]⟩
-- Paper: the printed q-expansion of `x48a` before Theorem 2.46 — p. 13, lines 1434–1453.
--   Checks the q-expansion printed in the paper for `x48a` (guards against transcription errors).
example : x48a.expansion 7 = [1, 0, 0, 0, 0, 0, 1] := by native_decide
-- Paper: the definition of `y48a` before Theorem 2.46 — p. 13, lines 1434–1453.
--   The eta quotient `y48a` as defined in the paper (used in Theorem 2.46).
def y48a : GEQ := ⟨-1, [br 48 6, br 48 10, br 48 22, br 48 2 (-1), br 48 14 (-1), br 48 18 (-1)]⟩
-- Paper: the printed q-expansion of `y48a` before Theorem 2.46 — p. 13, lines 1434–1453.
--   Checks the q-expansion printed in the paper for `y48a` (guards against transcription errors).
example : y48a.expansion 5 = [1, 0, 1, 0, 1] := by native_decide

-- Paper: Theorem 2.46 (statement) — p. 13, lines 1454–1466.
--   The data of Theorem 2.46: the level of the group Γ₁(L) of Table A.46, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_46 : ModId := ⟨48, x48a, y48a,
  U^4*V - U^3*V^2*(V^2-3) + 3*U^2*V*(V-1)*(V+1) + U*(1-3*V^2) - V^3⟩
-- Paper: Theorem 2.46; its proof; Table A.46 — p. 13, lines 1454–1466; p. 13, lines 1467–1469; pp.
--   120–121, lines 15485–15509.
--   Proves Theorem 2.46: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 67 (matches Table A.46) and 8 monomials (as in the proof).
/-- **Theorem 2.46.** -/
modular_identity theorem_2_46 : T2_46 bound 67 monomials 8

/-! ### 2.8.15 Γ_H(49) -/
-- Paper: the definition of `x49` before Theorem 2.47 — p. 13, lines 1471–1486.
--   The eta quotient `x49` as defined in the paper (used in Theorem 2.47).
def x49 : GEQ := ⟨-3, [br 49 21, br 49 7 (-1)]⟩
-- Paper: the printed q-expansion of `x49` before Theorem 2.47 — p. 13, lines 1471–1486.
--   Checks the q-expansion printed in the paper for `x49` (guards against transcription errors).
example : x49.expansion 8 = [1, 0, 0, 0, 0, 0, 0, 1] := by native_decide
-- Paper: the definition of `y49` before Theorem 2.47 — p. 13, lines 1471–1486.
--   The eta quotient `y49` as defined in the paper (used in Theorem 2.47).
def y49 : GEQ := ⟨-1, [br 49 21, br 49 14 (-1)]⟩

-- Paper: Theorem 2.47 (statement) — p. 13, lines 1487–1491.
--   The data of Theorem 2.47: the level of the group Γ₁(L) of Table A.47, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_47 : ModId := ⟨49, x49, y49, U^3 - U^2*V^3 - V^2⟩
-- Paper: Theorem 2.47; its proof; Table A.47 — p. 13, lines 1487–1491; pp. 13–14, lines 1492–1496;
--   p. 121, lines 15510–15534.
--   Proves Theorem 2.47: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 40 (matches Table A.47) and 3 monomials (as in the proof).
/-- **Theorem 2.47.** -/
modular_identity theorem_2_47 : T2_47 bound 40 monomials 3

/-! ### 2.8.16 Γ_H(50) -/
-- Paper: the definition of `x50` before Theorem 2.48 — p. 14, lines 1498–1515.
--   The eta quotient `x50` as defined in the paper (used in Theorem 2.48).
def x50 : GEQ := ⟨-2, [br 50 20, br 50 10 (-1)]⟩
-- Paper: the definition of `y50` before Theorem 2.48 — p. 14, lines 1498–1515.
--   The eta quotient `y50` as defined in the paper (used in Theorem 2.48).
def y50 : GEQ := ⟨-1, [br 50 10, br 50 15, br 50 5 (-1), br 50 20 (-1)]⟩
-- Paper: the printed q-expansion of `y50` before Theorem 2.48 — p. 14, lines 1498–1515.
--   Checks the q-expansion printed in the paper for `y50` (guards against transcription errors).
example : y50.expansion 6 = [1, 0, 0, 0, 0, 1] := by native_decide

-- Paper: Theorem 2.48 (statement) — p. 14, lines 1516–1522.
--   The data of Theorem 2.48: the level of the group Γ₁(L) of Table A.48, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_48 : ModId := ⟨50, x50, y50, U^3*V - U^2*V^3 + U + V^2⟩
-- Paper: Theorem 2.48; its proof; Table A.48 — p. 14, lines 1516–1522; p. 14, lines 1523–1525; pp.
--   121–122, lines 15535–15561.
--   Proves Theorem 2.48: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 43 (matches Table A.48) and 4 monomials (as in the proof).
/-- **Theorem 2.48.** -/
modular_identity theorem_2_48 : T2_48 bound 43 monomials 4

/-! ### 2.8.17 Γ₁(17) -/
-- Paper: the definition of `x1_17` before Theorem 2.49 — p. 14, lines 1526–1553.
--   The eta quotient `x1_17` as defined in the paper (used in Theorem 2.49).
def x1_17 : GEQ := ⟨-2, [br 17 6, br 17 7, br 17 1 (-1), br 17 4 (-1)]⟩
-- Paper: the printed q-expansion of `x1_17` before Theorem 2.49 — p. 14, lines 1526–1553.
--   Checks the q-expansion printed in the paper for `x1_17` (guards against transcription errors).
example : x1_17.expansion 9 = [1, 1, 1, 1, 2, 2, 1, 0, 1] := by native_decide
-- Paper: the definition of `y1_17` before Theorem 2.49 — p. 14, lines 1526–1553.
--   The eta quotient `y1_17` as defined in the paper (used in Theorem 2.49).
def y1_17 : GEQ := ⟨-1, [br 17 5, br 17 6, br 17 8, br 17 3 (-1), br 17 4 (-1), br 17 7 (-1)]⟩
-- Paper: the printed q-expansion of `y1_17` before Theorem 2.49 — p. 14, lines 1526–1553.
--   Checks the q-expansion printed in the paper for `y1_17` (guards against transcription errors).
example : y1_17.expansion 9 = [1, 0, 0, 1, 1, -1, 0, 2, -1] := by native_decide

-- Paper: Theorem 2.49 (statement) — p. 14, lines 1554–1563.
--   The data of Theorem 2.49: the level of the group Γ₁(L) of Table A.49, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_49 : ModId := ⟨17, x1_17, y1_17,
  U^4*(V+1)^2 + U^3*(-V^4-3*V^3-4*V^2-2*V-1) + U^2*V*(3*V+1) + U*V*(2*V^2-1) - V^2*(V+1)⟩
-- Paper: Theorem 2.49; its proof; Table A.49 — p. 14, lines 1554–1563; p. 14, lines 1564–1566; p.
--   122, lines 15562–15569.
--   Proves Theorem 2.49: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 12 (matches Table A.49) and 14 monomials (as in the proof).
/-- **Theorem 2.49.** -/
modular_identity theorem_2_49 : T2_49 bound 12 monomials 14

-- Paper: Theorem 2.50 (statement) — p. 14, lines 1567–1589.
--   The data of Theorem 2.50: the level of the group Γ₁(L) of Table A.50, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_50 : ModId := ⟨34, x1_17, x1_17.dilate 2,
  U^6*(V-1)^4 - 2*U^5*V*(V-1)^2*(2*V-1) - U^4*V^2*(2*V^3-5*V^2+4*V-2)
  + 2*U^3*V^2*(V+1)*(V^2-3*V+1) + U^2*V^2*(V^4+2*V^3+2*V^2+2*V-1) - 2*U*V^5*(V+1) + V^6⟩
-- Paper: Theorem 2.50; its proof; Table A.50 — p. 14, lines 1567–1589; p. 14, lines 1590–1592; p.
--   122, lines 15570–15582.
--   Proves Theorem 2.50: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 52 (matches Table A.50) and 25 monomials (as in the proof).
/-- **Theorem 2.50.** -/
modular_identity theorem_2_50 : T2_50 bound 52 monomials 25

/-! ### 2.8.18 Γ₁(20) -/
-- Paper: the definition of `x1_20` before Theorem 2.51 — p. 14, lines 1593–1614.
--   The eta quotient `x1_20` as defined in the paper (used in Theorem 2.51).
def x1_20 : GEQ := ⟨-1, [br 20 7, br 20 3 (-1)]⟩
-- Paper: the printed q-expansion of `x1_20` before Theorem 2.51 — p. 14, lines 1593–1614.
--   Checks the q-expansion printed in the paper for `x1_20` (guards against transcription errors).
example : x1_20.expansion 8 = [1, 0, 0, 1, 0, 0, 1, -1] := by native_decide
-- Paper: the definition of `y1_20` before Theorem 2.51 — p. 14, lines 1593–1614.
--   The eta quotient `y1_20` as defined in the paper (used in Theorem 2.51).
def y1_20 : GEQ := ⟨-2, [br 20 9, br 20 1 (-1)]⟩
-- Paper: the printed q-expansion of `y1_20` before Theorem 2.51 — p. 14, lines 1593–1614.
--   Checks the q-expansion printed in the paper for `y1_20` (guards against transcription errors).
example : y1_20.expansion 9 = [1, 1, 1, 1, 1, 1, 1, 1, 1] := by native_decide

-- Paper: Theorem 2.51 (statement) — p. 14, lines 1615–1621.
--   The data of Theorem 2.51: the level of the group Γ₁(L) of Table A.51, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_51 : ModId := ⟨20, x1_20, y1_20,
  U^3*V^2 + U^2*(V^2-V+1) - U*V*(V^2-V+1) - V⟩
-- Paper: Theorem 2.51; its proof; Table A.51 — p. 14, lines 1615–1621; p. 14, lines 1622–1624; p.
--   122, lines 15583–15592.
--   Proves Theorem 2.51: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 3 (matches Table A.51) and 8 monomials (as in the proof).
/-- **Theorem 2.51.** -/
modular_identity theorem_2_51 : T2_51 bound 3 monomials 8

-- Paper: Theorem 2.52 (statement) — pp. 14–15, lines 1625–1645.
--   The data of Theorem 2.52: the level of the group Γ₁(L) of Table A.52, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_52 : ModId := ⟨40, x1_20, x1_20.dilate 2,
  U^6*(V-1)*(V+1)^2 + 2*U^5*V*(V-1)^2 + U^4*V*(V-1)^3 - 4*U^3*V^2*(V^2+1)
  - U^2*V^2*(V-1)^3 + 2*U*V^3*(V-1)^2 - V^3*(V-1)*(V+1)^2⟩
-- Paper: Theorem 2.52; its proof; Table A.52 — pp. 14–15, lines 1625–1645; p. 15, lines 1646–1648;
--   pp. 122–123, lines 15593–15614.
--   Proves Theorem 2.52: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 60 (matches Table A.52) and 24 monomials (as in the proof).
/-- **Theorem 2.52.** -/
modular_identity theorem_2_52 : T2_52 bound 60 monomials 24

/-! ### 2.8.19 Γ₁(21) -/
-- Paper: the definition of `x1_21` before Theorem 2.53 — p. 15, lines 1649–1672.
--   The eta quotient `x1_21` as defined in the paper (used in Theorem 2.53).
def x1_21 : GEQ := ⟨-1, [br 21 8, br 21 9, br 21 5 (-1), br 21 6 (-1)]⟩
-- Paper: the printed q-expansion of `x1_21` before Theorem 2.53 — p. 15, lines 1649–1672.
--   Checks the q-expansion printed in the paper for `x1_21` (guards against transcription errors).
example : x1_21.expansion 9 = [1, 0, 0, 0, 0, 1, 1, 0, -1] := by native_decide
-- Paper: the definition of `y1_21` before Theorem 2.53 — p. 15, lines 1649–1672.
--   The eta quotient `y1_21` as defined in the paper (used in Theorem 2.53).
def y1_21 : GEQ := ⟨-2, [br 21 9, br 21 10, br 21 3 (-1), br 21 5 (-1)]⟩
-- Paper: the printed q-expansion of `y1_21` before Theorem 2.53 — p. 15, lines 1649–1672.
--   Checks the q-expansion printed in the paper for `y1_21` (guards against transcription errors).
example : y1_21.expansion 9 = [1, 0, 0, 1, 0, 1, 1, 0, 1] := by native_decide

-- Paper: Theorem 2.53 (statement) — p. 15, lines 1673–1682.
--   The data of Theorem 2.53: the level of the group Γ₁(L) of Table A.53, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_53 : ModId := ⟨21, x1_21, y1_21,
  U^4*(V+1)^3 + U^3*(2*V^3+5*V^2+5*V+1) - U^2*V*(V-1)*(V+1)*(V+2)
  - 2*U*V^2*(V+1)^2 - V^2*(V+1)^2⟩
-- Paper: Theorem 2.53; its proof; Table A.53 — p. 15, lines 1673–1682; p. 15, lines 1683–1685; p.
--   123, lines 15615–15627.
--   Proves Theorem 2.53: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 14 (matches Table A.53) and 18 monomials (as in the proof).
/-- **Theorem 2.53.** -/
modular_identity theorem_2_53 : T2_53 bound 14 monomials 18

-- Paper: Theorem 2.54 (statement) — p. 15, lines 1686–1735.
--   The data of Theorem 2.54: the level of the group Γ₁(L) of Table A.54, the functions u and v,
--   and the polynomial P exactly as printed.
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
-- Paper: Theorem 2.54; its proof; Table A.54 — p. 15, lines 1686–1735; p. 15, lines 1736–1738; pp.
--   123–124, lines 15628–15647.
--   Proves Theorem 2.54: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 180 (matches Table A.54) and 114 monomials (as in the proof).
/-- **Theorem 2.54.** -/
modular_identity theorem_2_54 : T2_54 bound 180 monomials 114

/-! ### 2.8.20 Γ₁(22) -/
-- Paper: the definition of `x1_22` before Theorem 2.55 — p. 15, lines 1739–1752.
--   The eta quotient `x1_22` as defined in the paper (used in Theorem 2.55).
def x1_22 : GEQ := ⟨-2, [br 22 7, br 22 9, br 22 10, br 22 3 (-1), br 22 5 (-1), br 22 8 (-1)]⟩
-- Paper: the printed q-expansion of `x1_22` before Theorem 2.55 — p. 15, lines 1739–1752.
--   Checks the q-expansion printed in the paper for `x1_22` (guards against transcription errors).
example : x1_22.expansion 9 = [1, 0, 0, 1, 0, 1, 1, -1, 2] := by native_decide

-- Paper: Theorem 2.55 (statement) — p. 15, lines 1753–1788.
--   The data of Theorem 2.55: the level of the group Γ₁(L) of Table A.55, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_55 : ModId := ⟨44, x1_22, x1_22.dilate 2,
  U^8*V^2*(V+1)^4 + U^7*(V^2+V+1)*(2*V^4-7*V^2-5*V-1)
  + U^6*(-2*V^7-7*V^6-31*V^5-56*V^4-46*V^3-32*V^2-13*V-2)
  + U^5*(-4*V^7-10*V^6-34*V^5-41*V^4-6*V^3-9*V^2-7*V-1)
  + U^4*V^2*(V^6+2*V^5+12*V^4+23*V^3+46*V^2+63*V+19)
  + U^3*V^2*(2*V^6+4*V^5+11*V^4+32*V^3+63*V^2+60*V+15)
  + U^2*V^2*(V^6-3*V^5-10*V^4+2*V^3+28*V^2+27*V+6)
  - U*V^2*(V+1)*(4*V^4+7*V^3+V^2-4*V-1) - V^4*(V+1)^3⟩
-- Paper: Theorem 2.55; its proof; Table A.55 — p. 15, lines 1753–1788; pp. 15–16, lines 1789–1793;
--   p. 124, lines 15648–15670.
--   Proves Theorem 2.55: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 164 (matches Table A.55) and 59 monomials (as in the proof).
/-- **Theorem 2.55.** -/
modular_identity theorem_2_55 : T2_55 bound 164 monomials 59

/-! ### 2.8.21 Γ₁(24) -/
-- Paper: the definition of `x1_24` before Theorem 2.56 — p. 16, lines 1794–1813.
--   The eta quotient `x1_24` as defined in the paper (used in Theorem 2.56).
def x1_24 : GEQ := ⟨-2, [br 24 10, br 24 2 (-1)]⟩
-- Paper: the printed q-expansion of `x1_24` before Theorem 2.56 — p. 16, lines 1794–1813.
--   Checks the q-expansion printed in the paper for `x1_24` (guards against transcription errors).
example : x1_24.expansion 9 = [1, 0, 1, 0, 1, 0, 1, 0, 1] := by native_decide
-- Paper: the definition of `y1_24` before Theorem 2.56 — p. 16, lines 1794–1813.
--   The eta quotient `y1_24` as defined in the paper (used in Theorem 2.56).
def y1_24 : GEQ := ⟨-3, [br 24 6, br 24 11, br 24 2 (-1), br 24 3 (-1)]⟩
-- Paper: the printed q-expansion of `y1_24` before Theorem 2.56 — p. 16, lines 1794–1813.
--   Checks the q-expansion printed in the paper for `y1_24` (guards against transcription errors).
example : y1_24.expansion 9 = [1, 0, 1, 1, 1, 1, 1, 1, 1] := by native_decide

-- Paper: Theorem 2.56 (statement) — p. 16, lines 1814–1823.
--   The data of Theorem 2.56: the level of the group Γ₁(L) of Table A.56, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_56 : ModId := ⟨24, x1_24, y1_24,
  U^4*V^2 + U^3*(-2*V^2+2*V-1) - U*(V-1)^2*(V^2+1) + V^2*(V-1)^2⟩
-- Paper: Theorem 2.56; its proof; Table A.56 — p. 16, lines 1814–1823; p. 16, lines 1824–1826; p.
--   124, lines 15671–15685.
--   Proves Theorem 2.56: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 8 (matches Table A.56) and 12 monomials (as in the proof).
/-- **Theorem 2.56.** -/
modular_identity theorem_2_56 : T2_56 bound 8 monomials 12

-- Paper: Theorem 2.57 (statement) — p. 16, lines 1827–1830.
--   The data of Theorem 2.57: the level of the group Γ₁(L) of Table A.57, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_57 : ModId := ⟨48, x1_24, x1_24.dilate 2, U^2*(V-1) - 2*U*V - V*(V-1)⟩
-- Paper: Theorem 2.57; its proof; Table A.57 — p. 16, lines 1827–1830; p. 16, lines 1831–1833; pp.
--   124–125, lines 15686–15714.
--   Proves Theorem 2.57: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 24 (matches Table A.57) and 5 monomials (as in the proof).
/-- **Theorem 2.57.** -/
modular_identity theorem_2_57 : T2_57 bound 24 monomials 5

/-! ### 2.8.22–2.8.28 Γ₀(N) -/
-- Paper: the definition of `x0_30` before Theorem 2.58 — p. 16, lines 1834–1866.
--   The eta quotient `x0_30` as defined in the paper (used in Theorem 2.58).
def x0_30 : GEQ := ⟨-1, [J 1, J 6 2, J 10 2, J 15, J 2 (-2), J 3 (-1), J 5 (-1), J 30 (-2)]⟩
-- Paper: the printed q-expansion of `x0_30` before Theorem 2.58 — p. 16, lines 1834–1866.
--   Checks the q-expansion printed in the paper for `x0_30` (guards against transcription errors).
example : x0_30.expansion 9 = [1, -1, 1, -1, 2, -2, 2, -3, 5] := by native_decide
-- Paper: the definition of `y0_30` before Theorem 2.58 — p. 16, lines 1834–1866.
--   The eta quotient `y0_30` as defined in the paper (used in Theorem 2.58).
def y0_30 : GEQ := ⟨-2, [J 1, J 6, J 10 5, J 15 5, J 2 (-1), J 3 (-1), J 5 (-5), J 30 (-5)]⟩
-- Paper: the printed q-expansion of `y0_30` before Theorem 2.58 — p. 16, lines 1834–1866.
--   Checks the q-expansion printed in the paper for `y0_30` (guards against transcription errors).
example : y0_30.expansion 9 = [1, -1, 0, 0, 0, 4, -4, -1, 1] := by native_decide

-- Paper: Theorem 2.58 (statement) — p. 16, lines 1867–1874.
--   The data of Theorem 2.58: the level of the group Γ₁(L) of Table A.58, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_58 : ModId := ⟨30, x0_30, y0_30,
  U^4*(V-1) + U^3*(3*V+2) - U^2*(V-1)^2 - U*V*(2*V+3) - V*(V-1)⟩
-- Paper: Theorem 2.58; its proof; Table A.58 — p. 16, lines 1867–1874; p. 16, lines 1875–1877; p.
--   125, lines 15715–15729.
--   Proves Theorem 2.58: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 42 (matches Table A.58) and 11 monomials (as in the proof).
/-- **Theorem 2.58.** -/
modular_identity theorem_2_58 : T2_58 bound 42 monomials 11

-- Paper: the definition of `x0_34` before Theorem 2.59 — p. 16, lines 1878–1906.
--   The eta quotient `x0_34` as defined in the paper (used in Theorem 2.59).
def x0_34 : GEQ := ⟨-2, [J 2 3, J 17 3, J 1 (-3), J 34 (-3)]⟩
-- Paper: the printed q-expansion of `x0_34` before Theorem 2.59 — p. 16, lines 1878–1906.
--   Checks the q-expansion printed in the paper for `x0_34` (guards against transcription errors).
example : x0_34.expansion 9 = [1, 3, 6, 13, 24, 42, 73, 120, 192] := by native_decide
-- Paper: the definition of `y0_34` before Theorem 2.59 — p. 16, lines 1878–1906.
--   The eta quotient `y0_34` as defined in the paper (used in Theorem 2.59).
def y0_34 : GEQ := ⟨-2, [J 1, J 2, J 17 (-1), J 34 (-1)]⟩
-- Paper: the printed q-expansion of `y0_34` before Theorem 2.59 — p. 16, lines 1878–1906.
--   Checks the q-expansion printed in the paper for `y0_34` (guards against transcription errors).
example : y0_34.expansion 7 = [1, -1, -2, 1, 0, 2, 1] := by native_decide

-- Paper: Theorem 2.59 (statement) — p. 16, lines 1907–1915.
--   The data of Theorem 2.59: the level of the group Γ₁(L) of Table A.59, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_59 : ModId := ⟨34, x0_34, y0_34,
  U^4*V^2 - 2*U^3*V*(V^2+10*V+17) + U^2*(V^4+4*V^3+4*V^2+68*V+289)
  - 2*U*V*(V^2+10*V+17) + V^2⟩
-- Paper: Theorem 2.59; its proof; Table A.59 — p. 16, lines 1907–1915; pp. 16–17, lines 1916–1920;
--   pp. 125–126, lines 15730–15744.
--   Proves Theorem 2.59: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 116 (matches Table A.59) and 13 monomials (as in the proof).
/-- **Theorem 2.59.** -/
modular_identity theorem_2_59 : T2_59 bound 116 monomials 13

-- Paper: the definition of `x0_39` before Theorem 2.60 — p. 17, lines 1921–1947.
--   The eta quotient `x0_39` as defined in the paper (used in Theorem 2.60).
def x0_39 : GEQ := ⟨-1, [J 3, J 13, J 1 (-1), J 39 (-1)]⟩
-- Paper: the printed q-expansion of `x0_39` before Theorem 2.60 — p. 17, lines 1921–1947.
--   Checks the q-expansion printed in the paper for `x0_39` (guards against transcription errors).
example : x0_39.expansion 9 = [1, 1, 2, 2, 4, 5, 7, 9, 13] := by native_decide
-- Paper: the definition of `y0_39` before Theorem 2.60 — p. 17, lines 1921–1947.
--   The eta quotient `y0_39` as defined in the paper (used in Theorem 2.60).
def y0_39 : GEQ := ⟨-3, [J 3 2, J 39 (-2)]⟩
-- Paper: the printed q-expansion of `y0_39` before Theorem 2.60 — p. 17, lines 1921–1947.
--   Checks the q-expansion printed in the paper for `y0_39` (guards against transcription errors).
example : y0_39.expansion 7 = [1, 0, 0, -2, 0, 0, -1] := by native_decide

-- Paper: Theorem 2.60 (statement) — p. 17, lines 1948–1955.
--   The data of Theorem 2.60: the level of the group Γ₁(L) of Table A.60, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_60 : ModId := ⟨39, x0_39, y0_39, U^4*V + U^3*(-3*V-13) - 3*U^2*V - U*V*(V+3) + V⟩
-- Paper: Theorem 2.60; its proof; Table A.60 — p. 17, lines 1948–1955; p. 17, lines 1956–1958; p.
--   126, lines 15745–15764.
--   Proves Theorem 2.60: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 89 (matches Table A.60) and 7 monomials (as in the proof).
/-- **Theorem 2.60.** -/
modular_identity theorem_2_60 : T2_60 bound 89 monomials 7

-- Paper: the definition of `x0_40` before Theorem 2.61 — p. 17, lines 1959–1994.
--   The eta quotient `x0_40` as defined in the paper (used in Theorem 2.61).
def x0_40 : GEQ := ⟨-1, [J 2, J 8 2, J 20 3, J 4 (-3), J 10 (-1), J 40 (-2)]⟩
-- Paper: the printed q-expansion of `x0_40` before Theorem 2.61 — p. 17, lines 1959–1994.
--   Checks the q-expansion printed in the paper for `x0_40` (guards against transcription errors).
example : x0_40.expansion 9 = [1, 0, -1, 0, 2, 0, -3, 0, 4] := by native_decide
-- Paper: the definition of `y0_40` before Theorem 2.61 — p. 17, lines 1959–1994.
--   The eta quotient `y0_40` as defined in the paper (used in Theorem 2.61).
def y0_40 : GEQ := ⟨-4, [J 8 4, J 20 2, J 4 (-2), J 40 (-4)]⟩
-- Paper: the printed q-expansion of `y0_40` before Theorem 2.61 — p. 17, lines 1959–1994.
--   Checks the q-expansion printed in the paper for `y0_40` (guards against transcription errors).
example : y0_40.expansion 9 = [1, 0, 0, 0, 2, 0, 0, 0, 1] := by native_decide

-- Paper: Theorem 2.61 (statement) — p. 17, lines 1995–2000.
--   The data of Theorem 2.61: the level of the group Γ₁(L) of Table A.61, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_61 : ModId := ⟨40, x0_40, y0_40, U^4*(V-5) + 4*U^2*V - V*(V-1)⟩
-- Paper: Theorem 2.61; its proof; Table A.61 — p. 17, lines 1995–2000; p. 17, lines 2001–2003; p.
--   126, lines 15765–15784.
--   Proves Theorem 2.61: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 56 (matches Table A.61) and 5 monomials (as in the proof).
/-- **Theorem 2.61.** -/
modular_identity theorem_2_61 : T2_61 bound 56 monomials 5

-- Paper: the definition of `x0_42` before Theorem 2.62 — p. 17, lines 2004–2040.
--   The eta quotient `x0_42` as defined in the paper (used in Theorem 2.62).
def x0_42 : GEQ := ⟨-2, [J 1, J 6 3, J 14, J 21 3, J 2 (-1), J 3 (-3), J 7 (-1), J 42 (-3)]⟩
-- Paper: the printed q-expansion of `x0_42` before Theorem 2.62 — p. 17, lines 2004–2040.
--   Checks the q-expansion printed in the paper for `x0_42` (guards against transcription errors).
example : x0_42.expansion 9 = [1, -1, 0, 2, -2, -1, 4, -3, -2] := by native_decide
-- Paper: the definition of `y0_42` before Theorem 2.62 — p. 17, lines 2004–2040.
--   The eta quotient `y0_42` as defined in the paper (used in Theorem 2.62).
def y0_42 : GEQ := ⟨-2, [J 2 2, J 3, J 14 2, J 21, J 1 (-1), J 6 (-2), J 7 (-1), J 42 (-2)]⟩
-- Paper: the printed q-expansion of `y0_42` before Theorem 2.62 — p. 17, lines 2004–2040.
--   Checks the q-expansion printed in the paper for `y0_42` (guards against transcription errors).
example : y0_42.expansion 9 = [1, 1, 0, 0, -1, 0, 1, 2, 1] := by native_decide

-- Paper: Theorem 2.62 (statement) — p. 17, lines 2041–2049.
--   The data of Theorem 2.62: the level of the group Γ₁(L) of Table A.62, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_62 : ModId := ⟨42, x0_42, y0_42,
  U^4*(V+1)^2 - 2*U^3*(V^3+3*V^2+2*V+2) + U^2*(V^4+V^2+6) + 2*U*(V^3-3*V^2+2*V-2) + (V-1)^2⟩
-- Paper: Theorem 2.62; its proof; Table A.62 — p. 17, lines 2041–2049; p. 17, lines 2050–2052; pp.
--   126–127, lines 15785–15806.
--   Proves Theorem 2.62: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 132 (matches Table A.62) and 17 monomials (as in the proof).
/-- **Theorem 2.62.** -/
modular_identity theorem_2_62 : T2_62 bound 132 monomials 17

-- Paper: the definition of `x0_45` before Theorem 2.63 — p. 17, lines 2053–2082.
--   The eta quotient `x0_45` as defined in the paper (used in Theorem 2.63).
def x0_45 : GEQ := ⟨-4, [J 9 3, J 15, J 3 (-1), J 45 (-3)]⟩
-- Paper: the printed q-expansion of `x0_45` before Theorem 2.63 — p. 17, lines 2053–2082.
--   Checks the q-expansion printed in the paper for `x0_45` (guards against transcription errors).
example : x0_45.expansion 7 = [1, 0, 0, 1, 0, 0, 2] := by native_decide
-- Paper: the definition of `y0_45` before Theorem 2.63 — p. 17, lines 2053–2082.
--   The eta quotient `y0_45` as defined in the paper (used in Theorem 2.63).
def y0_45 : GEQ := ⟨-1, [J 1, J 9 2, J 15, J 3 (-1), J 5 (-2), J 45 (-1)]⟩
-- Paper: the printed q-expansion of `y0_45` before Theorem 2.63 — p. 17, lines 2053–2082.
--   Checks the q-expansion printed in the paper for `y0_45` (guards against transcription errors).
example : y0_45.expansion 9 = [1, -1, -1, 1, -1, 2, 0, -3, 1] := by native_decide

-- Paper: Theorem 2.63 (statement) — pp. 17–18, lines 2083–2095.
--   The data of Theorem 2.63: the level of the group Γ₁(L) of Table A.63, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_63 : ModId := ⟨45, x0_45, y0_45,
  U^4 + U^3*(-V^4-4*V^3-10*V^2-9*V-5) - U^2*V^2*(3*V^2+5*V+4) - U*V^3*(3*V-8) - V^4⟩
-- Paper: Theorem 2.63; its proof; Table A.63 — pp. 17–18, lines 2083–2095; p. 18, lines 2096–2098;
--   pp. 127–128, lines 15807–15836.
--   Proves Theorem 2.63: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 176 (matches Table A.63) and 12 monomials (as in the proof).
/-- **Theorem 2.63.** -/
modular_identity theorem_2_63 : T2_63 bound 176 monomials 12

-- Paper: the definition of `x0_48` before Theorem 2.64 — p. 18, lines 2099–2126.
--   The eta quotient `x0_48` as defined in the paper (used in Theorem 2.64).
def x0_48 : GEQ := ⟨-1, [J 4, J 16 2, J 24 3, J 8 (-3), J 12 (-1), J 48 (-2)]⟩
-- Paper: the printed q-expansion of `x0_48` before Theorem 2.64 — p. 18, lines 2099–2126.
--   Checks the q-expansion printed in the paper for `x0_48` (guards against transcription errors).
example : x0_48.expansion 9 = [1, 0, 0, 0, -1, 0, 0, 0, 2] := by native_decide
-- Paper: the definition of `y0_48` before Theorem 2.64 — p. 18, lines 2099–2126.
--   The eta quotient `y0_48` as defined in the paper (used in Theorem 2.64).
def y0_48 : GEQ := ⟨-4, [J 16 4, J 24 2, J 8 (-2), J 48 (-4)]⟩
-- Paper: the printed q-expansion of `y0_48` before Theorem 2.64 — p. 18, lines 2099–2126.
--   Checks the q-expansion printed in the paper for `y0_48` (guards against transcription errors).
example : y0_48.expansion 9 = [1, 0, 0, 0, 0, 0, 0, 0, 2] := by native_decide

-- Paper: Theorem 2.64 (statement) — p. 18, lines 2127–2130.
--   The data of Theorem 2.64: the level of the group Γ₁(L) of Table A.64, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_64 : ModId := ⟨48, x0_48, y0_48, U^4*(V+3) - V*(V-1)⟩
-- Paper: Theorem 2.64; its proof; Table A.64 — p. 18, lines 2127–2130; p. 18, lines 2131–2136; p.
--   128, lines 15837–15861.
--   Proves Theorem 2.64: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 56 (matches Table A.64) and 4 monomials (as in the proof).
/-- **Theorem 2.64.** -/
modular_identity theorem_2_64 : T2_64 bound 56 monomials 4

end APT.Sec2
