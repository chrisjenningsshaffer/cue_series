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

-- Paper: the definition of `t7` before Theorem 2.1 — p. 1, lines 23–42.
--   The eta quotient `t7` as defined in the paper (used in Theorem 2.1).
/-- `t = q⁻¹ (q²,q⁵;q⁷)²(q³,q⁴;q⁷)/(q,q⁶;q⁷)³`, the Hauptmodul of Γ₁(7) (Duke's `h`). -/
def t7 : GEQ := ⟨-1, [br 7 2 2, br 7 3 1, br 7 1 (-3)]⟩
-- Paper: the printed q-expansion of `t7` before Theorem 2.1 — p. 1, lines 23–42.
--   Checks the q-expansion printed in the paper for `t7` (guards against transcription errors).
example : t7.expansion 9 = [1, 3, 4, 3, 0, -5, -7, -2, 8] := by native_decide

-- Paper: Theorem 2.1 (statement) — p. 1, lines 43–49.
--   The data of Theorem 2.1: the level of the group Γ₁(L) of Table A.1, the functions u and v, and
--   the polynomial P exactly as printed.
def T2_1 : ModId := ⟨14, t7, t7.dilate 2,
  U^3*(V-1)^2 + U^2*(-6*V^2+6*V-1) - U*V*(V^2-6*V+3) - V⟩
-- Paper: Theorem 2.1; its proof; Table A.1 — p. 1, lines 43–49; p. 1, lines 50–57; p. 104, lines
--   14718–14730.
--   Proves Theorem 2.1: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 5 (matches Table A.1) and 10 monomials (as in the proof).
/-- **Theorem 2.1.** `u = t(τ)`, `v = t(2τ)`. -/
modular_identity theorem_2_1 : T2_1 bound 5 monomials 10

-- Paper: Theorem 2.2 (statement) — p. 1, lines 58–68.
--   The data of Theorem 2.2: the level of the group Γ₁(L) of Table A.2, the functions u and v, and
--   the polynomial P exactly as printed.
def T2_2 : ModId := ⟨21, t7, t7.dilate 3,
  U^4*V^3 + U^3*(-10*V^3+6*V+1) + 3*U^2*V^2*(8*V-7) - U*V*(V^3+12*V^2-18*V+6) + V*(V-1)^3⟩
-- Paper: Theorem 2.2; its proof; Table A.2 — p. 1, lines 58–68; p. 1, lines 69–75; p. 104, lines
--   14731–14748.
--   Proves Theorem 2.2: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 33 (matches Table A.2) and 14 monomials (as in the proof).
/-- **Theorem 2.2.** `u = t(τ)`, `v = t(3τ)`. -/
modular_identity theorem_2_2 : T2_2 bound 33 monomials 14

-- Paper: Theorem 2.3 (statement) — pp. 1–2, lines 76–96.
--   The data of Theorem 2.3: the level of the group Γ₁(L) of Table A.3, the functions u and v, and
--   the polynomial P exactly as printed.
def T2_3 : ModId := ⟨35, t7, t7.dilate 5,
  U^6*(V-1)^5 + U^5*(-15*V^5+110*V^4-185*V^3+115*V^2-25*V+1)
  + 5*U^4*V*(14*V^4-132*V^3+201*V^2-83*V-1) - 5*U^3*V*(21*V^4-187*V^3+269*V^2-96*V-9)
  + 5*U^2*V*(7*V^4-62*V^3+82*V^2-27*V-2) - U*V*(V^5-15*V^4+70*V^3-105*V^2+35*V+9) - V⟩
-- Paper: Theorem 2.3; its proof; Table A.3 — pp. 1–2, lines 76–96; p. 2, lines 97–105; pp.
--   104–105, lines 14749–14775.
--   Proves Theorem 2.3: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 197 (matches Table A.3) and 34 monomials (as in the proof).
/-- **Theorem 2.3.** `u = t(τ)`, `v = t(5τ)`. -/
modular_identity theorem_2_3 : T2_3 bound 197 monomials 34

/-! ### 2.2 Level 9 -/

-- Paper: the definition of `t9` before Theorem 2.4 — p. 2, lines 106–123.
--   The eta quotient `t9` as defined in the paper (used in Theorem 2.4).
def t9 : GEQ := ⟨-1, [br 9 2, br 9 4, br 9 1 (-2)]⟩
-- Paper: the printed q-expansion of `t9` before Theorem 2.4 — p. 2, lines 106–123.
--   Checks the q-expansion printed in the paper for `t9` (guards against transcription errors).
example : t9.expansion 9 = [1, 2, 2, 2, 1, -1, -2, -3, -2] := by native_decide

-- Paper: Theorem 2.4 (statement) — p. 2, lines 124–130.
--   The data of Theorem 2.4: the level of the group Γ₁(L) of Table A.4, the functions u and v, and
--   the polynomial P exactly as printed.
def T2_4 : ModId := ⟨18, t9, t9.dilate 2,
  U^3*(V-1)^2 - U^2*(2*V-1)^2 - U*V*(V^2-4*V+1) - V⟩
-- Paper: Theorem 2.4; its proof; Table A.4 — p. 2, lines 124–130; p. 2, lines 131–133; p. 105,
--   lines 14776–14785.
--   Proves Theorem 2.4: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 5 (matches Table A.4) and 10 monomials (as in the proof).
/-- **Theorem 2.4.** -/
modular_identity theorem_2_4 : T2_4 bound 5 monomials 10

-- Paper: Theorem 2.5 (statement) — p. 2, lines 134–140.
--   The data of Theorem 2.5: the level of the group Γ₁(L) of Table A.5, the functions u and v, and
--   the polynomial P exactly as printed.
def T2_5 : ModId := ⟨27, t9, t9.dilate 3,
  U^3*(V^2-V+1) - 3*U^2*V*(2*V-1) + 3*U*V*(2*V-1) - V*(V^2-V+1)⟩
-- Paper: Theorem 2.5; its proof; Table A.5 — p. 2, lines 134–140; p. 2, lines 141–143; p. 105,
--   lines 14786–14800.
--   Proves Theorem 2.5: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 27 (matches Table A.5) and 10 monomials (as in the proof).
/-- **Theorem 2.5.** -/
modular_identity theorem_2_5 : T2_5 bound 27 monomials 10

-- Paper: Theorem 2.6 (statement) — p. 2, lines 144–161.
--   The data of Theorem 2.6: the level of the group Γ₁(L) of Table A.6, the functions u and v, and
--   the polynomial P exactly as printed.
def T2_6 : ModId := ⟨45, t9, t9.dilate 5,
  U^6*V^5 + U^5*(-11*V^5+10*V^4-10*V^3+5*V+1) + 5*U^4*V*(8*V^4-15*V^3+16*V^2-5*V-2)
  - 10*U^3*V*(6*V^4-12*V^3+11*V^2-3*V-1) + 5*U^2*V^2*(9*V^3-17*V^2+14*V-5)
  - U*V*(V^5+10*V^4-20*V^3+20*V^2-15*V+5) + V*(V-1)^5⟩
-- Paper: Theorem 2.6; its proof; Table A.6 — p. 2, lines 144–161; p. 2, lines 162–171; pp.
--   105–106, lines 14801–14832.
--   Proves Theorem 2.6: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 197 (matches Table A.6) and 32 monomials (as in the proof).
/-- **Theorem 2.6.** -/
modular_identity theorem_2_6 : T2_6 bound 197 monomials 32

/-! ### 2.3 Level 11 -/

-- Paper: the definition of `t11` before Theorem 2.7 — p. 2, lines 172–185.
--   The eta quotient `t11` as defined in the paper (used in Theorem 2.7).
def t11 : GEQ := ⟨-1, [br 11 2, br 11 3, br 11 1 (-2)]⟩
-- Paper: the printed q-expansion of `t11` before Theorem 2.7 — p. 2, lines 172–185.
--   Checks the q-expansion printed in the paper for `t11` (guards against transcription errors).
example : t11.expansion 9 = [1, 2, 2, 1, 0, 0, 0, 0, -1] := by native_decide

-- Paper: Theorem 2.7 (statement) — p. 2, lines 186–205.
--   The data of Theorem 2.7: the level of the group Γ₁(L) of Table A.7, the functions u and v, and
--   the polynomial P exactly as printed.
def T2_7 : ModId := ⟨22, t11, t11.dilate 2,
  U^6*V^2 - U^5*(V+1)*(V^3-V^2+3*V-1) + U^4*(4*V^4+2*V^3-5*V^2+6*V-1)
  + 2*U^3*V*(V^3-6*V^2+5*V-2) + U^2*V^2*(V-2)*(4*V^2-7*V+2)
  + U*V^2*(V-1)*(V^3-5*V^2+5*V+1) + V^2*(V-1)^2⟩
-- Paper: Theorem 2.7; its proof; Table A.7 — p. 2, lines 186–205; pp. 2–3, lines 206–211; p. 106,
--   lines 14833–14845.
--   Proves Theorem 2.7: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 33 (matches Table A.7) and 26 monomials (as in the proof).
/-- **Theorem 2.7.** -/
modular_identity theorem_2_7 : T2_7 bound 33 monomials 26

/-! ### 2.4 Level 13, Γ_H(13) with H = {±1, ±5} -/

-- Paper: the definition of `t13` before Theorem 2.8 — p. 3, lines 212–225.
--   The eta quotient `t13` as defined in the paper (used in Theorem 2.8).
def t13 : GEQ := ⟨-1, [br 13 4, br 13 6, br 13 1 (-1), br 13 5 (-1)]⟩
-- Paper: the printed q-expansion of `t13` before Theorem 2.8 — p. 3, lines 212–225.
--   Checks the q-expansion printed in the paper for `t13` (guards against transcription errors).
example : t13.expansion 8 = [1, 1, 1, 1, 0, 1, 0, -1] := by native_decide

-- Paper: Theorem 2.8 (statement) — p. 3, lines 226–232.
--   The data of Theorem 2.8: the level of the group Γ₁(L) of Table A.8, the functions u and v, and
--   the polynomial P exactly as printed.
def T2_8 : ModId := ⟨26, t13, t13.dilate 2,
  U^3*(V-1)^2 + U^2*(-2*V^2+2*V-1) - U*V*(V^2-2*V-1) - V⟩
-- Paper: Theorem 2.8; its proof; Table A.8 — p. 3, lines 226–232; p. 3, lines 233–237; pp.
--   106–107, lines 14846–14864.
--   Proves Theorem 2.8: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 17 (matches Table A.8) and 10 monomials (as in the proof).
/-- **Theorem 2.8.** -/
modular_identity theorem_2_8 : T2_8 bound 17 monomials 10

/-! ### 2.5 Triple covers of X₀(7), X₀(9), X₀(13) -/

-- Paper: the definition of `x7` before Theorem 2.9 — p. 3, lines 272–273.
--   The eta quotient `x7` as defined in the paper (used in Theorem 2.9).
def x7 : GEQ := ⟨1, [J 7 4, J 1 (-4)]⟩
-- Paper: the printed q-expansion of `x7` before Theorem 2.9 — p. 3, lines 272–273.
--   Checks the q-expansion printed in the paper for `x7` (guards against transcription errors).
example : x7.expansion 9 = [1, 4, 14, 40, 105, 252, 574, 1236, 2564] := by native_decide
-- Paper: the definition of `x9` before Theorem 2.10 — p. 3, lines 274–282.
--   The eta quotient `x9` as defined in the paper (used in Theorem 2.10).
def x9 : GEQ := ⟨1, [J 9 3, J 1 (-3)]⟩
-- Paper: the printed q-expansion of `x9` before Theorem 2.10 — p. 3, lines 274–282.
--   Checks the q-expansion printed in the paper for `x9` (guards against transcription errors).
example : x9.expansion 9 = [1, 3, 9, 22, 51, 108, 221, 429, 810] := by native_decide
-- Paper: the definition of `x13` before Theorem 2.11 — p. 3, lines 283–291.
--   The eta quotient `x13` as defined in the paper (used in Theorem 2.11).
def x13 : GEQ := ⟨1, [J 13 2, J 1 (-2)]⟩
-- Paper: the printed q-expansion of `x13` before Theorem 2.11 — p. 3, lines 283–291.
--   Checks the q-expansion printed in the paper for `x13` (guards against transcription errors).
example : x13.expansion 9 = [1, 2, 5, 10, 20, 36, 65, 110, 185] := by native_decide

-- Paper: Theorem 2.9 (statement) — p. 3, lines 274–279.
--   The data of Theorem 2.9: the level of the group Γ₁(L) of Table A.9, the functions u and v, and
--   the polynomial P exactly as printed.
/-- `x₇ = t(t-1)/(t³ - 8t² + 5t + 1)`, cleared of denominators, with `U = t`, `V = x₇`. -/
def T2_9 : ModId := ⟨7, t7, x7, V*(U^3-8*U^2+5*U+1) - U*(U-1)⟩
-- Paper: Theorem 2.9; its proof; Table A.9 — p. 3, lines 274–279; p. 3, lines 280–282; p. 107,
--   lines 14865–14874.
--   Proves Theorem 2.9: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 2 (matches Table A.9) and 6 monomials (as in the proof).
/-- **Theorem 2.9.** -/
modular_identity theorem_2_9 : T2_9 bound 2 monomials 6

-- Paper: Theorem 2.10 (statement) — p. 3, lines 283–288.
--   The data of Theorem 2.10: the level of the group Γ₁(L) of Table A.10, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_10 : ModId := ⟨9, t9, x9, V*(U^3-6*U^2+3*U+1) - U*(U-1)⟩
-- Paper: Theorem 2.10; its proof; Table A.10 — p. 3, lines 283–288; p. 3, lines 289–291; p. 107,
--   lines 14875–14884.
--   Proves Theorem 2.10: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 2 (matches Table A.10) and 6 monomials (as in the proof).
/-- **Theorem 2.10.** -/
modular_identity theorem_2_10 : T2_10 bound 2 monomials 6

-- Paper: Theorem 2.11 (statement) — p. 3, lines 292–297.
--   The data of Theorem 2.11: the level of the group Γ₁(L) of Table A.11, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_11 : ModId := ⟨13, t13, x13, V*(U^3-4*U^2+U+1) - U*(U-1)⟩
-- Paper: Theorem 2.11; its proof; Table A.11 — p. 3, lines 292–297; pp. 3–4, lines 298–318; p.
--   107, lines 14885–14894.
--   Proves Theorem 2.11: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 6 (matches Table A.11) and 6 monomials (as in the proof).
/-- **Theorem 2.11.** -/
modular_identity theorem_2_11 : T2_11 bound 6 monomials 6

/-! ### 2.6 Groups strictly between Γ₁(N) and Γ₀(N) -/

-- Paper: Theorem 2.12 (statement) — p. 4, lines 341–349.
--   The data of Theorem 2.12: the level of the group Γ₁(L) of Table A.12, the functions u and v,
--   and the polynomial P exactly as printed.
/-- **Theorem 2.12** (Γ_H(13), H = {±1,±5}, degree 3). -/
def T2_12 : ModId := ⟨39, t13, t13.dilate 3,
  U^4*(V-1)^3 + U^3*(-3*V^3+9*V^2-6*V+1) - 3*U^2*V*(2*V-1) - U*V*(V^3-3*V^2-1) - V⟩
-- Paper: Theorem 2.12; its proof; Table A.12 — p. 4, lines 341–349; p. 4, lines 350–353; pp.
--   107–108, lines 14895–14916.
--   Proves Theorem 2.12: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 79 (matches Table A.12) and 14 monomials (as in the proof).
modular_identity theorem_2_12 : T2_12 bound 79 monomials 14

-- Paper: the definition of `t13b` before Theorem 2.13 — p. 4, lines 354–370.
--   The eta quotient `t13b` as defined in the paper (used in Theorem 2.13).
/-- Γ_H(13), H = {±1, ±3, ±4}: `t = 1/R` with Cooper–Ye's `R`. -/
def t13b : GEQ := ⟨-1, [br 13 2, br 13 5, br 13 6, br 13 1 (-1), br 13 3 (-1), br 13 4 (-1)]⟩
-- Paper: the printed q-expansion of `t13b` before Theorem 2.13 — p. 4, lines 354–370.
--   Checks the q-expansion printed in the paper for `t13b` (guards against transcription errors).
example : t13b.expansion 9 = [1, 1, 0, 1, 2, 0, -1, 0, -1] := by native_decide

-- Paper: Theorem 2.13 (statement) — p. 4, lines 371–377.
--   The data of Theorem 2.13: the level of the group Γ₁(L) of Table A.13, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_13 : ModId := ⟨26, t13b, t13b.dilate 2,
  U^3*V^2 + U^2*(-2*V^2-2*V-1) - U*V*(V^2-2*V+2) - V⟩
-- Paper: Theorem 2.13; its proof; Table A.13 — p. 4, lines 371–377; p. 4, lines 378–380; p. 108,
--   lines 14917–14931.
--   Proves Theorem 2.13: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 23 (matches Table A.13) and 8 monomials (as in the proof).
/-- **Theorem 2.13.** -/
modular_identity theorem_2_13 : T2_13 bound 23 monomials 8

-- Paper: Theorem 2.14 (statement) — p. 4, lines 381–387.
--   The data of Theorem 2.14: the level of the group Γ₁(L) of Table A.14, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_14 : ModId := ⟨39, t13b, t13b.dilate 3,
  U^4 - U^3*V*(V^2-3*V+3) + 3*U^2*V*(V^2-V-1) - U*V*(3*V^2+3*V+1) + V^4⟩
-- Paper: Theorem 2.14; its proof; Table A.14 — p. 4, lines 381–387; pp. 4–5, lines 388–395; pp.
--   108–109, lines 14932–14951.
--   Proves Theorem 2.14: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 84 (matches Table A.14) and 11 monomials (as in the proof).
/-- **Theorem 2.14.** -/
modular_identity theorem_2_14 : T2_14 bound 84 monomials 11

-- Paper: the definition of `t17` before Theorem 2.15 — p. 5, lines 396–422.
--   The eta quotient `t17` as defined in the paper (used in Theorem 2.15).
/-- Γ_H(17), H = {±1, ±4} -/
def t17 : GEQ := ⟨-1, [br 17 2, br 17 8, br 17 1 (-1), br 17 4 (-1)]⟩
-- Paper: the printed q-expansion of `t17` before Theorem 2.15 — p. 5, lines 396–422.
--   Checks the q-expansion printed in the paper for `t17` (guards against transcription errors).
example : t17.expansion 6 = [1, 1, 0, 0, 1, 1] := by native_decide
-- Paper: the definition of `y17` before Theorem 2.15 — p. 5, lines 396–422.
--   The eta quotient `y17` as defined in the paper (used in Theorem 2.15).
def y17 : GEQ := ⟨-1, [br 17 6, br 17 7, br 17 2 (-1), br 17 8 (-1)]⟩
-- Paper: the printed q-expansion of `y17` before Theorem 2.15 — p. 5, lines 396–422.
--   Checks the q-expansion printed in the paper for `y17` (guards against transcription errors).
example : y17.expansion 9 = [1, 0, 1, 0, 1, 0, 0, -1, 1] := by native_decide

-- Paper: Theorem 2.15 (statement) — p. 5, lines 423–426.
--   The data of Theorem 2.15: the level of the group Γ₁(L) of Table A.15, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_15 : ModId := ⟨17, t17, y17, U^2*V - U*V*(V+1) + V + 1⟩
-- Paper: Theorem 2.15; its proof; Table A.15 — p. 5, lines 423–426; p. 5, lines 427–429; p. 109,
--   lines 14952–14961.
--   Proves Theorem 2.15: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 5 (matches Table A.15) and 5 monomials (as in the proof).
/-- **Theorem 2.15.** -/
modular_identity theorem_2_15 : T2_15 bound 5 monomials 5

-- Paper: Theorem 2.16 (statement) — p. 5, lines 430–450.
--   The data of Theorem 2.16: the level of the group Γ₁(L) of Table A.16, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_16 : ModId := ⟨34, t17, t17.dilate 2,
  U^6*V^4 - 2*U^5*V^3*(V+1) + U^4*(2*V^4+2*V^3-2*V^2-2*V-1)
  - 2*U^3*V*(V^4-V^3+4*V^2+V+1) - U^2*V^2*(V^4-2*V^3+2*V^2+2*V-2) - 2*U*V^2*(V-1) + V^2⟩
-- Paper: Theorem 2.16; its proof; Table A.16 — p. 5, lines 430–450; p. 5, lines 451–454; p. 109,
--   lines 14962–14974.
--   Proves Theorem 2.16: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 66 (matches Table A.16) and 21 monomials (as in the proof).
/-- **Theorem 2.16.** -/
modular_identity theorem_2_16 : T2_16 bound 66 monomials 21

-- Paper: the definition of `t17b` before Theorem 2.17 — p. 5, lines 455–472.
--   The eta quotient `t17b` as defined in the paper (used in Theorem 2.17).
/-- Γ_H(17), H = {±1, ±2, ±4, ±8} -/
def t17b : GEQ := ⟨-2, [br 17 3, br 17 5, br 17 6, br 17 7,
  br 17 1 (-1), br 17 2 (-1), br 17 4 (-1), br 17 8 (-1)]⟩
-- Paper: the printed q-expansion of `t17b` before Theorem 2.17 — p. 5, lines 455–472.
--   Checks the q-expansion printed in the paper for `t17b` (guards against transcription errors).
example : t17b.expansion 9 = [1, 1, 2, 1, 3, 1, 2, -2, 2] := by native_decide

-- Paper: Theorem 2.17 (statement) — p. 5, lines 473–489.
--   The data of Theorem 2.17: the level of the group Γ₁(L) of Table A.17, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_17 : ModId := ⟨34, t17b, t17b.dilate 2,
  U^6 - 2*U^5*V*(V-1) + U^4*V*(V^3-6*V^2+14*V+2) - 2*U^3*V^2*(3*V^2-14*V-3)
  - U^2*V^2*(2*V^3-14*V^2-6*V-1) + 2*U*V^4*(V+1) + V^6⟩
-- Paper: Theorem 2.17; its proof; Table A.17 — p. 5, lines 473–489; p. 5, lines 490–493; p. 109,
--   lines 14975–14987.
--   Proves Theorem 2.17: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 72 (matches Table A.17) and 17 monomials (as in the proof).
/-- **Theorem 2.17.** -/
modular_identity theorem_2_17 : T2_17 bound 72 monomials 17

-- Paper: the definition of `t19` before Theorem 2.18 — p. 5, lines 494–523.
--   The eta quotient `t19` as defined in the paper (used in Theorem 2.18).
/-- Γ_H(19), H = {±1, ±7, ±8} -/
def t19 : GEQ := ⟨-1, [br 19 1, br 19 7, br 19 8, br 19 2 (-1), br 19 3 (-1), br 19 5 (-1)]⟩
-- Paper: the printed q-expansion of `t19` before Theorem 2.18 — p. 5, lines 494–523.
--   Checks the q-expansion printed in the paper for `t19` (guards against transcription errors).
example : t19.expansion 9 = [1, -1, 1, 0, 0, 1, 0, -1, 1] := by native_decide
-- Paper: the definition of `y19` before Theorem 2.18 — p. 5, lines 494–523.
--   The eta quotient `y19` as defined in the paper (used in Theorem 2.18).
def y19 : GEQ := ⟨-1, [br 19 4, br 19 6, br 19 9, br 19 1 (-1), br 19 7 (-1), br 19 8 (-1)]⟩
-- Paper: the printed q-expansion of `y19` before Theorem 2.18 — p. 5, lines 494–523.
--   Checks the q-expansion printed in the paper for `y19` (guards against transcription errors).
example : y19.expansion 9 = [1, 1, 1, 1, 0, 0, -1, 0, 1] := by native_decide

-- Paper: Theorem 2.18 (statement) — pp. 5–6, lines 524–529.
--   The data of Theorem 2.18: the level of the group Γ₁(L) of Table A.18, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_18 : ModId := ⟨19, t19, y19, U^2*V - U*V*(V-2) + 1⟩
-- Paper: Theorem 2.18; its proof; Table A.18 — pp. 5–6, lines 524–529; p. 6, lines 530–532; pp.
--   109–110, lines 14988–15001.
--   Proves Theorem 2.18: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 6 (matches Table A.18) and 4 monomials (as in the proof).
/-- **Theorem 2.18.** -/
modular_identity theorem_2_18 : T2_18 bound 6 monomials 4

-- Paper: Theorem 2.19 (statement) — p. 6, lines 533–549.
--   The data of Theorem 2.19: the level of the group Γ₁(L) of Table A.19, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_19 : ModId := ⟨38, t19, t19.dilate 2,
  U^6*V^2 + U^5*V*(V^3+2*V^2+4*V-2) + U^4*(4*V^4+6*V^3-2*V^2-4*V+1)
  + 2*U^3*V*(V+2)*(V^2-3*V+1) - U^2*V*(3*V^3+10*V^2-8*V+2)
  - U*V^2*(V^4+4*V^3+2*V^2+4) + V^2⟩
-- Paper: Theorem 2.19; its proof; Table A.19 — p. 6, lines 533–549; p. 6, lines 550–553; p. 110,
--   lines 15002–15019.
--   Proves Theorem 2.19: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 113 (matches Table A.19) and 23 monomials (as in the proof).
/-- **Theorem 2.19.** -/
modular_identity theorem_2_19 : T2_19 bound 113 monomials 23

-- Paper: the definition of `t21` before Theorem 2.20 — p. 6, lines 554–567.
--   The eta quotient `t21` as defined in the paper (used in Theorem 2.20).
/-- Γ_H(21), H = {±1, ±4, ±5} -/
def t21 : GEQ := ⟨-2, [br 21 2, br 21 8, br 21 10, br 21 1 (-1), br 21 4 (-1), br 21 5 (-1)]⟩
-- Paper: the printed q-expansion of `t21` before Theorem 2.20 — p. 6, lines 554–567.
--   Checks the q-expansion printed in the paper for `t21` (guards against transcription errors).
example : t21.expansion 7 = [1, 1, 0, 0, 1, 2, 1] := by native_decide

-- Paper: Theorem 2.20 (statement) — p. 6, lines 568–586.
--   The data of Theorem 2.20: the level of the group Γ₁(L) of Table A.20, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_20 : ModId := ⟨42, t21, t21.dilate 2,
  U^6*V^4 + 2*U^5*V^2*(V^2-3*V-1) + U^4*(-2*V^5-2*V^4-18*V^3-2*V^2+2*V+1)
  - 2*U^3*V*(3*V^4+9*V^3+22*V^2+9*V+3) + U^2*V*(V^5+2*V^4-2*V^3-18*V^2-2*V-2)
  - 2*U*V^2*(V^2+3*V-1) + V^2⟩
-- Paper: Theorem 2.20; its proof; Table A.20 — p. 6, lines 568–586; p. 6, lines 587–590; pp.
--   110–111, lines 15020–15039.
--   Proves Theorem 2.20: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 92 (matches Table A.20) and 25 monomials (as in the proof).
/-- **Theorem 2.20.** -/
modular_identity theorem_2_20 : T2_20 bound 92 monomials 25

/-! ### 2.7 Groups of genus 2 -/

-- Paper: the definition of `x1_13` before Theorem 2.21 — p. 6, lines 595–619.
--   The eta quotient `x1_13` as defined in the paper (used in Theorem 2.21).
/-- Γ₁(13) -/
def x1_13 : GEQ := ⟨-1, [br 13 4, br 13 6, br 13 2 (-1), br 13 3 (-1)]⟩
-- Paper: the printed q-expansion of `x1_13` before Theorem 2.21 — p. 6, lines 595–619.
--   Checks the q-expansion printed in the paper for `x1_13` (guards against transcription errors).
example : x1_13.expansion 8 = [1, 0, 1, 1, 0, 1, 0, -1] := by native_decide
-- Paper: the definition of `y1_13` before Theorem 2.21 — p. 6, lines 595–619.
--   The eta quotient `y1_13` as defined in the paper (used in Theorem 2.21).
def y1_13 : GEQ := ⟨-1, [br 13 5 2, br 13 1 (-1), br 13 6 (-1)]⟩
-- Paper: the printed q-expansion of `y1_13` before Theorem 2.21 — p. 6, lines 595–619.
--   Checks the q-expansion printed in the paper for `y1_13` (guards against transcription errors).
example : y1_13.expansion 9 = [1, 1, 1, 1, 1, -1, 0, 1, -1] := by native_decide

-- Paper: Theorem 2.21 (statement) — p. 6, lines 620–626.
--   The data of Theorem 2.21: the level of the group Γ₁(L) of Table A.21, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_21 : ModId := ⟨13, x1_13, y1_13, U^3*V - U^2*V*(V-2) + U*(-V^2+V-1) + V⟩
-- Paper: Theorem 2.21; its proof; Table A.21 — p. 6, lines 620–626; pp. 6–7, lines 627–631; p.
--   111, lines 15040–15049.
--   Proves Theorem 2.21: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 3 (matches Table A.21) and 7 monomials (as in the proof).
/-- **Theorem 2.21.** -/
modular_identity theorem_2_21 : T2_21 bound 3 monomials 7

-- Paper: the definition of `x1_16` before Theorem 2.22 — p. 7, lines 632–654.
--   The eta quotient `x1_16` as defined in the paper (used in Theorem 2.22).
/-- Γ₁(16) -/
def x1_16 : GEQ := ⟨-1, [br 16 6, br 16 2 (-1)]⟩
-- Paper: the printed q-expansion of `x1_16` before Theorem 2.22 — p. 7, lines 632–654.
--   Checks the q-expansion printed in the paper for `x1_16` (guards against transcription errors).
example : x1_16.expansion 5 = [1, 0, 1, 0, 1] := by native_decide
-- Paper: the definition of `y1_16` before Theorem 2.22 — p. 7, lines 632–654.
--   The eta quotient `y1_16` as defined in the paper (used in Theorem 2.22).
def y1_16 : GEQ := ⟨-1, [br 16 5 2, br 16 1 (-1), br 16 7 (-1)]⟩
-- Paper: the printed q-expansion of `y1_16` before Theorem 2.22 — p. 7, lines 632–654.
--   Checks the q-expansion printed in the paper for `y1_16` (guards against transcription errors).
example : y1_16.expansion 7 = [1, 1, 1, 1, 1, -1, -1] := by native_decide

-- Paper: Theorem 2.22 (statement) — p. 7, lines 655–661.
--   The data of Theorem 2.22: the level of the group Γ₁(L) of Table A.22, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_22 : ModId := ⟨16, x1_16, y1_16, U^3*(V+1) + U^2*(-V^2-V+1) + U*V*(V-1) + V⟩
-- Paper: Theorem 2.22; its proof; Table A.22 — p. 7, lines 655–661; p. 7, lines 662–664; p. 111,
--   lines 15050–15059.
--   Proves Theorem 2.22: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 4 (matches Table A.22) and 8 monomials (as in the proof).
/-- **Theorem 2.22.** -/
modular_identity theorem_2_22 : T2_22 bound 4 monomials 8

-- Paper: the definition of `x1_18` before Theorem 2.23 — p. 7, lines 665–702.
--   The eta quotient `x1_18` as defined in the paper (used in Theorem 2.23).
/-- Γ₁(18) -/
def x1_18 : GEQ := ⟨-1, [br 18 7, br 18 8, br 18 4 (-1), br 18 5 (-1)]⟩
-- Paper: the printed q-expansion of `x1_18` before Theorem 2.23 — p. 7, lines 665–702.
--   Checks the q-expansion printed in the paper for `x1_18` (guards against transcription errors).
example : x1_18.expansion 8 = [1, 0, 0, 0, 1, 1, 0, -1] := by native_decide
-- Paper: the definition of `y1_18` before Theorem 2.23 — p. 7, lines 665–702.
--   The eta quotient `y1_18` as defined in the paper (used in Theorem 2.23).
def y1_18 : GEQ := ⟨-1, [br 18 4, br 18 7, br 18 1 (-1), br 18 8 (-1)]⟩
-- Paper: the printed q-expansion of `y1_18` before Theorem 2.23 — p. 7, lines 665–702.
--   Checks the q-expansion printed in the paper for `y1_18` (guards against transcription errors).
example : y1_18.expansion 8 = [1, 1, 1, 1, 0, 0, 0, -1] := by native_decide
-- Paper: the definition of `z1_18` before Theorem 2.24 — p. 7, lines 665–712.
--   The eta quotient `z1_18` as defined in the paper (used in Theorem 2.24).
def z1_18 : GEQ := ⟨-1, [br 18 2, br 18 7, br 18 1 (-1), br 18 4 (-1)]⟩
-- Paper: the printed q-expansion of `z1_18` before Theorem 2.24 — p. 7, lines 665–712.
--   Checks the q-expansion printed in the paper for `z1_18` (guards against transcription errors).
example : z1_18.expansion 8 = [1, 1, 0, 0, 1, 1, 0, -1] := by native_decide

-- Paper: Theorem 2.23 (statement) — p. 7, lines 703–709.
--   The data of Theorem 2.23: the level of the group Γ₁(L) of Table A.23, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_23 : ModId := ⟨18, x1_18, y1_18, U^3*(V-1) + U^2*(-V^2+3*V-1) - U*V*(V-2) + V⟩
-- Paper: Theorem 2.23; its proof; Table A.23 — p. 7, lines 703–709; p. 7, lines 710–712; p. 111,
--   lines 15060–15069.
--   Proves Theorem 2.23: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 4 (matches Table A.23) and 8 monomials (as in the proof).
/-- **Theorem 2.23.** -/
modular_identity theorem_2_23 : T2_23 bound 4 monomials 8

-- Paper: Theorem 2.24 (statement) — p. 7, lines 713–724.
--   The data of Theorem 2.24: the level of the group Γ₁(L) of Table A.24, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_24 : ModId := ⟨36, z1_18, z1_18.dilate 2,
  U^4*V^2*(V-1) + U^3*(-3*V^3+2*V^2-V+1) + U^2*(-V^4+5*V^3-3*V^2+2*V-1)
  + U*V*(V^3-2*V^2-V+1) - V*(V-1)^2⟩
-- Paper: Theorem 2.24; its proof; Table A.24 — p. 7, lines 713–724; p. 7, lines 725–727; pp.
--   111–112, lines 15070–15091.
--   Proves Theorem 2.24: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 40 (matches Table A.24) and 18 monomials (as in the proof).
/-- **Theorem 2.24.** -/
modular_identity theorem_2_24 : T2_24 bound 40 monomials 18

-- Paper: the definition of `x0_22` before Theorem 2.25 — p. 7, lines 728–740.
--   The eta quotient `x0_22` as defined in the paper (used in Theorem 2.25).
/-- Γ₀(22) -/
def x0_22 : GEQ := ⟨-1, [J 1 2, J 11 2, J 2 (-2), J 22 (-2)]⟩
-- Paper: the printed q-expansion of `x0_22` before Theorem 2.25 — p. 7, lines 728–740.
--   Checks the q-expansion printed in the paper for `x0_22` (guards against transcription errors).
example : x0_22.expansion 9 = [1, -2, 1, -2, 4, -4, 5, -6, 9] := by native_decide

-- Paper: Theorem 2.25 (statement) — p. 7, lines 741–745.
--   The data of Theorem 2.25: the level of the group Γ₁(L) of Table A.25, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_25 : ModId := ⟨44, x0_22, x0_22.dilate 2, U^2*V + 4*U*(V+1) - V^2⟩
-- Paper: Theorem 2.25; its proof; Table A.25 — p. 7, lines 741–745; pp. 7–8, lines 746–750; p.
--   112, lines 15092–15116.
--   Proves Theorem 2.25: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 56 (matches Table A.25) and 4 monomials (as in the proof).
/-- **Theorem 2.25.** -/
modular_identity theorem_2_25 : T2_25 bound 56 monomials 4

-- Paper: the definition of `x0_26` before Theorem 2.26 — p. 8, lines 751–780.
--   The eta quotient `x0_26` as defined in the paper (used in Theorem 2.26).
/-- Γ₀(26) -/
def x0_26 : GEQ := ⟨-1, [J 2 2, J 13 2, J 1 (-2), J 26 (-2)]⟩
-- Paper: the printed q-expansion of `x0_26` before Theorem 2.26 — p. 8, lines 751–780.
--   Checks the q-expansion printed in the paper for `x0_26` (guards against transcription errors).
example : x0_26.expansion 9 = [1, 2, 3, 6, 9, 14, 22, 32, 46] := by native_decide
-- Paper: the definition of `y0_26` before Theorem 2.26 — p. 8, lines 751–780.
--   The eta quotient `y0_26` as defined in the paper (used in Theorem 2.26).
def y0_26 : GEQ := ⟨-2, [J 2 2, J 26 (-2)]⟩
-- Paper: the printed q-expansion of `y0_26` before Theorem 2.26 — p. 8, lines 751–780.
--   Checks the q-expansion printed in the paper for `y0_26` (guards against transcription errors).
example : y0_26.expansion 9 = [1, 0, -2, 0, -1, 0, 2, 0, 1] := by native_decide

-- Paper: Theorem 2.26 (statement) — p. 8, lines 781–786.
--   The data of Theorem 2.26: the level of the group Γ₁(L) of Table A.26, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_26 : ModId := ⟨26, x0_26, y0_26, U^3*V + U^2*(-4*V-13) - U*V*(V+4) + V⟩
-- Paper: Theorem 2.26; its proof; Table A.26 — p. 8, lines 781–786; p. 8, lines 787–789; pp.
--   112–113, lines 15117–15133.
--   Proves Theorem 2.26: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 31 (matches Table A.26) and 6 monomials (as in the proof).
/-- **Theorem 2.26.** -/
modular_identity theorem_2_26 : T2_26 bound 31 monomials 6

-- Paper: the definition of `x0_28` before Theorem 2.27 — p. 8, lines 790–815.
--   The eta quotient `x0_28` as defined in the paper (used in Theorem 2.27).
/-- Γ₀(28) -/
def x0_28 : GEQ := ⟨-1, [J 1, J 7, J 4 (-1), J 28 (-1)]⟩
-- Paper: the printed q-expansion of `x0_28` before Theorem 2.27 — p. 8, lines 790–815.
--   Checks the q-expansion printed in the paper for `x0_28` (guards against transcription errors).
example : x0_28.expansion 9 = [1, -1, -1, 0, 1, 0, -1, 0, 3] := by native_decide
-- Paper: the definition of `y0_28` before Theorem 2.27 — p. 8, lines 790–815.
--   The eta quotient `y0_28` as defined in the paper (used in Theorem 2.27).
def y0_28 : GEQ := ⟨-1, [J 2 2, J 14 (-2)]⟩
-- Paper: the printed q-expansion of `y0_28` before Theorem 2.27 — p. 8, lines 790–815.
--   Checks the q-expansion printed in the paper for `y0_28` (guards against transcription errors).
example : y0_28.expansion 9 = [1, 0, -2, 0, -1, 0, 2, 0, 1] := by native_decide

-- Paper: Theorem 2.27 (statement) — p. 8, lines 816–822.
--   The data of Theorem 2.27: the level of the group Γ₁(L) of Table A.27, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_27 : ModId := ⟨28, x0_28, y0_28, U^3*V + U^2*(-V^2+3*V+7) - 2*U*(V^2+3*V-7) - 8*V⟩
-- Paper: Theorem 2.27; its proof; Table A.27 — p. 8, lines 816–822; p. 8, lines 823–825; p. 113,
--   lines 15134–15148.
--   Proves Theorem 2.27: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 44 (matches Table A.27) and 8 monomials (as in the proof).
/-- **Theorem 2.27.** -/
modular_identity theorem_2_27 : T2_27 bound 44 monomials 8

-- Paper: the definition of `x0_50` before Theorem 2.28 — p. 8, lines 826–850.
--   The eta quotient `x0_50` as defined in the paper (used in Theorem 2.28).
/-- Γ₀(50) -/
def x0_50 : GEQ := ⟨-1, [J 2, J 25, J 1 (-1), J 50 (-1)]⟩
-- Paper: the printed q-expansion of `x0_50` before Theorem 2.28 — p. 8, lines 826–850.
--   Checks the q-expansion printed in the paper for `x0_50` (guards against transcription errors).
example : x0_50.expansion 9 = [1, 1, 1, 2, 2, 3, 4, 5, 6] := by native_decide
-- Paper: the definition of `y0_50` before Theorem 2.28 — p. 8, lines 826–850.
--   The eta quotient `y0_50` as defined in the paper (used in Theorem 2.28).
def y0_50 : GEQ := ⟨-2, [J 2, J 50 (-1)]⟩
-- Paper: the printed q-expansion of `y0_50` before Theorem 2.28 — p. 8, lines 826–850.
--   Checks the q-expansion printed in the paper for `y0_50` (guards against transcription errors).
example : y0_50.expansion 5 = [1, 0, -1, 0, -1] := by native_decide

-- Paper: Theorem 2.28 (statement) — p. 8, lines 851–856.
--   The data of Theorem 2.28: the level of the group Γ₁(L) of Table A.28, the functions u and v,
--   and the polynomial P exactly as printed.
def T2_28 : ModId := ⟨50, x0_50, y0_50, U^3*V + U^2*(-2*V-5) - U*V*(V+2) + V⟩
-- Paper: Theorem 2.28; its proof; Table A.28 — p. 8, lines 851–856; pp. 8–9, lines 857–867; p.
--   113, lines 15149–15173.
--   Proves Theorem 2.28: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 55 (matches Table A.28) and 6 monomials (as in the proof).
/-- **Theorem 2.28.** -/
modular_identity theorem_2_28 : T2_28 bound 55 monomials 6

end APT.Sec2
