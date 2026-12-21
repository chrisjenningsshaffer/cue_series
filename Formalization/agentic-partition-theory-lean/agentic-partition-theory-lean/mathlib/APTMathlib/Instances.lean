/-
  The 101 identities proved by the valence method, as statements about functions on
  the upper half-plane: `∀ τ : ℍ, P(u(τ), v(τ)) = 0`.
-/
import APTMathlib.Main
import APT

open UpperHalfPlane APT APT.Analytic

namespace APT.Analytic.Instances

-- Paper: Theorem 2.1 — p. 1, lines 43–49.
--   Theorem 2.1 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_1 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_1 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_1 (5) 10 (by native_decide) (by native_decide)

-- Paper: Theorem 2.2 — p. 1, lines 58–68.
--   Theorem 2.2 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_2 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_2 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_2 (33) 14 (by native_decide) (by native_decide)

-- Paper: Theorem 2.3 — pp. 1–2, lines 76–96.
--   Theorem 2.3 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_3 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_3 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_3 (197) 34 (by native_decide) (by native_decide)

-- Paper: Theorem 2.4 — p. 2, lines 124–130.
--   Theorem 2.4 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_4 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_4 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_4 (5) 10 (by native_decide) (by native_decide)

-- Paper: Theorem 2.5 — p. 2, lines 134–140.
--   Theorem 2.5 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_5 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_5 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_5 (27) 10 (by native_decide) (by native_decide)

-- Paper: Theorem 2.6 — p. 2, lines 144–161.
--   Theorem 2.6 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_6 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_6 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_6 (197) 32 (by native_decide) (by native_decide)

-- Paper: Theorem 2.7 — p. 2, lines 186–205.
--   Theorem 2.7 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_7 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_7 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_7 (33) 26 (by native_decide) (by native_decide)

-- Paper: Theorem 2.8 — p. 3, lines 226–232.
--   Theorem 2.8 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_8 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_8 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_8 (17) 10 (by native_decide) (by native_decide)

-- Paper: Theorem 2.9 — p. 3, lines 274–279.
--   Theorem 2.9 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_9 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_9 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_9 (2) 6 (by native_decide) (by native_decide)

-- Paper: Theorem 2.10 — p. 3, lines 283–288.
--   Theorem 2.10 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_10 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_10 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_10 (2) 6 (by native_decide) (by native_decide)

-- Paper: Theorem 2.11 — p. 3, lines 292–297.
--   Theorem 2.11 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_11 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_11 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_11 (6) 6 (by native_decide) (by native_decide)

-- Paper: Theorem 2.12 — p. 4, lines 341–349.
--   Theorem 2.12 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_12 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_12 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_12 (79) 14 (by native_decide) (by native_decide)

-- Paper: Theorem 2.13 — p. 4, lines 371–377.
--   Theorem 2.13 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_13 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_13 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_13 (23) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.14 — p. 4, lines 381–387.
--   Theorem 2.14 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_14 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_14 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_14 (84) 11 (by native_decide) (by native_decide)

-- Paper: Theorem 2.15 — p. 5, lines 423–426.
--   Theorem 2.15 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_15 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_15 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_15 (5) 5 (by native_decide) (by native_decide)

-- Paper: Theorem 2.16 — p. 5, lines 430–450.
--   Theorem 2.16 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_16 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_16 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_16 (66) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.17 — p. 5, lines 473–489.
--   Theorem 2.17 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_17 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_17 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_17 (72) 17 (by native_decide) (by native_decide)

-- Paper: Theorem 2.18 — pp. 5–6, lines 524–529.
--   Theorem 2.18 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_18 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_18 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_18 (6) 4 (by native_decide) (by native_decide)

-- Paper: Theorem 2.19 — p. 6, lines 533–549.
--   Theorem 2.19 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_19 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_19 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_19 (113) 23 (by native_decide) (by native_decide)

-- Paper: Theorem 2.20 — p. 6, lines 568–586.
--   Theorem 2.20 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_20 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_20 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_20 (92) 25 (by native_decide) (by native_decide)

-- Paper: Theorem 2.21 — p. 6, lines 620–626.
--   Theorem 2.21 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_21 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_21 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_21 (3) 7 (by native_decide) (by native_decide)

-- Paper: Theorem 2.22 — p. 7, lines 655–661.
--   Theorem 2.22 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_22 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_22 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_22 (4) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.23 — p. 7, lines 703–709.
--   Theorem 2.23 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_23 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_23 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_23 (4) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.24 — p. 7, lines 713–724.
--   Theorem 2.24 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_24 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_24 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_24 (40) 18 (by native_decide) (by native_decide)

-- Paper: Theorem 2.25 — p. 7, lines 741–745.
--   Theorem 2.25 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_25 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_25 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_25 (56) 4 (by native_decide) (by native_decide)

-- Paper: Theorem 2.26 — p. 8, lines 781–786.
--   Theorem 2.26 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_26 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_26 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_26 (31) 6 (by native_decide) (by native_decide)

-- Paper: Theorem 2.27 — p. 8, lines 816–822.
--   Theorem 2.27 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_27 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_27 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_27 (44) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.28 — p. 8, lines 851–856.
--   Theorem 2.28 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_28 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_28 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_28 (55) 6 (by native_decide) (by native_decide)

-- Paper: Theorem 2.29 — p. 9, lines 901–907.
--   Theorem 2.29 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_29 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_29 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_29 (9) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.30 — p. 9, lines 911–927.
--   Theorem 2.30 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_30 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_30 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_30 (108) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.31 — p. 9, lines 955–963.
--   Theorem 2.31 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_31 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_31 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_31 (27) 9 (by native_decide) (by native_decide)

-- Paper: Theorem 2.32 — pp. 9–10, lines 967–1016.
--   Theorem 2.32 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_32 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_32 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_32 (291) 85 (by native_decide) (by native_decide)

-- Paper: Theorem 2.33 — p. 10, lines 1048–1055.
--   Theorem 2.33 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_33 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_33 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_33 (21) 12 (by native_decide) (by native_decide)

-- Paper: Theorem 2.34 — p. 10, lines 1059–1065.
--   Theorem 2.34 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_34 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_34 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_34 (41) 7 (by native_decide) (by native_decide)

-- Paper: Theorem 2.35 — p. 10, lines 1093–1100.
--   Theorem 2.35 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_35 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_35 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_35 (14) 9 (by native_decide) (by native_decide)

-- Paper: Theorem 2.36 — p. 10, lines 1104–1120.
--   Theorem 2.36 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_36 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_36 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_36 (120) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.37 — p. 11, lines 1145–1151.
--   Theorem 2.37 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_37 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_37 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_37 (23) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.38 — p. 11, lines 1183–1189.
--   Theorem 2.38 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_38 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_38 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_38 (17) 10 (by native_decide) (by native_decide)

-- Paper: Theorem 2.39 — p. 11, lines 1213–1219.
--   Theorem 2.39 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_39 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_39 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_39 (24) 9 (by native_decide) (by native_decide)

-- Paper: Theorem 2.40 — p. 12, lines 1243–1251.
--   Theorem 2.40 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_40 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_40 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_40 (27) 12 (by native_decide) (by native_decide)

-- Paper: Theorem 2.41 — p. 12, lines 1271–1277.
--   Theorem 2.41 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_41 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_41 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_41 (22) 5 (by native_decide) (by native_decide)

-- Paper: Theorem 2.42 — p. 12, lines 1309–1318.
--   Theorem 2.42 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_42 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_42 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_42 (84) 17 (by native_decide) (by native_decide)

-- Paper: Theorem 2.43 — p. 12, lines 1365–1373.
--   Theorem 2.43 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_43 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_43 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_43 (107) 13 (by native_decide) (by native_decide)

-- Paper: Theorem 2.44 — p. 13, lines 1397–1399.
--   Theorem 2.44 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_44 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_44 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_44 (18) 4 (by native_decide) (by native_decide)

-- Paper: Theorem 2.45 — p. 13, lines 1421–1430.
--   Theorem 2.45 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_45 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_45 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_45 (130) 18 (by native_decide) (by native_decide)

-- Paper: Theorem 2.46 — p. 13, lines 1454–1466.
--   Theorem 2.46 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_46 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_46 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_46 (67) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.47 — p. 13, lines 1487–1491.
--   Theorem 2.47 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_47 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_47 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_47 (40) 3 (by native_decide) (by native_decide)

-- Paper: Theorem 2.48 — p. 14, lines 1516–1522.
--   Theorem 2.48 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_48 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_48 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_48 (43) 4 (by native_decide) (by native_decide)

-- Paper: Theorem 2.49 — p. 14, lines 1554–1563.
--   Theorem 2.49 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_49 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_49 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_49 (12) 14 (by native_decide) (by native_decide)

-- Paper: Theorem 2.50 — p. 14, lines 1567–1589.
--   Theorem 2.50 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_50 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_50 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_50 (52) 25 (by native_decide) (by native_decide)

-- Paper: Theorem 2.51 — p. 14, lines 1615–1621.
--   Theorem 2.51 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_51 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_51 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_51 (3) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.52 — pp. 14–15, lines 1625–1645.
--   Theorem 2.52 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_52 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_52 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_52 (60) 24 (by native_decide) (by native_decide)

-- Paper: Theorem 2.53 — p. 15, lines 1673–1682.
--   Theorem 2.53 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_53 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_53 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_53 (14) 18 (by native_decide) (by native_decide)

-- Paper: Theorem 2.54 — p. 15, lines 1686–1735.
--   Theorem 2.54 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_54 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_54 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_54 (180) 114 (by native_decide) (by native_decide)

-- Paper: Theorem 2.55 — p. 15, lines 1753–1788.
--   Theorem 2.55 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_55 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_55 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_55 (164) 59 (by native_decide) (by native_decide)

-- Paper: Theorem 2.56 — p. 16, lines 1814–1823.
--   Theorem 2.56 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_56 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_56 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_56 (8) 12 (by native_decide) (by native_decide)

-- Paper: Theorem 2.57 — p. 16, lines 1827–1830.
--   Theorem 2.57 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_57 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_57 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_57 (24) 5 (by native_decide) (by native_decide)

-- Paper: Theorem 2.58 — p. 16, lines 1867–1874.
--   Theorem 2.58 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_58 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_58 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_58 (42) 11 (by native_decide) (by native_decide)

-- Paper: Theorem 2.59 — p. 16, lines 1907–1915.
--   Theorem 2.59 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_59 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_59 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_59 (116) 13 (by native_decide) (by native_decide)

-- Paper: Theorem 2.60 — p. 17, lines 1948–1955.
--   Theorem 2.60 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_60 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_60 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_60 (89) 7 (by native_decide) (by native_decide)

-- Paper: Theorem 2.61 — p. 17, lines 1995–2000.
--   Theorem 2.61 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_61 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_61 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_61 (56) 5 (by native_decide) (by native_decide)

-- Paper: Theorem 2.62 — p. 17, lines 2041–2049.
--   Theorem 2.62 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_62 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_62 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_62 (132) 17 (by native_decide) (by native_decide)

-- Paper: Theorem 2.63 — pp. 17–18, lines 2083–2095.
--   Theorem 2.63 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_63 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_63 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_63 (176) 12 (by native_decide) (by native_decide)

-- Paper: Theorem 2.64 — p. 18, lines 2127–2130.
--   Theorem 2.64 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_64 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_64 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_64 (56) 4 (by native_decide) (by native_decide)

-- Paper: Theorem 2.65 — p. 19, lines 2216–2232.
--   Theorem 2.65 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_65 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_65 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_65 (70) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.66 — p. 20, lines 2260–2272.
--   Theorem 2.66 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_66 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_66 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_66 (73) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.67 — p. 20, lines 2290–2308.
--   Theorem 2.67 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_67 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_67 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_67 (112) 18 (by native_decide) (by native_decide)

-- Paper: Theorem 2.68 — p. 20, lines 2328–2342.
--   Theorem 2.68 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_68 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_68 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_68 (156) 23 (by native_decide) (by native_decide)

-- Paper: Theorem 2.69 — p. 21, lines 2366–2398.
--   Theorem 2.69 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_69 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_69 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_69 (181) 60 (by native_decide) (by native_decide)

-- Paper: Theorem 2.70 — p. 21, lines 2422–2437.
--   Theorem 2.70 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_70 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_70 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_70 (125) 29 (by native_decide) (by native_decide)

-- Paper: Theorem 2.71 — p. 21, lines 2463–2490.
--   Theorem 2.71 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_71 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_71 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_71 (128) 28 (by native_decide) (by native_decide)

-- Paper: Theorem 2.72 — p. 22, lines 2533–2550.
--   Theorem 2.72 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_72 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_72 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_72 (128) 16 (by native_decide) (by native_decide)

-- Paper: Theorem 2.73 — p. 22, lines 2571–2583.
--   Theorem 2.73 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_73 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_73 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_73 (240) 20 (by native_decide) (by native_decide)

-- Paper: Theorem 2.74 — p. 22, lines 2605–2619.
--   Theorem 2.74 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_74 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_74 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_74 (126) 26 (by native_decide) (by native_decide)

-- Paper: Theorem 2.75 — p. 23, lines 2645–2667.
--   Theorem 2.75 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_75 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_75 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_75 (137) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.76 — p. 23, lines 2697–2728.
--   Theorem 2.76 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_76 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_76 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_76 (158) 49 (by native_decide) (by native_decide)

-- Paper: Theorem 2.77 — p. 23, lines 2770–2792.
--   Theorem 2.77 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_77 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_77 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_77 (144) 15 (by native_decide) (by native_decide)

-- Paper: Theorem 2.78 — p. 24, lines 2820–2854.
--   Theorem 2.78 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_78 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_78 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_78 (244) 45 (by native_decide) (by native_decide)

-- Paper: Theorem 2.79 — p. 24, lines 2872–2886.
--   Theorem 2.79 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_79 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_79 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_79 (229) 28 (by native_decide) (by native_decide)

-- Paper: Theorem 2.80 — pp. 24–25, lines 2927–2956.
--   Theorem 2.80 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_80 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_80 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_80 (720) 43 (by native_decide) (by native_decide)

-- Paper: Theorem 2.81 — p. 25, lines 2983–3002.
--   Theorem 2.81 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_81 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_81 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_81 (315) 48 (by native_decide) (by native_decide)

-- Paper: Theorem 2.82 — pp. 25–26, lines 3031–3074.
--   Theorem 2.82 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_82 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_82 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_82 (288) 108 (by native_decide) (by native_decide)

-- Paper: Theorem 2.83 — p. 28, lines 3201–3219.
--   Theorem 2.83 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_83 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_83 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_83 (98) 35 (by native_decide) (by native_decide)

-- Paper: Theorem 2.84 — p. 28, lines 3244–3264.
--   Theorem 2.84 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_84 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_84 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_84 (86) 27 (by native_decide) (by native_decide)

-- Paper: Theorem 2.85 — p. 28, lines 3287–3303.
--   Theorem 2.85 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_85 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_85 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_85 (113) 23 (by native_decide) (by native_decide)

-- Paper: Theorem 2.86 — p. 29, lines 3327–3358.
--   Theorem 2.86 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_86 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_86 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_86 (132) 48 (by native_decide) (by native_decide)

-- Paper: Theorem 2.87 — p. 29, lines 3380–3388.
--   Theorem 2.87 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_87 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_87 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_87 (88) 14 (by native_decide) (by native_decide)

-- Paper: Theorem 2.88 — p. 29, lines 3412–3430.
--   Theorem 2.88 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_88 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_88 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_88 (48) 24 (by native_decide) (by native_decide)

-- Paper: Theorem 2.89 — p. 30, lines 3454–3476.
--   Theorem 2.89 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_89 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_89 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_89 (147) 51 (by native_decide) (by native_decide)

-- Paper: Theorem 2.90 — p. 30, lines 3503–3521.
--   Theorem 2.90 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_90 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_90 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_90 (116) 27 (by native_decide) (by native_decide)

-- Paper: Theorem 2.91 — p. 30, lines 3547–3574.
--   Theorem 2.91 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_91 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_91 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_91 (178) 58 (by native_decide) (by native_decide)

-- Paper: Theorem 2.92 — p. 31, lines 3602–3618.
--   Theorem 2.92 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_92 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_92 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_92 (176) 37 (by native_decide) (by native_decide)

-- Paper: Theorem 2.93 — p. 31, lines 3639–3659.
--   Theorem 2.93 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_93 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_93 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_93 (139) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.94 — p. 31, lines 3687–3725.
--   Theorem 2.94 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_94 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_94 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_94 (260) 77 (by native_decide) (by native_decide)

-- Paper: Theorem 2.95 — p. 32, lines 3736–3754.
--   Theorem 2.95 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_95 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_95 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_95 (8) 3 (by native_decide) (by native_decide)

-- Paper: Theorem 2.96 — p. 32, lines 3813–3833.
--   Theorem 2.96 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_96 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_96 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_96 (8) 3 (by native_decide) (by native_decide)

-- Paper: Theorem 2.97 — p. 32, lines 3863–3877.
--   Theorem 2.97 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_97 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_97 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_97 (8) 3 (by native_decide) (by native_decide)

-- Paper: Theorem 2.98 — pp. 32–33, lines 3922–3949.
--   Theorem 2.98 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_98 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_98 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_98 (5) 4 (by native_decide) (by native_decide)

-- Paper: the modular equation of Section 3.1.1 — p. 34, lines 4117–4139.
--   The modular equation of Section 3.1.1 as a statement about the actual functions on ℍ: P(u(τ),
--   v(τ)) = 0 for every τ. The analytic proof uses the three axioms and native_decide.
theorem modular_equation_X0_10 : ∀ τ : ℍ, ModId.evalFun APT.Sec3.ModEq10 τ = 0 :=
  ModId.vanishes_analytic APT.Sec3.ModEq10 (APT.Sec3.ModEq10.valenceBound) 26 (by native_decide) (by native_decide)

-- Paper: the theta identity in the proof of Theorem 5.5 — p. 59, lines 7607–7620.
--   The theta identity in the proof of Theorem 5.5 as a statement about the actual functions on ℍ:
--   P(u(τ), v(τ)) = 0 for every τ. The analytic proof uses the three axioms and native_decide.
theorem theta_identity_5_5 : ∀ τ : ℍ, ModId.evalFun APT.Sec5.ThetaId55 τ = 0 :=
  ModId.vanishes_analytic APT.Sec5.ThetaId55 (4) 3 (by native_decide) (by native_decide)

-- Paper: "z = 1 + 5x" (Section 3.1.1) — p. 34, line 4077.
--   "z = 1 + 5x" (Section 3.1.1) as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0
--   for every τ. The analytic proof uses the three axioms and native_decide.
theorem z_eq_one_add_five_x : ∀ τ : ℍ, ModId.evalFun APT.Sec3.Z10 τ = 0 :=
  ModId.vanishes_analytic APT.Sec3.Z10 (APT.Sec3.Z10.valenceBound) 3 (by native_decide) (by native_decide)

end APT.Analytic.Instances
