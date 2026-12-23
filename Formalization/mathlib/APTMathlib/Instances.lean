/-
  The 101 identities proved by the valence method, as statements about functions on
  the upper half-plane: `∀ τ : ℍ, P(u(τ), v(τ)) = 0`.
-/
import APTMathlib.Main
import APT

open UpperHalfPlane APT APT.Analytic

namespace APT.Analytic.Instances

-- Paper: Theorem 2.1 — p. 5.
--   Theorem 2.1 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_1 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_1 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_1 (5) 10 (by native_decide) (by native_decide)

-- Paper: Theorem 2.2 — p. 5.
--   Theorem 2.2 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_2 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_2 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_2 (33) 14 (by native_decide) (by native_decide)

-- Paper: Theorem 2.3 — p. 5.
--   Theorem 2.3 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_3 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_3 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_3 (197) 34 (by native_decide) (by native_decide)

-- Paper: Theorem 2.4 — p. 5.
--   Theorem 2.4 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_4 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_4 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_4 (5) 10 (by native_decide) (by native_decide)

-- Paper: Theorem 2.5 — p. 5.
--   Theorem 2.5 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_5 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_5 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_5 (27) 10 (by native_decide) (by native_decide)

-- Paper: Theorem 2.6 — p. 5.
--   Theorem 2.6 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_6 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_6 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_6 (197) 32 (by native_decide) (by native_decide)

-- Paper: Theorem 2.7 — p. 6.
--   Theorem 2.7 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_7 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_7 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_7 (33) 26 (by native_decide) (by native_decide)

-- Paper: Theorem 2.8 — p. 6.
--   Theorem 2.8 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_8 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_8 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_8 (17) 10 (by native_decide) (by native_decide)

-- Paper: Theorem 2.9 — p. 6.
--   Theorem 2.9 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ. The
--   analytic proof uses the three axioms and native_decide.
theorem theorem_2_9 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_9 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_9 (2) 6 (by native_decide) (by native_decide)

-- Paper: Theorem 2.10 — p. 6.
--   Theorem 2.10 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_10 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_10 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_10 (2) 6 (by native_decide) (by native_decide)

-- Paper: Theorem 2.11 — pp. 6–7.
--   Theorem 2.11 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_11 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_11 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_11 (6) 6 (by native_decide) (by native_decide)

-- Paper: Theorem 2.12 — p. 7.
--   Theorem 2.12 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_12 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_12 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_12 (79) 14 (by native_decide) (by native_decide)

-- Paper: Theorem 2.13 — p. 7.
--   Theorem 2.13 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_13 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_13 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_13 (23) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.14 — p. 7.
--   Theorem 2.14 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_14 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_14 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_14 (84) 11 (by native_decide) (by native_decide)

-- Paper: Theorem 2.15 — p. 8.
--   Theorem 2.15 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_15 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_15 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_15 (5) 5 (by native_decide) (by native_decide)

-- Paper: Theorem 2.16 — p. 8.
--   Theorem 2.16 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_16 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_16 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_16 (66) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.17 — p. 8.
--   Theorem 2.17 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_17 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_17 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_17 (72) 17 (by native_decide) (by native_decide)

-- Paper: Theorem 2.18 — pp. 8–9.
--   Theorem 2.18 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_18 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_18 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_18 (6) 4 (by native_decide) (by native_decide)

-- Paper: Theorem 2.19 — p. 9.
--   Theorem 2.19 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_19 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_19 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_19 (113) 23 (by native_decide) (by native_decide)

-- Paper: Theorem 2.20 — p. 9.
--   Theorem 2.20 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_20 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_20 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_20 (92) 25 (by native_decide) (by native_decide)

-- Paper: Theorem 2.21 — p. 9.
--   Theorem 2.21 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_21 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_21 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_21 (3) 7 (by native_decide) (by native_decide)

-- Paper: Theorem 2.22 — p. 9.
--   Theorem 2.22 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_22 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_22 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_22 (4) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.23 — p. 10.
--   Theorem 2.23 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_23 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_23 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_23 (4) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.24 — p. 10.
--   Theorem 2.24 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_24 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_24 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_24 (40) 18 (by native_decide) (by native_decide)

-- Paper: Theorem 2.25 — p. 10.
--   Theorem 2.25 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_25 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_25 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_25 (56) 4 (by native_decide) (by native_decide)

-- Paper: Theorem 2.26 — p. 10.
--   Theorem 2.26 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_26 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_26 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_26 (31) 6 (by native_decide) (by native_decide)

-- Paper: Theorem 2.27 — p. 11.
--   Theorem 2.27 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_27 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_27 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_27 (44) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.28 — p. 11.
--   Theorem 2.28 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_28 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_28 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_28 (55) 6 (by native_decide) (by native_decide)

-- Paper: Theorem 2.29 — p. 12.
--   Theorem 2.29 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_29 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_29 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_29 (9) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.30 — p. 12.
--   Theorem 2.30 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_30 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_30 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_30 (108) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.31 — p. 12.
--   Theorem 2.31 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_31 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_31 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_31 (27) 9 (by native_decide) (by native_decide)

-- Paper: Theorem 2.32 — p. 12.
--   Theorem 2.32 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_32 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_32 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_32 (291) 85 (by native_decide) (by native_decide)

-- Paper: Theorem 2.33 — pp. 12–13.
--   Theorem 2.33 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_33 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_33 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_33 (21) 12 (by native_decide) (by native_decide)

-- Paper: Theorem 2.34 — p. 13.
--   Theorem 2.34 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_34 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_34 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_34 (41) 7 (by native_decide) (by native_decide)

-- Paper: Theorem 2.35 — p. 13.
--   Theorem 2.35 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_35 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_35 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_35 (14) 9 (by native_decide) (by native_decide)

-- Paper: Theorem 2.36 — p. 13.
--   Theorem 2.36 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_36 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_36 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_36 (120) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.37 — p. 13.
--   Theorem 2.37 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_37 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_37 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_37 (23) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.38 — p. 14.
--   Theorem 2.38 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_38 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_38 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_38 (17) 10 (by native_decide) (by native_decide)

-- Paper: Theorem 2.39 — p. 14.
--   Theorem 2.39 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_39 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_39 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_39 (24) 9 (by native_decide) (by native_decide)

-- Paper: Theorem 2.40 — p. 14.
--   Theorem 2.40 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_40 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_40 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_40 (27) 12 (by native_decide) (by native_decide)

-- Paper: Theorem 2.41 — p. 14.
--   Theorem 2.41 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_41 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_41 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_41 (22) 5 (by native_decide) (by native_decide)

-- Paper: Theorem 2.42 — p. 15.
--   Theorem 2.42 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_42 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_42 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_42 (84) 17 (by native_decide) (by native_decide)

-- Paper: Theorem 2.43 — p. 15.
--   Theorem 2.43 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_43 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_43 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_43 (107) 13 (by native_decide) (by native_decide)

-- Paper: Theorem 2.44 — p. 15.
--   Theorem 2.44 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_44 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_44 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_44 (18) 4 (by native_decide) (by native_decide)

-- Paper: Theorem 2.45 — p. 16.
--   Theorem 2.45 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_45 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_45 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_45 (130) 18 (by native_decide) (by native_decide)

-- Paper: Theorem 2.46 — p. 16.
--   Theorem 2.46 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_46 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_46 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_46 (67) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.47 — p. 16.
--   Theorem 2.47 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_47 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_47 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_47 (40) 3 (by native_decide) (by native_decide)

-- Paper: Theorem 2.48 — pp. 16–17.
--   Theorem 2.48 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_48 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_48 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_48 (43) 4 (by native_decide) (by native_decide)

-- Paper: Theorem 2.49 — p. 17.
--   Theorem 2.49 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_49 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_49 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_49 (12) 14 (by native_decide) (by native_decide)

-- Paper: Theorem 2.50 — p. 17.
--   Theorem 2.50 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_50 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_50 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_50 (52) 25 (by native_decide) (by native_decide)

-- Paper: Theorem 2.51 — p. 17.
--   Theorem 2.51 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_51 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_51 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_51 (3) 8 (by native_decide) (by native_decide)

-- Paper: Theorem 2.52 — p. 17.
--   Theorem 2.52 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_52 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_52 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_52 (60) 24 (by native_decide) (by native_decide)

-- Paper: Theorem 2.53 — p. 18.
--   Theorem 2.53 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_53 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_53 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_53 (14) 18 (by native_decide) (by native_decide)

-- Paper: Theorem 2.54 — p. 18.
--   Theorem 2.54 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_54 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_54 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_54 (180) 114 (by native_decide) (by native_decide)

-- Paper: Theorem 2.55 — p. 18.
--   Theorem 2.55 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_55 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_55 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_55 (164) 59 (by native_decide) (by native_decide)

-- Paper: Theorem 2.56 — pp. 18–19.
--   Theorem 2.56 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_56 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_56 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_56 (8) 12 (by native_decide) (by native_decide)

-- Paper: Theorem 2.57 — p. 19.
--   Theorem 2.57 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_57 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_57 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_57 (24) 5 (by native_decide) (by native_decide)

-- Paper: Theorem 2.58 — p. 19.
--   Theorem 2.58 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_58 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_58 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_58 (42) 11 (by native_decide) (by native_decide)

-- Paper: Theorem 2.59 — p. 19.
--   Theorem 2.59 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_59 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_59 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_59 (116) 13 (by native_decide) (by native_decide)

-- Paper: Theorem 2.60 — p. 19.
--   Theorem 2.60 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_60 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_60 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_60 (89) 7 (by native_decide) (by native_decide)

-- Paper: Theorem 2.61 — p. 20.
--   Theorem 2.61 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_61 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_61 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_61 (56) 5 (by native_decide) (by native_decide)

-- Paper: Theorem 2.62 — p. 20.
--   Theorem 2.62 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_62 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_62 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_62 (132) 17 (by native_decide) (by native_decide)

-- Paper: Theorem 2.63 — p. 20.
--   Theorem 2.63 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_63 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_63 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_63 (176) 12 (by native_decide) (by native_decide)

-- Paper: Theorem 2.64 — pp. 20–21.
--   Theorem 2.64 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_64 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_64 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_64 (56) 4 (by native_decide) (by native_decide)

-- Paper: Theorem 2.65 — p. 22.
--   Theorem 2.65 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_65 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_65 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_65 (70) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.66 — p. 22.
--   Theorem 2.66 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_66 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_66 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_66 (73) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.67 — p. 23.
--   Theorem 2.67 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_67 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_67 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_67 (112) 18 (by native_decide) (by native_decide)

-- Paper: Theorem 2.68 — p. 23.
--   Theorem 2.68 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_68 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_68 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_68 (156) 23 (by native_decide) (by native_decide)

-- Paper: Theorem 2.69 — p. 23.
--   Theorem 2.69 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_69 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_69 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_69 (181) 60 (by native_decide) (by native_decide)

-- Paper: Theorem 2.70 — p. 24.
--   Theorem 2.70 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_70 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_70 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_70 (125) 29 (by native_decide) (by native_decide)

-- Paper: Theorem 2.71 — p. 24.
--   Theorem 2.71 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_71 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_71 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_71 (128) 28 (by native_decide) (by native_decide)

-- Paper: Theorem 2.72 — p. 24.
--   Theorem 2.72 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_72 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_72 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_72 (128) 16 (by native_decide) (by native_decide)

-- Paper: Theorem 2.73 — p. 25.
--   Theorem 2.73 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_73 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_73 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_73 (240) 20 (by native_decide) (by native_decide)

-- Paper: Theorem 2.74 — p. 25.
--   Theorem 2.74 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_74 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_74 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_74 (126) 26 (by native_decide) (by native_decide)

-- Paper: Theorem 2.75 — p. 25.
--   Theorem 2.75 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_75 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_75 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_75 (137) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.76 — p. 26.
--   Theorem 2.76 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_76 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_76 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_76 (158) 49 (by native_decide) (by native_decide)

-- Paper: Theorem 2.77 — p. 26.
--   Theorem 2.77 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_77 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_77 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_77 (144) 15 (by native_decide) (by native_decide)

-- Paper: Theorem 2.78 — pp. 26–27.
--   Theorem 2.78 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_78 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_78 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_78 (244) 45 (by native_decide) (by native_decide)

-- Paper: Theorem 2.79 — p. 27.
--   Theorem 2.79 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_79 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_79 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_79 (229) 28 (by native_decide) (by native_decide)

-- Paper: Theorem 2.80 — p. 27.
--   Theorem 2.80 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_80 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_80 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_80 (720) 43 (by native_decide) (by native_decide)

-- Paper: Theorem 2.81 — p. 28.
--   Theorem 2.81 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_81 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_81 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_81 (315) 48 (by native_decide) (by native_decide)

-- Paper: Theorem 2.82 — p. 28.
--   Theorem 2.82 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_82 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_82 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_82 (288) 108 (by native_decide) (by native_decide)

-- Paper: Theorem 2.83 — pp. 30–31.
--   Theorem 2.83 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_83 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_83 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_83 (98) 35 (by native_decide) (by native_decide)

-- Paper: Theorem 2.84 — p. 31.
--   Theorem 2.84 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_84 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_84 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_84 (86) 27 (by native_decide) (by native_decide)

-- Paper: Theorem 2.85 — p. 31.
--   Theorem 2.85 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_85 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_85 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_85 (113) 23 (by native_decide) (by native_decide)

-- Paper: Theorem 2.86 — p. 31.
--   Theorem 2.86 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_86 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_86 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_86 (132) 48 (by native_decide) (by native_decide)

-- Paper: Theorem 2.87 — p. 32.
--   Theorem 2.87 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_87 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_87 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_87 (88) 14 (by native_decide) (by native_decide)

-- Paper: Theorem 2.88 — p. 32.
--   Theorem 2.88 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_88 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_88 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_88 (48) 24 (by native_decide) (by native_decide)

-- Paper: Theorem 2.89 — p. 32.
--   Theorem 2.89 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_89 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_89 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_89 (147) 51 (by native_decide) (by native_decide)

-- Paper: Theorem 2.90 — p. 33.
--   Theorem 2.90 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_90 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_90 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_90 (116) 27 (by native_decide) (by native_decide)

-- Paper: Theorem 2.91 — p. 33.
--   Theorem 2.91 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_91 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_91 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_91 (178) 58 (by native_decide) (by native_decide)

-- Paper: Theorem 2.92 — p. 33.
--   Theorem 2.92 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_92 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_92 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_92 (176) 37 (by native_decide) (by native_decide)

-- Paper: Theorem 2.93 — p. 34.
--   Theorem 2.93 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_93 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_93 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_93 (139) 21 (by native_decide) (by native_decide)

-- Paper: Theorem 2.94 — p. 34.
--   Theorem 2.94 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_94 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_94 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_94 (260) 77 (by native_decide) (by native_decide)

-- Paper: Theorem 2.95 — pp. 34–35.
--   Theorem 2.95 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_95 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_95 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_95 (8) 3 (by native_decide) (by native_decide)

-- Paper: Theorem 2.96 — p. 35.
--   Theorem 2.96 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_96 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_96 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_96 (8) 3 (by native_decide) (by native_decide)

-- Paper: Theorem 2.97 — p. 35.
--   Theorem 2.97 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_97 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_97 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_97 (8) 3 (by native_decide) (by native_decide)

-- Paper: Theorem 2.98 — p. 35.
--   Theorem 2.98 as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0 for every τ.
--   The analytic proof uses the three axioms and native_decide.
theorem theorem_2_98 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_98 τ = 0 :=
  ModId.vanishes_analytic APT.Sec2.T2_98 (5) 4 (by native_decide) (by native_decide)

-- Paper: the modular equation of Section 3.1.1 — pp. 36–37.
--   The modular equation of Section 3.1.1 as a statement about the actual functions on ℍ: P(u(τ),
--   v(τ)) = 0 for every τ. The analytic proof uses the three axioms and native_decide.
theorem modular_equation_X0_10 : ∀ τ : ℍ, ModId.evalFun APT.Sec3.ModEq10 τ = 0 :=
  ModId.vanishes_analytic APT.Sec3.ModEq10 (APT.Sec3.ModEq10.valenceBound) 26 (by native_decide) (by native_decide)

-- Paper: the theta identity in the proof of Theorem 5.5 — p. 60.
--   The theta identity in the proof of Theorem 5.5 as a statement about the actual functions on ℍ:
--   P(u(τ), v(τ)) = 0 for every τ. The analytic proof uses the three axioms and native_decide.
theorem theta_identity_5_5 : ∀ τ : ℍ, ModId.evalFun APT.Sec5.ThetaId55 τ = 0 :=
  ModId.vanishes_analytic APT.Sec5.ThetaId55 (4) 3 (by native_decide) (by native_decide)

-- Paper: "z = 1 + 5x" (Section 3.1.1) — p. 36.
--   "z = 1 + 5x" (Section 3.1.1) as a statement about the actual functions on ℍ: P(u(τ), v(τ)) = 0
--   for every τ. The analytic proof uses the three axioms and native_decide.
theorem z_eq_one_add_five_x : ∀ τ : ℍ, ModId.evalFun APT.Sec3.Z10 τ = 0 :=
  ModId.vanishes_analytic APT.Sec3.Z10 (APT.Sec3.Z10.valenceBound) 3 (by native_decide) (by native_decide)

end APT.Analytic.Instances
