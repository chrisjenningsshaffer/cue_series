# Referee report, round 2: revised `dyson_rank_gaps.md` and `dyson_rank.md` (Dyson rank, every u ≥ 2)

*Note (on committing): the referee's own scripts, outputs and downloaded papers are not in the repository; only the reports are.*

Referee run, 2026-12-19, round 2. **Objects of review:** the revised `dyson_rank_gaps.md` and `dyson_rank.md`, and the parts of `unitary_proof.md` they cite. I read PROOF §§0–5.2 and §6 in full, and both rounds of its referee report.

**Constraints followed:** as before, all new code is mine and lives in `referee/` (`r5_round2.py` → `r5_round2_output.txt`). It imports only my round-1 libraries `ref_lib.py` and `ref_vvmf.py`, never the author's modules. Nothing outside `referee/` was modified, and nothing was committed.

## Verdict table

| item | verdict |
|---|---|
| 1. Round-1 errors 1–4 | **All fixed in GAPS.md.** RESULTS.md keeps two stale passages without a "superseded" marker (minor, §1 below). |
| 1'. Round-1 minor issues | **All fixed.** The G3 integrality and determinant/constant-term steps are now written correctly. |
| 2. Switch to ρ_u⁺, and G_k = S^{ρ_u⁺}_{Q_m̃, Pe_{x₀}}(m̃, ñ, k) with no factor 2 | **Consistent and correct.** Checked independently for u = 12, 15, 18, 46 (agreement 6·10⁻¹⁵ in double precision; the factor-2 version is off by 100%). F_u(τ) ∈ V₋ᵢ was checked numerically for u = 2, 8, 9, 12. |
| 3. GAPS §1.6 (Lemma PP, Lemma 1.5, Prop. 1.6) | **Correct.** I re-derived the algebra of Lemma 1.5, Source 1 of Lemma PP and the B/D cases of Prop. 1.6. Lemma PP matches f_y from Â₃ to 10⁻¹¹–10⁻¹⁷ at 10 points, with up to 5 polar terms. Prop. 1.6 has 0 mismatches over 77 920 cusps in my code (max deviation 4·10⁻¹⁴). The author's 210 726-cusp count adds up exactly. |
| 4. Citations of PROOF.md vs what it proves | **Match**, with H₀/H₁ met by ρ_u⁺. Two small gaps: Prop. 5.4′ is stated for u ≥ 3 (u = 2 is trivial, but should be said), and GAPS §6 omits PROOF's Roelcke/DFI citation. |
| 5. Final status | **Theorem C is proved for every u ≥ 2, modulo the cited results of GAPS §6** (plus Roelcke/DFI). No mathematical gap remains. The remaining fixes are editorial. |

## 1. Round-1 errors and minor issues

| round-1 item | status |
|---|---|
| E1: the false "R(ζ;q) − 1" remark about Bringmann 2018 | Removed. GAPS §1.2 now says the result agrees with Bringmann §4.1, where R includes its constant term. |
| E2: the Whalen citation | Withdrawn, and so is the AA-sketch route (GAPS §2 preamble, Status table). Replaced by PROOF Theorem A, which treats mixed signs and every unitary ρ satisfying H₀. |
| E3: §2.5 justified by Hejhal's L² theory or AA Lemma 5.4 for m̃ < 0 | Replaced by PROOF Theorem B, which uses a cut-off plus the resolvent and handles the pole at ¾ via Lemma 2.2(d). PROOF §3.6 says explicitly that the L² argument does not apply for m̃ < 0. |
| E4: overstated status | Fixed. AA is no longer called published. "No other gap" is gone. §6 lists what is cited and what is open (Theorem B; the B-sign of B1). The status lines carry the "modulo GAPS §6" caveat. |
| Minor: "residual eigenfunctions exist" | Fixed. GAPS §2.2 and Corollary 3.2 now say the 3/16 eigenspace is empty, because M_{1/2}(ρ_u⁺) = 0. |
| Minor: G3 step 3 integrality | Written: r_j²t_j divides N/4, which divides 144u², so E ∈ ℤ. |
| Minor: G3 step 4 | Correct as rewritten. M has determinant 24 on both sides, and the triangular factor multiplies exponents by 24/δ′², which preserves the class t₀/24. Constant terms are set aside, and "a constant weight-½ form is 0" closes the argument. |
| Minor: the B-sign / the AA "cusp form" remark | Fixed. B1 is reframed as an extension; the D-sign is proved by Lemma W and the B-sign stays numerical. AA's remark is corrected in PROOF Lemma 2.2. |
| Minor: the (ρ, ½) vs (ρ̄, −½) bookkeeping | Handled in PROOF §3.1. |
| Minor: cite Zwegers 2019 Thm 4 directly | Done. |

**Stale text in RESULTS.md (minor):**
- RESULTS §5.2, the G2 bullets and the "Bottom line", still present the old Hejhal/AA-Cor.-5.2 argument ("Re S", "cusp form", ρ_u rather than ρ_u⁺) with no "superseded" marker in the section itself. Only the Status bullet says the old reduction is "kept for reference".
- RESULTS §7 item 2 (Theorem A's unwritten steps) should say these are no longer needed for Theorem C (GAPS §1.6).
- RESULTS §7 item 4 should say the D-sign is now proved.

## 2. ρ_u⁺ and Proposition 5.4′

**Consistency of the switch.**
- **G1.** GAPS now states F_u ∈ H_{1/2}(ρ_u⁺), with values in V₋ᵢ = ker(ρ_u(Z) + i).
  - With my convention ψ(−I) = −i, I get ρ_u(Z) = iM_u(−I), and F(Zτ) = F(τ) forces ρ_u(Z)F = −iF.
  - Numerically, |ρ_u(Z)F_u(τ) + iF_u(τ)|/|F_u(τ)| ≤ 2.4·10⁻¹⁶ for u = 2, 8, 9, 12, with all 48–96 components computed from Â₃. The floor is set by the double-precision phases.
  - For u = 2, ρ₂(Z) = −i·I exactly, so V₋ᵢ is everything.
- **G2 and the Poincaré series.** These are applied to ρ_u⁺ (H₀ holds by PROOF Prop. 5.4(3)) with the T-eigenvectors Q_m̃ and Pe_{x₀}, which is exactly PROOF Theorem A's "S_{v,w}" clause.
- **G3.**
  - It is now phrased for H ∈ M_{1/2}(ρ_u⁺), viewed in ℂ^{X_u}. It uses only the monomial ρ_u(S), the T-class of the component (l/u, 0) and µ ≡ 1 on Γ₁(2u²), all of which are unchanged by the restriction.
  - Corollary 3.2 (M_{1/2}(ρ_u⁺) = 0) follows from transitivity on X_u.
- **T_k^vec.**
  - GAPS §2.4 identifies T_k^vec with 2i sin(πl/u)(2π/k) Σ_m̃ S^{ρ_u⁺}_{Q_m̃,Pe_{x₀}} (|m̃|/ñ)^{1/4} I_{1/2}(…). That is PROOF Theorem B(ii) paired with w = Pe_{x₀}; the x₀-coefficient equals ⟨coefficient vector, Pe_{x₀}⟩ because the coefficients lie in V₋ᵢ.
  - The factor 2 in PROOF Theorem A comes from summing over ±c, and does not enter T_k. Correct.

**Independent spot check** (`r5_round2.py` (3)–(4)). Q_m̃ was built from GAPS Lemma PP. S was computed literally from PROOF (0.1), with ρ(γ̃)⁻¹ = ρ(γ⁻¹) (principal lifts), P = ½(1 + iρ_u(Z)), and both c = −k (γ = γ_{h,k}⁻¹) and c = +k (γ = −γ_{h,k}⁻¹).
- ‖ρ(Z)Q + iQ‖/‖Q‖ ≤ 2·10⁻¹⁵ and ‖ρ(T)Q − e(m̃)Q‖/‖Q‖ ≤ 8·10⁻¹⁶. This holds for u = 12 (l = 1), 15 (l = 2), 18 (l = 5, a constant-term modulus) and 46 (l = 3, with r = 1 terms).
- Over all principal m̃, k ≤ 20 and n ∈ {1, 5} (680 cases), |G_k − S⁺(±k)| ≤ 5.9·10⁻¹⁵.
- |2S⁺ − G_k|/|G_k| = 1.00 for every nonzero G_k: **no factor 2**.
- u = 15, 18 and 46 were not among the author's or the previous referee's test cases.

## 3. GAPS §1.6

**Lemma 1.5.** Correct. From ψ(γ) = e((h+d)/24k − s(d,k)/2 − 1/8) and s(d,k) = s(h,k) (since hd ≡ 1), ψ⁻¹e(h/24k)ω_{h,k}⁻¹ = e(1/8 − d/24k).
- This is the same formula for ψ that my `ref_lib.psi_exp` uses, and that was checked against η numerically in round 1.
- With the e(1/8) of §1.5, c^vec = −2s ε e(−d/24k) c_y(m) e(−md/k).

**Lemma PP.**
- *Source 1 (Appell sum).* I re-derived it. Exponents: −δ(a,m) + n(3n+1)/2 + mn for n ≥ 0, and −δ(1−a, m+2) for n = −1. The coefficients are as stated.
- *Sources 2–3 (non-decaying S-pieces, with the cancellation for a > 1/6 and the half-terms at a = 1/6, 5/6).* Checked numerically rather than by hand. I extracted Fourier coefficients of f_y computed from my own Â₃ at Y = 60 and 120, by projecting over the period d (`r5_round2.py` (2)).
  - Cases: y = (1/15, 4/15), (14/15, 2/15), (1/46, 7/46), (45/46, 3/46), (1/120, 7/120), (119/120, 11/120) (five polar terms), (1/6, 1/6), (5/6, 1/2), (0, 3/10), and (2/9, 1/9) (none).
  - Every predicted coefficient is reproduced to 9·10⁻¹² or better at Y = 120 (mostly 10⁻¹⁷). The residual decays with Y as expected from non-polar and non-holomorphic contamination.
- *The author's count.* The 210 726-cusp claim adds up exactly from the per-u lines of `g1_closedform_output.txt`, and the 8033 multi-term cusps (u = 35, 46, 60, 90, 120) do too.

**Proposition 1.6.**
- I checked the B case (M = λ, ν = λd, j = λB) and the D case with 0 < β < 1/6 (M = −λ, ν = −λd, j = −λB). The parity identities hold because (d+1)(B+1) is even. The 5/6 < β < 1 case is symmetric.
- *Independent numeric check* (`r5_round2.py` (5)). c^vec was built from Lemma PP and my own ρ_u entries, then compared with my own implementation of RESULTS §2.2 (ν, j, c₀).
  - Coverage: u ∈ {14, 15, 16, 20, 21, 24, 25, 30, 36, 46, 72, 95, 120}, all l, all cusps with k ≤ 40 (k ≤ 24 for u ≥ 72).
  - Result: 77 920 cusps and 29 680 terms (including constant terms for 6 | u, and 2176 cusps with ≥ 2 polar terms). There are 0 support mismatches, and the max deviation is 4·10⁻¹⁴ (double precision).
  - Most of these moduli (14, 16, 20, 21, 24, 25, 30, 36, 72, 95) are not in the author's list.
- *Consequence.* T_k^vec = T_k for every k, by algebra. Together with round 1's numerics (Σ T_k → A for u = 8, 9, 10, 12, 15, 46, 95), this makes the explicit closed form independent of RESULTS §3's unwritten principal-value Poisson and Abel steps.
- *Scope statement.* Correct: the uniform remainder bound is still unwritten, and only Theorem B needs it.

## 4. Citations of PROOF.md

| GAPS uses | PROOF proves | hypotheses for ρ_u⁺ |
|---|---|---|
| Theorem A: Σ_{c≤x}S/c ≪ x^{1/2−δ}, S_{v,w} version, m̃ñ < 0 | Theorem A (§3.5; step 5 for the vector version) | H₀: PROOF Prop. 5.4(3). Q_m̃ and Pe_{x₀} are T-eigenvectors: Prop. 5.4′(i), and my check above. m̃ < 0 < ñ = n − 1/24. |
| Theorem B: P_{α,m̃} at s = ¾, coefficient formula (ii), constant zero mode (iii), cuspidal shadow (iv) | Theorem B (§3.6), with only the constant 2π cited (Bruinier Thm 1.9) | H₀, k = ½, m̃ < 0. A principal part along the T-eigenvector Q_m̃ instead of e_α is fine by linearity. |
| Theorem C: Bruinier–Funke vanishing | Theorem C (§4) | H₀. Constant terms are allowed (for 6 \| u). |
| Theorem D(a), Prop. 5.4(4)–(5): µ₁ ≡ 1 on Γ₁(2u²), H₁ with N = lcm(2u², 24) | Prop. 5.4 | Proved there, and also proved in GAPS §1.3. I checked it exactly for all l in round 1. |
| Prop. 5.4′: G_k = S⁺_{Q,Pe_{x₀}}(m̃, ñ, ±k) | Prop. 5.4′ (u ≥ 3) | Verified above for u = 12, 15, 18, 46. |

Two small gaps:
- **u = 2.** Prop. 5.4′ is stated for u ≥ 3, while Theorem C is claimed for u ≥ 2. For u = 2, ρ₂(Z) = −i·I (checked), so V₋ᵢ = ℂ^{X₂}, P = I and 5.4′ is trivial. Bringmann–Ono also covers u = 2. One sentence suffices.
- **GAPS §6 cited list.** It omits PROOF Lemma 2.1's citation of Roelcke (Math. Ann. 167, §4) and Duke–Friedlander–Iwaniec (IMRN 2012, §4) for the Maass-operator mapping property and adjointness. The PROOF referee checked these symbolically, but they are formally [C] in PROOF.

## 5. Final status

**Theorem C is proved for every u ≥ 2, modulo the cited results of GAPS §6** (plus Roelcke/DFI as above). The chain is complete:
1. G1, with F_u ∈ H_{1/2}(ρ_u⁺). Checked independently in round 1 and now.
2. PROOF Theorems A–C under H₀ (refereed and accepted; consistent with what GAPS uses).
3. G3 and Corollary 3.2 (correct).
4. Prop. 5.4′ (no factor 2; checked).
5. Prop. 1.6 (algebraic; checked independently on 77 920 cusps).

Theorem C's numerics (round 1) are consistent with every step.

**Required before calling it final (all editorial):**
1. RESULTS §5.2: mark the old G2 bullets and "Bottom line" as superseded (or delete them). Update RESULTS §7 items 2 and 4 (Theorem A's steps are not needed for Theorem C; the D-sign is proved).
2. GAPS §2.4 or §4: add one sentence for u = 2 (ρ₂(Z) = −i·I, so P = I; also Bringmann–Ono).
3. GAPS §6: add PROOF's Roelcke/DFI citation to the list of cited results.

**Not affecting Theorem C:**
- Theorem B remains a sketch, as the author says.
- The B-sign of Prop. B1 is numerical only.

## Files added this round

| script | output | content |
|---|---|---|
| `r5_round2.py` | `r5_round2_output.txt` | (1) F_u ∈ V₋ᵢ for u = 2, 8, 9, 12; (2) Lemma PP against Fourier-extracted coefficients of f_y; (3) Q_m̃ ∈ V₋ᵢ and T-eigen; (4) Prop. 5.4′ against (0.1), with no factor 2, for u = 12, 15, 18, 46; (5) Prop. 1.6 over 77 920 cusps. About 4 min. |
