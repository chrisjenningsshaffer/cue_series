# Audit: what does Andersen–Anderson Thm 5.1 actually use about ρ?

Compiled 2026-12-19. This is Part 1 of the task (line-by-line audit). Part 2 (proofs) and Part 3 (the two representations) are in `unitary_proof.md` in `scripts/circle/unitary_aa/`. Scripts and outputs are listed in `unitary_proof.md` §7.

**Revision after `referee_unitary.md`.**
- §0 and §3.5: the claim about Fay 1977 is withdrawn.
- §5 item 3: the factor-2 statement is corrected (no factor 2; `unitary_proof.md` Prop. 5.4′).
- Rows 12 and 17: cross-references fixed.
- Rows 16 and 17: AA's slip Γ(2s−1) in Prop. 5.7 noted. (Row 16 once also claimed a missing conjugate in (5.6); the PDF has it.)

Source: N. Andersen and G. Anderson, *Formulas for the coefficients of Ramanujan's mock theta functions*, arXiv:2509.02777 (unrefereed preprint). Below, "AA" means this paper, and page numbers are those printed in it. AA §5 (pp. 24–29) is self-described as a sketch ("we sketch a proof", p. 24).

The coordinator relayed findings from the Dyson-rank referee (`referee_dyson_rank.md` §2). I checked each one against the sources; they are folded in below and marked **[ref]**. All of them are confirmed.

## 0. Verdict

**Is "the proofs only use unitarity" true?**
- **True** for the analytic part, with corrections to how it was justified. This covers the analogue of AA Thm 5.1 for m̃ñ < 0, the existence of the harmonic Maass–Poincaré series at s = 3/4 with no pole, its Fourier coefficients as Kloosterman–Bessel series, and the Bruinier–Funke vanishing argument. Each holds for every finite-dimensional unitary representation ρ of Mp₂(ℤ) with ρ(Z) = e(−k/2) (weight compatibility), k = ±½. Finite image is not needed, and neither are a congruence kernel, the Weil structure, a fundamental-discriminant condition, or theta functions.
- **What was wrong is the justification, not the claim.** The two GAPS files rest the unitary-only claim on four citations, and none of them supports it as cited:
  - **Whalen, arXiv:1406.0571.** Its Thm 6 proof covers only the same-sign case, and its Thm 7 covers only weight 0 (§3.3).
  - **AA Lemma 5.4 and AA Prop. 5.3** (which AA attribute to Hejhal, LNM 1001, Ch. 9), cited for continuing P_{α,m̃}, m̃ < 0, to s = 3/4. As used there these are L² statements for m > 0, but for m̃ < 0 the series is not in L² (§3.5). I could not access Hejhal or Fay 1977, and I make no claim about what they cover. In particular I do **not** claim that Fay's resolvent-kernel method fails for m̃ < 0: `unitary_proof.md` §3.6 uses essentially that method.
  - **"Iwaniec, Spectral methods, Cor. 5.7".** AA's [25] is Hislop–Sigal (§3.2, Prop. 5.7 row).
  - **AA's own §5,** which is a sketch.

  `unitary_proof.md` §§2–4 replaces all four with self-contained proofs. These need only:
  - the spectral theorem;
  - Rellich compactness on a compact piece of the fundamental domain;
  - elliptic regularity;
  - classical special-function identities.
- **The theta-correction step needs more than unitarity.** It uses Serre–Stark, which needs a **congruence** subgroup. The two GAPS files already use the level there. Both representations are congruence:
  - ρ_u (restricted to its weight-compatible half, §4) is trivial on the theta lift of Γ(lcm(2u², 24)), and its monomial part is trivial on Γ(2u²);
  - ρ_V is trivial on the theta lift of Γ(16c²).

  Both are now proved structurally (`unitary_proof.md` §5); before, the level of ρ_V was only checked numerically.

**Minimal hypotheses.**
- H₀ = "finite-dimensional, unitary, ρ(Z) = e(−k/2)" for Theorems A, B and C of `unitary_proof.md`.
- H₁ = H₀ + "congruence" (ρ(γ, j_θ(γ,·)) = 1 for γ ∈ Γ(N), some N ≡ 0 mod 4) for the theta step (Serre–Stark).

Finite image is implied by H₁ and is never needed on its own.

**Effectivity.** The power saving δ_ρ > 0 is effective only if one controls the exceptional eigenvalues λ ∈ (3/16, 1/4) of Δ_{1/2} on L²(ρ). For a non-congruence ρ nothing known excludes them, so δ_ρ is ineffective; it is still positive, which is all the two applications need. For congruence ρ the Shimura–Waldspurger correspondence plus Selberg's 3/16 bound should give δ = 1/6 − ε. That is not needed and not checked here (§3.4).

## 1. Properties of ρ that could be used

| code | property |
|---|---|
| **U** | ρ: Mp₂(ℤ) → GL(V) finite-dimensional, preserving a positive-definite Hermitian form; ρ(Z) = e(−k/2) for Z = (−I, i) (weight compatibility, AA (2.4)) |
| **D** | ρ(T) diagonal in the chosen orthonormal basis. Not a hypothesis: implied by U after a unitary change of basis |
| **FI** | finite image (equivalently, finite-index kernel, since Mp₂(ℤ) is finitely generated) |
| **CG** | congruence: ρ(γ, j_θ(γ,·)) = 1 for γ ∈ Γ(N), some N ≡ 0 (4), where j_θ(γ,τ) = θ(γτ)/θ(τ) |
| **W** | ρ is a Weil representation ρ_L |
| **FD** | m = m₀v² with (−1)^{(g−1)/2}m₀ a fundamental discriminant (AA Cor. 5.2) |
| **TH** | existence of the relevant theta functions |

Implications: CG ⇒ FI ⇒ (U after unitarization). W ⇒ CG.

## 2. The audit table

Columns (a), (b), (c): does the step hold, with its proof, for (a) every ρ satisfying U, (b) FI, (c) CG? "✓" means yes. "✓\*" means yes, but the cited source does not prove it in that generality, and `unitary_proof.md` supplies the proof (section given).

### 2.1 Definitions and Kloosterman sums

| # | step | source, page | property used | (a) U | (b) FI | (c) CG | remarks |
|---|---|---|---|---|---|---|---|
| 1 | Mp₂(ℤ), Z = S² = (ST)³, slash action, H_k(ρ) | AA §2.1, pp. 6–8 | none (definitions); ρ(Z) = e(−k/2) from (2.3) with g = Z | ✓ | ✓ | ✓ | For the formal monomial ρ_u on ℂ^{X_u}, ρ_u(Z) is **not** scalar (it pairs x with r(−x), up to unimodular phases). One must restrict to the (−i)-eigenspace of ρ_u(Z), which contains F_u (`unitary_proof.md` §5.2). ρ_V already identifies x ~ −x. |
| 2 | Kloosterman sum S_{αβ}(m,n,c) | AA (4.1), p. 21 | entries of ρ(γ̃); well defined mod Γ_∞ on both sides only if m̃ ≡ μ_α, ñ ≡ μ_β (1), with ρ(T) = diag e(μ_α) | ✓ | ✓ | ✓ | With AA's normalization (entries ρ_{αβ}(γ̃)), well-definedness needs m̃ ≡ −q(α); AA write m/2Δ ∈ ℤ + q(α). `unitary_proof.md` (1.2) uses (ρ(γ̃)^{-1})_{βα}, which is what the Poincaré series produces and is well defined. Bookkeeping only. |
| 3 | S(m,n,−c) = S(m,n,c) | AA (4.2), p. 21, citing Bruinier LNM 1780 Lemma 1.13 | only ρ(Z) = e(−k/2) | ✓ | ✓ | ✓ | Proof for general ρ: `unitary_proof.md` Lemma 1.1. (In AA, Cor. 5.2 is stated for Σ_{c>0} Re S/c; the real part is not needed here.) |
| 4 | trivial bound \|S\| ≤ φ(\|c\|) ≤ \|c\| | — | unitarity (entries of a unitary matrix have modulus ≤ 1) | ✓ | ✓ | ✓ | Hence B ≤ 1 in AA's notation. |

### 2.2 The proof of AA Thm 5.1

| # | step | source, page | property used | (a) U | (b) FI | (c) CG | remarks |
|---|---|---|---|---|---|---|---|
| 5 | Selberg–Poincaré series P_{α,m}(τ,s,k), m̃ > 0: absolute convergence for Re s > 1 | AA (5.2), Prop. 5.3, p. 25; Hejhal p. 415 (7.3) | \|ρ(g)^{-1}e_α\| = 1 (unitary); counting of cosets | ✓ | ✓ | ✓ | |
| 6 | P ∈ L², with norm bounded for Re s ≥ 3/2 | AA p. 25, citing Hejhal p. 668 Prop. 3 | m̃ > 0 (exponential decay at the cusp); unitary | ✓ | ✓ | ✓ | For m̃ < 0 this is **false**; see row 21. |
| 7 | recurrence (Δ_k + s(1−s))P(s) = −4πm̃(s − k/2)P(s+1) | AA (5.3), p. 25 | calculus (Δ_k commutes with the weight-k action) | ✓ | ✓ | ✓ | |
| 8 | meromorphic continuation of P to Re s > ½, simple poles only on (½, 1) | AA Prop. 5.3, citing Hejhal pp. 414, 321 | AA cite Hejhal. What is really used: Δ_k self-adjoint, and its spectrum in [0, ¼) finite and discrete (row 9), via P(s) = −4πm̃(s − k/2)R(s(1−s))P(s+1) | ✓\* | ✓ | ✓ | I could not access Hejhal (not on arXiv or in the local libraries), so I could not confirm that his "Version C" allows arbitrary finite-dimensional unitary χ. `unitary_proof.md` §2 proves the spectral facts directly for any U. For FI one may also reduce to scalar weight-k forms on ker ρ (Roelcke). |
| 9 | spectrum of −Δ_k: real, ≥ (\|k\|/2)(1 − \|k\|/2) = 3/16, finitely many eigenvalues in [0, ¼) | AA (5.4), p. 25, citing Hejhal pp. 291, 316–318, 414 | lower bound: Maass operators, K_{k−2}^* = L_k, and integration by parts over a fundamental domain, needing only unitarity. Finiteness: compactness on the truncated domain plus the cusp analysis (Neumann bracketing) | ✓\* | ✓ | ✓ | **Yes for every unitary multiplier system in weight ±½.** `unitary_proof.md` Lemmas 2.2–2.3 (identities checked symbolically in `laplace_check.py`). The 3/16 bound is attained iff M_{1/2}(ρ) ≠ 0 (k = ½), resp. M_{1/2}(ρ̄) ≠ 0 (k = −½). |
| 10 | Fourier expansion of eigenfunctions u_j: zero mode c(0)y^{1−s_j}, other modes c(ñ)W_{k sgn ñ/2, s_j−½}(4π\|ñ\|y) | AA p. 26 | separation of variables; L² at the cusp | ✓ | ✓ | ✓ | `unitary_proof.md` Lemma 2.4. |
| 11 | "the bottom eigenvalue 3/16 occurs iff there is a holomorphic **cusp** form F of weight \|k\|" | AA pp. 24, 26 | — | — | — | — | **Inaccurate [ref].** In weight ½, y^{1/4}F ∈ L² also for non-cuspidal F (y^{1/2}·y^{−2} is integrable). The 3/16 eigenspace is y^{1/4}M_{1/2}(ρ) (the residual spectrum), not y^{1/4}S_{1/2}(ρ). AA's Fourier expansion does include the c(0)y^{1−s} term, so their (5.9) is unaffected. |
| 12 | identification of the 3/16 eigenspace with y^{k/2}F, F holomorphic | AA p. 26 | L_k u = 0 ⇔ y^{−k/2}u holomorphic; L² ⇔ moderate growth with exponents ≥ 0 | ✓ | ✓ | ✓ | `unitary_proof.md` Lemma 2.2(b) (k = ½) and (c) (k = −½). Valid for every unitary ρ. Consequence: c_{αℓ}(ν) = 0 for ν < 0 when k = ½ (for ν > 0 when k = −½). |
| 13 | Lemma 5.4 (residue of P at s_j), m > 0 | AA pp. 26–27 | unfolding, using ρ unitary in the change of variables (stated on p. 26) | ✓ | ✓ | ✓ | m > 0 only. Not needed for Thm 5.1 itself, only for (5.6). |
| 14 | Lemma 5.5 (m > 0 > n): [P_{α,m}(s), P^*_{β,−n}(s+2)] = Γ-factor · Z_{m,n}(s) + R_{m,n}(s), with R holomorphic and O(1) on σ > ½ | AA pp. 27–28; Bruinier pp. 31–33 for the inner integral | unfolding; Bruhat decomposition with ρ-entries; \|S(c)\| ≪ \|c\| (unitary); the integral formulas [GR 3.384.9, 7.621.11] | ✓ | ✓ | ✓ | **This is the mixed-sign case both applications need.** AA's constant Γ(2s+1)/(4^{s+1}π\|ñ\|²Γ(s−k/2)Γ(s+2+k/2)) was checked numerically (`aa_lemma55_check.py`). Notation: P^* is built with ρ̄ = dual representation and weight −k. ρ̄ is unitary and compatible with weight −k whenever ρ satisfies U. |
| 15 | Lemma 5.6 (m, n > 0) | AA p. 28 | same as row 14 | ✓ | ✓ | ✓ | Not needed (both applications have m̃ñ < 0). |
| 16 | residue formula (5.6) | AA p. 28 | rows 13–14 | ✓ | ✓ | ✓ | Lemma 5.4 and (5.6) carry the complex conjugate, as in `unitary_proof.md` (3.3): the residue is ∝ Σ_ℓ \overline{c_{αℓ}(m̃)}c_{βℓ}(ñ). (An earlier version called this an AA slip; the text extraction had dropped the overline.) |
| 17 | Prop. 5.7: Z_{m,n}(s) ≪ \|t\|^{1/2}/(σ − ½), ½ < σ ≤ 1, \|t\| ≥ 1 | AA p. 29; "Corollary 5.7 of [25]" | Stirling; Cauchy–Schwarz; resolvent bound ‖(A − z)^{-1}‖ ≤ 1/\|Im z\| for self-adjoint A; recurrence (row 7) | ✓ | ✓ | ✓ | [25] is **Hislop–Sigal**, *Introduction to spectral theory*, not Iwaniec as GAPS-rank §2.2 states. The resolvent bound is the spectral theorem (`unitary_proof.md` Lemma 2.5). The resulting estimate is `unitary_proof.md` Lemma 3.2 (3.1) and Lemma 3.3 (3.2), and it holds for ½ < σ ≤ 2 (needed when B = 1). **AA slip:** the Stirling ratio in AA's proof has Γ(2s−1); it must be Γ(2s+1) (from Lemma 5.5's Γ*), otherwise one gets \|t\|^{5/2} (`unitary_proof.md` §3.4). |
| 18 | Perron's formula (Davenport Ch. 17), abscissa a = B + ε, truncation error x^{B+ε}/T | AA p. 29 | absolute convergence of Σ\|S\|/\|c\|^{1+a} | ✓ | ✓ | ✓ | B ≤ 1 trivially (row 4). |
| 19 | contour shift to Re = ε; Phragmén–Lindelöf; T = x^{2B/3}; error O(x^{B/3+ε}) | AA p. 29 | row 17 on the left edge, absolute convergence on the right edge | ✓ | ✓ | ✓ | **"The trivial bound gives x^{1/3+ε}" is correct [ref]**: with B = 1 the right edge Re(Perron var) = 1 + ε lies outside the range of (5.7), but there Z is absolutely convergent. Main terms x^{2s_j−1} remain, from poles s_j ∈ (½, ¾]. |
| 20 | (5.9): a_j ∝ Σ_ℓ c_{αℓ}(m̃)c_{βℓ}(ñ) | AA p. 29 | rows 12, 16 | ✓ | ✓ | ✓ | **For m̃ñ < 0 the term s_j = ¾ (λ = 3/16) vanishes**, for every unitary ρ, by row 12. The other exceptional s_j are < ¾ strictly, so δ_ρ > 0. |

### 2.3 Corollary 5.2 and the inputs it cites

| # | step | source, page | property used | (a) U | (b) FI | (c) CG | remarks |
|---|---|---|---|---|---|---|---|
| 21 | Cor. 5.2: Weil bound S ≪ c^{1/2+ε} | AA p. 24, citing AAW (Forum Math. 37 (2025)) Thm 1.1 | **W + FD + odd rank** | ✗ | ✗ | ✗ (not in general) | Only used to get B ≤ ½. **Not needed**: B ≤ 1 still leaves a power saving, provided the 3/16 term vanishes (row 20). |
| 22 | Cor. 5.2: Σ_{c>0} Re S/c ≪ x^{1/2−δ} | AA pp. 24–25 | (4.2) with a property of ρ_L to pass from Σ_{0<\|c\|≤x} to Σ_{c>0} Re | — | — | — | Not needed. For any U, S(−c) = S(c) (row 3), so Σ_{0<\|c\|≤x} = 2Σ_{0<c≤x} without taking real parts. |

## 3. The other inputs listed in the task

### 3.1 Spectral theory of Δ_k on L²(Γ\H, ρ) (Hejhal, Roelcke, Selberg)
- **What is used.**
  - (i) Δ_k is a semibounded symmetric operator, so it has a self-adjoint (Friedrichs) extension A.
  - (ii) A ≥ (|k|/2)(1−|k|/2).
  - (iii) σ_ess(A) ⊂ [¼, ∞), and A has finitely many eigenvalues in [0, ¼), each of finite multiplicity.
  - (iv) Eigenfunctions are real-analytic and have the stated Fourier expansions.
- **Property.** U only. For (iii) one needs dim V < ∞, so that min_{μ_α∉ℤ} dist(μ_α, ℤ) > 0 and there are finitely many singular components.
- **Sources.**
  - Roelcke (Math. Ann. 167 (1966), 168 (1967)) treats scalar multiplier systems of real weight on any Fuchsian group of the first kind. For FI ρ this covers the vector-valued case by restriction to ker ρ.
  - For general U, AA cite Hejhal Vol. 2, which I could not access. Its page references are AA's and are **unverified** here.
  - `unitary_proof.md` §2 therefore proves (i)–(iv) directly (Neumann bracketing), so nothing depends on Hejhal.

### 3.2 Kuznetsov / Proskurin / Goldfeld–Sarnak
- AA use **only** the Goldfeld–Sarnak device: the inner product of two Selberg–Poincaré series, plus the resolvent bound.
- No Kuznetsov or Proskurin formula is used, so no Kuznetsov-type input (Bessel transforms, Eisenstein contributions, coefficient bounds) is needed.
- Goldfeld–Sarnak's Lemma 1 (Invent. Math. 71 (1983)) has the same structure for scalar Γ.
- Pribitkin (Forum Math. 12 (2000)) treats general weight and multiplier.

### 3.3 Whalen, arXiv:1406.0571, Thms 6–7 — **not usable as cited [ref]**
I read the preprint (`papers/circle/whalen_vector_valued_rademacher_1406.0571.txt`).
- **Hypotheses.** Def. 1 (p. 3): a "normal multiplier system" is unitary, **finite image**, consistent, with ρ(Tʰ) diagonal. So Whalen assumes FI.
- **Thm 6** (p. 12) is *stated* for m_i n_j ≠ 0, with bound |m_i n_j|^{1−σ+ε}|t|^{1−σ+ε}/(σ − ½). Three problems:
  - the statement is garbled ("|Im s| < 1 … as Im s → ∞");
  - the bound is weaker than AA (5.7) near σ = ½ by an ε, and different near σ = 1;
  - its proof (App. C, Lemmas 1–2, pp. 16–19) defines the Poincaré series only for m_i > 0, and Lemma 2 assumes m_i, n_j > 0. **The mixed-sign case, which both applications need, is not proved.**
- **Thm 7** (n = 0) is proved in App. D (pp. 20–21) **only in weight 0 with μ_i = 0**, and the proof uses FI. It does **not** cover weight ½, contrary to GAPS-rank §2.2.
- **Publication status.** The paper is an unpublished preprint ("these notes"), so GAPS-rank's "published" is wrong.
- **Replacement.** Use AA Lemma 5.5 (mixed sign), rewritten in full in `unitary_proof.md` §3. Sun (arXiv:2406.06294, §6, Thm 6.1) is a precedent for the same argument with the non-Weil multiplier μ_p and m ≤ 0 < n. Sun also tracks polynomial dependence on m and n, which AA do not.

### 3.4 The residual spectrum at 3/16 and the exceptional eigenvalues in (3/16, ¼)
- **Lower bound.** λ ≥ 3/16 holds for **every** unitary multiplier system in weight ±½ (row 9).
- **Residual spectrum.**
  - The 3/16 eigenspace is y^{1/4}M_{1/2}(ρ) (k = ½), and its eigenfunctions have no Fourier modes of negative index (row 12). It contributes nothing when m̃ñ < 0. This needs only U.
  - For ρ_u it is in fact **empty**. GAPS-rank §3 (G3) shows H_{x₀} = 0 for every H ∈ M_{1/2}(ρ_u), and X_u is a single SL₂(ℤ)-orbit, so M_{1/2}(ρ_u) = 0 **[ref]**.
  - GAPS-rank §2.2's sentence "such eigenfunctions exist (unary theta series of type ρ_u)" is therefore wrong. It is harmless.
- **Exceptional eigenvalues in (3/16, ¼).**
  - They are finite in number for any U.
  - Each is > 3/16 strictly, since equality forces L_k u = 0. So s_j < ¾, and each contributes x^{2s_j−1} with 2s_j − 1 < ½.
  - Hence δ_ρ = ½ − max(⅓, max_j(2s_j−1)) > 0.
- **Can they appear?**
  - For FI with non-congruence kernel, nothing excludes them. In weight 0, Selberg (1965) observed that suitable finite-index (non-congruence) subgroups have arbitrarily small λ₁, and no argument in weight ½ rules out the analogue.
  - So δ_ρ > 0 always, but it is **not effective** without spectral information on ρ.
  - For CG, the Shimura–Waldspurger correspondence (spectral parameter r ↦ 2r, λ ↦ 4λ − ¾) together with Selberg's λ′ ≥ 3/16 should give λ ≥ 15/64, hence 2s_j − 1 ≤ ¼ < ⅓ and δ = 1/6 − ε. I did not check the correspondence for these level and multiplier data. It is **not needed**: both applications only need some δ > 0.

### 3.5 Continuation of the weight-½ Maass–Poincaré series to s = ¾; Fourier expansion; Bruinier–Funke
- **What was cited.**
  - GAPS-rank §2.5 and GAPS-overpartition §3.5 continue P_{α,m̃}(τ,s), with **m̃ < 0**, citing Hejhal Ch. 9 / Fay 1977 and AA Lemma 5.4. The argument they actually spell out is the L² one: continuation as in AA Prop. 5.3, with the pole killed via AA Lemma 5.4.
  - **That argument does not apply [ref].** AA Lemma 5.4 and AA's L² continuation are stated for m > 0, while the series with m̃ < 0 grows like e^{2π|m̃|y} and is not in L².
  - **Withdrawn (correction to the first version of this audit).** The first version also lumped **Fay 1977** with "L² statements that do not apply". I could not access Fay's paper. Its subject, Fourier coefficients of the resolvent kernel, is the standard source for continuing growing (Niebur-type) Poincaré series, and `unitary_proof.md` §3.6 uses essentially that method. The claim about Fay is therefore withdrawn. A citation of Fay may well be adequate, but I have not verified it.
- **The Fourier-expansion route.**
  - This is what Bringmann–Ono and Sun Props 5.3–5.4 do: define P(·, ¾) by its Fourier series, whose coefficients converge by the Kloosterman cancellation.
  - To get modularity this way, the Fourier series must converge **locally uniformly in τ and s**. That needs bounds on the coefficient series that are polynomial in ñ, uniformly in s near ¾.
  - AA Thm 5.1 gives no uniformity in ñ: its constant depends on m and n. Sun's Thm 6.1 does give it (|m n|³), at the price of coefficient bounds for the exceptional Maass forms (Sun, proof of Cor. 6.2). Here "coefficient bounds for Maass cusp forms" would enter.
- **The route used instead (`unitary_proof.md` §3).**
  - Subtract a cut-off copy G(s) of the growing term. Then (Δ_k + λ(s))G is compactly supported, and F(s) := G − R(λ(s))(Δ_k + λ(s))G is the continuation (Fay's / Colin de Verdière's method).
  - This uses only U (through rows 8–9) and **needs no uniformity in ñ**.
  - The pole at s = ¾ (λ = 3/16) has residue ∝ ⟨(Δ_k + λ)G, u⟩. This inner product picks out the m̃-th Fourier mode of u, which is 0 for u ∈ y^{1/4}M_{1/2}(ρ) and m̃ < 0.
  - The coefficients at s = ¾ are the Kloosterman–Bessel series, by the identity theorem for each fixed ñ separately.
- **The n = 0 coefficient.** The applications do not need the series at n = 0, only the fact that the constant term of P(·, ¾) is a constant (no y^{1/2} term). That follows from L² of F(¾) − G (`unitary_proof.md` Thm B(iii)). So Whalen Thm 7 is not needed.
- **Bruinier–Funke** (Duke 125 (2004), Prop. 3.5).
  - The pairing comes from Stokes' theorem applied to the closed 1-form Σ_α H_α g_α dτ.
  - Invariance of that form uses ρ^T ρ̄ = I, i.e. unitarity. Only the single cusp of Mp₂(ℤ) enters.
  - So it holds for U. `unitary_proof.md` Thm C gives the proof.

### 3.6 Coefficient bounds for Maass forms
- Not used in AA Thm 5.1: only the finitely many numbers c_{αℓ}(m̃), c_{βℓ}(ñ) enter (5.9).
- Needed only for uniformity in m and n (Sun Cor. 6.2), which neither application needs.

### 3.7 Weil bound vs trivial bound
- The trivial bound |S| ≤ |c| gives B ≤ 1, and the theorem then has error x^{1/3+ε}, plus exceptional terms x^{2s_j−1} with 2s_j − 1 < ½. This is enough.
- The Weil bound (W + FD) would improve the error to x^{1/6+ε}, which neither application needs.

### 3.8 Theta correction: Serre–Stark — **needs CG**
- Serre–Stark (LNM 627, Thm A) classifies M_{1/2}(Γ₁(N), χ). For non-congruence ρ, M_{1/2}(ρ) may contain non-congruence forms, and the argument fails.
- This is the **only** place where more than U is used.
  - GAPS-rank Lemma 3.1 needs μ₁ ≡ 1 on Γ₁(2u²).
  - GAPS-overpartition Lemma 3.6 needs level 2^a c² for some a ≥ 4, with theta multiplier.
- Both are now proved (`unitary_proof.md` §5): the first by a direct computation, the second structurally, with level exactly 16c².
- Shimura's theta inversion (Ann. of Math. 97 (1973)), used in GAPS-rank G3, concerns explicit theta series and has nothing to do with ρ.

## 4. Summary table (property actually needed)

| ingredient | needs | holds for ρ_u⁺, ρ_V? |
|---|---|---|
| Thm A (Σ S/c ≪ x^{1/2−δ}, m̃ñ < 0) | U | yes (U) |
| explicit error x^{1/3+ε} beyond exceptional terms | U (trivial bound) | yes |
| effective δ | spectral gap information (e.g. CG + Shimura lift, not checked) | not needed |
| Thm B (P(·, ¾) exists, harmonic, no pole, KB-series coefficients) | U | yes |
| Thm C (Bruinier–Funke vanishing) | U | yes |
| theta step (Serre–Stark) | CG with explicit level | yes: ρ_u⁺ level \| lcm(2u², 24) (monomial part Γ(2u²)), ρ_V level 16c² (`unitary_proof.md` §5) |
| Weil bound, FD, theta functions, Weil structure | — | never needed |

## 5. Corrections to the GAPS files implied by this audit

1. **GAPS-rank §2.2 table and caveat.**
   - Replace the Whalen citation by AA Lemma 5.5 / `unitary_proof.md` §3 (and Sun §6 as precedent).
   - Remove "Thm 7 covers n = 0" and "published".
   - Correct "Iwaniec, Cor. 5.7" to Hislop–Sigal Cor. 5.7 (or the spectral theorem).
   - Delete "such eigenfunctions exist": M_{1/2}(ρ_u) = 0 by G3.
   - "Finite image" is not needed.
2. **GAPS-rank §2.5 and GAPS-overpartition §3.5.** Replace the Hejhal/Lemma 5.4 continuation by `unitary_proof.md` Thm B.
3. **GAPS-rank §1.3 "Properties".** ρ_u on ℂ^{X_u} has ρ_u(Z) = i·M_u(−I), a monomial matrix pairing x with r(−x), which is not scalar for u ≥ 3. Weight compatibility holds on V_{−i} = ker(ρ_u(Z) + i), which contains every value of F_u (forced by the transformation law). Use ρ_u⁺ := ρ_u|_{V_{−i}}.
   - **Corrected; the first version of this item was wrong.** It said "GAPS's coset sums are 2·S⁺_{Pe_y,Pe_{x₀}}". That is false:
     - the entry identity behind it holds only for g with y = r(x₀γ);
     - Pe_y is not a ρ(T)-eigenvector when the first coordinate of y is non-zero;
     - the ρ_u⁻ part does not contribute equally.
   - **Correct statement (`unitary_proof.md` Prop. 5.4′), with no factor 2.** For each principal exponent m̃, the q^{m̃}-coefficient vector Q_{m̃} lies in V_{−i} and is a ρ_u(T)-eigenvector, and GAPS's k-sum equals S^{ρ_u⁺}_{Q_{m̃},Pe_{x₀}}(m̃, n − 1/24, ±k). Checked in `rho_u_plus_sums.py` to 3·10^{−29}, and consistent with GAPS's T_k^{vec} = T_k (3·10^{−30}).
4. **GAPS-overpartition Lemma 3.1(4).** The level 16c² is now proved (`unitary_proof.md` Thm 5.6). Unitarity also follows structurally: finite image from the level, then Weyl's averaging trick.
5. **Both GAPS files.** "[P modulo C]" for the cancellation step should read "[P]: `unitary_proof.md` §§2–4", because AA §5 is a sketch in an unrefereed preprint.
