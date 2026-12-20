# Referee report on `unitary_proof.md` and `unitary_audit.md`

*Note (on committing): the referee's own scripts, outputs and downloaded papers are not in the repository; only the reports are.*

Referee: independent check, 2026-12-19. All code and outputs are in this folder. Nothing outside it was modified. Run the scripts from this folder with `../../../../.venv/bin/python`.

## Verdict table

| # | item | verdict |
|---|---|---|
| 1 | **Theorem A** (AA-type estimate under H₀ only, error x^{1/3+ε}, no s = ¾ term when m̃ñ < 0) | **Correct.** Every step checks, including the mixed-sign case. Nothing uses finite image, congruence or Weil structure. Minor presentation fixes only. |
| 2 | **Theorem B** (harmonic Poincaré series at s = ¾, m̃ < 0, via cut-off and resolvent) | **Correct.** The resolvent construction, the absence of a pole at ¾, the expansion, the convergence in increasing c and the identity-theorem step all hold. I checked the cited constant 2π(\|m̃\|/ñ)^{1/4} against Bruinier LNM 1780, Thm 1.9 / Prop. 1.10 (PDF): it is right. |
| 3 | **Theorem C** (Bruinier–Funke vanishing) | **Correct.** The invariance of the 1-form uses exactly ρᵀρ̄ = I, and the Stokes argument is complete. |
| 4a | ρ_u⁺: eigenspace restriction, M_u homomorphism, M_u = I on Γ(2u²), µ₁ ≡ 1 on Γ₁(2u²), η with theta multiplier on Γ(24), H₁ with N = lcm(2u², 24) | **Correct.** The proofs check, and I reproduced them exactly in my own code (r4, r3). |
| 4b | ρ_u⁺: "the GAPS coset sums are exactly twice the Kloosterman sums S^{ρ_u⁺}_{Pe_y,Pe_{x₀}}" (PROOF §5.2) | **Incorrect as stated.** For each y the identity fails (r4). For y = (a,b) with a ∉ ℤ, Pe_y is not a ρ(T)-eigenvector, so the sum is not even well defined. "ρ_u⁻ contributes the same amount for c > 0" is also false. The correct statement has **no factor 2**: GAPS's c-sum with the full principal-part vector Q ∈ V_{−i} equals S^{ρ_u⁺}_{Q,Pe_{x₀}}. This does not affect cancellation or the exact formula, but the paragraph must be rewritten. |
| 4c | ρ_V: torsion specializations of μ̃, (5.1) on Γ(8), Prop. 5.5 on Γ(8c²), rescalings to Γ(16c²), exactness | **Correct.** I confirmed numerically with an independent μ̃ for c = 3, 5 (r5). Minor: the "sharpness" sentence is imprecise, and exactness of the level is better proved from the order of ρ_V(T). |
| 5 | **AUDIT.md** | **Substantially correct.** The claims about Whalen, AA Lemma 5.4 and AA's [25] = Hislop–Sigal are confirmed against the sources. The lumping of **Fay 1977** with "L² statements" is unsupported, and is inconsistent with PROOF §3.6, which uses Fay's method. Hejhal could not be checked (by the author or by me). There are a few wrong internal cross-references. |
| 6 | **Overall:** do A–C + H₁ complete G2 and the s = ¾ step? | **Yes, for both applications**, once item 4b is corrected. What remains outside this scope is listed in §6. |

**Overall verdict: accept with minor revision.** Theorems A, B and C are correct for every finite-dimensional unitary ρ with ρ(Z) = e(−k/2), k = ±½. The level statements (H₁) for ρ_u⁺ and ρ_V are proved. The one real error is a bookkeeping statement in PROOF §5.2: the claimed factor 2 between GAPS's coset sums and ρ_u⁺-Kloosterman sums, and the claim that Pe_y is a T-eigenvector. It does not affect any theorem, but it is false as written, and if applied literally it would put a factor 2 into the rank formula.

---

## 1. Theorem A

**What I checked, step by step.**

**Lemma 1.1.** The four items are correct.
- (2): the principal-branch lift of −γ is Z⁻¹γ̃, and the factors e(±k/2) cancel.
- (4): conjugation sends (ρ, k, m̃, ñ) to (ρ̄, −k, −m̃, −ñ), and ρ̄(Z) = e(k/2) = e(−(−k)/2).
- Checked numerically on ρ_u⁺ (r4 (e)): S⁺(−c) = S⁺(c) to 10⁻³⁰. On the complementary V_{+i}, S⁻(−c) = −S⁻(c).

**Lemma 2.1 / 2.2: Maass operators and the bound λ ≥ 3/16.** Checked symbolically (r1):
- (1a, 1b): −Δ_k = K_{k−2}L_k + (k/2)(1−k/2) = L_{k+2}K_k − (k/2)(1+k/2).
- (2): y⁻²[(K_{k−2}w) ū − w \overline{L_k u}] = ∂_x(iy⁻¹wū) + ∂_y(y⁻¹wū) exactly. The associated 1-form −y⁻¹wū dτ̄ is Γ̃-invariant when ρ is unitary (I checked the factor (cτ+d)⁻²|cτ+d|⁴(cτ̄+d)⁻² = 1). So K_{k−2}* = L_k with no boundary terms.

Consequences:
- For k = ½ the first form gives λ ≥ 3/16. For k = −½ the second form gives λ ≥ 3/16 (r1 (8)).
- Equality forces L_k u = 0 (resp. K_k u = 0), so the 3/16 eigenspace is y^{1/4}M_{1/2}(ρ) (resp. y^{1/4}\overline{M_{1/2}(ρ̄)}).
- These eigenfunctions have modes of one sign only.
- y^{1/4}F is in the form domain even when F has a constant term: the cut-offs have ‖L_k(χ_Y y^{1/4})‖² ≍ Y^{−1/2} → 0.

This is valid for every unitary multiplier in weight ±½. It also corrects AA's "cusp form" to "holomorphic form" (the residual spectrum).

**Lemma 2.3: finiteness below ¼ (Neumann bracketing).** Correct.
- The averaged density is pointwise y²|∇u|² − ky·Im(ū u_x) (r1 (3)). PROOF writes "·(±1)"; the sign is −, which is what step 4's −2πkν/y uses.
- Zero mode: the substitution y = Ye^t, a = e^{t/2}b is checked exactly (r1 (6)). The Robin form has the single eigenvalue −¼, so each zero mode contributes only the eigenvalue 0 (constants), and its essential spectrum starts at ¼.
- The nonzero-mode estimate (Y ≥ max(|k|/πν_*, 1/(2√2πν_*))) is right. ν_* > 0 needs only dim V < ∞; the μ_α may be irrational.
- Rellich on the Lipschitz domain 𝔽_Y and min–max bracketing are standard.

**Lemma 2.4 / 2.5.** Correct.
- The Whittaker modes solve (Δ_k + s(1−s))u = 0 to 10⁻³⁹ (r1 (5)).
- The resolvent bound is the spectral theorem. A pole of P(s) at an eigenvalue is simple, because λ′(s_j) = 1 − 2s_j ≠ 0.
- A remark worth adding: −Δ_k on C_c^∞ is in fact essentially self-adjoint (complete surface, bounded magnetic term), so the choice of Friedrichs extension is immaterial.

**Lemma 3.1 / 3.2: the series and the continuation.**
- Δ_k(e(m̃τ)y^s) = [s(s−1) − 4πm̃(s−k/2)y]e(m̃τ)y^s (r1 (4)).
- One point should be said explicitly: (3.1) needs ‖P(s+1)‖ ≪ 1 **uniformly in Im s**. This holds because the majorant Σ e^{−2πm̃ Im γτ}(Im γτ)^σ does not depend on t. As written, "bounded for Re s in compact subsets" does not say this.

**Lemma 3.3: the mixed-sign Goldfeld–Sarnak identity.** Correct. Independently checked (r2):
- (a) i^k ∫(t+i)^{−k}(t²+1)^{k/2−s}e(−ñyt)dt = π(π|ñ|y)^{s−1}W_{−k/2,½−s}(4π|ñ|y)/Γ(s−k/2), for ñ < 0, both signs of k, and complex s: 10⁻²²–10⁻²⁶.
- (b) the Mellin value Γ*(s): 10⁻²⁶.
- (c) |Γ*(σ+it)|·|t|^{1/2}·4π^{3/2}ñ² → 1, uniformly for σ ∈ [0.55, 2]. So |Γ*|⁻¹ ≍ |t|^{1/2}.

PROOF's Γ(2s+1) is right. AA's Prop. 5.7 writes Γ(2s−1) in the Stirling ratio, which is a typo (it would give |t|^{5/2}).

**The remainder, and why the reduction to m̃ > 0 matters.** The reduction to m̃ > 0 > ñ (via (ρ̄, −k)) is essential and is done correctly.
- For m̃ > 0, Re w ≤ 0 and |e^w − 1| ≤ |w| (r2 (d)). For m̃ < 0 directly, e^w would blow up as y → 0.
- The c-th remainder is ≪ c⁻² with y-power exactly 0, and the t-integral converges for σ > 0. So R is holomorphic and bounded on Re s ≥ σ₀ > 0.

This is the precise point where Whalen's proof (m_i, n_j > 0 only) does not cover the case. Sun §6 (Lemma 6.4) uses the same conjugation trick with weight −½ and μ̄_p; I confirmed this in the arXiv text.

**§3.4: no contribution from s = ¾.** Correct.
- One of c_{αℓ}(m̃), c_{βℓ}(ñ) is a wrong-sign coefficient of y^{1/4}F or y^{1/4}F̄.
- R is holomorphic there, and Γ*(¾) ≠ 0.
- All other exceptional s_j are strictly below ¾, because equality forces L_k u = 0 or K_k u = 0.

PROOF's (3.3) correctly conjugates c_{αℓ}(m̃); AA's Lemma 5.4 and (5.6) omit the conjugate.

**§3.5: Perron and the contour shift.** Correct.
- With Ψ(w) = Z((1+w)/2), (3.2) gives |t|^{1/2}/ε on Re w = ε.
- Absolute convergence gives O(1) on Re w = 1+ε, and Phragmén–Lindelöf gives T^{(1+ε−σ)/2+ε} in between.
- The total error is x^{1+ε}/T + x^εT^{1/2}, which is x^{1/3+ε} at T = x^{2/3}.
- The near-diagonal terms (x ∈ ℤ+½) cost log x. The residues are 2Res_{s_j}Z·x^{w_j}/w_j.

**Hidden hypotheses?** None.
- Finite image is not used anywhere. (μ_α may be irrational: only dim V < ∞ enters, through ν_* and the finitely many zero modes.)
- Congruence and the Weil structure are not used either.
- The Eisenstein majorant is that of SL₂(ℤ) and is independent of ρ.

**Numerical sanity (r6).** This uses the genuine ρ_u⁺ sums S⁺ = (formal(c) + formal(−c))/2, not the formal ρ_u sum used in `kloosterman_partial_sums.py`. For u = 8, 9, 12 and c ≤ 2400, |Σ_{c≤x}S⁺/c| stays ≤ 0.26, with no growth, and max|P|/x^{1/3} ≤ 0.061.

**Minor fixes for item 1.**
- (i) Write the density in Lemma 2.3 with the definite sign −ky Im(ū u_x).
- (ii) Lemma 3.1(b): state uniformity in Im s.
- (iii) "eigenvalue of Δ_k" in the definition of E_ρ should read "of −Δ_k = A".
- (iv) Theorem A's last display carries +ε; the summary in the task statement ("≪ x^{1/2−δ_ρ}") drops it.
- (v) Note AA's Γ(2s−1) typo, and that AA (5.6) omits the conjugate.

## 2. Theorem B

**Construction.**
- φ_s = M_{−k/2,s−½}(4π|m̃|y)e(m̃x) solves (Δ_k+λ)φ = 0. I checked this for k = ½ at s = ¾ and at complex s (r1 (5)); the index −k/2 matches (k/2)sgn(m̃).
- G is well defined and smooth. Within 𝔽, Im γτ ≥ 2 forces γ ∈ Γ_∞, because Im is maximal on 𝔽. So G = hφ_s e_α on 𝔽, and g(s) is supported in 2 ≤ y ≤ 3. Its dependence on s as an L²-valued function is holomorphic for Re s > ½: M_{κ,μ} has poles only at 2μ ∈ −ℕ.
- 𝓕^♯ = G + (A−λ(s))⁻¹g. The sign is right: (A−λ)u = g is equivalent to (Δ+λ)(G+u) = 0.
- For Re s > 1, 𝓕 − G ∈ 𝒟(A), with an O(y^{1−σ}) tail. Also λ(s) ∉ σ(A), since λ(s) is non-real or < 0. So 𝓕 = 𝓕^♯.
- Poles in Re s > ½ occur only where λ(s) ∈ σ_p(A) ∩ [3/16, ¼), i.e. at s ∈ E′.

**No pole at ¾.** The polar part is Π_{3/16}g(s)/(3/16 − λ(s)). ⟨g(s), u⟩ is an x-integral over the strip, which picks the m̃-mode of u_α, and that mode vanishes for every s (Lemma 2.2(d)). So Π_{3/16}g(s) ≡ 0. Correct; this needs only H₀.

**Properties (i), (iii), (iv).**
- At s = ¾: M_{−1/4,1/4}(Y) = (√π/2)Y^{1/4}e^{Y/2}erf√Y, W_{1/4,1/4}(Y) = Y^{1/4}e^{−Y/2} and W_{−1/4,1/4}(Y) = Y^{1/4}e^{Y/2}Γ(½,Y), all to 10⁻⁴¹ (r1 (7)).
- The zero mode of the L² remainder solves y²a″ + (3/16)a = 0, with solutions y^{3/4} and y^{1/4}. L² excludes y^{3/4}, so in the f-normalization the zero mode is a constant.
- So ξ_{1/2}P has only positive exponents and is a cusp form.
- Uniqueness up to M_{1/2}(ρ) follows from Theorem C.

**Fourier coefficients (ii).**
- β(ñ, s) is holomorphic on U = {Re s > ¾ − δ_ρ/2}, because every s_j ∈ E_ρ has s_j ≤ ¾ − δ_ρ/2.
- The j = 0 term of the I-Bessel expansion is the Dirichlet series Σ(S(c)/c)c^{1−2s}. By Theorem A its partial sums are ≪ x^{½−δ_ρ+ε}, so it converges, locally uniformly, on U.
- The j ≥ 1 terms converge absolutely on Re s > ½. Splitting I_{2s−1}(z/c) into its leading term plus O(c^{−2σ−1}) justifies the c-series in increasing order.
- The identity theorem on the connected set U is correctly applied, one ñ at a time.

**The constant.** I checked it against the source: Bruinier, LNM 1780, Thm 1.9 and Prop. 1.10 (author's PDF, `dl/bruinier_lnm1780.pdf`, pp. 30 and 34).
- For principal index m < 0 and n > 0, Bruinier has b(γ,n,s) = 2π|n/m|^{(k−1)/2}Γ(s+k/2)⁻¹ Σ_{c≠0} H_c I_{2s−1}(4π√|mn|/|c|), with H_c ∋ 1/|c| and the same phase e^{−πi sgn(c)k/2} and ρ⁻¹-entries as (0.1).
- At s = 1−k/2 this is 2π|n/m|^{(k−1)/2}.
- For a ρ with scalar ρ(Z), Bruinier's normalization (sum over Γ̃_∞ = ⟨T⟩ with 1/(2Γ(2s))) has principal part 2q^m e_α. Normalizing to q^m e_α and using S(−c) = S(c) gives 2π(|m̃|/ñ)^{1/4} Σ_{c≥1} S(c)/c · I_{1/2}(4π√(|m̃|ñ)/c), exactly PROOF's (ii).
- Bruinier's Bruhat computation (pp. 31–33) uses only linearity of ρ-entries, as PROOF claims.

**What PROOF says this replaces.** The claims are right.
- The Fourier-series route (Bringmann–Ono; Sun Props 5.3–5.4) needs locally uniform convergence in (τ, s). Sun gets it from his Thm 6.1, which is polynomial in |m n|; I confirmed this in the arXiv text.
- The resolvent route needs no uniformity in ñ.

**Minor fixes for item 2.** State that β(ñ, s) is obtained by dividing the ñ-th Fourier integral by W_{k/2,s−½}(4πñy₀), at a locally chosen y₀ where W ≠ 0.

## 3. Theorem C

- The transformation of g = ξ_kH is g(γτ) = φ^{4−2k}ρ̄(g)g(τ). I rederived this, including conj(φ)^{2k}|φ|^{−4k} = φ^{−2k}.
- The 1-form Hᵀg dτ is then invariant exactly because ρᵀρ̄ = I.
- dω = −|g|²y^{2−k}dμ.
- On the boundary, only modes (ν, −ν) survive. H⁺ has no ν < 0 terms, the constant term pairs with b(0) = 0, and the H⁻ pairs carry Γ(1−k, 4π|ν|Y) → 0. Polynomial growth of the coefficients holds for any unitary ρ (Hecke's argument).
- **Correct; H₀ suffices.** In the applications the constant terms (6 | u for the rank; the Ĝ_β slot for overpartitions) are allowed, as stated.

## 4. H₁ for ρ_u⁺ and ρ_V

### 4.1 ρ_u⁺: correct parts

**Eigenspace restriction.**
- χ_η(Z) = −i, so ρ_u(Z) = iM_u(−I) is monomial, pairing x with r(−x). It is not scalar for u ≥ 3, and ρ_u(Z)² = −1 (r4 (d), u = 5, 8).
- F_u(Zτ) = F_u(τ) forces F_u ∈ V_{−i}.
- ρ_u⁺ satisfies H₀ with k = ½. (ρ_u⁻ satisfies H₀ with k = −½, since ρ(Z) = +i = e(−(−½)/2). This remark is useful: it explains why the formal ρ_u sums also show cancellation.)

**Homomorphism and level.** I rederived the cocycle identity, the invariance (the parity argument via (A+1)(B+1) and (C+1)(D+1) even) and the homomorphism. I implemented them exactly (r4 (a)–(c)), for u ∈ {4, 5, 6, 8, 9, 10, 12}:
- 0 cocycle/invariance failures in 600 tests per u;
- 0 homomorphism failures in 60·|X_u| tests per u;
- M_u = I on Γ(2u²): 0 failures;
- µ₁ = 1 on Γ₁(2u²): 0 failures;
- contrast: M_u ≠ I for most sampled elements of Γ(u²) when u is even, and for none when u = 5, 9. This matches the author's data, and only 2u² is claimed.

**η and the theta multiplier on Γ(24).**
- PROOF's proof (η(24τ) = θ_{χ₁₂,1}, rescaling by 24, χ₁₂(D)(24/D) = 1 for D ≡ 1 mod 24, including negative D with Shimura's symbol) is correct.
- Independently (r3), with j_θ computed as θ(γτ)/θ(τ) from q-series and no symbol conventions: η(γτ)/η(τ) = j_θ on Γ(24) to 10⁻⁶⁸; it fails on Γ(12) (deviation 2.0).
- Together these give H₁ for ρ_u⁺ with N = lcm(2u², 24).

**The theta multiplier source.** Shimura 1973 (local PDF) gives j_θ as (1.10) in §1 (citing Hecke), not as Prop. 2.2. Minor citation fix.

### 4.2 ρ_u⁺: the coset-sum identification (item 4b) is wrong

PROOF §5.2 claims ⟨ρ_u(g)Pe_y, Pe_{x₀}⟩ = ½ρ_u(g)_{x₀,y}, and hence that "the c > 0 coset sums Σ_h ρ_u(γ_{h,k})_{x₀,y}e(…) of GAPS-rank §2.4 are 2·S^{ρ_u⁺}_{Pe_y,Pe_{x₀}}(m̃, ñ, k)". It also says the ρ_u⁻ part "contributes the same amount for c > 0". Both are wrong.

1. **Per vector, the identity fails.** Pe_{x₀} = ½(e_{x₀} − c′e_{x̄₀}), so ⟨ρ(g)e_y, Pe_{x₀}⟩ also has the term −½c̄′ρ(g)_{x̄₀,y}. That term is nonzero for those g with y = r(−x₀γ). PROOF checks only g with y = r(x₀γ), but the Kloosterman sum for fixed y runs over all d mod c, so both kinds of g occur.
   - In general, S⁺(c) = ½(formal(c) + formal(−c)) and S⁻(c) = ½(formal(c) − formal(−c)), with S⁻ ≠ S⁺.
   - r4 (e), for B-case y = (0, 2/u): formal(c) − 2S⁺_{Pe_y,Pe_{x₀}}(c) has modulus 1.0, 1.0, 1.97 (u = 5, c = 5, 10, 15) and 1.0, 2.0, 1.29 (u = 8, c = 8, 16, 24). The identity S⁺ = (formal(c)+formal(−c))/2 holds to 10⁻³⁰.
   - For α = β = x₀, u = 8, c = 8: formal(c) − 2S⁺ also has modulus 1.0.
2. **For D-case y, Pe_y is not a ρ(T)-eigenvector.** For y = (a,b) with a ∉ ℤ, ρ(T)e_y is supported at r(yT⁻¹) ≠ y. So S_{Pe_y,·} depends on the choice of representatives. r4: u = 8, c = 9, y = (1/8, 0) gives −0.316−0.388i for a and −0.440+0.237i for a + c.
3. **The correct statement has no factor 2.** For each exponent m̃, the principal-part vector Q_{m̃} = Σ_y c_y(m̃)e_y lies in V_{−i} (it is a Fourier coefficient of F_u) and is a ρ(T)-eigenvector.
   - Because P is self-adjoint and commutes with ρ, ⟨ρ⁻¹Q, Pe_{x₀}⟩ = ⟨ρ⁻¹Q, e_{x₀}⟩. (r4 checks this identity to 0.)
   - GAPS's c-sum (one y = r(x₀γ_{h,k}) per h, weighted by c_y) is therefore S^{ρ_u⁺}_{Q_{m̃},Pe_{x₀}}(m̃, ñ, c), with no factor 2. (GAPS's sum uses ρ(γ_{h,k}) rather than ρ(γ̃)⁻¹; this is the c ↔ −c relabelling, harmless because S⁺(−c) = S⁺(c).)
   - Summing PROOF's per-y claim over y with weights c_y would give 2S⁺_{Q,Pe_{x₀}}, i.e. twice GAPS's sum. That would contradict GAPS's numerically verified formula (T_k^{vec} = T_k and the exact formula).

**Consequence.** No theorem is affected. Theorem A applies to S^{ρ_u⁺}_{Q_{m̃},Pe_{x₀}} (vectors version, §3.5 step 5), and Theorem B with principal part Σ_{m̃}q^{m̃}Q_{m̃} gives P with x₀-coefficients exactly GAPS's T_k^{vec}. But PROOF §5.2's paragraph and the matching AUDIT §5 item 3 must be replaced. The parenthetical "(c < 0 gives the same sum)" in `kloosterman_partial_sums_output.md` is also false for the formal x₀,x₀ sum: formal(−c) is the conjugate-type partner (r4: −0.981 ± 0.195i). That check sums formal = S⁺ + S⁻, a combination of a weight-½ and a weight-(−½) H₀ sum, so its conclusion still stands. The genuine ρ_u⁺ check is r6.

### 4.3 ρ_V

**Prop. 5.5.**
- I rederived the reduction to the difference variables (A, B) = (a−a′, b−b′) with index −½. This is Zwegers' Thm 1.11(1),(2), checked against the thesis text.
- I also rederived the torsion phase on Γ(8c²): λ, μ ∈ 8cℤ and λ′, μ′ ∈ 4c²ℤ give κ, ν ∈ 4cℤ and A, B ∈ (2c)⁻¹ℤ, and all phases are integers.
- (5.1) on Γ(8): I checked ϑ(τ/2+½; τ) = −e^{−πiτ/4}θ(τ/2) and the torsion phase at x = (½, ½). r3: v_η³√(Cτ+D) = j_θ and v_η⁻³√(Cτ+D) = j_θ on Γ(8) to 10⁻⁶⁷; this fails on Γ(4).
- Minor citation fix: Zwegers' Prop. 1.3 states only the S and T laws (6), (7) and ϑ′(0) = −2πη³ (10). The general SL₂ law with v_η³ follows because both sides are automorphy factors, which should be said.

**Thm 5.6.**
- I checked the slot formulas E = e(Ab/2)h_{x₁}(2τ) and O = 2^{−1/2}e(A(b−½)/2)h_{x₂}(τ/2) against GAPS §3.1.
- MγM⁻¹ ∈ Γ(8c²) for γ ∈ Γ(16c²) and M ∈ {M₁, M₂, M₃}. The theta-factor identities j_{θ∘M} = j_θ hold; r3 shows they already hold on Γ(8), so the passage from 8c² to 16c² comes only from the conjugation.
- r5 uses μ̃ implemented from Zwegers' definitions, with τ = −D/C + i/C and dps ≈ 0.8C + 40, at two precisions:
  - Prop. 5.5 on Γ(8c²): 10⁻¹¹³ (c = 3) and 10⁻¹⁹⁴ (c = 5).
  - All slot families E, O, O′ on Γ(16c²): 10⁻¹⁶⁰ (c = 3) and 10⁻³⁵⁴ (c = 5).
  - On Γ(8c²)∖Γ(16c²) some slots fail (deviation 2.0).

**Sharpness, and a cleaner exactness proof.**
- Minor imprecision: PROOF says "the E-slots fail while the O-slots still pass". Which family fails depends on γ. For c = 3, γ = (−25847, −25488, −72, −71), the E and O′ slots fail (as in the author's own output, which lists Op failing). For c = 5, γ = (−79799, −79400, −200, −199), the E and O slots fail and O′ passes.
- A cleaner proof of exactness: s_θ(Tᴺ) = Tᴺ ∈ Γ(N), so Γ(N) ⊂ ker forces ρ_V(T)ᴺ = 1. The O_{(1,0)} exponents lie in −(c−2)²/(16c²) + (1/2c)ℤ with gcd(c−2, c) = 1, so 16c² | N.
- r5 (iii): O_{(1,0)}(τ+N)/O_{(1,0)}(τ) − 1 is 10⁻³⁹, 2.0 and 1.73 for N = 144, 72, 48 (c = 3), and 10⁻³⁸, 2.0 and 1.18 for N = 400, 200, 80 (c = 5).

**Unitarity and the slot basis.** Finite image plus Weyl averaging gives unitarity on the function space V, which suffices: the slot sums (3.1) are fixed linear combinations of orthonormal-basis sums. If the slot functions were linearly dependent, the level on ℂ^{slots} would also need the slot matrices to be defined by the same torsion law. That holds, but PROOF's closing remark should say so. For ρ_V, ρ_V(Z) = −i on V, so no eigenspace projection is needed. The 𝒮_{s,α₀} for a non-T-eigen slot s are individually ill-defined, but GAPS's Σ_s p_s(λ)𝒮_{s,α₀} uses the T-eigen vector Σ_s p_s(λ)e_s, so it is fine.

## 5. AUDIT.md

Checked against the sources.

**Confirmed.**
- **Whalen** (`papers/circle/whalen…txt`):
  - Def. 1 requires finite image.
  - Thm 6 is stated for m_i n_j ≠ 0, with a garbled hypothesis ("|Im s| < 1 … as Im s → ∞").
  - The Poincaré series in App. C is defined only for m_i > 0, and Lemma 2 assumes m_i, n_j > 0. **The mixed-sign case is not proved.**
  - App. D (Thm 7) is weight 0 with μ_i = 0.
  - It is called "these notes" (a preprint).
- **AA Lemma 5.4** is stated for m > 0, and P_{α,m} ∈ L² is asserted "when m > 0". It is an L² statement and does not apply to m̃ < 0.
- **AA's "Corollary 5.7 of [25]"**: [25] is Hislop–Sigal, *Introduction to spectral theory* (AA bibliography). So "Iwaniec, Cor. 5.7" in GAPS-rank is wrong. (Goldfeld–Sarnak cite Riesz–Nagy p. 342 for the same resolvent bound.)
- **Goldfeld–Sarnak 1983** (PDF, `dl/goldfeld_sarnak1983.pdf`): scalar multiplier, weight k, finite-index Γ, and Lemma 2 for m, n > 0 only. AUDIT's description of the method is right. Their Remark 3 asserts, for Γ₀(4N), k = ½, that apart from 3/16 every exceptional eigenvalue is ≥ 15/64. This supports AUDIT §3.4's unchecked δ = 1/6 − ε remark for congruence ρ (still not needed).
- **Sun** (arXiv text): Thm 6.1 handles m ≤ 0 < n with μ_p by passing to weight −½ (Lemmas 6.3–6.4), with explicit |mn|³ dependence. His §5 continuation is the Fourier-series route, made legitimate by Prop. 6.10 (uniformity). AUDIT §3.5 characterizes this correctly.

**Not confirmed / inaccurate.**
- **Fay 1977.** AUDIT §0 and §3.5 say "Hejhal/Fay … are L² statements … the citation does not apply". I could not access Fay (EuDML did not respond). But Fay's paper is about Fourier coefficients of the resolvent kernel, which is the standard source for the continuation of Niebur-type (growing) Poincaré series. PROOF §3.6 itself calls its construction "Fay's and Colin de Verdière's method". The blanket claim about Fay should be withdrawn or checked. For AA Lemma 5.4 and the L² argument as GAPS used it, AUDIT is right.
- **Hejhal, LNM 1001.** Not checked by the author or by me. Since PROOF §2 is self-contained, nothing depends on it.
- **Not accessible to me:** Roelcke (Math. Ann. 167/168), Selberg 1965, Pribitkin (Forum Math. 2000), Serre–Stark (LNM 627), Hislop–Sigal. None is load-bearing:
  - PROOF proves the spectral facts itself;
  - Pribitkin and Selberg appear only as context;
  - Serre–Stark enters only in G3 / Lemma 3.6, which is outside this task except for the level inputs, now proved;
  - the role of η(24τ) = θ_{χ₁₂,1} ∈ M_{1/2}(Γ₀(576), χ₁₂) is confirmed directly by r3.
- **Wrong internal cross-references.**
  - Row 17 cites "PROOF.md Prop. 3.4", which does not exist (it should be Lemmas 3.2–3.3).
  - Row 12 cites "Lemma 2.2(c)" for the k = ½ identification; it should be (b), with (c) for k = −½.
  - §5 item 3 repeats the wrong factor-2 statement of §4.2 above.
- **Not noted by AUDIT** (PROOF silently corrects both): AA Prop. 5.7's Γ(2s−1) typo, and the missing conjugate in AA Lemma 5.4 / (5.6).

## 6. Overall: do A–C + H₁ complete G2 and the s = ¾ step?

**Dyson rank, composite u (GAPS-rank Theorem C).**
- **G2:** Theorem A, applied to S^{ρ_u⁺}_{Q_{m̃},Pe_{x₀}}(m̃, n − 1/24, c), with m̃ < 0 ranging over the finitely many principal exponents.
- **The s = ¾ step:** Theorem B for ρ_u⁺ with principal part Σ_{m̃}q^{m̃}Q_{m̃}, so that its x₀-coefficients are GAPS's Σ_k T_k^{vec}(n). The constant terms when 6 | u are handled by Theorem C plus M_{1/2}(ρ_u) = 0.
- **Theorem C,** and µ₁ ≡ 1 on Γ₁(2u²) for GAPS Lemma 3.1.
- **Complete,** after rewriting PROOF §5.2 as in §4.2 above.

**Overpartition M₂-rank, odd c (GAPS-overpartition Theorem 4).** Theorems A, B and C for ρ_V (H₀ holds on V), and level 16c² with theta multiplier for Lemma 3.6 step 3. **Complete.**

**What remains outside this report's scope or only cited.**
1. The rest of G3: Serre–Stark Thm A and Shimura's theta inversion, used in Prop. G3.
2. The exponent-class arithmetic of GAPS-overpartition Lemma 3.6.
3. The individual cited transformation laws (Zwegers' thesis Thm 1.11 and RMS 2019 Thm 4). Both are checked numerically in GAPS and, for μ̃, in r5.
4. Standard functional analysis (bracketing, Rellich, elliptic regularity, Davenport's Perron formula).
5. The unverified Fay and Hejhal citations in AUDIT (§5).
6. Not needed: effective δ_ρ, uniformity in n, and Weil bounds.

## Required fixes

**Errors.**
1. PROOF §5.2, "Kloosterman sums of ρ_u⁺ versus GAPS's coset sums":
   - the identity ⟨ρ_u(g)Pe_y, Pe_{x₀}⟩ = ½ρ_u(g)_{x₀,y} holds only for g with y = r(x₀γ);
   - Pe_y is not a T-eigenvector when the first coordinate of y is nonzero;
   - "coset sums = 2·S⁺_{Pe_y,Pe_{x₀}}" and "ρ_u⁻ contributes the same amount for c > 0" are false.

   Replace them with: GAPS's c-sum for the principal-part vector Q_{m̃} ∈ V_{−i} equals S^{ρ_u⁺}_{Q_{m̃},Pe_{x₀}} (no factor 2). The same correction is needed in AUDIT §5 item 3.
2. AUDIT §0 and §3.5: the claim that Fay 1977 is an L² statement that does not apply to m̃ < 0 is unsupported, and contradicts PROOF §3.6's attribution of the method to Fay. Withdraw it or verify it.

**Minor issues.**
1. Lemma 2.3: the density sign is −ky Im(ū u_x), not "(±1)".
2. Lemma 3.1(b): state that ‖P(s)‖ is bounded uniformly in Im s, which (3.1) needs.
3. E_ρ is defined through −Δ_k (= A), not Δ_k.
4. Note AA Prop. 5.7's Γ(2s−1) typo and the missing conjugate in AA (5.6).
5. Theorem B Step 4: say how β(ñ, s) is extracted (divide by W at a y₀ where it does not vanish).
6. Theorem D(b) and "Sharpness": the failing slot family on Γ(8c²)∖Γ(16c²) depends on γ (E and O′ in one test, E and O in another). Prove exactness from ord ρ_V(T) = 16c² rather than from one Γ(8c²) test.
7. Lemma 5.1: Shimura's j_θ is (1.10) in §1, not Prop. 2.2. Lemma 5.2(b): Zwegers' Prop. 1.3 gives only the S and T laws; add the cocycle argument.
8. Theorem 5.6 remark: if the slot functions could be dependent, say that the level also holds for the slot matrices.
9. `kloosterman_partial_sums_output.md`: drop "(c < 0 gives the same sum)" and note that it sums the formal ρ_u (= S⁺ + S⁻).
10. AUDIT row 17 ("Prop. 3.4") and row 12 ("Lemma 2.2(c)"): fix the references.

## Files (this folder)

| script → output | content | run time |
|---|---|---|
| `r1_operators.py` → `r1_operators_output.txt` | sympy: Maass-operator identities, adjointness as an exact divergence, the pointwise density (sign), Δ_k(e(mτ)y^s), the zero-mode substitution and Robin eigenvalue, λ ≥ 3/16 for k = ±½; mpmath: Whittaker/M eigenfunctions (10⁻³⁹), M_{−1/4,1/4} ↔ erf, W_{±1/4,1/4} (10⁻⁴¹) | 10 s |
| `r2_mellin.py` → `r2_mellin_output.txt` | AA Lemma 5.5 inner integral by oscillatory quadrature vs closed form (10⁻²²), Mellin value Γ* (10⁻²⁶), Stirling \|Γ*\|·\|t\|^{1/2}·4π^{3/2}ñ² → 1 for σ ∈ [0.55, 2], \|e^w−1\| ≤ \|w\| | 13 s |
| `r3_eta_theta.py` → `r3_eta_theta_output.txt` | η vs j_θ on Γ(24) (10⁻⁶⁸; fails on Γ(12)); v_η^{±3}√(Cτ+D) = j_θ on Γ(8) (fails on Γ(4)); θ∘M vs j_θ on Γ(16) and already on Γ(8) | 1 s |
| `r4_rho_u.py` → `r4_rho_u_output.txt` | ρ_u from scratch (exact): cocycle, homomorphism, level Γ(2u²), µ₁ on Γ₁(2u²), ρ_u(Z); Kloosterman sums (0.1): S(−c) = ±S(c) on V_{∓i}; **the factor-2 claim fails**; ill-definedness for non-T-eigen Pe_y | 5 s |
| `r5_rho_V.py` → `r5_rho_V_output.txt` | independent μ̃: Prop. 5.5 on Γ(8c²), all slot families on Γ(16c²), failures on Γ(8c²)∖Γ(16c²), exactness via Tᴺ (c = 3, 5) | 41 s (c = 3), ~10 min (c = 5) |
| `r6_partial_sums.py` → `r6_partial_sums_output.txt` | partial sums of the genuine ρ_u⁺ Kloosterman sums S⁺ (and S⁻), u = 8, 9, 12, c ≤ 2400: bounded | 15 s |
| `dl/` | sources downloaded for checking: Goldfeld–Sarnak 1983 (`goldfeld_sarnak1983.pdf`, `gs.txt`), Bruinier LNM 1780 (author's PDF `bruinier_lnm1780.pdf`, `bruinier.txt`) | — |

Other sources were read from the existing local copies: AA, Whalen and Sun in `papers/circle/`; Shimura 1973 and Zwegers' thesis in `overpartition_rank/referee/refs/`; Zwegers RMS 2019 in `rank_composite/referee/dl/`.
