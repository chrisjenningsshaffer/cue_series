# Goldfeld–Sarnak cancellation, harmonic Poincaré series and the Bruinier–Funke vanishing for an arbitrary unitary representation of Mp₂(ℤ); application to ρ_u and ρ_V

Compiled 2026-12-19. Parts 2–3 of the task; Part 1 (the audit) is `unitary_audit.md`.

**Revision (after the referee report `referee_unitary.md`, verdict: accept with minor revision).**
- **§5.2 rewritten.** The claimed factor 2 between GAPS's coset sums and ρ_u⁺-Kloosterman sums was false, and so was the claim that Pe_y is a T-eigenvector. The correct identification is Prop. 5.4′: no factor 2, with the principal-part vectors Q_{m̃}. It is proved, and checked in `rho_u_plus_sums.py`.
- **Minor fixes:**
  - the density sign (Lemma 2.3);
  - uniformity in Im s (Lemma 3.1(b));
  - E_ρ defined through −Δ_k;
  - AA's slip Γ(2s−1) → Γ(2s+1) in Prop. 5.7, noted in §3.4 (an earlier version also claimed a missing conjugate in AA (5.6); the PDF has it, and the claim came from a text extraction that drops overlines);
  - the extraction of β(ñ, s) (Theorem B, Step 4);
  - exactness of ρ_V's level from ord ρ_V(T);
  - citations (Shimura (1.10); the cocycle argument after Zwegers Prop. 1.3);
  - the slot-matrix remark;
  - the Fay remark.

Labels: **[P]** proved here; **[C]** cited (precise reference); **[N]** checked numerically (script named in §7).

AA = Andersen–Anderson, arXiv:2509.02777 (unrefereed preprint; its §5 is a sketch). This file is self-contained wherever AA only sketches. AA's results are cited only for statements re-proved here, and for one integral evaluation (AA Lemma 5.5), which was re-checked numerically.

---

## 0. Results

Throughout:
- k ∈ {½, −½};
- Γ̃ = Mp₂(ℤ), with T = ((1 1; 0 1), 1), S = ((0 −1; 1 0), √τ) and Z = S² = (−I, i);
- j(g,τ) = φ(τ)/|φ(τ)| for g = (γ, φ) ∈ Γ̃.

**Hypothesis H₀.** ρ: Γ̃ → GL(V) is a representation on a finite-dimensional complex vector space V. It preserves a positive-definite Hermitian form ⟨·,·⟩, and ρ(Z) = e(−k/2)·id_V.

**Hypothesis H₁ (congruence).** H₀ holds, and for some N ≡ 0 (mod 4), ρ(s_θ(γ)) = id for all γ ∈ Γ(N). Here s_θ(γ) = (γ, j_θ(γ,·)) with j_θ(γ,τ) = θ(γτ)/θ(τ) and θ(τ) = Σ_n q^{n²} (Lemma 5.1).

Under H₀, fix an orthonormal basis {e_α} with ρ(T)e_α = e(μ_α)e_α, where μ_α ∈ [0,1). For c ≠ 0, m̃ ∈ μ_α + ℤ and ñ ∈ μ_β + ℤ, define the **Kloosterman sum**
$$S_{\alpha\beta}(\tilde m,\tilde n,c)=e\Big(-\frac{\operatorname{sgn}(c)\,k}{4}\Big)\sum_{d\bmod |c|,\ (d,c)=1}\big\langle \rho(\tilde\gamma)^{-1}e_\alpha,e_\beta\big\rangle\,e\Big(\frac{\tilde m a+\tilde n d}{c}\Big),\tag{0.1}$$
where γ = (a b; c d) ∈ SL₂(ℤ) and γ̃ = (γ, √(cτ+d)) with the principal branch. This is the sum that the Fourier expansion of a Poincaré series produces (§3). AA (4.1) is the same sum written with matrix entries. More generally, for vectors v, w ∈ V that are ρ(T)-eigenvectors with eigenvalues e(μ), e(μ′), S_{v,w} is defined by the same formula with ⟨ρ(γ̃)^{-1}v, w⟩.

> **Theorem A (cancellation; H₀ suffices).** Assume H₀ and m̃ñ < 0. Let E_ρ be the finite set of s ∈ (½, ¾) such that s(1−s) is an eigenvalue of A = −Δ_k on L²_k(ρ) (equivalently, of −Δ_{−k} on L²_{−k}(ρ̄)). Then for every ε > 0,
> $$\sum_{0<|c|\le x}\frac{S_{\alpha\beta}(\tilde m,\tilde n,c)}{|c|}=2\sum_{0<c\le x}\frac{S_{\alpha\beta}(\tilde m,\tilde n,c)}{c}=\sum_{s_j\in E_\rho}a_j\,x^{2s_j-1}+O_{\rho,\alpha,\beta,\tilde m,\tilde n,\varepsilon}\big(x^{1/3+\varepsilon}\big),$$
> with a_j = 4Res_{s=s_j}Z/(2s_j−1) given explicitly by (3.3) and §3.5. The eigenvalue 3/16 (s = ¾) contributes nothing. Consequently, with δ_ρ := ½ − max({⅓} ∪ {2s − 1 : s ∈ E_ρ}) > 0,
> $$\sum_{0<c\le x}\frac{S_{\alpha\beta}(\tilde m,\tilde n,c)}{c}\ll x^{1/2-\delta_\rho+\varepsilon}.$$
> The same holds for S_{v,w}, for any ρ(T)-eigenvectors v, w with the corresponding exponent conditions.

> **Theorem B (harmonic Poincaré series at s = ¾; H₀ suffices).** Assume H₀ with k = ½, and let m̃ < 0, m̃ ∈ μ_α + ℤ. There is P = P_{α,m̃} ∈ H_{1/2}(ρ), unique up to adding an element of M_{1/2}(ρ), such that P − q^{m̃}e_α·(1 − Γ(½, 4π|m̃|y)/√π) is O(1) as y → ∞, and the following hold.
> - (i) P is harmonic and real-analytic, with P(γτ) = φ(τ)ρ(g)P(τ) for all g = (γ, φ) ∈ Γ̃.
> - (ii) For β and ñ > 0 with ñ ∈ μ_β + ℤ, the coefficient of q^ñ e_β in P⁺ is
> $$b_\beta(\tilde n)=2\pi\Big(\frac{|\tilde m|}{\tilde n}\Big)^{1/4}\sum_{c=1}^{\infty}\frac{S_{\alpha\beta}(\tilde m,\tilde n,c)}{c}\,I_{1/2}\Big(\frac{4\pi\sqrt{|\tilde m|\tilde n}}{c}\Big),$$
>   and the series converges when summed in order of increasing c.
> - (iii) For β with μ_β = 0, the e_β-component of the zero mode of P is a constant: there is no y^{1/2} term.
> - (iv) ξ_{1/2}P ∈ S_{3/2}(ρ̄) is a cusp form.
>
> The constant 2π in (ii) is Bruinier's normalization ([C], see §3.6). Everything else in (i)–(iv) is proved here.

> **Theorem C (Bruinier–Funke vanishing; H₀ suffices).** Assume H₀. Let H ∈ H_k(ρ). Suppose H⁺ has no terms q^ν with ν < 0, and ξ_k H is a cusp form. Then ξ_k H = 0, so H is holomorphic.

> **Theorem D (the two representations).**
> - (a) Let ρ_u⁺ be the restriction of Garvan's induced representation ρ_u (GAPS-rank §1.3) to the (−i)-eigenspace of ρ_u(Z), which contains every value of F_u. Then ρ_u⁺ satisfies H₁ with N = lcm(2u², 24). The monomial part M_u = χ_η ⊗ ρ_u is trivial on Γ(2u²), and µ₁ ≡ 1 on Γ₁(2u²).
> - (b) ρ_V (GAPS-overpartition §3.1) satisfies H₁ with N = 16c². Every function f ∈ V satisfies f(γτ) = j_θ(γ,τ)f(τ) for γ ∈ Γ(16c²), and 16c² is the exact level: ρ_V(s_θ(Γ(N))) = 1 forces 16c² | N, because ord ρ_V(T) = 16c² (Theorem 5.6).
>
> Hence Theorems A–C apply to both. The level inputs used by the two theta-exclusion lemmas (GAPS-rank Lemma 3.1, GAPS-overpartition Lemma 3.6 step 3) are proved.

**Answer to the question.**
- "The proofs only use unitarity" is **true** for Theorems A–C. Finite image, a congruence kernel and the Weil structure are not needed.
- The theta-correction step needs **congruence** (Serre–Stark). Both representations satisfy it.

---

## 1. Kloosterman sums for a general ρ

**Lemma 1.1 [P].** Assume H₀.
1. (0.1) does not depend on the choice of a, b, or the representative of d mod |c|.
2. S_{αβ}(m̃,ñ,−c) = S_{αβ}(m̃,ñ,c).
3. |S_{αβ}(m̃,ñ,c)| ≤ φ(|c|) ≤ |c|.
4. S^{ρ,k}_{αβ}(m̃,ñ,c) equals the complex conjugate of S^{ρ̄,−k}_{αβ}(−m̃,−ñ,c), where ρ̄ is the entrywise conjugate in the basis {e_α} (the dual representation). ρ̄ satisfies H₀ for the weight −k.

*Proof.*
1. Replacing γ by T^jγT^l changes (a, d) to (a + jc, d + lc). Then ⟨ρ(T^jγ̃T^l)^{-1}e_α, e_β⟩ = e(−jμ_α − lμ_β)⟨ρ(γ̃)^{-1}e_α, e_β⟩, while the exponential gains e(jm̃ + lñ) = e(jμ_α + lμ_β).
   - The lifts agree: T^jγ̃T^l = (T^jγT^l, √(cτ+d+lc)) with the principal branch, since T has φ ≡ 1.
2. For c > 0 the principal-branch lift of −γ is (−γ, √(−cτ−d)) = (−γ, −i√(cτ+d)) = Z^{-1}γ̃. Hence ρ(Z^{-1}γ̃)^{-1} = ρ(γ̃)^{-1}ρ(Z) = e(−k/2)ρ(γ̃)^{-1}. The prefactor changes from e(−k/4) to e(k/4), and e((m̃(−a)+ñ(−d))/(−c)) is unchanged. The two factors e(±k/2) cancel.
3. Each term has modulus ≤ 1, because ρ(γ̃)^{-1} is unitary.
4. Conjugate (0.1). ρ̄(Z) = e(k/2) = e(−(−k)/2), and ρ̄(T) has eigenvalues e(−μ_α). □

**Remark 1.2.** Item 2 is what replaces AA's use of (4.2) and "Re" in Cor. 5.2. For any ρ satisfying H₀, Σ_{0<|c|≤x} S/|c| = 2Σ_{0<c≤x} S/c. If ρ(Z) ≠ e(−k/2) on part of V, as for the formal ρ_u on ℂ^{X_u}, item 2 fails on that part. One must first restrict to the e(−k/2)-eigenspace of ρ(Z) (§5.2).

---

## 2. Spectral theory of Δ_k on L²_k(ρ) for any unitary ρ

Notation:
- L²_k(ρ) is the Hilbert space of measurable u: ℍ → V with u(γτ) = j(g,τ)^{2k}ρ(g)u(τ) for g = (γ, φ) ∈ Γ̃, and ‖u‖² = ∫_𝔽 ⟨u,u⟩ dμ < ∞, where dμ = dx dy/y² and 𝔽 is the standard fundamental domain.
- f ↦ u = y^{k/2}f identifies forms with f(γτ) = φ(τ)^{2k}ρ(g)f(τ) with functions of this type.
- Δ_k = y²(∂²_x + ∂²_y) − iky∂_x (AA (5.1)).
- K_k = k/2 + y(i∂_x + ∂_y) and L_k = k/2 + y(i∂_x − ∂_y).

**Lemma 2.1 [P; identities checked symbolically in `laplace_check.py`].**
1. −Δ_k = K_{k−2}L_k + (k/2)(1 − k/2) = L_{k+2}K_k − (k/2)(1 + k/2).
2. L_k(y^{k/2}F) = −2i y^{k/2+1} ∂_τ̄ F.
3. Δ_k(y^{k/2}f) = −y^{k/2}(Δ^{HM}_k + (k/2)(1 − k/2))f, where Δ^{HM}_k = −y²(∂²_x + ∂²_y) + iky(∂_x + i∂_y) is the harmonic-Maass Laplacian of AA §2.1.
4. K_k (resp. L_k) maps ρ-automorphic functions of weight k to weight k + 2 (resp. k − 2).

For u, w smooth and compactly supported modulo Γ̃, of weights k and k − 2:
$$\langle K_{k-2}w,u\rangle=\langle w,L_ku\rangle.$$
The formal adjoint of y∂_y in L²(dy/y²) is −y∂_y + 1, and iy∂_x is formally self-adjoint. The boundary terms on ∂𝔽 cancel because the integrand is a Γ̃-invariant exact form; unitarity of ρ enters here.

[C] for item 4 and the adjointness: Roelcke, Math. Ann. 167 (1966) §4; Duke–Friedlander–Iwaniec, IMRN 2012, §4 (same K_k, L_k). ρ is a constant unitary matrix, so the scalar proofs apply componentwise.

**Lemma 2.2 (lower bound and the bottom eigenspace) [P].** Let 𝒟 be the smooth elements of L²_k(ρ) with compact support modulo Γ̃. For u ∈ 𝒟,
$$\langle-\Delta_ku,u\rangle=\|L_ku\|^2+\tfrac k2(1-\tfrac k2)\|u\|^2=\|K_ku\|^2-\tfrac k2(1+\tfrac k2)\|u\|^2\ \ge\ \lambda_k\|u\|^2,\qquad \lambda_k:=\tfrac{|k|}2\big(1-\tfrac{|k|}2\big)=\tfrac3{16}.$$
Let A be the Friedrichs extension of −Δ_k|_𝒟. Then:
- (a) A is self-adjoint and A ≥ 3/16, for every ρ satisfying H₀.
- (b) For k = ½, ker(A − 3/16) = {y^{1/4}F : F ∈ M_{1/2}(ρ)}.
- (c) For k = −½, ker(A − 3/16) = {y^{1/4}F̄ : F ∈ M_{1/2}(ρ̄)}.
- (d) Every eigenfunction with eigenvalue 3/16 has Fourier modes e(νx) only for ν ≥ 0 (k = ½), resp. only for ν ≤ 0 (k = −½).

*Proof.*
1. The identities follow from Lemma 2.1(1) and the adjointness relations K_{k−2}* = L_k and L_{k+2}* = K_k.
2. Take k = ½. If Au = (3/16)u, then the closed form gives ‖L_k u‖ = 0. So y^{−1/4}u is weakly, hence genuinely, holomorphic, by Lemma 2.1(2) and Weyl's lemma for ∂_τ̄.
3. Write F = y^{−1/4}u = Σ_ν b_ν e(ντ) on y > 1, with ν ∈ μ_α + ℤ in each component. The ν-mode of u has size y^{1/4}e^{−2πνy}. It lies in L²((1,∞), dy/y²) iff ν ≥ 0; for ν = 0, ∫^∞ y^{1/2}y^{−2} dy < ∞.
4. So F ∈ M_{1/2}(ρ). Conversely, y^{1/4}F is in L² and is killed by L_k.
5. The case k = −½ is the same with K_k, by conjugation. □

The bound λ ≥ 3/16 therefore holds for **every** unitary multiplier system in weight ±½. It is attained iff M_{1/2}(ρ) ≠ 0 (resp. M_{1/2}(ρ̄) ≠ 0). This includes non-cuspidal F (the residual spectrum), correcting AA's "cusp form" (AUDIT row 11).

**Lemma 2.3 (finiteness below ¼) [P].** σ_ess(A) ⊂ [¼, ∞). A has finitely many eigenvalues in [0, ¼), counted with multiplicity.

*Proof.* (Neumann bracketing.)
1. **An invariant density.** Average the two expressions in Lemma 2.2. Then q(u) := ⟨Au, u⟩ = ∫_𝔽 ω(u) dμ, where
$$\omega(u)=\tfrac12\big(|L_ku|^2+|K_ku|^2\big)-\tfrac{k^2}4|u|^2=y^2|\nabla u|^2-ky\operatorname{Im}(\bar u\,u_x).$$
   The density ω is pointwise Γ̃-invariant, because L_k u and K_k u are ρ-automorphic and ρ is unitary. Its x-integral over a cusp cross-section has **no boundary term** in y. The two one-sided densities |L_k u|² and |K_k u|² produce opposite boundary terms ∓(k/2 − 2πνY)|a(Y)|²/Y, which cancel in the average.
2. **Splitting.** Fix Y ≥ 1. Split 𝔽 = 𝔽_Y ∪ C_Y, with C_Y = {|x| ≤ ½, y > Y}. Put q_1(u) = ∫_{𝔽_Y} ω and q_2(u) = ∫_{C_Y} ω. These are closed forms on
   - H¹_ρ(𝔽_Y): H¹ functions satisfying the ρ-twisted side identifications, a closed subspace of H¹(𝔽_Y, V);
   - the quasi-periodic functions on C_Y with q_2 < ∞, with no condition at y = Y.

   The form domain of q embeds in their direct sum, and q = q_1 ⊕ q_2 there. By min–max (Reed–Simon IV, §XIII.15, "Dirichlet–Neumann bracketing"), μ_n(A) ≥ μ_n(A_1 ⊕ A_2) for every n.
3. **The compact piece.** On 𝔽_Y (where y ≥ √3/2), |ky Im(ū u_x)| ≤ ½y²|u_x|² + (k²/2)|u|². So q_1(u) ≥ ½∫_{𝔽_Y}|∇u|² dx dy − C_Y‖u‖². Since dμ and dx dy are comparable on 𝔽_Y, q_1 + C is equivalent to the H¹ norm. By Rellich, A_1 has compact resolvent and hence finitely many eigenvalues below ¼.
4. **The cusp: Fourier modes.** On C_Y write u_α = Σ_{ν∈μ_α+ℤ} a_{α,ν}(y)e(νx). Then
$$q_2(u)=\sum_{\alpha,\nu}\int_Y^\infty\Big(|a_{\alpha,\nu}'|^2+\big(4\pi^2\nu^2-\tfrac{2\pi k\nu}{y}\big)|a_{\alpha,\nu}|^2\Big)\,dy,\qquad \|u\|^2=\sum\int_Y^\infty|a_{\alpha,\nu}|^2\frac{dy}{y^2}.$$
5. **Non-zero modes.** Let ν_* := min{|ν| : ν ∈ μ_α + ℤ, ν ≠ 0} > 0; it is positive because dim V < ∞. For Y ≥ max(|k|/(πν_*), 1/(2√2πν_*)), the coefficient satisfies 4π²ν² − 2π|k||ν|/y ≥ 2π²ν_*² ≥ 1/(4y²). So these modes contribute ≥ ¼‖·‖².
6. **Zero modes.** These occur only for μ_α = 0. Substitute y = Ye^t and a = e^{t/2}b. Then Y·∫|a′|² dy = ∫_0^∞(|b′|² + ¼|b|²) dt − ½|b(0)|² and ‖a‖² = Y^{−1}∫|b|² dt. The Robin form ∫|b′|² − ½|b(0)|² on L²(0,∞) has exactly one negative eigenvalue and essential spectrum [0, ∞). So each zero mode adds at most one eigenvalue below ¼, and none to σ_ess below ¼.
7. **Conclusion.** The number of eigenvalues of A in [0, ¼) is at most N(¼; A_1) + dim ker(ρ(T) − 1) < ∞, and σ_ess(A) ⊂ [¼, ∞). □

Nothing here uses finite image. For finite-image ρ the lemma also follows from Roelcke's scalar theory on ker ρ. AA cite Hejhal LNM 1001, Ch. 9; I could not check that source (AUDIT §3.1).

**Lemma 2.4 (expansions of eigenfunctions) [P].** Let u ∈ ker(A − λ) with λ = s(1 − s) < ¼, so s ∈ (½, ¾]. Then u is real-analytic (elliptic regularity), and on y > 1
$$u_\alpha(\tau)=c_\alpha(0)\,y^{1-s}\,[\mu_\alpha=0]+\sum_{\nu\in\mu_\alpha+\mathbb Z,\ \nu\ne0}c_\alpha(\nu)\,W_{\frac k2\operatorname{sgn}\nu,\,s-\frac12}(4\pi|\nu|y)\,e(\nu x).$$
*Proof.*
- The ν-mode solves the Whittaker equation (`laplace_check.py` (d)). The M-solution grows exponentially, so L² forces W.
- The zero mode solves y²a″ + λa = 0, with solutions y^s and y^{1−s}. L²(dy/y²) at ∞ excludes y^s, since 2s − 2 ≥ −1. □

**Lemma 2.5 (resolvent) [P].** For z ∉ σ(A), ‖(A − z)^{-1}‖ = dist(z, σ(A))^{-1} ≤ |Im z|^{-1}. This is the spectral theorem; it is AA's "Cor. 5.7 of [25]" (Hislop–Sigal), not Iwaniec. For Re s > ½, s(1 − s) ∈ σ(A) only if s ∈ (½, ¾] is real with s(1 − s) an eigenvalue (Lemmas 2.2, 2.3). Near such s_j, (A − s(1 − s))^{-1} has a simple pole, because d/ds[s(1 − s)] = 1 − 2s_j ≠ 0.

---

## 3. Selberg–Poincaré series and the proof of Theorem A

### 3.1 Reduction to m̃ > 0 > ñ

By Lemma 1.1(4), the case m̃ < 0 < ñ for (ρ, k) is the complex conjugate of the case −m̃ > 0 > −ñ for (ρ̄, −k).

Complex conjugation u ↦ ū is an antiunitary bijection L²_k(ρ) → L²_{−k}(ρ̄) with conj(Δ_k u) = Δ_{−k}ū. So the two operators have the same spectrum, and E_ρ is the same set.

The vanishing of the s = ¾ term (§3.4) holds in both formulations: by Lemma 2.2(d), one of the two coefficients in (3.3) is a coefficient of the "wrong sign". From now on, **m̃ > 0 > ñ**, and (ρ, k) is any pair satisfying H₀ with k = ±½.

### 3.2 The series

For m̃ > 0, m̃ ∈ μ_α + ℤ and Re s > 1, put
$$P_{\alpha,\tilde m}(\tau,s)=\sum_{g\in\langle T,Z\rangle\backslash\tilde\Gamma}j(g,\tau)^{-2k}\rho(g)^{-1}e_\alpha\ e(\tilde m\,\gamma\tau)\,(\operatorname{Im}\gamma\tau)^{s}.$$
Z acts trivially on the summand: j(Z,τ)^{−2k}ρ(Z)^{-1} = i^{−2k}e(k/2) = 1. So this equals AA's ½Σ_{⟨T,Z²⟩∖Γ̃}.

**Lemma 3.1 [P].** For Re s > 1:
- (a) the series converges absolutely and locally uniformly;
- (b) P(s) ∈ 𝒟(A), with ‖P(s)‖ ≤ C(σ₀, σ₁) for σ₀ ≤ Re s ≤ σ₁ (where 1 < σ₀), **uniformly in Im s**, in particular on [3/2, 3]. The majorant Σ e^{−2πm̃ Im γτ}(Im γτ)^σ does not depend on t = Im s, and (3.1) needs exactly this uniformity;
- (c) (Δ_k + s(1 − s))P(s) = −4πm̃(s − k/2)P(s + 1).

*Proof.*
- (a) The summand has modulus e^{−2πm̃ Im γτ}(Im γτ)^σ ≤ (Im γτ)^σ, and Σ(Im γτ)^σ is the Eisenstein series, convergent for σ > 1.
- (b) On 𝔽 the sum is y^σe^{−2πm̃y} + O(y^{1−σ}). The O-term is in L²(dy/y²) for σ > ½, and derivatives obey the same bounds. Membership in 𝒟(A) follows: P(s) is in the form domain, and ΔP ∈ L² by (c).
- (c) Δ_k commutes with the weight-k action of Γ̃. A direct computation gives Δ_k(e(m̃τ)y^s) = [s(s − 1) − 4πm̃(s − k/2)y]e(m̃τ)y^s. □

**Lemma 3.2 (continuation and norm bound) [P].** Define, for Re s > ½ and s ∉ E′ := {s ∈ (½, ¾] : s(1 − s) ∈ σ_p(A)},
$$P(s):=4\pi\tilde m\,(s-\tfrac k2)\,\big(A-s(1-s)\big)^{-1}P(s+1).$$
Then:
- P(s) agrees with the series for Re s > 1;
- s ↦ P(s) is L²-valued meromorphic on Re s > ½, with at most simple poles at E′;
- for ½ < σ ≤ 2 and |t| ≥ 1,
$$\|P(s)\|\le\frac{4\pi\tilde m\,|s-k/2|\,\|P(s+1)\|}{|t|\,(2\sigma-1)}\ll\frac1{\sigma-\frac12}.\tag{3.1}$$

*Proof.*
- For Re s > 1, s(1 − s) ∉ σ(A), and Lemma 3.1(c) reads (A − s(1 − s))P(s) = 4πm̃(s − k/2)P(s + 1).
- The rest is Lemma 2.5, plus the bound ‖P(s + 1)‖ ≪ 1 for Re(s + 1) ∈ [3/2, 3] from Lemma 3.1(b). □

This replaces AA Prop. 5.3's appeal to Hejhal.

### 3.3 The Kloosterman–Selberg zeta function (AA Lemma 5.5, mixed signs)

Put Z(s) := Σ_{c≥1} S_{αβ}(m̃,ñ,c) c^{−2s}, which equals ½Σ_{c≠0} by Lemma 1.1(2). It is absolutely convergent for Re s > 1 by Lemma 1.1(3).

Let Q(τ, w) := P^{ρ̄,−k}_{β,−ñ}(τ, w), the series of §3.2 for (ρ̄, −k) with the positive index −ñ. Define the bilinear pairing [f, g] := ∫_𝔽 Σ_γ f_γ g_γ dμ, for f of type (ρ, k) and g of type (ρ̄, −k).
- The integrand is invariant because ρ^Tρ̄ = I.
- |[f, g]| ≤ ‖f‖‖g‖.
- s ↦ [P(s), Q(s + 2)] is meromorphic on Re s > ½, because the pairing is bilinear rather than sesquilinear.

**Lemma 3.3 [P, with one integral evaluation checked numerically].** For Re s > 1,
$$[P_{\alpha,\tilde m}(s),Q(s+2)]=\Gamma^*(s)\,Z(s)+R(s),\qquad \Gamma^*(s)=\frac{\Gamma(2s+1)}{4^{s+1}\pi|\tilde n|^2\,\Gamma(s-\frac k2)\,\Gamma(s+2+\frac k2)},$$
where R is holomorphic on Re s > 0 and bounded on Re s ≥ σ₀ > 0. Hence:
- Z continues meromorphically to Re s > ½, with poles only in E′;
- for ½ < σ ≤ 2 and |t| ≥ 1,
$$Z(s)\ll\frac{|t|^{1/2}}{\sigma-\frac12}.\tag{3.2}$$

*Proof.*
1. **Unfold Q.** Unitarity gives (ρ̄(g)^{-1}e_β)^T P(τ) = e_β^T ρ(g)P(τ) = j(g,τ)^{−2k}P_β(γτ). Hence
$$[P,Q(w)]=\int_0^\infty\!\!\int_0^1P_\beta(x+iy,s)\,e(-\tilde nx)\,dx\ e^{2\pi\tilde ny}y^{w-2}\,dy.$$
2. **The ñ-th coefficient of P_β.** Since ñ < 0 < m̃, the identity coset does not contribute. The cosets with c ≠ 0 are taken modulo ⟨T, Z⟩, so c > 0. Write τ + d/c = y(t + i). Then j(g,τ)^{−2k} = (t + i)^{−k}(t² + 1)^{k/2}, Im γτ = 1/(c²y(t² + 1)), and γτ = a/c − 1/(c²y(t + i)). Using Σ_d⟨ρ(γ̃)^{-1}e_α, e_β⟩e((m̃a + ñd)/c) = e(k/4)S(c) = i^k S(c),
$$\int_0^1P_\beta e(-\tilde nx)\,dx=i^k\,y^{1-s}\sum_{c\ge1}\frac{S(c)}{c^{2s}}\int_{\mathbb R}(t+i)^{-k}(t^2+1)^{\frac k2-s}e\Big(\frac{-\tilde m}{c^2y(t+i)}-\tilde n yt\Big)dt.$$
   This agrees with AA's display on p. 27.
3. **Goldfeld–Sarnak split.** Write e(−m̃/(c²y(t + i))) = 1 + (e(·) − 1). The "1" gives Z(s)·∫_0^∞ y e^{2πñy}I_ñ(y, s) dy, with I_ñ as in AA. By [GR 3.384.9] and [GR 7.621.11] this equals Γ*(s)Z(s).
   - [N] `aa_lemma55_check.py` verified I_ñ(y,s) = π(π|ñ|y)^{s−1}W_{−k/2, ½−s}(4π|ñ|y)/Γ(s − k/2) to 10^{−15} (it also determines the index −k/2, which is garbled in the text extraction of AA), and verified the Mellin value Γ*(s) to 6·10^{−16}, at three (k, ñ, s), one of them with complex s.
4. **The remainder.** w := −2πim̃/(c²y(t + i)) has Re w = −2πm̃/(c²y(t² + 1)) ≤ 0 (since m̃ > 0) and |w| = 2πm̃/(c²y√(t² + 1)). Since |e^w − 1| ≤ |w| for Re w ≤ 0, the c-th remainder is at most
$$\frac{2\pi\tilde m}{c^2}\int_0^\infty e^{2\pi\tilde ny}dy\int_{\mathbb R}(t^2+1)^{-\sigma-1/2}dt\ll_\sigma c^{-2}.$$
   With |S(c)| ≤ c, R(s) = Σ_c S(c)c^{−2s}R_c(s) converges absolutely and locally uniformly on Re s > 0.
5. **The bound (3.2).** Stirling gives |Γ*(s)|^{-1} ≍ |t|^{1/2} uniformly for σ in compact sets ([N], step (iii) of the script: the ratio is 0.7715 at t = 10⁴). By Cauchy–Schwarz, |[P(s), Q(s + 2)]| ≤ ‖P(s)‖‖Q(s + 2)‖ ≪ (σ − ½)^{-1}, using (3.1) and ‖Q(s + 2)‖ ≪ 1 since Re(s + 2) ≥ 5/2. Then use R = O(1). □

### 3.4 Residues; the bottom eigenvalue contributes nothing

Let s_j ∈ E′ with eigenvalue λ_j = s_j(1 − s_j), let Π_j be the orthogonal projection onto ker(A − λ_j), and let {u_ℓ} be an orthonormal basis of that eigenspace with coefficients as in Lemma 2.4.

From Lemma 3.2, since λ(s) − λ_j ∼ (1 − 2s_j)(s − s_j),
$$\operatorname*{Res}_{s=s_j}P(s)=\frac{4\pi\tilde m(s_j-\frac k2)}{2s_j-1}\,\Pi_jP(s_j+1),\qquad \langle P(s_j+1),u_\ell\rangle=\overline{c_{\alpha\ell}(\tilde m)}\,\int_0^\infty y^{s_j-1}e^{-2\pi\tilde my}\,\overline{W_{\frac k2,s_j-\frac12}(4\pi\tilde my)}\,dy.$$
The second identity is by unfolding, using unitarity, as in AA Lemma 5.4. Similarly, unfolding Q gives [u_ℓ, Q(s_j + 2)] = c_{βℓ}(ñ) × (a Mellin integral). Hence
$$\operatorname*{Res}_{s=s_j}Z(s)=\kappa_j\sum_\ell\overline{c_{\alpha\ell}(\tilde m)}\,c_{\beta\ell}(\tilde n),\tag{3.3}$$
with κ_j an explicit nonzero product of Gamma factors (AA (5.6)).

**One slip in AA, corrected here.**
- AA Lemma 5.4 and (5.6) have the complex conjugate \overline{c_{αℓ}(m̃)}, as in (3.3). (An earlier version of this file said it was missing; that came from a text extraction that drops overlines.)
- AA Prop. 5.7 writes Γ(2s−1) in the Stirling ratio. It must be Γ(2s+1) (from Γ* in Lemma 5.5); with Γ(2s−1) the ratio would be ≍ |t|^{5/2}.

Neither slip affects AA's conclusions.

**The case s_j = ¾ (λ_j = 3/16).**
- If k = ½, every u_ℓ is y^{1/4}F_ℓ with F_ℓ holomorphic (Lemma 2.2(b)), so c_{βℓ}(ñ) = 0 for ñ < 0.
- If k = −½, every u_ℓ is y^{1/4}F̄_ℓ, so c_{αℓ}(m̃) = 0 for m̃ > 0.

Either way the residue is 0, and Z is holomorphic at ¾. This needs nothing beyond H₀. All remaining poles lie in E_ρ ⊂ (½, ¾), strictly below ¾, because an eigenvalue equal to 3/16 forces L_k u = 0 or K_k u = 0.

### 3.5 Proof of Theorem A

1. **Perron.** It suffices to take x ∈ ℤ + ½. Put Ψ(w) := Σ_{c≥1}(S(c)/c)c^{−w} = Z((1 + w)/2). It converges absolutely for Re w > 1, since |S(c)/c| ≤ 1. Truncated Perron (Davenport, *Multiplicative Number Theory*, Ch. 17), with a = 1 + ε and 2 ≤ T ≤ x:
$$\sum_{c\le x}\frac{S(c)}c=\frac1{2\pi i}\int_{a-iT}^{a+iT}\Psi(w)\frac{x^w}w\,dw+O\Big(\frac{x^{1+\varepsilon}}T\Big).$$
   The terms with |x/c − 1| ≤ ¼ cost at most a factor log x, as in AA p. 29.
2. **Contour shift.** Move the line to Re w = ε, with ε < min_{s∈E_ρ}(2s − 1).
   - The poles crossed are w_j = 2s_j − 1, s_j ∈ E_ρ. The point w = ½ (s = ¾) is not a pole, by §3.4.
   - Residue: 2Res_{s_j}Z · x^{w_j}/w_j.
3. **Bounds on the new contour.**
   - Left edge: by (3.2), |Ψ(ε + it)| ≪ |t|^{1/2}/ε for |t| ≥ 2, so the integral is ≪ x^εT^{1/2}.
   - Horizontal edges: in the strip ε ≤ Re w ≤ 1 + ε, Ψ is holomorphic for |t| ≥ 2 and of finite order by (3.2), which holds up to Re s = 2. It is ≪ |t|^{1/2} on the left edge and ≪_ε 1 on the right edge. Phragmén–Lindelöf gives Ψ(σ + iT) ≪ T^{(1+ε−σ)/2+ε}. So each horizontal segment is ≪ x^{1+ε}/T + T^{−1/2}x^ε.
4. **Conclusion.** Choosing T = x^{2/3},
$$\sum_{c\le x}\frac{S(c)}c=\sum_{s_j\in E_\rho}\frac{2\operatorname{Res}_{s_j}Z}{2s_j-1}\,x^{2s_j-1}+O(x^{1/3+2\varepsilon}).$$
   Set a_j := 4Res_{s_j}Z/(2s_j − 1) for the sum over 0 < |c| ≤ x. That sum is twice the sum over c > 0 by Lemma 1.1(2). The residues are given by (3.3).
5. **Vectors.** For general T-eigenvectors v, w, S_{v,w} is a fixed linear combination of the S_{αβ} with μ_α ≡ μ, μ_β ≡ μ′. □

**Remarks.**
1. The proof uses |S| ≤ |c| (B = 1 in AA). The Weil bound B = ½ would only improve x^{1/3} to x^{1/6}.
2. δ_ρ is effective iff E_ρ is known. For non-congruence ρ nothing rules out s_j close to ¾, so δ_ρ is ineffective (AUDIT §3.4). Both applications need only δ_ρ > 0.
3. Uniformity in (m̃, ñ) is not claimed and not needed. For that one would track the constants, as Sun does (Thm 6.1, polynomial in |m n|), which needs coefficient bounds for the exceptional eigenfunctions.

### 3.6 Proof of Theorem B (the harmonic Poincaré series at s = ¾, m̃ < 0)

Here k = ½ and m̃ < 0. For m̃ < 0 the Poincaré series is **not** in L², so Lemma 3.2 does not apply directly. Instead, subtract a cut-off copy of the growing term (Fay's and Colin de Verdière's method).

**Setup.**
- Put λ(s) = s(1 − s) and φ_s(τ) = M_{−k/2, s−½}(4π|m̃|y)e(m̃x). This is an exact solution of (Δ_k + λ(s))φ_s = 0 (`laplace_check.py` (d)), and φ_s = O(y^σ) as y → 0.
- For Re s > 1 the series
$$\mathcal F(\tau,s)=\sum_{g\in\langle T,Z\rangle\backslash\tilde\Gamma}j(g,\tau)^{-2k}\rho(g)^{-1}e_\alpha\,\varphi_s(\gamma\tau)$$
  converges absolutely, by the Eisenstein majorant as in Lemma 3.1. It is ρ-automorphic of weight k, and (Δ_k + λ(s))𝓕 = 0.
- Fix h ∈ C^∞(ℝ) with h = 0 on (−∞, 2] and h = 1 on [3, ∞). Let G(τ, s) := Σ_{g} j^{−2k}ρ(g)^{-1}e_α h(Im γτ)φ_s(γτ). For each τ at most one term is non-zero, since the sets {Im γτ > 1} are disjoint modulo ⟨T, Z⟩. So G is smooth and automorphic, equal to φ_s e_α on y ≥ 3 in 𝔽, and g(s) := (Δ_k + λ(s))G is smooth and supported in {2 ≤ Im ≤ 3} modulo Γ̃. In particular g(s) ∈ L².
- Define, for Re s > ½ and s ∉ E′,
$$\mathcal F^\sharp(s):=G(s)+\big(A-\lambda(s)\big)^{-1}g(s).\tag{3.4}$$

**Step 1 (agreement and continuation).**
- For Re s > 1, 𝓕(s) − G(s) is smooth. Near the cusp its Fourier modes are: the zero mode C y^{1−s} (only for μ_β = 0); W-Whittaker modes; and (1 − h)φ_s e_α, which is compactly supported. So 𝓕(s) − G(s) ∈ 𝒟(A), and (A − λ(s))(𝓕 − G) = (Δ_k + λ)G = g. Since λ(s) ∉ σ(A), 𝓕(s) = 𝓕^♯(s).
- By Lemma 2.5, 𝓕^♯ is meromorphic on Re s > ½ (pointwise in τ by elliptic regularity), with poles only in E′. It satisfies (Δ_k + λ(s))𝓕^♯ = 0.

**Step 2 (no pole at s = ¾).**
- The only possible pole at s = ¾ is Π_{3/16}g(s)/(3/16 − λ(s)), where Π_{3/16} projects onto ker(A − 3/16) = y^{1/4}M_{1/2}(ρ).
- For u in that space, g(s) is supported (mod Γ̃) in the strip {2 ≤ y ≤ 3, |x| ≤ ½} of 𝔽, where it equals (Δ_k + λ)(hφ_s)e_α. So ⟨g(s), u⟩ = ∫_2^3[(Δ_k + λ)(hφ_s)](y) · \overline{(m̃-th Fourier mode of u_α)} dy/y².
- By Lemma 2.2(d), u_α has no mode m̃ < 0. Hence Π_{3/16}g(s) = 0 for **every** s. So 𝓕^♯ is holomorphic at ¾, and 𝓕^♯(¾) − G(¾) ∈ 𝒟(A).
- All other poles s_j ∈ E_ρ satisfy s_j ≤ ¾ − δ_ρ/2.

**Step 3 (P and its properties (i), (iii), (iv)).** Put P := c_*·y^{−1/4}𝓕^♯(¾), with c_* normalizing the principal part.
- **(i)** P transforms with φ(τ)ρ(g), and Δ^{HM}_{1/2}P = 0 by Lemma 2.1(3), since λ(¾) = 3/16 = (k/2)(1 − k/2).
- **The principal term.** At s = ¾, y^{−1/4}φ_{3/4} = (4π|m̃|)^{1/4}(√π/2)·q^{m̃}(1 − Γ(½, 4π|m̃|y)/√π). This uses M_{−1/4,1/4}(Y) = (√π/2)Y^{1/4}e^{Y/2}erf(√Y), i.e. ₁F₁(1; 3/2; Y) = (√π/2)Y^{−1/2}e^Y erf√Y. Its non-holomorphic part q^{m̃}Γ(½, 4π|m̃|y) decays like e^{−2π|m̃|y}.
- **(iii)** 𝓕^♯(¾) − G ∈ L² and is annihilated by Δ_k + 3/16 near the cusp. Its zero mode is a combination of y^{3/4} and y^{1/4}, and L²(dy/y²) excludes y^{3/4}. In the f-normalization the zero mode is therefore a constant.
- **Other modes.** The non-zero modes ν ≠ m̃ are multiples of W_{(k/2)sgn ν, ¼}(4π|ν|y)e(νx). For ν > 0 this is y^{1/4}q^ν up to a constant (`laplace_check.py` (e)). For ν < 0 it is y^{1/4}Γ(½, 4π|ν|y)q^ν up to a constant.
- **(iv)** P is harmonic, so ξ_{1/2}P is holomorphic (Δ^{HM}_k = −ξ_{2−k}ξ_k). It has type ρ̄ and weight 3/2. By the list above it has only positive exponents, so it is a cusp form.
- **Membership.** Hence P ∈ H_{1/2}(ρ) in the sense of AA §2.1.
- **Uniqueness.** Two such forms differ by an element of H_{1/2}(ρ) with no principal part and cuspidal shadow. By Theorem C that difference is in M_{1/2}(ρ). (Uniqueness is only up to M_{1/2}(ρ), which is 0 for ρ_u⁺ by GAPS-rank G3; the applications use only "some P with this principal part".)

**Step 4 (Fourier coefficients (ii)).**
1. Fix β and ñ > 0. The ñ-mode of 𝓕^♯(s) is β(ñ, s)W_{k/2, s−½}(4πñy)e(ñx). This uses Lemma 2.4's argument: 𝓕^♯(s) − G(s) ∈ L², and G has no ñ-mode for ñ ≠ m̃.
   - **Extraction.** β(ñ, s) = W_{k/2,s−½}(4πñy₀)^{-1}∫_0^1 ⟨𝓕^♯(x+iy₀, s), e_β⟩e(−ñx)dx, for any y₀ ≥ 3 with W_{k/2,s−½}(4πñy₀) ≠ 0. Such y₀ can be chosen locally constant in s, since W ≢ 0 is real-analytic in y and holomorphic in s.
   - So β(ñ, s) is holomorphic wherever 𝓕^♯ is, in particular on U := {Re s > ¾ − δ_ρ/2}.
2. For Re s > 1 the Bruhat computation of §3.3 step 2, with φ_s in place of e(m̃τ)y^s, gives
$$\beta(\tilde n,s)=C(s)\sum_{c\ge1}\frac{S_{\alpha\beta}(\tilde m,\tilde n,c)}{c}\,I_{2s-1}\Big(\frac{4\pi\sqrt{|\tilde m|\tilde n}}c\Big),$$
   with C(s) holomorphic and non-vanishing. [C] Bruinier LNM 1780, Thm 1.9 and its proof pp. 31–33. That computation uses only the Bruhat decomposition and the linearity of ρ-entries, so it holds verbatim for any ρ satisfying H₀.
3. Expand I_{2s−1}(z) = Σ_{j≥0}(z/2)^{2s−1+2j}/(j!Γ(2s + j)). The c-series becomes Σ_j γ_j(s) Σ_c S(c)c^{−2s−2j}.
   - For j ≥ 1 the inner series converge absolutely on Re s > ½, since |S(c)| ≤ c, and the j-sum converges locally uniformly.
   - For j = 0 the inner series is the Dirichlet series Σ_c(S(c)/c)c^{1−2s}. By Theorem A its partial sums satisfy Σ_{c≤x}S(c)/c ≪ x^{½−δ_ρ+ε}, so it converges, locally uniformly, on Re(2s − 1) > ½ − δ_ρ, i.e. on U. (A Dirichlet series converges locally uniformly in the open half-plane to the right of a point of convergence.)
4. So the right side is holomorphic on U, and as a c-series it converges at s = ¾ in order of increasing c.
5. Both sides are holomorphic on the connected set U and agree for real s > 1. By the identity theorem they agree at s = ¾. Normalizing, with the constant of Bruinier Thm 1.9 / Prop. 1.10 at s = 1 − k/2, gives (ii). □

**What this replaces.** GAPS-rank §2.5 and GAPS-overpartition §3.5 justified the continuation by Hejhal Ch. 9 together with AA Lemma 5.4 (and named Fay 1977).
- AA Lemma 5.4, and the L² continuation of AA Prop. 5.3, are L² statements for m > 0 and do not apply to m̃ < 0 [ref].
- I could not access Fay's paper and have not checked it. Its subject (Fourier coefficients of the resolvent kernel) is the standard source for growing Poincaré series, and its method is in substance the one used here. No claim is made that Fay is inapplicable. The Fourier-series route (Bringmann–Ono; Sun Props 5.3–5.4) needs bounds polynomial in ñ, uniformly in s, to get modularity of the continued function. Theorem A as stated, like AA Thm 5.1, gives no such uniformity. Step 1–4 needs none: modularity is built into (3.4), and Theorem A is used only for each fixed ñ.

**The constant in (ii).** This is the one ingredient not re-derived here; it is Bruinier's classical normalization. It does not depend on ρ, because ρ enters only through S. It is confirmed numerically for both applications:
- GAPS-rank §2.4: T_k^{vec} = T_k to 6·10^{−28};
- GAPS-overpartition §3.3: the Kloosterman identification at 10 814 cusps;
- the exact formulas themselves (GAPS-rank §3, GAPS-overpartition §3.7).

---

## 4. Proof of Theorem C (Bruinier–Funke vanishing) [P]

1. **The invariant 1-form.** Let g := ξ_k H = 2iy^k \overline{∂_τ̄ H}. It has weight 2 − k and type ρ̄, and it is holomorphic. Put ω := Σ_α H_α g_α dτ. For g = (γ, φ),
$$H(\gamma\tau)^Tg(\gamma\tau)\,d(\gamma\tau)=\varphi^{2k}\varphi^{4-2k}(c\tau+d)^{-2}H^T\rho(g)^T\bar\rho(g)\,g\,d\tau=H^Tg\,d\tau,$$
   because ρ^Tρ̄ = I (unitarity). So ω is Γ̃-invariant.
2. **Its exterior derivative.** Since ∂_τ̄H = (i/2)y^{−k}ḡ and dτ̄∧dτ = 2i dx∧dy,
$$d\omega=(\partial_{\bar\tau}H)^Tg\,d\bar\tau\wedge d\tau=-|g|^2y^{2-k}\,d\mu .$$
3. **Stokes.** Apply Stokes on 𝔽_Y. The sides cancel under T, and the arc cancels under S, by invariance. So
$$\|g\|^2_{\rm Pet}=\pm\int_{-1/2}^{1/2}\sum_\alpha H_\alpha(x+iY)\,g_\alpha(x+iY)\,dx+o(1)\qquad(Y\to\infty).$$
4. **The boundary integral tends to 0.** It keeps only exponent pairs (ν, −ν), with ν ∈ μ_α + ℤ for H_α and −ν ∈ −μ_α + ℤ for g_α. Here g = Σ_{ν>0} b(ν)q^ν is cuspidal.
   - An H⁺-mode q^ν with ν > 0 would pair with g's (−ν)-mode, which is absent because g is cuspidal. H⁺ has no ν < 0 terms by hypothesis.
   - The constant c⁺(0) pairs with b(0) = 0.
   - The non-holomorphic part H⁻ = Σ_{ν<0}c⁻(ν)Γ(1 − k, 4π|ν|y)q^ν contributes Σ_ν c⁻(ν)b(|ν|)Γ(1 − k, 4π|ν|Y). This tends to 0, since the coefficients have polynomial growth. There is no y^{1−k} term, since g has no constant term.
5. Hence ‖g‖ = 0. □

This is Bruinier–Funke, Duke 125 (2004), Prop. 3.5, written out for general unitary ρ. Only H₀ and the single cusp of Mp₂(ℤ) are used.

**Use in the applications.** Let F be the given harmonic form (F_u, resp. F built from the Ĝ_β), and let P := Σ (principal-part coefficient)·P_{α,m̃} (Theorem B). Then H = F − P satisfies the hypotheses of Theorem C:
- F and P have the same principal parts;
- both shadows are cuspidal (GAPS-rank §1.3; GAPS-overpartition §3.2; Theorem B(iv));
- constant terms are allowed, by Theorem B(iii).

So H ∈ M_{1/2}(ρ). The remaining theta step is where congruence is needed (§5).

---

## 5. Part 3: the two representations

### 5.1 The theta splitting and two classical multipliers

**Lemma 5.1 [P + C].** For γ = (A B; C D) ∈ Γ₁(4), j_θ(γ,τ) := θ(γτ)/θ(τ) = ε_D^{−1}(C/D)√(Cτ+D). This is the theta multiplier, [C] Shimura, Ann. of Math. 97 (1973), §1, (1.10) (after Hecke).
- j_θ² = Cτ + D (since ε_D² = (−1/D) = 1 for D ≡ 1 mod 4).
- j_θ is a cocycle, being a ratio of values of one function. So s_θ(γ) := (γ, j_θ(γ,·)) is a homomorphism Γ₁(4) → Γ̃. It is the unique lift of γ that fixes θ under |_{1/2}.
- Since θ|T = θ, T s_θ(γ) T^{-1} = s_θ(TγT^{-1}).

**Lemma 5.2 [P].**
- (a) For γ ∈ Γ(24), η(γτ) = j_θ(γ,τ)η(τ). Equivalently, χ_η(s_θ(γ)) = 1, where χ_η is the character of Γ̃ with η(gτ) = χ_η(g)φ(τ)η(τ).
- (b) For γ ∈ Γ(8), v_η(γ)³√(Cτ+D) = j_θ(γ,τ), where v_η is the eta multiplier with the principal branch. Hence, using j_θ² = Cτ + D,
$$v_\eta(\gamma)^{-3}\sqrt{C\tau+D}=j_\theta(\gamma,\tau)\qquad(\gamma\in\Gamma(8)).\tag{5.1}$$

*Proof.*
- **(a)** η(24τ) = Σ_n χ₁₂(n)q^{n²} ∈ M_{1/2}(Γ₀(576), χ₁₂) ([C] Shimura 1973 / Serre–Stark LNM 627 §2, the theta series θ_{ψ,t} with ψ = χ₁₂, t = 1).
  - For γ ∈ Γ(24) put γ″ = (A, B/24; 24C, D) ∈ Γ₀(576) and w = 24τ. Then η(γw) = η(24γ″τ) = χ₁₂(D)ε_D^{−1}(24C/D)(Cw + D)^{1/2}η(w) = χ₁₂(D)(24/D) j_θ(γ, w)η(w).
  - For D ≡ 1 mod 24, χ₁₂(D) = 1, (2/D) = 1 and (3/D) = 1.
- **(b)** Zwegers' theta function ϑ(z;τ) = Σ_{ν∈½+ℤ}e^{πiν²τ+2πiν(z+½)} satisfies ϑ(z + λτ + μ) = (−1)^{λ+μ}e^{−πiλ²τ−2πiλz}ϑ(z) and ϑ(z/(Cτ+D); γτ) = v_η(γ)³(Cτ+D)^{1/2}e^{πiCz²/(Cτ+D)}ϑ(z;τ).
  - **Source of the general law.** Zwegers' thesis (Utrecht 2002), Prop. 1.3 [C], states the elliptic law and only the S and T laws (with ϑ′(0) = −2πη³).
  - **Cocycle argument.** For each γ, put J(γ; z, τ) := ϑ(z/(Cτ+D); γτ)/ϑ(z; τ). The chain rule makes J a cocycle: J(γ₁γ₂; z, τ) = J(γ₁; z/(C₂τ+D₂), γ₂τ)·J(γ₂; z, τ).
  - The right side v_η(γ)³(Cτ+D)^{1/2}e^{πiCz²/(Cτ+D)} is a cocycle too. Its z-part is the standard index-½ factor, and v_η(γ)³(Cτ+D)^{1/2} is the automorphy factor of η³.
  - Two cocycles that agree on the generators S and T agree on SL₂(ℤ). So the general law holds.
  - Apply the torsion lemma (Lemma 5.3 below) with index m = ½ at x = (½, ½): g_x(τ) := e(½(¼τ + ¼))ϑ(τ/2 + ½; τ) = −e(⅛)θ(τ/2).
  - For γ ∈ Γ(8), n = x(γ − I) ∈ (4ℤ)², and the torsion phase (−1)^{λ+μ}e(½(aμ − bλ + λμ)) = 1. So θ(γτ/2) = v_η(γ)³(Cτ+D)^{1/2}θ(τ/2).
  - Directly, θ(γτ/2) = θ(γ‴(τ/2)) with γ‴ = (A, B/2; 2C, D) ∈ Γ₁(4). So θ(γτ/2) = ε_D^{−1}(2C/D)(Cτ+D)^{1/2}θ(τ/2) = j_θ(γ,τ)θ(τ/2), since (2/D) = 1 for D ≡ 1 mod 8.
  - Compare the two expressions. □

[N] `congruence_check.py` (1), (2): agreement to 4·10^{−45} and 4·10^{−36}. For contrast, (a) fails on Γ(12).

**Lemma 5.3 (torsion lemma) [P].** Let φ(z;τ) satisfy:
- elliptic law: φ(z + λτ + μ) = ε(λ,μ)e(−m(λ²τ + 2λz))φ(z);
- modular law: φ(z/(Cτ+D); γτ) = ν(γ)(Cτ+D)^{κ}e(mCz²/(Cτ+D))φ(z;τ).

For x = (a, b) ∈ ℚ² put h_x(τ) := e(m(a²τ + ab))φ(aτ + b; τ). Then for γ ∈ SL₂(ℤ) and n = (λ, μ) ∈ ℤ²:
$$h_x(\gamma\tau)=\nu(\gamma)(C\tau+D)^{\kappa}h_{x\gamma}(\tau),\qquad h_{x+n}=\varepsilon(\lambda,\mu)\,e\big(m(a\mu-b\lambda+\lambda\mu)\big)\,h_x.$$
The same holds for a function of z ∈ ℂ^r with a quadratic form in place of m z² (applied below to μ̃).

*Proof.*
- **Modular law.** Let (a′, b′) = xγ and w = Cτ + D. Then a′τ + b′ = w(aγτ + b), and a = a′D − b′C. So a²γτ + ab + C(a′τ + b′)²/w = (a′τ + b′)(a + C(a′τ + b′))/w = a′(a′τ + b′). Insert this in the modular law.
- **Elliptic law.** Expand: (a + λ)²τ + (a + λ)(b + μ) − λ²τ − 2λ(aτ + b) = a²τ + ab + aμ − bλ + λμ. □

### 5.2 ρ_u (Dyson rank, composite u)

Setup:
- GAPS-rank Lemma 1.1 is the torsion lemma's input for Φ = −Â₃(z, 0)/η (from Zwegers' Â_ℓ law [C]), with index m = −3/2, κ = ½, ν = ψ^{-1}, ε = (−1)^{λ+μ}.
- So f̂_x = h_x, and Lemma 5.3 is GAPS Prop. 1.3.
- Let c(x, n) := (−1)^{λ+μ}e(−(3/2)(aμ − bλ + λμ)).
- For x ∈ X_u and γ ∈ SL₂(ℤ), put n(x,γ) := xγ − r(xγ) and M_u(γ)_{x,r(xγ)} := c(r(xγ), n(x,γ)), with the other entries 0.

**Proposition 5.4 [P].**
1. c(x, n + n′) = c(x, n)c(x + n, n′) and c(xγ, nγ) = c(x, n). Hence M_u is a homomorphism SL₂(ℤ) → U(ℂ^{X_u}). It is monomial with unimodular entries.
2. ρ_u(g) := χ_η(g)^{-1}M_u(γ) is a unitary representation of Γ̃, and F_u(γτ) = φ(τ)ρ_u(g)F_u(τ).
3. ρ_u(Z) = i·M_u(−I) is a monomial matrix mapping e_x to a unimodular multiple of e_{r(−x)}. For u ≥ 3 this is not scalar, since r(−x) ≠ x. Every value of F_u lies in V_{−i} := ker(ρ_u(Z) + i). Hence ρ_u⁺ := ρ_u|_{V_{−i}} satisfies H₀ with k = ½.
4. M_u(γ) = I for γ ∈ Γ(2u²). Also µ₁(γ) := M_u(γ)_{x₀,x₀} = 1 for γ ∈ Γ₁(2u²), where x₀ = (0, 1/u).
5. ρ_u⁺(s_θ(γ)) = id for γ ∈ Γ(lcm(2u², 24)). So ρ_u⁺ satisfies H₁. In particular it has finite image.

*Proof.*
1. **The cocycle identity.** The two exponents differ by −2μλ′, and −(3/2)(−2μλ′) ∈ ℤ.
   - **Invariance.** aμ − bλ is the determinant of (x; n), so it is SL₂-invariant. With (λ′, μ′) = nγ, λ′μ′ = λμ + λ²AB + 2λμBC + μ²CD. The phase ratio is (−1)^{λ(A+1)(B+1)+μ(C+1)(D+1)} = 1, because A, B are not both even and C, D are not both even.
   - **Homomorphism.** For y = r(xγ₁) and z = r(yγ₂), invariance gives c(y, xγ₁ − y) = c(yγ₂, xγ₁γ₂ − yγ₂). The cocycle identity at base point z then gives M(γ₁)_{x,y}M(γ₂)_{y,z} = M(γ₁γ₂)_{x,z}.
2. χ_η and M_u are homomorphisms. The transformation law is Lemma 5.3 combined with reduction.
3. **The transformation law forces the eigenspace.** F_u(Zτ) = F_u(τ) = iρ_u(Z)F_u(τ), so ρ_u(Z)F_u = −iF_u. V_{−i} is a subrepresentation, since Z is central. χ_η(Z) = −i, and M_u(−I)_{x,r(−x)} = c(r(−x), −x − r(−x)) by definition. (Lemma 5.3 with γ = −I also shows f̂_{r(−x)} is a unimodular multiple of f̂_x.)
4. **Triviality on Γ(2u²).** For γ ∈ Γ(2u²) and x ∈ X_u ⊂ (u^{-1}ℤ)², x(γ − I) ∈ (2uℤ)². So r(xγ) = x and n = (λ, μ) ∈ (2uℤ)².
   - Then (−1)^{λ+μ} = 1.
   - (3/2)aμ and (3/2)bλ lie in (3/2)·2ℤ ⊂ ℤ.
   - (3/2)λμ ∈ 6u²ℤ.

   For x₀ and γ ∈ Γ₁(2u²): λ = C/u and μ = (D − 1)/u lie in 2uℤ, and the same computation applies. This is exactly the input of GAPS-rank Lemma 3.1 (H_{x₀}η has trivial weight-1 multiplier on Γ₁(2u²)).
5. Combine item 4 with Lemma 5.2(a). □

**Kloosterman sums of ρ_u⁺ versus GAPS's coset sums (corrected; supersedes the first version).**

The first version of this paragraph was wrong. It claimed that ⟨ρ_u(g)Pe_y, Pe_{x₀}⟩ = ½ρ_u(g)_{x₀,y} for every g; that Pe_y is a ρ(T)-eigenvector; and that the coset sums are 2·S⁺_{Pe_y,Pe_{x₀}}.
- The entry identity holds only for those g with y = r(x₀γ). In a Kloosterman sum with fixed y, the d-sum also meets g with y = r(−x₀γ).
- e_y, hence Pe_y, is not a ρ(T)-eigenvector when the first coordinate of y is non-zero, so S_{Pe_y,·} is not even well defined.
- The ρ_u⁻ part does not "contribute the same amount".

There is **no factor 2**. The correct statement follows.

**Proposition 5.4′ [P].** Fix x₀ = (0, l/u) (u ≥ 3) and a principal exponent m̃ < 0. Let Q_{m̃} ∈ ℂ^{X_u} be the vector of q^{m̃}-coefficients of the holomorphic parts: (Q_{m̃})_y = c_y(m̃), the coefficient of q^{m̃} in f̂_y⁺.
- (i) Q_{m̃} ∈ V_{−i}, and ρ_u(T)Q_{m̃} = e(m̃)Q_{m̃}. Also Pe_{x₀} is a ρ_u(T)-eigenvector with eigenvalue e(−1/24).
- (ii) For every g ∈ Γ̃, ⟨ρ_u(g)^{-1}Q_{m̃}, Pe_{x₀}⟩ = (ρ_u(g)^{-1}Q_{m̃})_{x₀}.
- (iii) For k ≥ 1 and ñ = n − 1/24, GAPS's k-sum (GAPS-rank §2.4; `g1_identify.py`)
$$G_k(\tilde m,n):=e(\tfrac18)\sum_{h\bmod k}^{*}\rho_u(\tilde\gamma_{h,k})_{x_0,y}\,c_y(\tilde m)\,e\Big(\frac{-\tilde m\delta-\tilde nh}{k}\Big),\qquad \gamma_{h,k}=\begin{pmatrix}h&\beta\\k&\delta\end{pmatrix},\ y=r(x_0\gamma_{h,k}),$$
  equals S^{ρ_u⁺}_{Q_{m̃},Pe_{x₀}}(m̃, ñ, −k) = S^{ρ_u⁺}_{Q_{m̃},Pe_{x₀}}(m̃, ñ, k). Hence GAPS's T_k^{vec}(n) = 2i sin(πl/u)(2π/k)Σ_{m̃} S^{ρ_u⁺}_{Q_{m̃},Pe_{x₀}}(m̃, ñ, k)(|m̃|/ñ)^{1/4}I_{1/2}(4π√(|m̃|ñ)/k).

*Proof.*
- **(i)** F_u(τ) ∈ V_{−i} for every τ (Prop. 5.4(3)). Write F_u = F_u⁺ + F_u⁻. The decomposition into holomorphic and non-holomorphic parts is unique, and (1 − P) acts componentwise by a constant matrix, so (1 − P)F_u⁺ = 0. Fourier coefficients of a V_{−i}-valued function lie in V_{−i}.
  - Comparing q^{m̃}-coefficients in F_u(τ + 1) = ρ_u(T)F_u(τ) gives ρ_u(T)Q_{m̃} = e(m̃)Q_{m̃}.
  - e_{x₀} is a ρ_u(T)-eigenvector (x₀T = x₀), and P commutes with ρ_u(T).
- **(ii)** P = P* commutes with ρ_u, and PQ = Q.
- **(iii)** Put γ := γ_{h,k}^{-1} = (δ, −β; −k, h): c = −k, d = h, a = δ.
  - *The lift.* The principal-branch lift is γ̃ = (γ, √(−kτ + h)). Its inverse is (γ_{h,k}, 1/√(−kγ_{h,k}τ + h)). Since −kγ_{h,k}τ + h = (kτ + δ)^{-1} and kτ + δ ∈ ℍ, √((kτ+δ)^{-1}) = (√(kτ+δ))^{-1} for the principal branch. So γ̃^{-1} = γ̃_{h,k}, the principal-branch lift of γ_{h,k}.
  - *The summand.* By (ii) and monomiality, ⟨ρ_u(γ̃)^{-1}Q, Pe_{x₀}⟩ = Σ_y ρ_u(γ̃_{h,k})_{x₀,y}c_y(m̃), and only y = r(x₀γ_{h,k}) contributes.
  - *The phases.* The exponential in (0.1) is e((m̃δ + ñh)/(−k)), and the prefactor is e(−sgn(−k)/8) = e(⅛). So G_k = S⁺_{Q,Pe_{x₀}}(m̃, ñ, −k).
  - *The sign of c.* S⁺(−k) = S⁺(k) by Lemma 1.1(2), since ρ_u⁺(Z) = −i.
  - *Summing.* Summing over m̃ with the Bessel weights reproduces g1_identify's T_k^{vec}. □

**Consequences.**
- GAPS's c-sums are, with no factor 2 and summand by summand in h, the Kloosterman sums of the H₀-representation ρ_u⁺ for the two T-eigenvectors Q_{m̃} and Pe_{x₀}. So Theorem A (vector version, §3.5 step 5) applies.
- Theorem B for ρ_u⁺ with principal part Σ_{m̃}q^{m̃}Q_{m̃} has x₀-coefficients Σ_k T_k^{vec}(n).
- Summing the false per-y identity over y with the weights c_y would have given 2S⁺_{Q,Pe_{x₀}} = 2G_k. That contradicts GAPS's verified T_k^{vec} = T_k.
- For the record, the formal ρ_u-sum for (x₀, x₀) splits as S⁺ + S⁻. Here S⁺(c) = ½(formal(c) + formal(−c)) is a weight-½ H₀ sum, and S⁻(c) = ½(formal(c) − formal(−c)) is a weight-(−½) H₀ sum, since ρ_u⁻(Z) = +i = e(−(−½)/2). Both are covered by Theorem A.

**[N]** `rho_u_plus_sums.py` → `rho_u_plus_sums_output.txt`. Q_{m̃} is built from `vvmf.principal_part`, and S⁺ is computed literally from (0.1) with P = ½(1 + iρ_u(Z)). Cases: (u, l) ∈ {(8,1), (8,3), (9,2), (12,5), (5,1)}, n ∈ {1, 7}, k ≤ 24 (k ≤ 16 for u = 12).
- (a) ‖ρ_u(Z)Q + iQ‖ ≤ 3·10^{−30} and ‖ρ_u(T)Q − e(m̃)Q‖ ≤ 2·10^{−30}.
- (b) |G_k − S⁺_Q(k)| and |G_k − S⁺_Q(−k)| ≤ 3·10^{−29}.
- (c) |2S⁺_Q(k) − G_k|/|G_k| = 1 whenever G_k ≠ 0, so the factor-2 version is false.
- (d) T_k^{vec} built from S⁺_Q matches Theorem C's T_k (`rc.kterm`) to 3·10^{−30}.

This agrees with the referee's `r4_rho_u.py` ("S⁺_{(Q,Pe_{x₀})} − formal_{(Q,e_{x₀})} = 0", and formal(c) − 2S⁺_{Pe_y,Pe_{x₀}} of modulus 1–2), but uses independent code.

Partial sums of these genuine ρ_u⁺ sums: `rho_u_plus_partial.py` → `rho_u_plus_partial_output.md` (see §7).

[N] `congruence_check.py` (5): M_u(γ) = I exactly, with 0 failures in 48 300 (point, γ) pairs, for u ∈ {4, 5, 6, 8, 9, 10, 12, 46}, 25 elements of Γ(2u²) each. For even u, 25 of 25 elements of Γ(u²) give M_u ≠ I. For odd u = 5, 9 the sampled elements of Γ(u²) all give M_u = I (only the stated level is claimed).

**What ρ_u⁺ needs, and has.**
- Theorems A–C need H₀: ρ_u⁺ is unitary (monomial, unimodular, restricted to a subrepresentation), with ρ(Z) = −i.
- GAPS-rank Lemma 3.1 needs µ₁ ≡ 1 on Γ₁(2u²): proved in item 4.
- By GAPS-rank G3 (not re-audited here beyond its level input), M_{1/2}(ρ_u⁺) = 0. So the 3/16 eigenspace is empty and P_{α,m̃} is unique.

### 5.3 ρ_V (overpartition M₂-rank, odd c)

For x = ((a, b), (a′, b′)) ∈ (ℚ²)², put A = a − a′, B = b − b′ and
$$h_x(\tau):=e\big(-\tfrac12(A^2\tau+AB)\big)\,\tilde\mu(a\tau+b,\,a'\tau+b';\tau).$$
Zwegers' thesis Thm 1.11 [C] gives:
- (1) μ̃(u + kτ + l, v + mτ + n) = (−1)^{k+l+m+n}e^{πi(k−m)²τ+2πi(k−m)(u−v)}μ̃(u, v);
- (2) μ̃(u/(Cτ+D), v/(Cτ+D); γτ) = v_η(γ)^{−3}(Cτ+D)^{1/2}e^{−πiC(u−v)²/(Cτ+D)}μ̃(u, v; τ).

These are the hypotheses of Lemma 5.3 for the quadratic form −½(u − v)², which depends only on the difference.

**Proposition 5.5 [P].**
- h_x(γτ) = v_η(γ)^{−3}(Cτ+D)^{1/2}h_{xγ}(τ), where xγ = ((a, b)γ, (a′, b′)γ).
- h_{x+n} = (−1)^{λ+μ+λ′+μ′}e(−½(Aν − Bκ + κν))h_x, for n = ((λ, μ), (λ′, μ′)), κ = λ − λ′ and ν = μ − μ′.
- If c is odd, (a, b) ∈ c^{-1}ℤ², (a′, b′) ∈ ½ℤ² ∖ ℤ² and γ ∈ Γ(8c²), then h_x(γτ) = j_θ(γ,τ)h_x(τ).

*Proof.*
- The first two statements are Lemma 5.3 in the difference variables (A, B).
- For γ ∈ Γ(8c²): (λ, μ) ∈ 8cℤ² and (λ′, μ′) ∈ 4c²ℤ² are all even. So κ, ν ∈ 4cℤ, and A, B ∈ (2c)^{-1}ℤ. Then ½Aν, ½Bκ ∈ ℤ and ½κν ∈ 8c²ℤ. So h_{xγ} = h_x.
- Finally apply (5.1), since Γ(8c²) ⊂ Γ(8). □

**Theorem 5.6 (level of ρ_V) [P].** Let c ≥ 3 be odd. Every slot function of V, and hence every f ∈ V, satisfies f(γτ) = j_θ(γ,τ)f(τ) for γ ∈ Γ(16c²). Thus ρ_V(s_θ(γ)) = id_V on Γ(16c²), and ρ_V satisfies H₁ with N = 16c².

*Proof.*
1. **Each slot is a scaled torsion function.** By the definitions in GAPS-overpartition §3.1:
   - E_{(x,y)}(τ) = e(Ab/2)·h_{x₁}(2τ), with x₁ = ((x/c, y/c), (½, 0));
   - O_{(x,y)}(τ) = 2^{−1/2}e(A(b − ½)/2)·h_{x₂}(τ/2), with x₂ = ((x/c, y/c), (0, ½));
   - O′(τ) = O(τ + 1).

   So each slot is a constant times h_x∘M with M ∈ {M₁ = (2 0; 0 1), M₂ = (1 0; 0 2), M₃ = (1 1; 0 2)}.
2. **Conjugating into Γ(8c²).** For γ ∈ Γ(16c²), γ′ := MγM^{-1} = I + ½M(γ − I)adj(M) lies in Γ(8c²). By Prop. 5.5, h_x(Mγτ) = h_x(γ′Mτ) = j_θ(γ′, Mτ)h_x(Mτ), and j_θ(γ′, Mτ) = θ(Mγτ)/θ(Mτ) = j_{θ∘M}(γ, τ).
3. **It remains that j_{θ∘M} = j_θ on Γ(16).**
   - M₁: θ(2γτ) = θ(γ₁(2τ)) with γ₁ = (A, 2B; C/2, D) ∈ Γ₁(4). This gives the factor ε_D^{−1}((C/2)/D)√(Cτ+D) = (2/D)j_θ = j_θ.
   - M₂: the computation in Lemma 5.2(b).
   - M₃: θ∘M₃ = (θ∘M₂)(· + 1). For γ ∈ Γ(16), γ₁ := TγT^{-1} ∈ Γ(16), so (θ∘M₃)(γτ) = (θ∘M₂)(γ₁(τ + 1)) = j_θ(γ₁, τ + 1)(θ∘M₃)(τ). Finally j_θ(γ₁, τ + 1) = θ(Tγτ)/θ(Tτ) = j_θ(γ,τ). □

**Consequences.**
- ρ_V has finite image, hence is unitarizable (Weyl's averaging trick). This gives unitarity structurally, independent of GAPS's numerical check of the 1/√2 normalization.
- ρ_V(Z) = −i on V, by the same argument as in Prop. 5.4(3).
- The input of GAPS-overpartition Lemma 3.6 step 3 ("D_{s_*} is modular on Γ(16c²) with multiplier ν_θ") holds. A component of D ∈ M_{1/2}(ρ_V) transforms under ρ_V(s_θ(γ)) = id, so D_s(γτ) = j_θ(γ,τ)D_s(τ).
- The remark after that lemma (any level 2^a c², a ≥ 4) is not needed.

**Exactness of the level [P].** Suppose ρ_V(s_θ(γ)) = id for all γ ∈ Γ(N).
- j_θ(T^N, τ) = θ(τ+N)/θ(τ) = 1, so s_θ(T^N) = T^N and ρ_V(T)^N = id.
- O_{(1,0)} ≠ 0, and its exponents in q = e(τ) lie in −(c−2)²/(16c²) + (2c)^{-1}ℤ. This is the class of GAPS-overpartition §3.2 with a = 1/c and θ = ½(a − ½)² = (c−2)²/(8c²); the computation is the same as in GAPS Lemma 3.6 step 2.
- O_{(1,0)}(τ + N) = O_{(1,0)}(τ) then forces N(−(c−2)² + 8cj)/(16c²) ∈ ℤ for some j. Since c is odd, −(c−2)² + 8cj is odd and prime to c, so 16c² | N.
- Hence ord ρ_V(T) = 16c², and 16c² is the exact level.

**[N]**
- Referee `r5_rho_V.py` (iii): O_{(1,0)}(τ+N)/O_{(1,0)}(τ) − 1 equals 10^{−39}, 2.0 and 1.73 for N = 144, 72, 48 (c = 3), and 10^{−38}, 2.0 and 1.18 for N = 400, 200, 80 (c = 5).
- GAPS `rho_V.py`: ord ρ_V(T) = 16c².
- `congruence_check.py` (4): the Γ(16c²) law holds to 4·10^{−114} (c = 3) and 4·10^{−241} (c = 5, at about 330 digits).
- For a single γ ∈ Γ(8c²) ∖ Γ(16c²) some slots fail (deviation 2.0). Which families fail depends on γ: E and O′ in my c = 3 test, E and O in one of the referee's c = 5 tests.

**The slot matrices.** If the slot functions were linearly dependent, the slot "matrices" of GAPS would not be canonical. Theorem 5.6 holds on the function space V regardless.
- It also holds on ℂ^{slots} for the formal monomial matrices defined by the transformation laws (Prop. 5.5 plus the reduction and rescaling rules). The proof above is literally a computation of those formal entries: for γ ∈ Γ(16c²), each slot is sent to itself with torsion phase 1 and multiplier j_θ.
- GAPS's identification (3.1) uses only the transformation factor r_h of the single function Ĝ_β, which is well defined.
- An individual 𝒮_{s,α₀} for a slot s that is not a T-eigenvector is not well defined. GAPS's combination Σ_s p_s(λ)𝒮_{s,α₀} is well defined, because Σ_s p_s(λ)e_s (the q^{λ/2}-coefficient vector) is a ρ_V(T)-eigenvector.

---

## 6. The two applications: complete chain, hypotheses and what remains

**Dyson's rank at composite u** (GAPS-rank Theorem C):
1. F_u ∈ H_{1/2}(ρ_u⁺) (GAPS G1, Zwegers [C]).
2. Cancellation in the c-sums: Theorem A for ρ_u⁺ (H₀).
3. P exists at s = ¾, with coefficients given by the c-series: Theorem B (H₀).
4. H = F_u − P is holomorphic: Theorem C (H₀).
5. H_{x₀} = 0 (theta step: Serre–Stark): congruence, µ₁ ≡ 1 on Γ₁(2u²) (Prop. 5.4(4)), with the rest of G3 as in GAPS.

**Overpartition M₂-rank at odd c** (GAPS-overpartition Theorem 4): the same chain with ρ_V.
- Steps 2–4 need only H₀.
- The theta step (Lemma 3.6) uses level 16c² with theta multiplier: Theorem 5.6.

**Hypotheses actually used.** H₀ for the analytic part; H₁ for the theta step. Both ρ_u⁺ and ρ_V satisfy H₁. Finite image is a consequence of H₁ and is never used on its own.

**What remains open or only cited.**
1. **The constant in Theorem B(ii).** This is Bruinier's normalization [C]. It is independent of ρ and confirmed numerically for both applications.
2. **The effective value of δ_ρ.** Not needed. For congruence ρ, Shimura–Waldspurger plus Selberg should give δ = 1/6 − ε (unchecked).
3. **Hejhal's Version C.** Not accessed. It is no longer needed, since §2 is self-contained.
4. **Cited transformation laws.** Zwegers' laws (thesis Prop. 1.3, Thm 1.11; the Â_ℓ law via Bringmann 2018 Thm 2.4) and Shimura's theta multiplier are the external inputs to §5. They are checked numerically there and in GAPS.
5. **Not re-audited.** The remaining parts of GAPS-rank G3 and of GAPS-overpartition Lemma 3.6 (exponent-class arithmetic) are outside this task, except for their level inputs, which are now proved.
6. **Standard functional analysis.** Rellich compactness on 𝔽_Y, Neumann bracketing (Reed–Simon IV §XIII.15), elliptic regularity, and Davenport's truncated Perron formula are used as standard.

---

## 7. Numerical checks (scripts in `scripts/circle/unitary_aa/`, `.venv/bin/python`)

| script → output | checks | result |
|---|---|---|
| `laplace_check.py` → `laplace_check_output.txt` | Maass-operator identities (Lemma 2.1), conversion Δ_k ↔ Δ^{HM}, Whittaker eigenfunctions, W_{1/4,1/4}(Y) = Y^{1/4}e^{−Y/2} | symbolic residuals 0; numeric ≤ 3·10^{−32} |
| `aa_lemma55_check.py` → `aa_lemma55_check_output.txt` | AA Lemma 5.5: I_ñ closed form (index −k/2), Mellin constant Γ*(s), Stirling \|Γ*\|^{-1} ≍ \|t\|^{1/2} | rel. err ≤ 6·10^{−15}; ratio → 0.7715 |
| `congruence_check.py` → `congruence_check_output.txt` | (1) η vs j_θ on Γ(24); (2) θ(τ/2) vs η³ on Γ(8); (3) μ̃-torsion h_x on Γ(8c²); (4) slots of V on Γ(16c²) and failure on Γ(8c²); (5) M_u = I on Γ(2u²) exactly; (6) f̂_x vs j_θ on Γ(lcm(2u², 24)) | (1) 4·10^{−45}, but fails on Γ(12); (2) 4·10^{−36}; (3) c = 3: 4·10^{−40}, c = 5: 3·10^{−82}; (4) c = 3: 4·10^{−114}, c = 5: 4·10^{−241}, while on Γ(8c²)∖Γ(16c²) the E-slots deviate by 2.0 and the O-slots pass; (5) 0 failures in 48 300 exact tests; (6) u = 4 (Γ(96)): 8·10^{−53}, u = 6 (Γ(72)): 4·10^{−63}. Evaluation points τ = −D/C + i/C need about 0.75C digits, because the functions are exponentially small near cusps; the script sets precision adaptively (a first run at 30 digits gave spurious failures) |
| `rho_u_plus_sums.py` → `rho_u_plus_sums_output.txt` | corrected §5.2 (Prop. 5.4′): Q_{m̃} ∈ V_{−i} and T-eigen; GAPS's k-sum G_k = S^{ρ_u⁺}_{Q,Pe_{x₀}}(m̃, ñ, ±k) with no factor 2; T_k^{vec} from S⁺ equals rc.kterm | ≤ 3·10^{−29}; the factor-2 version is off by 100%; T_k agreement 3·10^{−30} |
| `rho_u_plus_partial.py` → `rho_u_plus_partial_output.md` | Theorem A with the genuine ρ_u⁺ sums: Σ_{k≤x} S^{ρ_u⁺}_{Q,Pe_{x₀}}(k)/k, u = 8, 9, 12, k ≤ 2000 | all partial sums ≤ 1.04 with no growth from x/8 to x; max\|P(x)\|/x^{1/3} ≤ 1.0, the maximum being attained at small x |
| `kloosterman_partial_sums.py` → `kloosterman_partial_sums_output.md` | Theorem A sanity check: \|Σ_{c≤x}S/c\| for the **formal** ρ_u sum (x₀, x₀; m̃ = −1/24, n = 1, 3, 5; u = 8, 9, 10, 12; c ≤ 8000). This sum is S⁺ + S⁻, a weight-½ ρ_u⁺ sum plus a weight-(−½) ρ_u⁻ sum, both covered by Theorem A. It does **not** satisfy formal(−c) = formal(c); the genuine ρ_u⁺ check is `rho_u_plus_partial.py` and for ρ_V (Σ_{k odd ≤ x}A_{k,λ}/k; β = 1/3, 2/5; k ≤ 3001). Well-definedness of (0.1) in (a, d) is asserted on the fly | all partial sums stay O(1): ≤ 0.14 for ρ_u, ≤ 1.6 for ρ_V, with no growth from x/8 to x. This is consistent with Theorem A (in fact much better than x^{1/3}). The trivial bound would allow growth like x |
