# Referee report: Theorem C (exact formula for A(l/u; n), every u ≥ 2) and its supporting claims

*Note (on committing): the referee's own scripts, outputs and downloaded papers are not in the repository; only the reports are.*

Referee run, 2026-12-19. Objects of review: `dyson_rank.md` and `dyson_rank_gaps.md` in `scripts/circle/rank_composite/`. All code in this folder is mine. It imports none of the author's modules, and each script writes a matching output file (§9). I read the cited sources from the PDFs: Andersen–Anderson §5, Whalen App. C, Sun §§1 and 6, Bringmann 2018 (pp. 2–12), Bringmann 2009 (pp. 3485–3493), Zwegers 2019 Thm 4, and Shimura 1973 Prop. 2.2.

## Verdict table

| item | claim | verdict |
|---|---|---|
| 1. G1: F_u ∈ H_{1/2}(ρ_u) | The completed rank functions at the torsion points form a vector-valued harmonic Maass form for a monomial, unitary, finite-image ρ_u. | **Correct.** Verified independently to 10⁻³³ at cusps for u = 8, 9, 12, 15 (LHS taken from the rank q-series itself). The algebra of ρ_u was checked exactly, and harmonicity to 10⁻³¹. |
| 2. G2: cancellation for ρ_u | Andersen–Anderson's proof of Thm 5.1 needs only a unitary ρ with finite image, with B ≤ 1 trivially, giving error x^{1/3+ε}. | **Correct in substance; proof-sketch level.** The Weil hypothesis is genuinely avoidable, and the residual-spectrum term vanishes. Several justifications are mis-cited, though: Whalen Thm 6, Hejhal and AA Lemma 5.4 for m̃ < 0. Also, AA §5 is itself a self-described sketch in an unrefereed preprint. Fixable. |
| 3. G3: no theta correction | A new argument via Serre–Stark, the S-transform, Shimura's inversion and a mod-p projection. | **Correct.** Each step checks out, and the numerical inputs were verified. Two small expository gaps need a sentence each. It actually shows that M_{1/2}(ρ_u) = 0. |
| 4a. Lemma W | The D-sums (and constant-term sums) are pointwise (−1)^M·(Andrews–Lehner sums). The B-weight is gcd(k,2u)-periodic. | **Correct.** Checked exactly, with 0 failures in 1 041 628 pointwise identities and 2487 periodicity checks. |
| 4b. Prop. B1 | Two corrected sign factors make Bringmann's closed form match T_k for every u. | **Correct (numerical).** As printed, the formula fails for even u: 533/1766 B-mismatches and 1716/7184 D-mismatches. Corrected, there are 0 mismatches; odd u gives 0 either way. Not an error in Bringmann, whose theorem is for odd u only. |
| 5. Theorem C numerically | Σ_k T_k(n) = A(l/u; n). | **Strongly supported.** For u = 8, 9, 10, 12, 15, all l and n ≤ 200, the error is max 0.128 at K = 2000, decaying like K^{−1/2}. Large n (up to 3000, A ≈ 2·10³⁴) agrees to ≤ 0.045. At u = 46 and 95 there is no offset at the special n. |
| 6. Theorem A | Principal parts at every cusp. | **Statement correct** (confirmed at 15 new cusps, including u = 15, 18, 46). **Proof incomplete:** two routine steps are unwritten. Theorem C in its *explicit* form depends on it, or on an unwritten algebraic identity. |
| 7. Literature / novelty | Exact formula new for composite u ≠ 4, 6; "R(ζ;q) − 1" is an error in Bringmann 2018 §4.1. | **Novelty: confirmed**, with no prior or competing result found to Dec 2026. **The Bringmann "error" claim is false:** it is a pdftotext artifact, and the paper has R(ζ;q). |

## Overall verdict

**Theorem C is correct for every u ≥ 2**, as far as I can determine. The vector-valued identity A(l/u;n) = Σ_k T_k^vec(n) is proved by G1 + G2 + G3 together with standard Poincaré-series theory. G2 is at the level of a careful sketch. The explicit closed form T_k follows modulo Theorem A's unwritten steps; equivalently, modulo writing out the algebraic identity T_k^vec = T_k, which the author has checked numerically for k ≤ 60, u ≤ 12. I found no mathematical error that threatens the result. The numerics are compelling and independent. This covers the formerly open moduli 8, 9, 10, 12, 14, 15, 16, … and the formerly "exceptional" 46, 69, 92, 95, 119, ….

It is **not yet a complete proof in publishable form.** Caveats:
1. G2 rests on applying the proof of an unrefereed preprint's theorem (Andersen–Anderson, arXiv:2509.02777; no journal reference). That proof is itself labelled a sketch by its authors. The best published precedent is Sun, Trans. AMS 379 (2026), §6. It runs the same trivial-bound Goldfeld–Sarnak argument for a non-Weil multiplier with mixed-sign indices, and should be the primary citation.
2. The harmonic Poincaré series at s = 3/4 for principal-part indices m̃ < 0 is justified with L² tools that do not apply when m̃ < 0 (GAPS §2.5). The correct argument is the standard Fourier-expansion continuation (Bringmann–Ono; Sun Props 5.3–5.4), which G2 supplies.
3. The explicit form of T_k needs Theorem A, or a written derivation of T_k^vec = T_k from Prop. 1.3.

---

## 1. G1 — the vector-valued form F_u

**Definitions checked against sources.**
- Â_ℓ, ϑ and S (Zwegers' R) in GAPS §1.1 agree with Bringmann 2018 (1.6), (2.2), §2.4.
- They also agree with Zwegers, Res. Math. Sci. 6 (2019) 16, Def. 3–4. **Theorem Z is exactly Zwegers' Theorem 4** (elliptic and modular laws). The author says he could not fetch Zwegers; the paper is in `a local article collection` (copied to `dl/zwegers_multivariable.pdf`) and should be cited directly.
- Bringmann's §4.1 also derives R̂ = −Â₃(z,0)/η · e^{−π²E₂z²/2}, which is the author's Φ up to the E₂ factor.

**Independent numerics** (`r1_g1.py`, my own ϑ, S, A₃, Â₃, η, ψ via Dedekind sums, and ρ_u):

1. **Zwegers Thm 4, ℓ = 3.** Five elliptic shifts and four matrices at random points: relative deviation 1.2·10⁻³⁴.
2. **Lemma 1.2.** R(ζ;q) was computed from the *Eulerian* series 1 + Σ q^{n²}/((ζq)_n(ζ⁻¹q)_n), not from the Appell form. Then Φ(α;τ) = q^{−1/24}R/(ζ^{1/2}−ζ^{−1/2}) + Φ⁻ holds to 4·10⁻⁴⁰ for eight fractions, including 7/15 and 4/15. With R − 1 the deviation would be 1.57.
3. **ρ_u algebra (exact, Fractions), for u = 8, 9, 10, 12, 15, 46.**
   - ψ is a metaplectic cocycle: ψ(g₁g₂) = ψ(g₁)ψ(g₂)·(branch sign), 0 failures.
   - The monomial part satisfies E(xg₁g₂) = E(xg₁)E(r(xg₁)g₂) with r(xg₁g₂) = r(r(xg₁)g₂): 0 failures in 40·|X_u| cases per u.
   - Γ₁(2u²) fixes x₀ = (0, l/u), and the multiplier is trivial there: 0 failures in 300 random elements per u.
   - On Γ₁(u) the multiplier is genuinely nontrivial.
   - So ρ_u is a representation of Mp₂(ℤ) that is monomial with root-of-unity entries, hence unitary with finite image. It is induced from the stabilizer Γ₁(u) of x₀, the action on X_u being transitive.
4. **Transformation law at cusps.** f_{x₀}(gτ) was computed from the rank q-series (Eulerian R plus Φ⁻) at gτ, with Im(gτ) down to 0.0031. It was compared with e(phase)(cτ+d)^{1/2} f_{r(x₀g)}(τ), computed from Â₃ at τ = 0.13 + 0.9i.
   - Cases: u ∈ {8, 9, 12, 15} (nine fractions), and 12 matrices with c ∈ {1, 2, 4, 5, 6, 8, 9, 12, 15, 16, −4}, including d < 0 and c < 0.
   - Worst relative deviation: **3.9·10⁻³³**.
   - The elliptic factor (−1)^{λ+μ}e(−(3/2)(a₀μ − b₀λ + λμ)), which I derived myself from the elliptic law of Φ, agrees with Prop. 1.3(1).
5. **Harmonicity.** Δ_{1/2}f_x = −y²(f_xx+f_yy) + iky(f_x+if_y), by mpmath differentiation, is ≤ 3·10⁻³¹ relative, while |∂f/∂τ̄| ≈ 0.2 (the functions are not holomorphic).
   - This holds for six points, including a = 0, a = 1/6 and u = 15.
   - The analytic argument is sound: every nonholomorphic piece is a holomorphic function times S(·;3τ), and ξ(S) is a unary theta series (Zwegers' thesis, Prop. 1.15/Thm 1.16).

The x₀ component, unitarity, finite image, harmonicity and growth are all fine.
- *Growth:* the shadows have coefficient ν, so there is no constant term and the nonholomorphic parts decay.
- *Minor:* the claimed Garvan µ identification for primes was not rechecked. It is not needed.

**Verdict: correct.**

## 2. G2 — cancellation (main risk)

I read AA §5 line by line (pp. 24–29 of arXiv:2509.02777) and the author's table in GAPS §2.2.

**(a) Is the Weil hypothesis avoidable? Yes.**
- AA's Theorem 5.1 is *stated* with a general B = limsup log|S|/log c. The Weil bound enters only in Corollary 5.2, to get B ≤ 1/2.
- In the proof, B appears only in:
  - the Perron abscissa a = B + ε;
  - the truncation error x^{B+ε}/T;
  - the Phragmén–Lindelöf exponent;
  - the choice T = x^{2B/3}.
- With B = 1:
  - the abscissa Re = 1 + ε lies outside the strip of Prop. 5.7, but there Z is absolutely convergent and bounded, so PL between Re s = ε and 1 + ε is fine;
  - the error is x/T + T^{1/2}x^ε = O(x^{1/3+ε}).
- |S_{αβ}| ≤ φ(|c|) holds for any unitary ρ.
- Sun 2026, Thm 6.1, obtains exactly this error x^{1/3+ε} for the non-Weil µ_p with m ≤ 0 < n. It is a published precedent of the identical argument.

**(b) Is the residual spectrum handled? Yes.**
- e_j = 2s_j − 1 ≤ 1/2 because λ ≥ 3/16 in weight ±1/2. Equality holds only at λ = 3/16, where eigenfunctions are y^{1/4}F (weight 1/2) or y^{1/4}F̄ (weight −1/2) with F holomorphic.
- By (5.9), a_j ∝ Σ c(m̃)c(ñ), which vanishes when m̃ñ < 0. Indeed it vanishes whenever m̃ < 0 in weight 1/2.
- Finitely many exceptional e_j < 1/2 remain, so δ > 0, though not effectively.
- Small points:
  - AA say the bottom eigenvalue occurs "iff there is a holomorphic *cusp* form". In weight 1/2, y^{1/4}·(non-cuspidal theta) is also L², which is the residual spectrum. This is irrelevant here.
  - GAPS §2.2 asserts that such eigenfunctions "exist (unary theta series of type ρ_u)". That contradicts the author's own G3: §3 shows H_{(0,1/u)} = 0 for every H ∈ M_{1/2}(ρ_u), and X_u is one SL₂(ℤ)-orbit of (0, 1/u), so M_{1/2}(ρ_u) = 0. The 3/16 eigenspace is therefore empty. Harmless, but the sentence should be corrected.

**(c) Is Whalen's theorem applicable? Not as cited.**
- arXiv:1406.0571 is an unpublished preprint ("these notes"; no journal reference), so "published" is wrong.
- Theorem 6 is *stated* for m_i n_j ≠ 0. Its proof (App. C, Lemma 1 and Lemma 2), however, treats only m_i, n_j > 0: the Poincaré series is defined "given m_i > 0", and Lemma 2 assumes m_i, n_j > 0. Theorem C needs m̃ < 0 < ñ.
- The bound is |m n|^{1−σ+ε}|t|^{1−σ+ε}/(σ−1/2). That is not "exactly the bound of Prop. 5.7" (|t|^{1/2}/(σ−1/2)), and the statement is garbled ("|Im s| < 1 … as Im s → ∞").
- The definition of "normal multiplier system" (finite image, unitary, consistent, ρ(T) diagonal) is satisfied by ρ_u in a T-eigenbasis. Whalen nevertheless does **not** supply the mixed-sign estimate.
- The mixed-sign case is AA Lemma 5.5 (formally valid for any unitary ρ), or Sun §6. Cite those instead.

**(d) Line-by-line check of the GAPS §2.2 table.**
- *Prop. 5.3 (continuation, simple poles); spectrum (5.4); Lemmas 5.4–5.6; Prop. 5.7 (resolvent bound).*
  - Each uses only unitarity, finite dimension and the ±c Bruhat cells. I agree.
  - AA use Hejhal (LNM 1001, Ch. 9) for the vector-valued ρ_L, so it must cover finite-dimensional unitary multipliers. I did not have Hejhal to check this directly.
- *The ±c issue.* AA's Cor. 5.2 is about Σ_{c>0} Re S/c, because their (4.2) S(−c) = conj S(c) uses a property of ρ_L. The author correctly avoids this: Theorem 5.1 controls Σ_{0<|c|≤x} S/|c| directly, and that is the combination appearing in the Mp₂ Poincaré coefficients. No real-part restriction is needed. Good.
- *GAPS §2.5 (an error in justification).* It continues P_{α,m̃}(τ,s), with m̃ < 0, to s = 3/4 "by Hejhal Ch. 9", and kills its poles "by AA Lemma 5.4". Both are L² statements for m > 0; for m̃ < 0 the Poincaré series grows exponentially and is not in L².
  - *The repair is standard:* define P(τ, 3/4) via its Fourier expansion. The Kloosterman–Bessel coefficient series converge locally uniformly for Re s > 3/4 − δ/2 by G2 and partial summation, which gives analytic continuation, modularity and harmonicity. This is Bringmann–Ono, *Coefficients of harmonic Maass forms*, and Sun Props 5.3–5.4.
  - The shadow is cuspidal, and the n = 0 coefficient at s = 1 − k/2 is y⁰ (Bruinier Thm 1.9), as the author says.
- *Bruinier–Funke pairing.* Stokes' theorem, valid for any unitary ρ. Fine.

**(e) Verdict.** Valid in substance. It is a proof sketch whose analytic core is the standard Goldfeld–Sarnak–Pribitkin argument, correctly adapted. It is not flawed. For a complete proof:
- replace the Whalen citation by Sun §6 and AA Lemma 5.5;
- rewrite §2.5 as above;
- state the sign bookkeeping, i.e. which of (ρ_u, 1/2) or (ρ̄_u, −1/2) is fed to Lemma 5.5 so that m > 0 > n;
- note that AA is unrefereed and its §5 is a sketch. "[P modulo C]" overstates this.

## 3. G3 — no theta correction (new argument)

Checked step by step.

- **Lemma 3.1.**
  - H_{x₀}η has weight 1 and trivial multiplier on Γ₁(2u²), confirmed exactly in r1 (3).
  - For γ ∈ Γ₁(N), N = lcm(48u², 576), the associated γ′ = (a, 24b; c/24, d) lies in Γ₁(2u²).
  - ψ(γ′)² = χ₋₄(d) = 1, so ψ^{−1}(γ′) = ψ(γ′), the multiplier of η(24τ).
  - Serre–Stark then applies with 4r²t | N.
  - Support on exponents ≡ 23 (mod 24) forces t₀ ≡ 23 (mod 24), coprime to 6, so t₀ > 1 with prime factors ≥ 5 dividing u. Correct.
- **Step 1 (exponent class at the cusp 0).** x₀S = (l/u, 0), and ρ_u(T^u) acts on that component by e(−(u−6l)²/(24u)).
  - I verified this exactly for u ∈ {8, 9, 10, 12, 15, 35, 46, 95, 119, 143} and all l: 0 mismatches (r1 (3)).
  - It also follows by hand: −u/24 + l/2 − 3l²/(2u) = −(u−6l)²/(24u). So E ≡ −36l² ≢ 0 (mod p).
- **Step 2 (Shimura Prop. 2.2).** The citation is correct: h(−1/4r²z; ψ) ∝ (−2irz)^{1/2}h(z; ψ̄) for primitive ψ.
  - Verified numerically for r = 1, 5, 7 (complex, order 3), 8, 12, 13 (r4 (2)).
  - The valuation computation is right. I enumerated all 300 candidate (r, t) for every formerly exceptional u ≤ 150: E is integral and v_p(E) is odd and ≥ 1 for p | t₀, with 0 violations (r4 (3)).
- **Step 3 (projection).** Π₀ = (1/p)Σ_k |T^{24u²k/p} is a projector only on exponents with *integral* E. That holds here, since r²t | lcm(12u², 144) | 144u² gives E ∈ ℤ for every θ_j|S, and H_y has integral E. **The write-up should say this.**
- **Step 4 (disjoint square classes).** M = S·T^x·S⁻¹ ∈ SL₂(ℚ). Slashing a unary theta series of "class 6t" (exponents (t/24)m²) by SL₂(ℤ) gives coset theta series of the same class. A rational upper-triangular factor of *square determinant* then multiplies exponents by a rational square. Write that it is det = 1 that makes this work, and that constant terms (ψ trivial, m = 0) are set aside. With that, the argument is correct.
- **Conclusion.** Valid, and it supersedes the old exceptional list. It reproves Sun's Lemma 4.13 for p ≡ 23 (mod 24).
- **Corollary worth stating.** As noted in §2(b), M_{1/2}(ρ_u) = 0.
- **Verdict: correct**, with two missing sentences (integrality of E; determinant/constant terms in Step 4).

## 4. Lemma W and the D-sum shape of Prop. B1

`r3_lemmaW_B1.py`, exact arithmetic:

- **Lemma W (D).** The summand ω(−1)^{ν+j}e((3hν² − (2r+1)ν)/2k) equals (−1)^M ω e(m₀h′/k), with m₀ = M(2r+1−3M)/2 ∈ ℤ.
  - Checked pointwise in h, for both lifts h′ and h′ + k, over all u ≤ 30, all l, k ≤ 150 and all admissible r: **0 failures in 1 041 628**.
  - The proof in GAPS §5 is correct, including the k-even choice hh′ ≡ −1 (mod 2k).
- **Lemma W (B).** The B-weight depends only on h mod gcd(k, 2u): 0 failures in 2487 pairs. The bound Σ|ŵ| ≤ 2u/sin(π/u) is immediate.
- **Corollary W.** The complete Andrews–Lehner sums satisfy |Σω e((−nh+mh′)/k)| ≤ τ(k)√(gcd(24n−1,k)·k) *uniformly in m* for k ≤ 200 (max ratio 1.000). This supports using Bringmann Lemma 3.2(1) (her (3.3), with gcd(24n+1,k) for e((hn+h′m)/k), i.e. gcd(24n−1,k) after n → −n). The author's observation is correct: Bringmann's proof of (3.4) uses c̃ = 2c | k, which can fail for even u, and Lemma W(B) repairs it.
- **Prop. B1.** Bringmann's closed form, transcribed from Sun (1.11)–(1.14), which matches Bringmann 2009 (1.11)–(1.13): B_{ℓ,u,c}(−n,0) = s·B_k(n) and D_{ℓ,u,a}(−n,m_r) = −σ D_{k,r}(n). Mismatch counts:

  | sums | u | as printed | corrected |
  |---|---|---|---|
  | B | even | 533/1766 | 0 |
  | D | even | 1716/7184 | 0 |
  | B, D | odd | 0 | 0 |

  - The D-sign correction (−1)^{⌊aℓ/u⌋} is *proved* by Lemma W(D).
  - The B-sign correction is numerical only.
  - **Framing:** Bringmann's Theorem 1.1 assumes c odd (Remark 4), so "Bringmann's formula has wrong signs for even u" should read "its naive extension to even u needs two sign changes".

## 5. Theorem C numerically (`r2_theoremC.py`)

**Method.** T_k is coded from RESULTS §2.1 with my own ν, j, Dedekind sums and h-sums. A(l/u;n) comes from exact rank counts, using the N(m,n) generating function convolved with p(n) in flint, checked against brute force for n ≤ 22.

**Scan: u = 8, 9, 10, 12, 15; all 26 fractions l/u with gcd(l,u) = 1; 1 ≤ n ≤ 200.**
- max_n |S_K − A| goes from 0.6–3.6 at K = 10 to 0.10–0.63 at K = 100, and to **0.020–0.128 at K = 2000**, decaying like K^{−1/2}.
- |Im S_K| ≤ 7·10⁻⁹, which is roundoff on |A| up to 6·10⁷.
- The symmetry A(l/u) = A((u−l)/u) is reproduced exactly.
- The figures are consistent with the author's §6.3 tables (u = 8, 9, 10, 12; the author used n ≤ 300).

**Large n** (mpmath for k ≤ 40; K = 2000):

| l/u | n | S_2000 − A |
|---|---|---|
| 1/8 | 2000 | −0.003 |
| 3/8 | 2000 | −0.044 |
| 4/9 | 2000 | 0.044 |
| 3/10 | 1500 | −0.017 |
| 5/12 | 2000 | 0.015 |
| 7/15 | 2000 | −0.023 (A = −1.96·10¹³) |
| 2/15 | 1000 | −0.011 |
| 1/15 | 3000 | −0.007 (A = 2.19·10³⁴) |

**Formerly exceptional u (K = 1000, n ≤ 130, all l < u/2).**

| u | special n (24n − 1 = t₀m²) | error at special n | other n: max | other n: median |
|---|---|---|---|---|
| 46 | 1, 24, 47, 116 | 0.109, 0.118, 0.175, 0.106 | 0.239 | 0.098 |
| 95 | 4, 99 | 0.157, 0.186 | 0.293 | 0.183 |

There is no offset at the special n, so no theta correction is visible.

## 6. Theorem A

**Statement.** I checked it at 15 cusps the author did not use (`r4_thmA_G3.py`). R comes from the Eulerian series near h/k, and Q(z) = z^{1/2}R/(ω e^{−πz/12k}) − Σ_j c_j e^{2πδ_j/(kz)} was extrapolated in z^{1/2}.
- Cusps tested:
  - u = 15: (1/15 at 0/1, 1/2, 1/15, 3/13, 5/14), (2/15 at 7/15, 3/8), (7/15 at 0/1), (4/15 at 1/4);
  - constant-term cusps: (5/12, 1/12 at 1/2), (1/18, 5/18 at 1/3);
  - (1/8 at 3/8);
  - (1/46 at 0/1), which has two polar terms.
- The limit equals c₀ to 10⁻⁷–10⁻³. Convergence is slow at D-cusps with small β, as the author also reports.
- Because the polar terms are as large as e^{80}, any wrong sign or coefficient would show up as a huge discrepancy. The constant terms c₀ for 6 | u (e.g. −0.9659 at 5/12, h/k = 1/2; −0.383 + 0.663i at 5/18, h/k = 1/3) are confirmed.

**Proof status.** The Poisson-summation proof (RESULTS §3) leaves unwritten:
- (i) Poisson summation with a principal value on the line;
- (ii) the Abel summation at t = 0;
- (iii) the explicit remainder constants.

**Does Theorem C need it?**
- *The vector-valued identity A = Σ T_k^vec:* no.
- *The explicit closed form:* yes. Step 4 of GAPS §4 identifies T_k^vec = T_k by "uniqueness of principal parts", which needs the fixed-cusp asymptotics of Theorem A, i.e. (i) and (ii). It does **not** need the uniform bound (iii), which is only for Theorem B.
- *Alternative:* derive Theorem A directly from G1, by computing ρ_u(γ_{h,k})_{x₀,y}c_y(m)e(−mδ/k) in closed form (Dedekind sums against ψ). That is pure algebra, but unwritten; the author checked it only numerically (k ≤ 60, u ≤ 12, to 10⁻²⁷).
- Either route must be written before the explicit Theorem C counts as proved.

**Theorem B** remains a sketch ("routine Mordell-integral bounds"). Its O(n^ε) version for even u has a self-declared open PV lemma.

## 7. Literature and novelty

**Search** (helper agent plus my own checks): arXiv API through Dec 2026, Semantic Scholar citations of 2406.06294, 2509.02777 and 2305.19651, Crossref, the authors' listings, Sun's March 2026 slides, and web searches.
- No exact formula for A(l/u;n) or N(a,u;n) at composite u ∉ {4, 6} exists.
  - Sun 2406.06294 (Trans. AMS 379 (2026)) is still prime-only in v2.
  - Andersen–Anderson 2509.02777 (unrefereed) never mentions Dyson's rank.
  - Andersen–Williams 2212.08574 gives vector-valued mock theta functions for gcd(u,6) = 1, but no coefficient formulas.
  - Males 1903.05857 gives the leading term only.
- Recent near-misses do not do this: Jin–Jo 2608.26617, Alfes–Ono–Swaminathan 2607.13159, Nasri-Roudsari 2612.25022, Mao 2606.21870.
- Coverage limits: MathSciNet and Google Scholar were not accessible, and Semantic Scholar's coverage is incomplete. Absence is therefore "not found", not proved.
- **Novelty claim stands.**
- RESULTS' attribution of u = 4, 6 to AA via R(i;q) = φ(q) and R(ζ₆;q) = χ(q) is correct; both identities are elementary.

**"R(ζ;q) − 1" in Bringmann 2018 §4.1: not real.**
- arXiv:1707.02703 has only v1. Its p. 12 display (`dl/bringmann_1707.02703.pdf`) reads R(ζ;q)/(ζ^{1/2}−ζ^{−1/2})·q^{−1/24} + …, with no "−1". Her R(ζ;q) := 1 + ΣΣN(m,n)ζ^m q^n includes the constant term (her (1.2)), so the display is correct.
- pdftotext renders the superscript fragments q^{−1/24}, ζ^{−1} as "R(ζ; q) − 1 1 −1 − 1", which is evidently the source of the claim.
- My numerics (r1 (2)) confirm that R must appear without −1. That agrees with the author's numerics, but not with the claim that Bringmann wrote −1.
- **Remove this claim.** I did not see the Res. Math. Sci. typeset version; no erratum exists (Crossref).

## 8. Required fixes

**Errors (must fix):**
1. GAPS §1.2: the claim that Bringmann 2018 §4.1 has "R(ζ;q) − 1" is false (text-extraction artifact).
2. GAPS §2.2 and §6: Whalen arXiv:1406.0571 is misdescribed.
   - It is unpublished.
   - Its proof covers only m_i, n_j > 0.
   - Its bound is |t|^{1−σ+ε}, not that of AA Prop. 5.7.
   - It does not cover the mixed-sign case Theorem C needs. Cite Sun §6 (published, non-Weil, mixed sign, trivial bound) and AA Lemma 5.5 instead.
3. GAPS §2.5: the continuation of P_{α,m̃}(τ,s), m̃ < 0, to s = 3/4 cannot be justified by Hejhal's L² theory or AA Lemma 5.4. Replace it with the Fourier-expansion continuation driven by G2 (Bringmann–Ono; Sun Props 5.3–5.4).
4. GAPS Verdict and §6 overstate the status.
   - AA 2509.02777 is an unrefereed preprint, and its §5 is a self-described sketch, so "cites published theorems and one published proof" and "No other gap remains" are inaccurate.
   - Theorem C's explicit form still depends on Theorem A's unwritten steps, or on the unwritten identity T_k^vec = T_k.
   - RESULTS' header "Theorem C is now a theorem for every u" should carry these caveats.

**Minor:**
- GAPS §2.2: the claim that weight-1/2 residual eigenfunctions of type ρ_u "exist" contradicts G3, which gives M_{1/2}(ρ_u) = 0. State that corollary.
- G3 Step 3: state that all S-transformed exponents E are integers (r²t | 144u²), so Π₀ is a projector.
- G3 Step 4: say the slash is by det-1 (or square-determinant) matrices, and treat constant terms separately.
- G2: state explicitly which pair, (ρ_u, 1/2) or (ρ̄_u, −1/2), is fed to Lemma 5.5 so that m > 0 > n, and the conjugation identity used.
- Cite Zwegers, Res. Math. Sci. 6 (2019) 16, Thm 4 directly; it is in the user's library.
- Prop. B1: frame it as extending Bringmann's odd-c theorem, not as correcting it. The B-sign is numerical only; the D-sign is proved by Lemma W.
- AA's own remark (bottom eigenvalue "iff holomorphic cusp form") should read "holomorphic modular form" in weight 1/2. Irrelevant here.
- Theorem B remains a sketch. The O(n^ε) version for even u has an open PV Mordell lemma, as the author says.

## 9. Files (all in `referee/`)

| file | output | content |
|---|---|---|
| `ref_lib.py` | (library) | Dedekind sums (exact), η multiplier ψ (checked against η numerically), exact rank counts (flint; brute-force checked n ≤ 22), A(l/u;n), and T_k(n) coded from RESULTS §2.1 (float and mpmath). |
| `ref_vvmf.py` | (library) | Zwegers ϑ, S (=R), A₃, Â₃; Φ; f_x; Eulerian R(ζ;q); Φ⁻; the monomial ρ_u (exact). |
| `r1_g1.py` | `r1_g1_output.txt` | Item 1: Zwegers Thm 4; Lemma 1.2 against the Eulerian R; exact ρ_u algebra, level and exponent class; the transformation law at cusps for u = 8, 9, 12, 15; harmonicity. 17 s. |
| `r2_theoremC.py` | `r2_theoremC_output.md` | Item 5: Theorem C scans (u = 8, 9, 10, 12, 15, n ≤ 200, K ≤ 2000; u = 46, 95; large n). 153 s on 10 processes. |
| `r3_lemmaW_B1.py` | `r3_lemmaW_B1_output.txt` | Item 4: Lemma W (D) and (B) exact; Weil-size of shifted Andrews–Lehner sums; Prop. B1 with and without corrections. 32 s. |
| `r4_thmA_G3.py` | `r4_thmA_G3_output.txt` | Items 3 and 6: Theorem A at 15 new cusps; Shimura inversion; G3 valuation and integrality enumeration. 17 s. |
| `dl/` | — | Copies of the sources: Bringmann 2018 (arXiv v1), Bringmann 2009, Zwegers 2019, Shimura 1973, Bruinier–Funke, with text extractions. |

Run each with `.venv/bin/python <script>` from `referee/`.
