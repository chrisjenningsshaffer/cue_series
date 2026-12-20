# Referee report: `c615/RESULTS.md` and `small/RESULTS.md` §2–§4

*Note (on committing): local copies of papers (`refs/`, `lit_dl/`, `cites/`), and the referee's own scripts and outputs, are not in the repository. Paths below that point to them are kept as a record of where each check was made.*

Referee run of 2026-12-19. I wrote all the code here independently and import nothing from the authors' scripts. I modified no existing file.

## Verdict table

| # | claim | verdict |
|---|---|---|
| 1 | 6.15(iii) sign: Merca prints "nonpositive"; Ballantine–Feigon (BF) quote "non-negative" | **Confirmed** from the PDFs. Minor: the page reference is imprecise, and BF's journal version is unchecked. |
| 2 | Theorem A (c615): 6.15(iii) for all 1 ≤ S < R, k ≥ 1, via the two-variable form of Wu §3 | **Correct.** I checked every step by hand and by machine. No hidden use of distinctness. The specialisation works for every 1 ≤ S < R, including S = R/2, gcd > 1 and the Laurent case. Novelty relative to Wu is modest (see 7). |
| 3 | Theorem B (c615): the exact zero pattern for k ≥ 2 | **Correct.** The proof is complete. It matches exact data in 2610 cases with no mismatch. |
| 4 | Ding–Sun Conj. 7.1 from Mao's Theorem 1.3, both readings, k ≥ 4 not needed | **Correct** (ineffective N). Mao's theorem applies for all 1 ≤ S < R with gcd 1, so the S ↔ R−S step is legitimate. Minor: Mao's error term is quoted from his statement rather than his proof. |
| 5 | D′ ⪯ 0 for all 1 ≤ S < R (small §3, the two-variable form of Wu §4 and Lemma 2.3) | **Correct.** Wording fix needed: for S ≥ R/2 this extends Merca's 2022 conjecture, which is stated only for S < R/2. It does not prove part of that conjecture. |
| 6 | Independent exact numerics | **All claimed statements reproduced.** No discrepancy anywhere. |
| 7 | Novelty | No competing proof found for 6.15(iii) with S ≥ R/2, for D′ with S ≥ R/2, or for Ding–Sun 7.1. **Error in small §1:** Wu's Zenodo record 10.5281/zenodo.24152756 (12 Nov 2026) claims Zhou's unimodality conjecture (U) for k ≥ 2, d ≥ 4. |
| §4 | Discriminant obstruction (small §4.4) | **Not valid as stated.** It is a heuristic and overstates what it rules out (details in §8). |

**Overall verdict.** The mathematics of the main claims is sound:
- Theorem A, Theorem B, the Ding–Sun corollary and Theorem 3.1 (D′) are all correct.
- My own hand derivations and independent exact computations confirm them.
- The computations include exact two-variable reassembly of both positive expansions, with negative controls.

Three fixes are needed before these write-ups can be relied on:
- small §1's claim that (U) is open is wrong;
- small §4.4's "no 2-dimensional bijection can work" is not a proof;
- c615 says Wu's (3.4) has a typo. It does not; the "typo" comes from the text extraction.

Several framing points should also be corrected. The most important is that the extension S ≥ R/2 is a short observation on Wu's argument. Wu's restriction 2S < R was never essential, even in q. So the write-ups should credit Wu with the method and present the extension as a remark, not as an independent advance.

---

## 1. The 6.15(iii) sign question

**Merca.** The rendered page is `img/m9a.png`. It is PDF page 9 of `refs/merca_expmath.pdf`. That PDF is the 2019 online-first version (doi:10.1080/10586458.2018.1542642), with a cover sheet as page 1, and the running head is "8 M. MERCA". The text reads:

> Conjecture 6.15. For 1 ≤ S < R and k ≥ 1, 1. T₋(q,k,S,R) has non-positive coefficients; 2. T₊(q,k,S,R) has non-negative coefficients; 3. T₋(q,k,S,R)+T₊(q,k,S,R) has nonpositive coefficients.

The display just above it is T₋+T₊ = P − (Σ_{|n|<k} …)/B. This is consistent with (iii) "⪯ 0", and with the later Merca-2022 form D ⪰ 0.

**BF.** In arXiv:2401.04019v1, p. 18, §7 (`img/bf18a.png`), BF define T_± exactly as Merca does. They then write "each of T₊, −T₋, and T₋+T₊ has non-negative coefficients". This is a sign slip in their transcription of (iii). Their Theorem 7.1 proves only (i) and (ii).

**The counterexample.** For R=5, S=1, k=1 I get T₋+T₊ = −q³−q⁴−q⁵−q⁶−q⁷−q⁹−… (`ref_qseries.out`). This refutes only the misquotation.

**Minor issues.**
- c615 cites "Exp. Math. 30 (2021) 364–371, p. 8". The file is the online-first version, where the page is article p. 8 (PDF p. 9). In the issue pagination it would be p. 371. State which version was read.
- c615 attributes the misquote to "arXiv:2401.04019 v1; Discrete Math. 348 (2025) 114319". Only v1 was read, by the authors or by me. Say "arXiv v1; journal version not checked".

## 2. Theorem A (c615)

I re-derived each step by hand in the variables z = x, Q = xu.

**Ramanujan's identity G(a) = Σ a^{3m}Q^{m(3m−1)/2}(1−aQ^m).**
- I checked recurrences (2.5) and (2.6) by hand. g₀ + H₁ = (1−a²)/(1+a) = 1−a.
- The identity holds in ℤ[[a,Q]], since g_m has a-order 2m.
- Substituting monomials of positive total degree into ℤ[[x,u]] is a continuous homomorphism. a₋ = x^K u^{K+1} and Q = xu qualify for every K ≥ 0.
- Machine checks (`ref_identities.out`): the recurrences for m ≤ 8 symbolically, and the identity itself in ℤ[[a,Q]] to bidegree 40. The same for the F identity used in §5.

**Tail identity.**
- With r = K+1+m: a_r − a_{K+1} = m(3m−1)/2 + 3m(K+1). The a₋ series gives Q^{a_r}z^{1−3r} − Q^{b_r}z^{−3r}, and the a₊ series gives −Q^{a_r}z^{3r} + Q^{b_r}z^{3r+1}. Together these are −A_r − A_{−r}.
- Also T₋+T₊ = Σ_{|n|≥k}(A_n+A_{−n})/B, so G_k = −(T₋+T₊).
- Checked exactly in (z,Q) for K ≤ 11 to Q-degree 400.

**Pairing.**
- g_{2j}+g_{2j+1} = a^{4j}Q^{j(2j−1)}(1+aQ^{2j+1}−a²Q^{2j})/(−a;Q)_{2j+2}.
- With a = a₋: U = a₋Q^{2j+1}, X = a₋²Q^{2j} = ξ_j², and the a₊ side carries z^{8j+6K+5}.
- Checked symbolically for j ≤ 4. The full Δ_j form is checked for K ≤ 2, j ≤ 2.

**Subset expansion (Lemma 2.2).**
- Subset I contributes y_I[(1−z^C) + U(1−z^{C+2}) − X(1−z^{C+4})], with C = L−2|I| ≥ 4j+6K+1 ≥ 1.
- Checked symbolically for M ≤ 4, with z^L an independent symbol, so the check holds for every L.

**Split into positive pieces.**
- (3.8) holds for X = Uv and C ≥ 2.
- (3.10) and (3.12) hold for U = Xz and C ≥ 2.
- The k=1, j=0 formula (3.17) holds, with J₃ and J₅ split as in (3.12).
- All are checked symbolically with Z = z^C independent, i.e. for all C.
- I verified by hand that 1−Y and 1−X are literal factors of p_j (index i = j).
- 1−v = 1−Q^K/z is the level-K factor of (Q/z;Q)_∞. It is distinct, as an indexed factor, from the levels K+1 … K+2j+2 that make up d_j.

**Two variables and distinctness.**
- Every denominator factor is 1 − x^α u^β with α, β ≥ 0 and α+β > 0: ξ_i, z²ξ_i, X, Y, b, bz⁴, v (K ≥ 1), and the factors of B.
- B is the product over the index set {(z,ℓ): ℓ ≥ 0} ∪ {(1/z,ℓ): ℓ ≥ 1}, and d_j, e_j are products over index subsets. So B/d_j is the product over the complementary indices, whatever the values.
- No distinctness in q is used, and in fact none is needed even in q. Coinciding values of factors are harmless, because the sub-product is taken over indices. c615's remark that coinciding factors at S = R/2 are "why Wu needed 2S < R" is therefore misleading (minor).
- In q, Wu's 2S < R is really used only to keep exponents non-negative, and the only possibly negative one is the outer monomial m₁ = q^{R−2S}.
- Hence Wu's own q-argument already extends to all S < R up to a Laurent shift. The two-variable formulation is a clean way to say this.

**Specialisation.** All series live in x^{−1}ℤ[[x,u]], since the x-exponents of the A_n are ≥ −1. The map x ↦ q^S, u ↦ q^{R−S} is a well-defined continuous ring homomorphism to q^{−S}ℤ[[q]]: each q^n has finitely many preimages, because S ≥ 1 and R−S ≥ 1. It sends ℤ_{≥0}-combinations to ℤ_{≥0}-combinations. This covers S = R/2 (where x = u), gcd(R,S) > 1, and the Laurent case k = 1, S > R/2.

**Assembly.** The j-th prefactor is x^{4jK+j(2j−1)}u^{4j(K+1)+j(2j−1)}. It has non-negative exponents and u-degree → ∞, so the sum is locally finite.

**Independent end-to-end check** (`ref_twovar.out`, Part 2):
- I rebuilt the whole positive expansion piece by piece as exact bivariate series, for k = 1..8, on the box a, b ≤ 120.
- Each numerator is asserted non-negative, each denominator monomial admissible, and each removed factor a distinct indexed factor of B whose value matches its index.
- The sum equals G_k/m_k computed from the definition, exactly.
- A planted bug makes the comparison fail (`ref_mutation.out`).

**Verdict:** correct.

**Minor issue.** c615 §3 item 4 says Wu's (3.4) has the typo "X = x_{2j}". The PDF (`img/wu7.png`) shows X = Q^{2(k+j+1)}/z² = x_j², which is correct. The "typo" is an artifact of pdftotext rendering x_j² as "x2j". Remove the claim.

## 3. Theorem B (c615), zero pattern for k ≥ 2

**Symmetric form.** Dividing the numerator by 1−x gives H_k = Σ_{n≥k}(Q^{a_n}[3n−1] − Q^{b_n}[3n]) and G_k = H_k/(Qx,Q/x;Q)_∞. Checked to Q⁷⁰ for k ≤ 8 (`ref_symmetric.out`), together with the symmetric quintuple identity.

**Upper support.**
- Every monomial x^tQ^N of 1/(Qx,Q/x;Q)_∞ has t ≤ N. The coefficient is exactly 1 on t = N.
- Over the terms of H_k, max(e−c) = 3k−1−a_k. For k ≥ 2 it is attained only by +Q^{a_k}x^{3k−1}, because 3n−1−a_n is strictly decreasing for n ≥ 2 and 3k−b_k is smaller by k−1.
- Converting to (a,b) relative to m_k gives: zero for a > 6k−2+2b, coefficient 1 on a = 6k−2+2b, and by symmetry coefficient 1 on a = 0. I verified the arithmetic.

**Lower bound.**
- Take the piece j=0, I=∅: m_k[6k−1]/((B/d₀)(p₀/(1−Y))). Here the explicit 1/(1−v) cancels the 1−v in e₀.
- B/d₀ omits only the levels K+1, K+2 ≥ 2 and 1−z. So it contains 1−u and 1−x²u.
- The support of [6k−1]/((1−u)(1−x²u)) is exactly {0 ≤ a ≤ 6k−2+2b}.

**Specialisation and eventual positivity.**
- The coefficient of q^{D_k+m} is positive iff m ∈ P_k, where D_k = (3k−1)(kR−2S)/2.
- Eventual positivity for gcd(R,S) = 1: gcd(R+S, R−S) divides 2, and the shift by S fixes the parity when both are odd.

**Numerics.**
- Two variables (`ref_twovar.out`, Part 1): the support and both edges with coefficient 1 hold exactly on the box a, b ≤ 120 for k = 2..8. The k=1 zero set equals Z₁ on the same box.
- q-series (`ref_qseries.out`, Part 2): all R ≤ 30, S < R, k ≤ 6, exponents ≤ 3000, 2610 cases. No mismatch with Theorem B or with the Z₁ rule. The quoted examples (5,1,1), (7,3,2), (13,1,2), (20,1,2) are reproduced.

**Verdict:** correct. The k = 1 rule is correctly labelled as partly proved and partly checked.

## 4. Ding–Sun Conjecture 7.1

**Statement.** The rendered page is `img/ds42b.png`, together with the text of p. 42.
- (7.2) is (−1)^{k−1}(Σ_{j=−k+1}^{k} − Σ_{j=−ℓ+1}^{ℓ})(−1)^j q^{Rj(j+1)/2+Sj}/(q^S,q^{R−S},q^R;q^R)_∞, for k > ℓ ≥ 1 and k ≥ 4.
- Reading (A) (literal) is the same as N_k(R+S) − N_ℓ(R+S). Reading (C) (exponent Rj(j−1)/2+Sj) is the same as N_k(S) − N_ℓ(S), and N_k(S) is exactly the Andrews–Merca/Guo–Zeng numerator, i.e. Ding–Sun's Conj. 1.1 numerator.
- Machine-checked for R ≤ 7, ℓ < k ≤ 6 (`ref_dingsun.out`). Reading (C) is the natural one.

**Mao's Theorem 1.3.**
- It is stated for "arbitrary fixed positive integers k, 1 ≤ S < R, (R,S)=1", not only S < R/2.
- His proof of (1.4) uses G_{2R,c,d} with c = (2k+1)R ± 2S and (2k+3)R ± 2S, and d = T_i. These are positive for every S < R when k ≥ 1.
- So applying (1.4) with S replaced by R−S is legitimate. Uniformity is needed only for fixed (R,S,k), which is what is used.

**Reduction.**
- The lemma p(N) − p(N−h) = hΦ(N)(1+o(1)) follows by telescoping in steps S and R−S, which is valid since gcd(S, R−S) = 1. Each step error is o(Φ(N)), Φ(N−c)/Φ(N) → 1, and boundedly many steps are used. Negative h is fine too.
- Then [q^N]P/full = −P′(1)Φ(N) + o(Φ) for any Laurent polynomial P with P(1) = 0.

**First moments.**
- The range [−k, k−1] is invariant under j ↦ −1−j. This kills Σ(−1)^j j(j+1)/2, and Σ(−1)^j j = −k(−1)^k.
- So P′(1) = −σ(k−ℓ) for k ≡ ℓ (mod 2) and −σ(k+ℓ) otherwise. This is verified by hand and by machine.
- The leading term σ(k−ℓ)Φ is positive. **Correct.**

**"k ≥ 4 unnecessary".**
- With k−ℓ even and k > ℓ ≥ 1, the only case excluded by k ≥ 4 is (k,ℓ) = (3,1), and the proof covers it.
- Exact last negative coefficients (my computation, to n = 40000) match the authors' table exactly:

| (R,S,k,ℓ) | (C) | (A) |
|---|---|---|
| (3,1,3,1) | 193 | 132 |
| (3,1,4,2) | 1100 | 957 |
| (5,2,4,2) | 1827 | 1568 |
| (5,1,5,3) | 6041 | 5681 |

- Further cases with no prior data: (5,3,3,1) gives 308/167, and (6,2,3,1) gives 386/264, i.e. twice the (3,1,3,1) values, as the gcd reduction predicts.
- k−ℓ odd: no negative coefficient in 270 (case, reading) pairs, R ≤ 6, n ≤ 800.
- Ratios to the predicted main term rise towards 1. For example, (3,1,4,2) gives 0.23 → 0.55 → 0.75 at n = 2500, 10⁴, 4·10⁴. Mao's (1.4) ratio with S > R/2, e.g. (5,3,1), gives 0.942 → 0.970 → 0.985.

**Minor issues.**
- Error term. Mao's displayed (1.4) error is O(N^{−2}e^{…}), i.e. relative O(N^{−1/2}). The last display of his proof gives O(N^{−7/4}e^{…}), i.e. relative O(N^{−1/4}). The argument only needs relative o(1), so it is unaffected. Write "(1 + o(1))" or note the discrepancy. Numerically, 1 − ratio halves as N quadruples, which is consistent with N^{−1/2}.
- Reading (A) contains the term q^{−S}. For ℓ = 1 and k odd it has coefficient −1. This is harmless for "n ≥ N", but worth one sentence.

## 5. D′ ⪯ 0 for all 1 ≤ S < R (small §3)

Re-derived by hand:
- A_r + A_{−r−1} = Q^{b_r}z^{−3r}[(1−Q^{2r+1}/z²) − z^{6r+1}(1−Q^{2r+1}z²)].
- The F identity gives T_k = Q^{b_k}z^{−3k}{F(Q^k/z) − z^{6k+1}F(Q^kz)}, with prefactor m′_k = x^{k(3k−5)/2}u^{k(3k+1)/2}. Checked exactly for k ≤ 11 to Q-degree 400.
- Pairing with ratio −uv/(1+u) gives (4.5)–(4.6). Checked symbolically.
- Combining I with I ∪ {2j} gives (4.9). Checked symbolically for all C.
- **Lemma 2.3:** I re-derived (2.16)–(2.22), including the edge cases a = 0 and a = 1 of (2.18), and C ≥ 4 for (2.19) and (2.20).
  - Machine check (`ref_twovar.out` Part 5): the formulas (2.21)–(2.22) equal the series of K_C exactly, and are ≥ 0, for 4 ≤ C ≤ 20 with u, v degrees ≤ 14.
  - K₃ has negative coefficients, so C ≥ 4 is sharp. In the proof C ≥ 7.
- **e_j/B:** e_j consists of the level-k factors 1−Q^k/z and 1−Q^kz (k ≥ 1, so the latter is not the level-0 factor 1−z), plus 1−z and the levels k+1 … k+2j+1. These are distinct indices with admissible monomials.
- **Prefactor:** x^{2j²+(4k−3)j}u^{j(2j+1)+4kj}, with non-negative exponents and locally finite sum. The constant term of −D′/m′_k is 1.
- **QPI with S ≥ R/2:** P = (1−u/x)·(power series), so both sides lie in x^{−1}ℤ[[x,u]] and the identity specialises.
- **Independent reassembly** (`ref_twovar.out` Part 4): uses K_C built from the explicit formulas (2.21)–(2.22), not from the rational function. It equals −D′_k/m′_k from the definition, exactly, for k = 1..8 on the box 120². A planted bug makes it fail.

**Verdict:** correct.

**Required wording fix.** Merca's 2022 conjecture is stated only for 1 ≤ S < R/2. small/RESULTS says "newly proved for R/2 ≤ S < R" and "both halves of Merca 2022 now hold for all 1 ≤ S < R". The correct wording is: "the inequalities of Merca 2022 extend to all 1 ≤ S < R". For S ≥ R/2 they are not part of the conjecture. (By contrast, 6.15(iii) is stated by Merca for all S < R, so Theorem A does settle a stated conjecture.)

## 6. Independent exact numerics

All computations are exact integer arithmetic.

| check | range | result |
|---|---|---|
| T₊ ⪰ 0, T₋ ⪯ 0, T₋+T₊ ⪯ 0; lowest term −q^{D_k}; BF quotation fails | 2 ≤ R ≤ 20, all S < R, k ≤ 8, exponents ≤ 5000 (1520 cases, 5.5·10⁶ nonzero coefficients) | no sign failure; BF fails in 1520/1520 |
| D_{R,S,k−1} ⪰ 0 and D′_{R,S,k} ⪯ 0, with P computed as a product (not via the QPI); D_{R,S,k−1} = −(T₋+T₊)(k) | same range | all hold; identity exact |
| Theorem B / Z₁ zero pattern in q | R ≤ 30, all S < R, k ≤ 6, exponents ≤ 3000 (2610 cases) | 0 mismatches |
| two-variable positivity, support, edges, Z₁ | box 120², k ≤ 8 | all hold |
| reassembled positive expansions (Wu §3 and §4 in two variables) | box 120², k ≤ 8 | exact equality; negative controls fail as they should |
| every identity in the proofs | symbolic, for all C or L where relevant | all OK |
| Ding–Sun, both readings; Mao (1.4) incl. S > R/2 | n ≤ 40000 | as in §4 |
| symmetric form, symmetric QPI, unimodality spot-check | Q ≤ 70, k ≤ 8 | all hold; no unimodality failure |

## 7. Novelty

**Searches run.**
- arXiv API: truncated ∧ quintuple; Merca ∧ truncated; quintuple ∧ Merca; "Jacobi triple product" ∧ truncated; title "quintuple"; the authors Mao, Ding, Zhou (N. H.), Xia, Wu (H.), sorted by date.
- Zenodo API: "quintuple product", title truncated ∧ theta, title Jacobi ∧ tails, creator "Wu, Haoyuan", and others.
- Semantic Scholar citations of 2411.13818, 2408.09467, 2401.04019 and Merca 2022.
- Web search.

**2026 papers found.**

| author(s) | paper | relevance |
|---|---|---|
| Ding–Sun | arXiv:2606.27507 | JTP tails (Merca Conj. 1.2, i.e. 4.3); its literature review calls it open in general; no Conj. 7.1 |
| Zhou | arXiv:2607.10968 | Jacobi tails, d = ∞ |
| Mao | arXiv:2606.21870, 2610.16024 | unrelated |
| Xia | arXiv:2607.07145, 2609.x, 2612.16050 | unrelated |
| Xia | JNT 281 (2026) | other truncations |
| Saikia–Sarma | arXiv:2609.25739 | pentagonal series only (no "quintuple" in the text) |
| Chen–Deng–He–Huang | arXiv:2606.24243 | bilateral JTP |

**Wu's Zenodo records (Oct–Nov 2026).**
- 23828967: the quintuple proof for S < R/2.
- 23889398: Zhou's positivity (P).
- 24149717: sparse denominators.
- 24153570: unimodality of the quintuple-product finite-denominator tails.
- **24152756, "Unimodality and coefficientwise inequalities for Jacobi tails with finite denominators"** (12 Nov 2026). Its abstract: "We prove the unimodality assertion in Zhou's conjecture … for truncation orders at least two and denominator lengths at least four." This is exactly (U) for k > 1, d > 3.

**Conclusions.**
- No other proof was found of: 6.15(iii) for S ≥ R/2; the D′ (or D) inequalities for S ≥ R/2; Ding–Sun Conj. 7.1. None of these works notes BF's sign slip.
- **Theorem A / Theorem 3.1:** new as stated. The content beyond Wu is that his restriction 2S < R is inessential, and that is close to immediate from his argument. Present it as a remark on Wu's (unrefereed) proof, crediting Wu with the method.
- **Theorem B:** genuinely additional.
- **Ding–Sun 7.1:** a short corollary of Mao 2024/25, which Ding–Sun do not cite (they cite only Mao 2015). Fair to report, with modest weight.
- **Error in small §1.3 and the status table:** "(U) is open. I found no paper on it." This is wrong: see Zenodo 24152756 (unrefereed). small §1.3 lists Wu's 24149717 and 24153570 but misses this record.

## 8. small §4 (Weierstraß), brief check

I checked the cleared form of Thm 14, f(−q²,−q³)[ψ(q²) − qψ(q¹⁰)] = f(−q,−q⁴)f(q⁴,q⁶), to q¹⁵⁰⁰. The three completed-square forms (10m−1)²+10(2n+1)², (10m−1)²+50(2n+1)² and (10m−3)²+2(10n−1)² are correct (`ref_weierstrass.out`).

The conclusion "A linear lattice bijection preserves the discriminant, so none exists between the two sides" is not a valid obstruction, for four reasons:
1. **Wrong invariant.** The invariant relevant to affine maps on a positive-density piece is the rational equivalence class, i.e. the discriminant modulo squares. −200/−8 = 25 is a square: x²+50y² = x²+2(5y)², so one form embeds isometrically in the other. Only the −40 form is separated from the other two.
2. **Each side is itself signed.** f(−q²,−q³) and f(−q,−q⁴) carry (−1)^m. A sign-reversing involution can cancel within a single form class, leaving density-zero remainders. The positive-density argument then gives nothing.
3. **Only one kind of map is excluded.** At best the argument rules out a single global linear isometry. It says nothing about piecewise-affine maps combined with internal cancellation, or about nonlinear bijections, which are standard in combinatorial proofs.
4. **"Bijection" is undefined.** It is not specified what a "2-dimensional bijection" between a signed difference of two sets and a third set is.

Downgrade §4.4's sentence "Why no 2-dimensional bijection can work" to a heuristic, or prove a precise statement, e.g. "no finite piecewise-affine weight-preserving bijection without internal cancellation". The rest of §4 (Lemma A and the lattice proof of (W)) is classical, and the write-up says so. Its "partial" label is appropriate.

## 9. Required fixes

**Errors**
1. small §1.3 and the status table row 1: (U) is not open in the literature. Cite Wu, Zenodo 10.5281/zenodo.24152756 (12 Nov 2026, unrefereed), which claims (U) for k ≥ 2, d ≥ 4.
2. small §4.4: the discriminant argument is not a proof (see §8). It needs rewording, or a precise statement and proof.
3. c615 §3 item 4: Wu's (3.4) has no typo. It reads X = x_j², and "x_{2j}" is a text-extraction artifact.

**Minor issues**
1. small §3 and the status table: say that for S ≥ R/2 this *extends* Merca 2022's inequalities, whose conjecture covers only S < R/2.
2. c615 §5.2 and small §3.3 step 5: coinciding factors in q are harmless, because sub-products are taken over indices. Wu's 2S < R is essential only for exponent positivity, so the extension follows from Wu's own q-argument up to a Laurent shift. Re-frame the novelty and credit Wu accordingly.
3. c615 §1: the page reference. The PDF is the 2019 online-first version, article p. 8 = PDF p. 9 (p. 371 in the issue pagination).
4. c615 §1: BF's journal version (Discrete Math. 348 (2025)) was not checked. Cite the arXiv v1 wording only.
5. small §2.3: quote Mao's error as relative o(1), or note that his proof displays O(N^{−7/4}e^{…}) while his statement says O(N^{−2}e^{…}). Also mention the q^{−S} term of reading (A).
6. c615's He–Liu and Xia entries are [A/S]-level. I did not verify them further.

## 10. Files (all in ``)

| script | output | content | run |
|---|---|---|---|
| `ref_qseries.py 20 8 5000 30 6 3000` | `ref_qseries.out` | q-series from the definitions: Theorem A signs, BF misquote, D ⪰ 0 and D′ ⪯ 0 with P as a product, Theorem B and Z₁ zero patterns | 108 s |
| `ref_identities.py` | `ref_identities.out` | every identity of both proofs (Lemma 1 G/F, tails, pairing, Lemma 2.2, (3.8), (3.10), (3.12), (3.17), (4.9), (2.18)–(2.20)) | 80 s |
| `ref_twovar.py 120 8` | `ref_twovar.out` | two-variable positivity and support; exact reassembly of the Wu §3 and §4 expansions; Lemma 2.3 in three variables | 90 s |
| `ref_mutation.sh` | `ref_mutation.out` | negative controls for the two reassemblies | 1 s |
| `ref_symmetric.py 70 8` | `ref_symmetric.out` | symmetric form G_k = H_k/(Qx,Q/x;Q), symmetric QPI, unimodality spot-check | <1 s |
| `ref_dingsun.py 800 40000` | `ref_dingsun.out` | Ding–Sun (7.2), both readings; P′(1); thresholds; asymptotic ratios; Mao (1.4) incl. S > R/2 | 11 s |
| `ref_weierstrass.py 1500` | `ref_weierstrass.out` | cleared Thm 14, completed squares, rational classes | <1 s |
| `img/` | — | renders: Merca p. 9 (`m9a.png`), BF p. 18 (`bf18a.png`), Ding–Sun p. 42 (`ds42b.png`), Wu (3.4) (`wu7.png`) | — |

Run from this folder with `../../../.venv/bin/python <script> <args>`.
