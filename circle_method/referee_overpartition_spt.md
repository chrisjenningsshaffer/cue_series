# Referee report: `overpartition_spt.md`

*Note (on committing): the referee's own scripts and their `*_output.txt` files were kept out of the repository. Only the report is committed here.*

Refereed 2026-12-19. All code in this folder is my own and does not import the author's scripts. Run everything from the repo root with `.venv/bin/python`.

## Verdict

| item | verdict |
|---|---|
| Normalization (Jennings-Shaffer's papers count only a non-overlined smallest part; BLO/ABL values are twice ours) | **correct** |
| 1. Theorem 1, recomputed independently | **correct**: exact for all 1 ≤ n ≤ 1000 |
| 2. Proof of Theorem 1, and the cited identities | **correct, with one minor error**: a typo in a proof line |
| 2. spt̄₂ = p̄_o/4: proved? new? | **proved**; it seems never to have been *stated*, but it follows in two lines from BLO IMRN 2010 |
| 2. The answer to the 1402.5098 question | **correct for k = 1 only**; the question was asked for all k |
| 3. Lemma 4 | **correct** (checked numerically); the Gauss-sum step and Salié's evaluation are cited, not written out |
| 3. Theorems 2–3, numerically | **correct**: n up to 1000, truncation K up to 10⁷ |
| 3. G1 | **gap (standard)**. It is *not* literally the bound AA use; a short reduction is needed before it can be cited |
| 3. G2 | **gap (finite)**. The logic of the sketch is sound; its one missing input, Γ₀(2)-modularity of the completed f̄, I confirmed to 40 digits |
| 4a. Zapata Rolón δ_r | **real error** in arXiv v3; the published version is still unchecked |
| 4b. ABL ḡ(8τ) → ḡ(τ) | **real error**, confirmed in the published PDF; a harmless typo |
| 5. "No exact formulas published" | **correct in the strict sense**, but Theorem 1 is an assembly of published identities, and two of its four formulas are implicit in ABL |

**Overall.** Theorem 1 is correct and fully proved from published identities. Its novelty is modest, and the write-up mostly says so. Theorems 2–3 are numerically beyond doubt. They are proved modulo G1 and G2, and both are of the "routine but must be written" kind. Neither literature flag is a false alarm.

---

## 1. Independent recomputation (`ref_series.py` → `ref_series_output.txt`)

- **Definitions.** Brute-force enumeration of all overpartitions for n ≤ 18 gives three things:
  - The defining generating functions of spt̄, spt̄₁, spt̄₂ and M2spt (partitions without repeated odd parts, smallest part even) agree with the enumeration.
  - The BLO count (all overpartitions) is exactly 2× our count.
  - p̄_e − p̄_o agrees with an independent DP over the largest part (rank = largest part − number of parts).
- **Generating functions.** Values at n = 4: spt̄ = 13, spt̄₁ = 10, spt̄₂ = 3, p̄ = 14; also M2spt(4) = 3 and M2spt(7) = 3. These match 1311.3680, 1402.5098, ABL, and BLO's 26/20/6. The rank-parity DP equals R̄(−1;q) = Σ(−1;q)_n q^{n(n+1)/2}/(−q;q)_n² to q¹⁰⁰⁰.
- **Class numbers and r₃.** H(n) comes from my own reduced-form count, checked against a table. r₃ is by direct count.
- **Theorem 1.** Exact rational arithmetic, all 1 ≤ n ≤ 1000:
  - ε(n) = −ᾱ(n)/8;
  - spt̄₂ = p̄_o/4 = p̄/8 + ε;
  - the spt̄₁, spt̄ and M2spt formulas;
  - the case form (1.16) of BLO JNT / BL Cor. 1.2.

  **All true.**
- **Consistency with a published theorem.** Garvan–Jennings-Shaffer (1311.3680) prove a parity theorem: spt̄₂(n) is odd iff n is an even square or twice a square, with the analogous statements for spt̄₁ and spt̄. All three hold for n ≤ 1000. Via Theorem 1 this says p̄_o(n) ≡ 4 (mod 8) exactly on that set.
- **Asymptotics at n = 1000.** spt̄₂/(p̄/8) = 1.000000000000. spt̄/(√n p̄/π) = 1.023, and spt̄·8π√n/e^{π√n} = 1.012; both are approaching 1 with O(n^{−1/2}) corrections.

## 2. Proof of Theorem 1

**Cited identities.** I checked each against the source text.

- **BLO IMRN 2010, (4.2).** From (1.1) I derived N₂(1,0;q) = −2P̄U, where U = Σ_{n≥1}(−1)ⁿq^{n²+n}/(1−qⁿ)². So (4.2) says exactly Lemma 1, 2U + V = 1/4 − 4A(q²).
  - The Lambert sum on the right of (4.2) must therefore be read as Σ 2nq^{2n}/(1−q^{2n}). That reading is consistent with the E₂(2z)/6 in Theorem 4.1.
  - The other reading (2A(q²)) is false; I tested it.
- **BLO §5.** I likewise derived N₂(1,1/q;q²) = −2P̄U₂. With that, the ₆φ₅ step gives P̄A(q²) + N₂(1,1/q;q²) = N₂(1,0;q)/2. Combined with Lemma 1, this is Lemma 2. Both lemmas hold to q¹⁰⁰⁰.
- **BL (PNAS) Thm 1.1(i).** It reads f̄(−q) = −16𝓗(q) − Θ³/3, exactly as quoted. It gives ε(n) = −ᾱ/8 (verified).
- **ABL.** Prop. 4.1 (4M + f̄ = 0) together with (4.5) gives spt̄₁ = −ᾱ/8 + c(n)/8 − n p̄(n), in our normalization; c(n) are the coefficients of h̄. (1.16), (1.17) and (5.5) give (−1)ⁿM2spt(n) = H(8n−1) − (1/24)[p_do(−q)(E₂(q²) − E₂(q))]_n, verified to n = 1000.

**Minor error in the proof.** The spt̄ bullet states [P̄A]_n − 4[P̄A(q²)]_n = (n/2)p̄(n) − (1/8)p̄(n) − 3Σσ(k)p̄(n−2k). That is false. The correct identity has no −p̄/8 term, and it follows from qP̄′ = 2P̄(A − A(q²)) (verified). The boxed formula (n/2 + 1/4)p̄(n) is right, and is what the correct line gives.

**Is spt̄₂ = p̄_o/4 proved, and is it new?**
- **Proved:** yes. From BLO's two identities and the moment generating functions, spt̄₂ = P̄A(q²) − N₂(1,1/q;q²) = 2P̄A(q²) − N₂(1,0;q)/2 = (P̄ − f̄)/8. Only q-series identities are used.
- **Stated anywhere?** I could not find it: not in BLO JNT/IMRN, ABL, Jennings-Shaffer's 1311.3680/1402.5098/1404.1883/1406.5458, or a web search. So "I have not seen it stated" is fair. It should be presented as an immediate corollary of BLO IMRN Theorems 4.1/5.1 (their proofs), not as a new theorem.
- **Overstated corollary.** The corollary "p̄_o(n) ≡ 0 (mod 4)" is trivial without the theorem: f̄ = P̄(1 + 8Σ(−1)ⁿq^{n²+n}/(1+qⁿ)²) gives ᾱ ≡ p̄ (mod 8) at once.
- **Still worthwhile.** The bijective question remains a nice one.

**The 1402.5098 question.**
- **The passage.** It is in §1.2 of `papers/own/1402.5098/main.tex`, around line 632. It reads: "In [Mao2], Mao derived asymptotics for N̄2_{2k} (as well as N̄_{2k}), however we do not yet have asymptotics for M̄2_{2k}(n) nor M̄2_{2k}(n) − N̄2_{2k}(n)." So it was posed as open (in 2014), for every k.
- **The identity behind the answer.** 1402.5098 defines spt̄2 = μ̄2₂ − η̄2₂. Since μ̄2₂ = M̄2₂/2 and η̄2₂ = N̄2₂/2, we get M̄2₂ − N̄2₂ = 2 spt̄₂. So for k = 1, Theorem 1 gives M̄2₂ − N̄2₂ = p̄(n)/4 + O(n^{1/2+ε}). This is correct.
- **What else to say:**
  - The answer covers only k = 1. The write-up does say "for k = 1", and §6 excludes higher k.
  - The other half of the question is elementary for k = 1: M̄2₂ = nov − ov is quasimodular (BLO JNT Prop. 4.1). So both quantities in the question are settled for k = 1.
  - The k = 1 difference was already implicit in BLO 2010, as shown above.
  - I found no later paper answering it.

## 3. Theorems 2–3

**Lemma 4** (`ref_lemma4.py`, with my own Dedekind sums):
- The multiplier identity ω²_{h,k}/ω_{2h,k} = ε̄_k(h/k)e(16̄h̄/k) holds for all odd k < 120 (max error 9·10⁻¹⁴).
- K̄_k(n) = √k·S_n(k) holds for odd k < 80 and 0 ≤ n ≤ 2k (error 8·10⁻¹³).
- Zuckerman's formula, in both the derivative form and the Bessel form of RESULTS, reproduces p̄(n) for n = 1, 2, 3, 7, 20, 50.
- The Salié step is right as written: m = −n, second index 16̄ coprime to k, (16̄/k) = 1, then y = 2x. The first identity remains a cited Gauss-sum computation, verified only numerically (as RESULTS says).

**Theorem 2 and Theorem 3, sinh forms** (`ref_thm23.py`). I used my own CRT root sums, exact p̄, p_do and H(8n−1), and mpmath for the large terms.

Signed error at truncation K:

| n | Thm 2, K = 10⁴ | Thm 2, K = 10⁶ | Thm 2, K = 10⁷ | Thm 3, K = 10⁴ | Thm 3, K = 10⁶ | Thm 3, K = 10⁷ |
|---|---|---|---|---|---|---|
| 1 | 7.6e-4 | −1.6e-5 | −5.8e-5 | −1.5e-3 | −3.7e-6 | −1.5e-5 |
| 37 | −3.2e-3 | −1.9e-4 | −6.7e-5 | −8.4e-3 | 4.7e-4 | −7.3e-5 |
| 100 | −2.5e-3 | −5.4e-4 | | 7.3e-2 | 2.7e-3 | |
| 500 | −1.1e-2 | 9.7e-4 | | 0.46 | −1.4e-3 | |
| 1000 | 3.7e-2 | 2.3e-3 | 6.7e-4 | 0.63 | 4.3e-3 | −2.1e-3 |

- Values of spt̄₁(1000) and M2spt(1000) are of size 10⁴¹ and 10²⁸; the errors above are absolute.
- n = 2, 3, 5, 12 and 250 behave the same way (full list in `ref_thm23_output.txt`).
- The errors decay roughly like K^{−1/2}, as expected for root sums with O(√x) partial sums. In `ref_g1.py`, |Σ_{k≤x}S_n(k)|/√x ≤ 0.51 for x ≤ 2·10⁶ and n ∈ {1, 5, 37, 100}. The Zagier sums with 16 | c stay below 0.98.
- n = 1000 is outside the author's range.

**Other parts of Section 3.**
- **Lemma 5** (`ref_lemma5.py`): it holds for n = 1, 2, 3, 5, 10, 20, 50 with c ≤ 40000. It probably follows from Sills (2010), whose Rademacher-type formula for pod(n) = p_do(n) can be put in Salié form exactly as in Lemma 4.
- **Bessel forms and corollaries.** The Bessel forms of Theorems 2 and 3, and the spt̄ and spt̄₂ corollaries, follow algebraically from the sinh forms plus Zuckerman's formula and Lemma 5. I checked the constants by hand.

**G1 (cancellation in Σ S_n(k)).**
- **Needed:** for fixed n, Σ_{k≤x, k odd} S_n(k) ≪ x^{1−δ}, plus the analogue for the Zagier sums, to run AA §5's partial summation. Any power saving suffices.
- **Not literally AA's input.** AA's bound comes from their Prop. 7 (Goldfeld–Sarnak/Pribitkin). That proposition is stated for *single-cusp* (∞,∞) Kloosterman sums on a general Γ with a general multiplier.
- **Theorem 3.** The S_D(c) with 16 | c are (∞,∞) sums for Γ₀(16) in weight 3/2, because ḡ has its only pole at ∞. So Prop. 7 applies after the usual weight-3/2 → 1/2 duality. That needs a paragraph, not new mathematics.
- **Theorem 2.** The S_n(k) are (0,∞) sums for (Γ₀(2), ν). Citing them needs one of two things:
  - a cusp-pair version of Goldfeld–Sarnak (Proskurin, or Deshouillers–Iwaniec-type spectral bounds); or
  - an explicit identification of S_n(k) with Γ₀(4) plus-space Salié sums (Kohnen), followed by Duke 1988 or AA Prop. 7.

  The author admits "the rewriting is not done".
- **Residual-spectrum argument.** The pole at s = 3/4 from theta functions has a residue proportional to a theta coefficient at a negative index, which is 0 for n ≥ 1. This is right. It parallels AA Thm 3, where the main term appears only for −n pentagonal.
- **Small inaccuracies.** The exponent attributed to Duke ("x^{5/6+ε}") is quoted from memory and unverified; it is immaterial. "|S_n(k)| ≤ 2^{ω(k)+O(1)}" needs the O(1) to depend on n, through gcd(n,k).
- **Assessment:** a genuine but low-risk gap. Citing "Hooley; Duke; Goldfeld–Sarnak" is legitimate in spirit, but it is not yet a citation of a theorem that applies verbatim.

**G2 (identification).**
- **The sketch's logic is sound:**
  - In weight 3/2 the shadow ξF lies in weight 1/2. The Petersson norm of a weight-1/2 theta series converges, since |θ|²y^{1/2−2} ~ y^{−3/2} at the cusps. So ‖ξF‖² = {ξF, F} is valid even for a non-cuspidal shadow.
  - Cusp 0 of Γ₀(2) is irregular for ν: P̄|S = 2^{−1/2}q^{−1/16}(series in q^{1/2}), so no n = 0 term occurs.
  - So only the constant term at ∞ matters: 1 − 1 − 0 = 0. Then ξF = 0 and F/P̄ ∈ S₂(Γ₀(2)) = 0.
- **Missing input.** The one ingredient not supplied is that f̂ = f̄ − 4N_H is modular for **all of Γ₀(2)** with multiplier ν. BL proved only Γ₀(16).
- **My numerical check** (`ref_g2.py`). Γ₀(2) is generated by T, (1 0; 2 1) and −I. At four random points I computed f̂((1 0; 2 1)τ)/(ν(2τ+1)^{3/2}f̂(τ)), with N_H in closed form (checked against quadrature to 10⁻²³). The ratio is 1 to 40 digits, while the holomorphic part f̄ alone fails badly. So G2's content is true.
- **Route to a proof.** By BL Thm 1.1(i), completed, f̂(τ) = −16𝓗̂(τ+½) − Θ(τ+½)³/3. Conjugating (1 0; 2 1) by τ ↦ τ+½ gives τ ↦ 1 − 1/(4τ). So the needed statement is the behaviour of Zagier's 𝓗̂ (and Θ³) under the Fricke involution W₄, which is classical (plus-space theory). G2 is therefore a finite, classical computation, as claimed.
- **Also only implicit.** The two absolute constants in (*) and (**) were fixed numerically rather than computed from the Poincaré-series normalization. This is routine, and the numerics pin them unambiguously.

## 4. Flagged literature errors

**(a) Zapata Rolón, arXiv:1402.0398v3, Thm 1.3(ii).** This is a real error, at least in the arXiv version. Script: `ref_zapata.py`.
- **Setup.** His M̄ is the first residual crank and N̄ the Dyson rank, the same as BLO and 1402.5098. For even r, M̄_r^+ = M̄_r/2 (his Remark).
- **Moments.** I derived the moment generating functions from the bilateral rank and crank forms. They satisfy M̄₂ − N̄₂ = 2spt̄ exactly for n ≤ 1000, so M̄₂^+ − N̄₂^+ = spt̄ in our normalization.
- **Constants.** Least-squares extrapolation in n^{−1/2}, over n ≤ 2000, gives:

| r | true δ_r (extrapolated) | ZR's δ_r | ZR / true |
|---|---|---|---|
| 2 | 0.0397887 = 1/(8π), proved by Theorem 1 | 0.190546 = (1+log 2)/(2√2π) | 4.79 |
| 4 | 0.318310, which matches 1/π to 6 digits | 1.39375 | 4.38 |
| 6 | 4.45634, which matches 14/π to 6 digits | 19.0736 | 4.28 |

- **Not a normalization issue.** The ratio is not constant in r, and his part (i) constants γ_r agree with the data (r = 2, 4, 6), so the formula for δ_r is wrong.
- **Published version unchecked.** It is Ann. Comb. 20 (2016) 177–191, doi:10.1007/s00026-015-0296-3. It is not in the local article collection, and Springer is paywalled. As RESULTS says, check it before reporting an erratum.

**(b) ABL, Adv. Math. 228 (2011), last display on p. 644.** The published PDF (`img/abl-16.png`, rendered from the published PDF in `refs/`) prints M2 − S2 = (1/16)(ḡ(8τ) + qR′). Here ḡ(τ) := E(8τ)η(8τ)/η²(16τ) = q⁻¹ + O(q⁷) already lives on exponents 8n−1. So ḡ(8τ), supported on q^{8m}, cannot be right.
- **Algebraically:** (1/16)(ḡ(τ) + qR′) = (1/24)(η(8τ)/η²(16τ))(E₂(16τ) − E₂(8τ)) = M2 − S2.
- **Coefficientwise:** verified for n ≤ 1000.
- **Severity:** a typo; their argument uses ḡ(τ) and is unaffected.

## 5. Literature claim

I searched the collection (BLO ×2, ABL, BL, ACKO, Zapata Rolón, Andersen's Hecke-type paper, AA, GJS, Jennings-Shaffer's papers) and the web. I found no exact or Rademacher-type formula for spt̄, spt̄₁, spt̄₂ or M2spt. The claim stands, with these qualifications, which the write-up mostly acknowledges:
- The class-number closed forms for spt̄₁ and M2spt are immediate from ABL (Prop. 4.1, (4.5), (5.5)) together with BL.
- spt̄₂ = (P̄ − f̄)/8 is immediate from BLO 2010.
- Zuckerman (1939) and Sills (2010) supply the Rademacher series for p̄ and p_do.
- So Theorem 1's "exact formulas" are a modest assembly. Theorems 2–3, the Ahlgren–Andersen-type I-Bessel/Salié formulas, appear to be genuinely new, and are conditional on G1 and G2.

## Files

| file | content |
|---|---|
| `ref_series.py`, `ref_series_output.txt`, `ref_data.json` | brute force, generating functions, class numbers, Theorem 1, Lemmas 1–2, the ABL typo, the proof-line typo |
| `ref_lemma4.py`, `ref_lemma4_output.txt` | Lemma 4 and Zuckerman's formula |
| `ref_thm23.py`, `ref_thm23_output.txt`, `ref_thm23_output_1e7.txt` | Theorems 2–3 |
| `ref_lemma5.py`, `ref_lemma5_output.txt` | Lemma 5 |
| `ref_g1.py`, `ref_g1_output.txt` | partial sums of the root sums and Zagier sums |
| `ref_g2.py`, `ref_g2_output.txt` | Γ₀(2)-modularity of f̂ |
| `ref_zapata.py`, `ref_zapata_output.txt` | Zapata Rolón constants |
| `img/abl-16.png` | the ABL page with ḡ(8τ) |
