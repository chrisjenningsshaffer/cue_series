# Small targets around Merca's truncated-theta conjectures

*Note (on committing): local copies of papers (`refs/`, `lit_dl/`, `cites/`), and the referee's own scripts and outputs, are not in the repository. Paths below that point to them are kept as a record of where each check was made.*

Compiled 2026-12-19. Labels:
- **[proved]**: complete proof given here, or a complete deduction from a cited published theorem.
- **[checked]**: exact integer computation in the stated finite range.
- **[conj]**: conjectured.
- **[T] / [A] / [S]** for literature: read in the full text / abstract or metadata only / secondary source.

Scripts are in this folder. Each one writes `<name>.out`. Run them from this folder with
`../../../.venv/bin/python <script> <args>`. Downloads are in `lit_dl/`.

| target | status |
|---|---|
| 1. Zhou's finite-d conjecture | **Both parts are claimed in unrefereed preprints by H. Wu.** Positivity: Zenodo 23889398 (2 Nov 2026). Unimodality for k ≥ 2, d ≥ 4: Zenodo 24152756 (12 Nov 2026). Here: numerics agreeing with both, and partial results |
| 2. Ding–Sun Conjecture 7.1 | **newly proved here**, as a short corollary of Mao's asymptotic theorem; holds under both readings of the printed formula; the hypothesis k ≥ 4 is not needed |
| 3. Merca 2022, D′ ⪯ 0 for all S < R | **extended to R/2 ≤ S < R** (Theorem 3.1), using Wu's method. Merca's conjecture covers only S < R/2, where Wu proves it (unrefereed). With c615, both of Merca's 2022 inequalities extend to all 1 ≤ S < R |
| 4. Combinatorial proof of a Weierstraß-class identity | **partial**: lattice-point bijective proof of Weierstraß (8.1), hence of Thms 14, 15, 17, 20 modulo the JTP; a direct partition bijection is open |

---

## 1. Zhou's two-variable positivity and unimodality conjecture (finite d)

### 1.1 Statement

The conjecture is Conjecture 4 in N. H. Zhou, JCTA 208 (2024) 105933, arXiv:2403.06196, §4 [T]. Its positivity part is
restated as Conjecture 1.3 in Zhou, arXiv:2607.10968 [T].

For k, d ≥ 1 define

Σ_{n≥0} L^d_{k,n}(z) q^n = (−1)^k q^{−k(k+1)/2} / ((z;q)_{d+1}(q/z;q)_d) · Σ_{j≥k} (−1)^j q^{j(j+1)/2} z^{−j}(1 − z^{2j+1}),

and write L^d_{k,n}(z) = Σ_{|m|≤n+k} J^d_{k,n}(m) z^m. The 2024 paper writes the denominator as (1−z)(qz,q/z;q)_d, which is the same thing.

> **Conjecture (Zhou).**
> - (P) J^d_{k,n}(m) > 0 for all k ≥ 1, d ≥ 2, n ≥ 0 and |m| ≤ n+k.
> - (U) The sequence (J^d_{k,n}(m))_{−k−n≤m≤k+n} is unimodal for all k > 1, d > 3 and n ≥ 0.

After cancelling 1−z, the generating function is

F_{k,d} = Σ_{j≥k} (−1)^{j−k} q^{T_j−T_k} [2j+1]_z / (qz, q/z; q)_d,

where T_j = j(j+1)/2 and [2j+1]_z = z^{−j} + ⋯ + z^j. This form is symmetric under z ↔ 1/z.

### 1.2 Numerics [checked]

`zhou_numerics.py 300 12 10` computes L^d_{k,n} exactly for n ≤ 300, d ≤ 12 and k ≤ 10. Output is in
`zhou_numerics.out`; the run takes 13 s.

- **d = 1.** (P) fails for every k. For example, k = 1 has negative coefficients at (n,m) = (3,±1), and zeros inside the support.
- **d ≥ 2.** No coefficient in the support is ≤ 0, no coefficient lies outside the support, and the top coefficient J(n+k) is always 1.
- **Unimodality, d ≥ 4 and k ≥ 2.** No failures in the whole range. This is consistent with (U).
- **Unimodality failures elsewhere.** Some occur in every case with d = 2, k ≥ 1. With d = 3 they occur for k = 1, 2, 3, 5 (for k = 2 only at n = 9), but not for k = 4 or k = 6–10. With d ≥ 4 and k = 1 they occur only at n ∈ {4, 6}, plus {10, 12} when d = 5.
- So the thresholds "k > 1, d > 3" in (U) are sharp in this range.

### 1.3 Literature

- **Positivity (P) is proved** by H. Wu, *Positivity of Jacobi theta tails with finite denominators*, Zenodo
  doi:10.5281/zenodo.23889398, 2 Nov 2026 (`lit_dl/wu_23889398/`) [T: abstract, §1].
  - Theorem 1.1 states J^d_{k,n}(m) ≥ 1 for |m| ≤ n+k, and J = 0 outside that range, for all d ≥ 2.
  - Method: reduce to d = 2; decompose the coefficients exactly; bound Gaussian polynomials; build a combinatorial injection.
  - It also uses three exact finite computations, done by Python scripts supplied with the record.
  - The preprint is **not refereed**. I have not checked its proof.
- Wu has two related records [T: introductions].
  - doi:10.5281/zenodo.24149717 characterises the finite sets A for which ∏_{a∈A}(1−zq^a)(1−q^a/z) works as a denominator.
  - doi:10.5281/zenodo.24153570 proves a unimodality threshold d ≥ 4 for the **quintuple-product** analogue, not for Zhou's Jacobi tails.
- **Unimodality (U) is claimed** by H. Wu, *Unimodality and coefficientwise inequalities for Jacobi tails with finite denominators*, Zenodo doi:10.5281/zenodo.24152756, 12 Nov 2026 (`lit_dl/wu_24152756/`) [T: abstract, §1, end of the proof].
  - Theorem 1.1: for all k ≥ 2, d ≥ 4 and n ≥ 0, (J^d_{k,n}(m))_m is symmetric and unimodal. This is exactly (U).
  - Method:
    - prove a stronger comparison at d = 7, D_{k,m+1} − qD_{k,m} ∈ ℤ_{≥0}[[q]] with D_{k,m} = (q⁸;q)₈[z^m](1−z^{−1})F_{k,7}, together with D_{k,0} ⪰ 0;
    - pass to d ≥ 7 by a "character argument" (Prop. 2.3);
    - treat d = 4, 5, 6 separately in a supplement.
  - The proof relies on exact finite polynomial and coefficient certificates, supplied in supplementary material.
  - The preprint is **not refereed**. I have not checked its proof.
  - My first literature pass missed this record; the referee report pointed it out.
- The Schlosser–Zhou unimodality conjecture (Conjecture 3 in Zhou 2024) is a different statement. I found nothing on it.
- The d = ∞ case of (P) is Zhou 2607.10968, Corollary 1.6 [T]. Ding–Sun 2606.27507 proved nonnegativity for d = ∞ [T].
- The searches are listed in §5.

### 1.4 What I proved and found (independently of Wu)

**(a) Reduction to d = 2 [proved].** F_{k,d+1} = F_{k,d} · 1/((1−q^{d+1}z)(1−q^{d+1}/z)).
- The second factor has non-negative coefficients and constant term 1.
- Its monomials q^{(d+1)(a+b)} z^{a−b} satisfy |a−b| ≤ (d+1)(a+b), so they preserve the support condition |m| ≤ n+k.
- Hence J^{d+1}_{k,n}(m) ≥ J^d_{k,n}(m) on the support, and (P) for d = 2 implies (P) for every d ≥ 2.
- Wu uses the same reduction (his Lemma 2.1). For unimodality the argument does not work, and the data show (U) is not monotone in d: it fails for d = 3, k = 3 but holds for d = 4.

**(b) The Ding–Sun/Zhou decomposition, for finite d.** Zhou's Lemma 2.3 (2607.10968) is an identity of numerators, so it holds for any denominator:

Σ_{j≥k}(−1)^{j−k} q^{T_j} z^{−j}(1+⋯+z^{2j}) = (1+⋯+z^{2k−2}) h_k + (1+z) Σ_{r≥k} (−1)^{r−k} z^{2r−1} h_r,

where h_r = Σ_{j≥r}(−1)^{j−r} q^{T_j} z^{−j}. The identity is checked in `zhou_pieces.out` (a). Two facts about the pieces:

- **h_r/D_d ⪰ 0 for d ≥ 2 and all r ≥ 1 [proved].**
  - Write h_r = q^{T_r}z^{−r} Σ_{i≥0} q^{i(2i−1)} x^{2i}(1 − q^{2i}x), with x = q^{r+1}/z.
  - Each factor 1 − q^N/z with N ≥ 2 equals 1 − ∏ F_i, where every F_i ∈ {qz, q/z, q²z, q²/z}:
    - N odd: (q/z)^{(N+1)/2}(qz)^{(N−1)/2};
    - N even: (q²/z)(q/z)^{(N−2)/2}(qz)^{(N−2)/2}.
  - Telescoping writes 1 − ∏F_i as a sum of terms (monomial)·(1 − F_i). Each such term divided by D_d has non-negative coefficients.
  - For d = 1 the same argument works when r is even, and the result is false when r is odd.
- **The other pieces.** Write Π_r := h_r − z²h_{r+1} = q^{T_r}z^{−r}[1 − (q^{r+1}/z + q^{r+1}z)θ(q^{r+2}/z)], where θ(x) = Σ(−1)^i q^{i(i−1)/2} x^i.
  - Π_r/D_2 has negative coefficients for r = 1 and r = 2, e.g. at (n,m) = (17,0) and (11,−2) [checked].
  - Π_r/D_2 ⪰ 0 for 3 ≤ r ≤ 8, and Π_r/D_3 ⪰ 0 for 1 ≤ r ≤ 8 [checked, q-degree ≤ 200] (`zhou_pieces.out`).
  - So the decomposition reduces (P) for d = 2, k ≥ 3, and for d = 3 and all k, to the one-parameter family Π_r/D_d ⪰ 0. That family is [checked] but not proved here.
- **Strictness.** Zhou's main term [2k+1]_z/((1−qz)(1−q/z)) already has every coefficient ≥ 1 on the support, and F_{k,2} − [2k+1]_z/((1−qz)(1−q/z)) ⪰ 0 [checked: k ≤ 8, n ≤ 200] (`zhou_pieces.out` (d)).

**Why I stopped.** The infinite-product argument of Zhou (d = ∞) cancels (q^{r+1}/z;q)_∞ against the partial theta function by Heine's transformation. The c615 subset expansion likewise uses factors 1 − Q^ℓ z^{±1} for ℓ up to K+2j+2. Neither works with a fixed finite d.

The pairing obstruction is concrete. At z = 1 each pair (P_j − q^{j+1}P_{j+1})/D_2 has total mass ≈ −2/((1−q)²(1−q²)²) near q = 1. So no termwise or pairwise positive decomposition exists, and a proof for d = 2 needs either a genuinely new identity or a quasi-polynomial (Pólya–Szegő type) analysis with a finite check. Wu takes the second route. Since (P) is now claimed in the literature, I did not continue. (U) is also claimed (Wu, Zenodo 24152756), and I have no independent approach to it beyond the numerics.

**Status of target 1:** both (P) and (U) are claimed in unrefereed preprints: Wu, Zenodo 23889398 for (P) and Zenodo 24152756 for (U). Here (U) is [checked] for n ≤ 300, 4 ≤ d ≤ 12 and 2 ≤ k ≤ 10, and (P) for n ≤ 300, 2 ≤ d ≤ 12 and k ≤ 10.

---

## 2. Ding–Sun Conjecture 7.1 (doubly truncated Jacobi triple product series)

### 2.1 Statement

The conjecture is in X. Ding, L. H. Sun, *Proof of Merca's stronger conjecture on truncated Jacobi triple product series*, arXiv:2411.13818v3, §7, p. 42 [T]. It was rendered from the PDF to check the typesetting. The full-proof paper arXiv:2606.27507 contains no Conjecture 7.1 [T].

> **Conjecture 7.1.** For positive integers 1 ≤ S < R with k > ℓ ≥ 1 and k ≥ 4, there exists an integer N such that
> (−1)^{k−1} ( Σ_{j=−k+1}^{k} − Σ_{j=−ℓ+1}^{ℓ} ) (−1)^j q^{Rj(j+1)/2+Sj} / (q^S, q^{R−S}, q^R; q^R)_∞
> has nonnegative coefficients for n ≥ N.

Ding–Sun's Theorem 7.3 says that N = 0 when k − ℓ is odd. So the content is the case k − ℓ even.

**Two readings.**
- **(A), as printed.** The exponent is e(j) = Rj(j+1)/2 + Sj. The window [−k+1, k] is not symmetric under the pairing of this exponent, and q^{−S} occurs.
- **(C), the natural one.** Use exponent Rj(j−1)/2 + Sj on the same window. After j ↦ −j this is the window [−k, k−1] with exponent e_S(j) = Rj(j+1)/2 − Sj. It is the "generalised truncation" of the Andrews–Merca/Guo–Zeng series (their Conjecture 1.1), which is what the text says it is.

I prove the conjecture under both readings.

Notation:
- full := (q^S,q^{R−S},q^R;q^R)_∞ = Σ_{j∈ℤ}(−1)^j q^{e_S(j)}, by the Jacobi triple product (JTP).
- N_k(σ) := Σ_{j=−k}^{k−1} (−1)^j q^{Rj(j+1)/2 − σj}.

Then:
- (C) is Y^C_{k,ℓ} = (−1)^{k−1}(N_k(S) − N_ℓ(S))/full.
- (A) is Y^A_{k,ℓ} = (−1)^{k−1}(N_k(R+S) − N_ℓ(R+S))/full, by j ↦ −j.

Mao's C′_{R,S,k}(N) (arXiv:2408.09467, Conj. 1.1) is [q^N] of (−1)^{k−1}N_k(S)/full. So for N ≥ 1, [q^N] Y^C = C′_{R,S,k}(N) − (−1)^{k−ℓ} C′_{R,S,ℓ}(N).

### 2.2 Numerics [checked]

`ds_numerics.py 5 6 800` runs all 1 ≤ S < R ≤ 5, 1 ≤ ℓ < k ≤ 6 and n ≤ 800, exactly. Output is in `ds_numerics.out`; the run takes 1 s.
- **k − ℓ odd:** no negative coefficient in either reading (90 + 90 cases). This agrees with Theorem 7.3.
- **k − ℓ even:** every case has negative coefficients. In 49 of 60 cases they are still present among the last 200 coefficients.

`ds_large.py` solves full·Y = numerator by the sparse JTP recurrence, exactly, up to n = 20000. Last negative coefficient (`ds_large.out`):

| R,S,k,ℓ | (C) | (A) |
|---|---|---|
| 3,1,3,1 | 193 | 132 |
| 3,1,4,2 | 1100 | 957 |
| 5,2,4,2 | 1827 | 1568 |
| 5,1,5,3 | 6041 | 5681 |

So the threshold N is genuinely positive, and grows quickly with k and R. The case (k,ℓ) = (3,1), which Ding–Sun exclude with "k ≥ 4", also becomes eventually positive.

### 2.3 Theorem and proof

**Theorem 2.1 [proved].** Let 1 ≤ S < R and k > ℓ ≥ 1 with k ≡ ℓ (mod 2). Let g = gcd(R,S), r = R/g and s = S/g. Put Φ(N) = π N^{−3/2} e^{2π√(N/(2r))} / (8√(2r) sin(πs/r)). Then, as N → ∞:
- [q^{gN}] Y^C_{k,ℓ} = s(k−ℓ) Φ(N) (1 + o(1));
- [q^{gN}] Y^A_{k,ℓ} = (r+s)(k−ℓ) Φ(N) (1 + o(1));
- all coefficients of q^n with g ∤ n vanish.

In particular both readings of Conjecture 7.1 hold, for all k > ℓ ≥ 1 (the hypothesis k ≥ 4 is not needed).

For k − ℓ odd the same computation gives leading term s(k+ℓ)Φ, resp. (r+s)(k+ℓ)Φ. That agrees with Theorem 7.3, where N = 0.

*Proof.*
1. **Reduce to g = 1.** All exponents and all denominator parts are multiples of g, so Y(q) = Ỹ(q^g), where Ỹ is the same object for (r,s). From now on assume gcd(R,S) = 1, and write p(n) for the coefficients of 1/full.

2. **Input (Mao, arXiv:2408.09467 = Appl. Math. Comput. 507 (2025) 129592, Theorem 1.3, eq. (1.4)) [T].** For fixed k, 1 ≤ S < R and gcd(R,S) = 1:
   C′_{R,S,k}(N) = kSΦ(N)(1 + o(1)).
   - On the error term: Mao's displayed (1.4) states O(N^{−2}e^{2π√(N/2R)}), i.e. relative O(N^{−1/2}). The last display of his proof gives only O(N^{−7/4}e^{…}), i.e. relative O(N^{−1/4}) (referee report).
   - Only relative o(1) is used below, and that holds under either version.

   For k = 1 the numerator is 1 − q^S, so
   p(N) − p(N−S) = SΦ(N)(1 + o(1)).
   The product full is symmetric under S ↔ R−S, and sin(π(R−S)/R) = sin(πS/R). Applying the same theorem with S replaced by R−S gives
   p(N) − p(N−(R−S)) = (R−S)Φ(N)(1 + o(1)).

3. **Lemma: p(N) − p(N−h) = hΦ(N)(1 + o(1)) for every fixed integer h.**
   - gcd(S, R−S) = 1, so h = aS + b(R−S) with a, b ∈ ℤ.
   - Telescope p(N) − p(N−h) into |a| differences of step S and |b| differences of step R−S, at arguments N − c with |c| bounded in terms of h.
   - Use Φ(N−c) = Φ(N)(1 + O(N^{−1/2})). Boundedly many steps are used, each with error o(Φ(N)).

4. **Consequence.** Let P(q) = Σ c_e q^e be a Laurent polynomial with P(1) = 0. Then
   [q^N] P/full = Σ c_e p(N−e) = Σ c_e (p(N−e) − p(N)) = −P′(1)Φ(N) + o(Φ(N)).

5. **Moments of the numerators.** For P = (−1)^{k−1}(N_k(σ) − N_ℓ(σ)), P(1) = 0, because each N_k has 2k terms of alternating sign.
   - Over [−k, k−1], Σ(−1)^j j(j+1)/2 = 0: pair j = −k+2i with j+1, which gives Σ_i (−1)^{k+1}(j+1) = 0.
   - Over the same range, Σ(−1)^j j = −k(−1)^k.
   - Hence Σ_{j=−k}^{k−1} (−1)^j (Rj(j+1)/2 − σj) = σk(−1)^k.
   - So P′(1) = (−1)^{k−1}σ((−1)^k k − (−1)^ℓ ℓ). This equals −σ(k−ℓ) when k ≡ ℓ (mod 2), and −σ(k+ℓ) otherwise.

6. **Conclusion.** Take σ = S for (C) and σ = R+S for (A), and apply step 4. Since Φ(N) > 0, the coefficients are positive for all large N. ∎

For (C) with k − ℓ even this is just the difference of Mao's two asymptotics, C′_k − C′_ℓ. The lemma in step 3 is needed only for reading (A), whose numerator is not of Mao's form.

**Remark on reading (A): the negative exponents.** In reading (A) the j = −1 term contributes q^{−S}, so Y^A is a Laurent series.
- When ℓ = 1 (and k ≥ 2), j = −1 lies in the k-window but not in the ℓ-window. The coefficient of q^{−S} in the numerator is then (−1)^{k−1}(−1)^{−1} = (−1)^k, and it is the lowest term of Y^A.
- So for ℓ = 1 and k odd, Y^A has coefficient −1 at q^{−S}.
- For ℓ ≥ 2 the j = −1 terms cancel.
- This does not affect the conjecture, which only asks for n ≥ N. It is one more reason to prefer reading (C).

**Checks of the asymptotics [checked]** (`ds_large.py 40000 "<6 cases>" lemma`, 12 s, `ds_large.out`).
- P(1) = 0 and P′(1) agree with the formula in all 12 cases.
- The ratio [q^n]Y / (−P′(1)Φ(n)) increases towards 1 in every case, for example 0.23 → 0.55 → 0.75 at n = 2500, 10⁴, 4·10⁴ for (3,1,4,2).
- [q^{40000}](1−q^S)/full ÷ SΦ = 0.98–0.99.
- Numerically 1 − ratio roughly halves as N quadruples, which is consistent with relative error ≈ c·k²R/√N. This slow convergence explains the large thresholds in the table of §2.2.

**Literature status.** No paper proves Conjecture 7.1 (search in §5). Ding–Sun cite Mao 2015 but not Mao 2024, and so apparently missed that his Theorem 1.3 settles the qualitative statement. What remains open: an explicit N(R,S,k,ℓ). Mao's error term is not effective, so an effective version of Theorem 1.3 would be needed.

**Status of target 2: newly proved** (as a corollary of a published theorem). This also confirms the literature sub-agent's independent observation for reading (C).

---
## 3. Merca 2022, second half: extending D′_{R,S,k} ⪯ 0 to all 1 ≤ S < R

### 3.1 Statement

M. Merca, *On two truncated quintuple series theorems*, Exp. Math. 31 (2022) 606–610. The conjecture is quoted as Conjecture 1.5 in Mao, arXiv:2408.09467 [T], and stated identically by Wu [T].

Notation (Wu's (1.2)–(1.7)):
- B = (q^S, q^{R−S}; q^R)_∞;
- P = (q^R;q^R)_∞ (q^{R−2S}, q^{R+2S}; q^{2R})_∞;
- A_n = q^{Rn(3n+1)/2}(q^{−3nS} − q^{(3n+1)S}).

> **Conjecture (Merca 2022).** For 1 ≤ S < R/2:
> - D_{R,S,k} := B^{−1}Σ_{n=−k}^{k} A_n − P ⪰ 0 for k ≥ 0;
> - D′_{R,S,k} := B^{−1}Σ_{n=−k}^{k−1} A_n − P ⪯ 0 for k ≥ 1.

**Range S ≥ R/2.** Merca states the conjecture only for S < R/2. So for S ≥ R/2 the result below is an *extension* of his inequalities, not a proof of part of his conjecture. For S ≥ R/2 the same definitions still make sense as Laurent series. Only the factor 1 − q^{R−2S} can have a non-positive exponent, and it vanishes when S = R/2, giving P = 0. The quintuple identity Σ_n A_n = BP holds there too: it holds in ℤ((x))[[u]], with x = q^S and u = q^{R−S}, as the image of the (z,Q) identity under z ↦ x, Q ↦ xu. So D′_{R,S,k} = −T_k/B, where T_k = (Σ_{n≤−k−1} + Σ_{n≥k}) A_n.

### 3.2 Literature

- Wu (Zenodo 10.5281/zenodo.23828966, 31 Oct 2026, unrefereed) proves both halves for S < R/2 [T].
- Mao proves both for large N only [T].
- c615 extended the first half (D) to all S < R.
- Nothing else is known for D′ (see §5).

### 3.3 Theorem and proof

**Theorem 3.1 [proved].** For all integers 1 ≤ S < R and k ≥ 1, D′_{R,S,k} ⪯ 0. For S < R/2 this is Merca's conjecture, proved by Wu (unrefereed). For S ≥ R/2 it extends Merca's inequality.

Stronger, two-variable form. Put x = q^S, u = q^{R−S} (so z = x and Q = xu). Then

−D′_k = T_k/B ∈ m′_k · ℤ_{≥0}[[x,u]], where m′_k = x^{k(3k−5)/2} u^{k(3k+1)/2},

and the coefficient of m′_k is 1.

Specialising gives the theorem for every 1 ≤ S < R at once, including S = R/2 and gcd(R,S) > 1. For k = 1, m′_1 = x^{−1}u², so the series starts at q^{2R−3S}, which is negative when S > 2R/3. The statement is then about a Laurent series, as in c615.

*Proof.* The method is entirely Wu's: this is his §4, read with z, Q replaced by the monomials x, xu. I checked each step by hand:

1. **The F-identity.** Pair A_r with A_{−r−1} (Wu (4.2)) and apply Ramanujan's identity F(a;Q) = Σ_{m≥0} a^{3m}Q^{m(3m+1)/2}(1 − a²Q^{2m+1}) (Wu Lemma 2.1, (2.4)). This gives T_k = Q^{k(3k+1)/2}z^{−3k}{F(Q^k/z) − z^{6k+1}F(Q^k z)}.
   - The lemma needs a and Q to be monomials of positive degree.
   - In two variables a = Q^k/z = x^{k−1}u^k and a = Q^k z = x^{k+1}u^k. Both have positive degree for k ≥ 1, with no condition on S.
2. **Pairing.** Pair terms 2j and 2j+1 of F, using the ratio −uv/(1+u). This gives Wu (4.5)–(4.6), with:
   - v = Q^k/z = x^{k−1}u^k;
   - x_i = Q^{k+1+i}/z = x^{k+i}u^{k+1+i} for 0 ≤ i ≤ 2j;
   - u = x_{2j};
   - L = 8j+6k+1.
3. **Subset expansion** (Wu Lemma 2.2, w = uv, M = 2j+1, L ≥ 2M+1). Combine I with I ∪ {2j}, using the identity [C+2] + z²[C−2] = (1+z²)[C]. This gives the exact formula
   Δ_j/e_j = Σ_{I⊆{0..2j−1}} y_I K_{L−2|I|}(u,v,z) / ∏_{i<2j}(1−x_i²)(1−x_i²z⁴),
   with L − 2|I| ≥ 4j+6k+1 ≥ 7. Here e_j = (1−v)(1−vz²)(1−z)∏_{i≤2j}(1−x_i)(1−x_i z²).
4. **Lemma 2.3** (Wu): K_C(u,v,z) ∈ ℤ_{≥0}[[u,v,z]] for C ≥ 4, in three independent variables.
   - I re-derived its coefficient formulas (2.21) and (2.22). The step (1+z⁴)[C] − [C+4] = z⁴[C−4] needs C ≥ 4.
   - u, v, z become monomials with non-negative exponents and positive total degree, so substituting them preserves non-negativity.
5. **e_j is a sub-product of B, with no condition on S.** In two variables:
   - the factors of B are 1 − x^{m+1}u^m (m ≥ 0) and 1 − x^{m−1}u^m (m ≥ 1), all distinct;
   - the factors of e_j are 1 − x (m = 0); 1 − v and 1 − vz², the two factors at level m = k; and the two factors at each level m = k+1, …, k+2j+1.

   So B/e_j is a product of factors 1 − x^αu^β with α, β ≥ 0, and e_j/B ⪰ 0.

   **Note (corrected after refereeing).** In the q-specialisation with 2S ≥ R some of these factors coincide as q-series, but that is harmless. B and e_j are products over *indices*, and e_j uses each index at most once, so B/e_j is again a product over the remaining indices even when two factors are equal as q-series. Wu remarks "since 2S < R, all these factors are distinct", but distinctness is not actually needed.

   Wu's restriction 2S < R is essential only to keep the q-exponents of the monomials (u, v, z, x_i and the prefactors) positive, so that his substitutions and sums make sense in ℤ[[q]]. The two-variable reading supplies exactly this: all monomials lie in ℤ[[x,u]] up to the Laurent shift m′_k. Equivalently, Wu's own q-argument goes through for S ≥ R/2 once one allows a Laurent shift.

   So the extension is a modest observation on top of Wu's proof, not a new method.
6. **Prefactors and convergence.** The outer prefactors are Q^{k(3k+1)/2}z^{−3k} · Q^{j(2j+1)+4kj}z^{−4j} = x^{k(3k−5)/2 + 2j² + (4k−3)j} u^{k(3k+1)/2 + j(2j+1) + 4kj}.
   - The x-exponent is at least k(3k−5)/2.
   - The u-degree grows quadratically in j, so the sum is locally finite.
   - Hence T_k/B ∈ m′_k ℤ_{≥0}[[x,u]].
   - The j = 0, I = ∅ term contributes exactly m′_k·1 at the lowest monomial. ∎

No finite check enters the proof. Every step is an identity or a positivity statement for all parameters.

### 3.4 Machine checks [checked]

`dprime.py 200 8 30 50 12 8 1500` runs in 81 s; output in `dprime.out`.

- **Part 1.** For k = 1..8, the expansion of step 3 is assembled as an exact bivariate series, with x- and u-exponents ≤ 200.
  - It is compared with T_k/B computed from the definition: **equal** in all cases.
  - Each j-piece is non-negative, every removed factor is checked to be in B (as a multiset), and every denominator monomial has non-negative exponents.
  - Nothing lies outside m′_k ℤ[[x,u]], and the coefficient of m′_k is 1.
- **Part 2.** Lemma 2.3 in three independent variables: K_C ⪰ 0 for 4 ≤ C ≤ 30, with powers of u and v ≤ 50.
- **Part 3.** D′_{R,S,k} ⪯ 0 and D_{R,S,k} ⪰ 0, computed from the definition with P as a Laurent series (not through the tail formula).
  - Range: all 2 ≤ R ≤ 12, 1 ≤ S < R, 1 ≤ k ≤ 8, exponents ≤ 1500.
  - 1056 series and about 10⁶ non-zero coefficients, all with the conjectured sign. This includes the range 2S ≥ R, which lies outside Merca's conjecture.

**Status of target 3.** Merca's inequality D′ ⪯ 0 is **extended to R/2 ≤ S < R** by Wu's method, read in two variables. The conjectured range S < R/2 is Wu's theorem (unrefereed), whose argument I re-checked. Together with c615, both of Merca's 2022 inequalities (D ⪰ 0 and D′ ⪯ 0) hold for all 1 ≤ S < R. For S ≥ R/2 they lie beyond what Merca conjectured.

---
## 4. Combinatorial proofs of the Weierstraß-class identities (KMR Theorems 14, 15, 17, 20)

### 4.1 Statement and status

The four identities, from KMR (the KMR text extract, §2), which are Merca's Ids 6.8, 6.9, 6.11 and 6.14:
- **Thm 14:** Σ_{n≥0}(q^{n(n+1)} − q^{5n(n+1)+1}) = (q,q⁹,q^{10};q^{10})_∞(q⁸,q^{12};q^{20})_∞ / (q²,q³;q⁵)_∞.
- **Thm 15:** 1 + Σ_{n≥1}(q^{n²} + q^{5n²}) = (q²,q⁸,q^{10};q^{10})_∞(q⁶,q^{14};q^{20})_∞ / (q,q⁴;q⁵)_∞.
- **Thm 17:** Σ_{n≥0}(q^{n(n+1)} + q^{5n(n+1)+1}) = (q³,q⁷,q^{10};q^{10})_∞(q⁴,q^{16};q^{20})_∞ / (q,q⁴;q⁵)_∞.
- **Thm 20:** Σ_{n≥1}(q^{n²−1} − q^{5n²−1}) = (q⁴,q⁶,q^{10};q^{10})_∞(q²,q^{18};q^{20})_∞ / (q²,q³;q⁵)_∞.

Ballantine–Feigon (arXiv:2401.04019, §6) [T]: "Proving identities (6.8), (6.9), (6.11), and (6.14) in [14] combinatorially is still an open problem. The difficulty consists in finding a combinatorial proof of the Weierstrass addition formula." The literature search (§5) found no later work.

### 4.2 A lattice-point proof of Weierstraß' relation [proved]

Put J(a) = J(a;q) := Σ_{n∈ℤ}(−1)^n q^{n(n−1)/2} a^n. By the Jacobi triple product (JTP), J(a) = (q;q)_∞ θ(a;q). So KMR's (8.1), multiplied by (q;q)_∞⁴, reads

(W) J(xy)J(x/y)J(uv)J(u/v) − J(xv)J(x/v)J(uy)J(u/y) = (u/y) J(yv)J(y/v)J(xu)J(x/u).

Both sides are generating functions of signed lattice points in ℤ⁴. The following is a proof by explicit weight-preserving bijections and a sign-reversing involution.

**Lemma A (two-theta dissection; this is Ramanujan's Entry 29 in Chapter 16 of the Notebooks).** Put A(x) := J(−x²;q²) and C(x) := J(−qx²;q²). Then J(xy)J(x/y) = A(x)C(y) − (x/y) C(x)A(y).

*Bijective proof.*
- The left side is Σ_{(m,n)∈ℤ²} (−1)^{m+n} q^{C(m,2)+C(n,2)} x^{m+n} y^{m−n}.
- Write ε ≡ m+n (mod 2), s = m+n = 2i+ε and t = m−n = 2j+ε. Then (m,n) ↦ (ε,i,j) is a bijection ℤ² → {0,1}×ℤ², and the weight is C(m,2)+C(n,2) = (s²+t²)/4 − s/2.
- **ε = 0.** The weight is i² − i + j², the sign is +, and the monomial is x^{2i}y^{2j}. This is exactly the (i,j) term of A(x)C(y) = Σ q^{2C(i,2)}x^{2i} q^{2C(j,2)+j}y^{2j}.
- **ε = 1.** The weight is i² + j² + j, the sign is −, and the monomial is x^{2i+1}y^{2j+1}. This is exactly the (i, j+1) term of −(x/y)C(x)A(y).
- So the map is a sign- and weight-preserving bijection. ∎

**Proof of (W).**
1. Apply Lemma A to each of the four pairs. Each side of (W) becomes a signed sum over the disjoint union of the sets indexing the products A(·)C(·)A(·)C(·).
2. Expanding (A(x)C(y) − (x/y)C(x)A(y))(A(u)C(v) − (u/v)C(u)A(v)) − (same with y ↔ v) gives 8 classes of terms.
3. Two pairs of classes consist of literally the same lattice points with opposite signs:
   - A(x)C(y)A(u)C(v) against A(x)C(v)A(u)C(y);
   - (xu/yv)·C(x)A(y)C(u)A(v) against its counterpart.
   The involution that exchanges the y-slot and v-slot coordinates cancels them.
4. The remaining four classes regroup, as an equality of index sets, into [uA(x)C(u) − xC(x)A(u)] · [y^{−1}A(y)C(v) − v^{−1}C(y)A(v)].
5. By Lemma A read backwards this is (u/y) J(xu)J(x/u) J(yv)J(y/v). ∎

The algebra of steps 2–4 is checked symbolically, and Lemma A as a 3-variable series to q-degree 40, in `weierstrass.out` (1)–(2).

### 4.3 Consequence for Theorems 14, 15, 17, 20

KMR §9 [T] derive each theorem from one instance of (8.1) plus product manipulations. In J-form (J_a := J(q^a; q^{20}), resp. J(±q^a; q^{10})), the instances are:

- **Thm 14** (u=q⁵, v=q², x=q^{12}, y=q⁴, q→q^{20}): J₄J₈J₇J₃ − J₆J₁₀J₉J₁ = q J₆J₂J₃J₇.
- **Thm 17** (u=q⁵, v=q², x=q⁶, y=q⁴): J₁₀J₂J₇J₃ − J₈J₄J₉J₁ = q J₆J₂J₁₁J₁.
- **Thms 15 and 20** (u=−q³, v=q, x=q⁴, y=q³, q→q^{10}): J(q²)J(q⁴)J(−q)J(−q³) ± J(q)J(q³)J(−q²)J(−q⁴) = …, with the two right sides given in KMR §9.

Each instance is a special case of (W), so by §4.2 each has a bijective proof as an identity of signed lattice-point sets in ℤ⁴. All instances are [checked] exactly to q^{2000} in `weierstrass.out` (3).

The passage from the instance to the theorem uses only:
- Gauss' identity Σ_{n≥0} q^{n(n+1)} = (q⁴;q⁴)_∞/(q²;q⁴)_∞, and its q → q⁵ form. These are JTP specialisations (KMR (4.2)–(4.3)).
- For Thms 15 and 20, Euler's odd = distinct theorem (KMR (9.3)–(9.4)).
- Regrouping infinite products by residue classes.

Example, Thm 14:
- The instance gives θ₄θ₈/(θ₂θ₆) − q = θ₁θ₉θ₁₀/(θ₂θ₃θ₇), where θ_a = θ(q^a;q^{20}).
- Also ψ(q²) − qψ(q^{10}) = (q^{20};q^{20})²_∞/(q^{10};q^{10})_∞ · [θ₄θ₈/(θ₂θ₆) − q].
- Finally (q^{20};q^{20})²_∞ θ₁θ₉θ₁₀ / ((q^{10};q^{10})_∞ θ₂θ₃θ₇) = (q,q⁹,q^{10};q^{10})_∞(q⁸,q^{12};q^{20})_∞/(q²,q³;q⁵)_∞, by matching residues mod 20.

The four theorems themselves are [checked] to q^{2000} (`weierstrass.out` (4)).

### 4.4 Assessment

- **What this gives.** A proof of all four identities in which the Weierstraß step is a bijection plus a sign-reversing involution on lattice points. The only other ingredients are the JTP, Gauss' and Euler's theorems, which all have classical bijective proofs, and rearrangements of products.
- **What it does not give.** It is not a partition-theoretic bijection that interprets both sides of, say, Thm 14 directly. The proof passes through ℤ⁴ and divides by theta products.
- **Heuristic remark (not a proof; downgraded after refereeing).** Clear denominators, using KMR Thm 13 = BF Thm 5.1. Thm 14 then becomes f(−q²,−q³)·[ψ(q²) − qψ(q^{10})] = f(−q,−q⁴)·f(q⁴,q⁶), an identity between products of two theta series.
  - Completing squares (exponent ×40 + 11) turns its three terms into signed theta series of the binary forms x²+10y², x²+50y² and x²+2y², on cosets mod 20.
  - The x²+10y² term (discriminant −40) is not rationally equivalent to the other two, since −40/−8 = 5 is not a square. By contrast x²+50y² = x²+2(5y)² embeds in x²+2y².
  - This suggests that no simple change of summation variables in ℤ² identifies the two sides. That would explain why KMR and the proof above pass through a 4-variable (Weierstraß-type) step.
  - It does **not** prove that no 2-dimensional combinatorial proof exists:
    - signs can cancel inside each series;
    - the argument excludes at most a single global linear isometry, not piecewise or non-linear correspondences;
    - "bijection" between signed sets would first need a precise definition.
- **Novelty.** The lattice argument is classical in substance: Lemma A is Entry 29, and deriving the three-term relation from it is the standard "Schröter-type" argument. I make no novelty claim for the argument. What is new here is the observation that it removes BF's stated obstacle at the level of signed lattice points.
- **Comparison with BF.** BF's own combinatorial proofs (BF §5) are partition-theoretic sign-reversing involutions on tuples of partitions. They use a combinatorial JTP bijection (Kolitsch–Kolitsch, their [12]) as a black box.
  - Composing the lattice bijections of §4.2 with such JTP bijections turns (W), and hence each instance, into a sign-reversing involution on 4-tuples of (distinct partition, partition) pairs.
  - So a partition-theoretic proof exists in principle. I have not written it out, and it would not be a "natural" bijection between the two sides of Thm 14.
  - Whether this meets BF's notion is a judgement call.

**Status of target 4: partial.** There is a combinatorial (lattice-bijection) proof modulo the JTP, for all four theorems. A direct partition bijection remains open.

---

## 5. Literature searches (all targets)

Done by a sub-agent; downloads are in `lit_dl/`.
- **Semantic Scholar citations of:** 2403.06196, 2606.27507, 2411.13818, Merca 2022 (doi:10.1080/10586458.2019.1660742), KMR 1912.04658, BF 2401.04019 and its journal DOI. 2607.10968 has no indexed citations yet.
- **OpenAlex.**
- **arXiv API:** "theta series"+positivity, truncated+theta+unimodal, truncated+quintuple, "Jacobi triple product"+truncated, Weierstrass+theta+combinatorial, "addition formula"+theta, "theta tails", "doubly truncated", and abs:Merca / truncated restricted to Jun–Dec 2026.
- **Zenodo API:** truncated / quintuple / theta / Merca / Weierstrass / unimodal.

Relevant hits:
- Wu's Zenodo records 23889398, 24149717, 24153570 and 23828966 (§1.3, §3.2). The sub-agent missed Wu's record 24152756, the (U) claim, which the referee found; it was added later (§1.3).
- Ding–Sun 2606.27507, now JCTA (2027), doi:10.1016/j.jcta.2026.106281.
- Jin–Fan–Yao, RACSAM 2026, and Xia, JNT 281 (2026): titles or abstracts only, apparently not on these questions.
- **Nothing on Ding–Sun Conj. 7.1, nothing on D′ for S ≥ R/2, and nothing on combinatorial Weierstraß proofs.**

## 6. Files

| file | purpose | output | run time |
|---|---|---|---|
| `zhou_numerics.py 300 12 10` | (P) and (U) for Zhou's L^d_{k,n} | `zhou_numerics.out` | 13 s |
| `zhou_pieces.py 200 8` | Lemma 2.3 identity, h_r/D_d, Π_r/D_d, E_k | `zhou_pieces.out` | 2 s |
| `ds_numerics.py 5 6 800` | Ding–Sun (7.2), both readings, all small cases | `ds_numerics.out` | 1 s |
| `ds_large.py 20000 "3,1,4,2;5,2,4,2;3,1,3,1;5,1,5,3"` and `ds_large.py 40000 "<6 cases>" lemma` | thresholds; P′(1) and asymptotic ratio checks (appends) | `ds_large.out` | 2 s + 12 s |
| `dprime.py 200 8 30 50 12 8 1500` | Theorem 3.1: two-variable end-to-end check, Lemma 2.3, q-series signs of D′ and D | `dprime.out` | 81 s |
| `weierstrass.py 40 2000` | Lemma A, factorisation, the four (8.1) instances, Thms 14/15/17/20 | `weierstrass.out` | 1 s |
| `biv.py` | bivariate series helper (copied from `scripts/merca/c615/`) | — | — |
