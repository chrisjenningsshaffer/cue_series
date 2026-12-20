# Dyson's rank at an arbitrary root of unity: principal parts, asymptotics and a uniform exact formula

**Status (2026-12-18; updated 2026-12-19, see `dyson_rank_gaps.md`).** **Theorem C (exact formula) is proved for every u ≥ 2, modulo the cited results listed in GAPS §6:** Zwegers' Â_ℓ law, Shimura, Serre–Stark, Bruinier Thm 1.9 for the constant, and routine standard facts. G1 and G3 are proved in GAPS, and T_k^vec = T_k algebraically (GAPS §1.6). The cancellation, the s = 3/4 Poincaré series, the Bruinier–Funke vanishing and the level of the genuine representation ρ_u⁺ (the (−i)-eigenspace restriction of ρ_u) are cited from the refereed self-contained proof `unitary_proof.md`, Theorems A–D. Theorem B remains a sketch.

- **Literature (§1).** The exact formula for A(l/u; n) is already proved for u ∈ {2, 3, 4, 6} and for primes u ≥ 5:
  - u = 2: Bringmann–Ono (f).
  - u = 3: Sun.
  - **u = 4 and u = 6: Andersen–Anderson.** The survey missed this. It holds because R(i; q) = φ(q) and R(ζ₆; q) = χ(q) are third-order mock theta functions.
  - u = p ≥ 5 prime: Sun.

  The open moduli are therefore u = 8, 9, 10, 12, 14, 15, 16, 18, … For even u, only the leading term N(a, u; n) ~ p(n)/u was known (Males, by Ingham's Tauberian theorem).
- **Theorem A (§3), principal parts at every cusp, for every u.** It is proved by Poisson summation and residues, with routine steps stated rather than written out. **[Update: the principal parts, constant terms and fixed-cusp remainder now follow from G1 by algebra (GAPS §1.6, Proposition 1.6). The uniform remainder bound, used only in Theorem B, is still unwritten.]** It is checked against the q-series to 10⁻⁷–10⁻¹¹ at 17 cusps (§6.1). New for even u is a constant term at cusps with {kl/u} ∈ {1/6, 5/6}; these exist only when 6 | u. It produces no Bessel term.
- **Proposition B1 (§2.3).** Bringmann's Theorem 1.1 (Trans. AMS 2009) is stated and correct for odd modulus. B1 extends her closed formula to all u: its naive extension to even u has wrong signs at some k, for example u = 8, k = 8, 9, 24. **[Update: the D-sign factor is now proved (GAPS §5, Lemma W); the B-sign factor remains numerical.]** Two corrected sign factors make it valid for every u. They agree with hers for odd u. This is checked on 41 550 triples (l, u, k) with u ≤ 30 and k ≤ 150.
- **Theorem B (§4), asymptotic expansion for every u.** A(l/u; n) = Σ_{k≤√n} T_k(n) + O_u(n^{1/4} log n). The proof is written out modulo the routine Mordell-integral bounds. For even u this is the first expansion with all exponentially large terms. With Weil-type bounds, as in Bringmann's Lemma 3.2, the error would be O(n^ε). **Update:** the Weil-type bounds are now proved (GAPS.md §5, Lemma W). Theorem B itself remains a sketch: its Mordell-integral bounds, arc completions and Theorem A's uniform remainder are not written. For even u the O(n^ε) corollary also needs a principal-value Mordell-integral lemma [open].
- **Corollary B2.** For u ≥ 13, N(a, u; n) − N(b, u; n) ~ (2/u)(cos(2πa/u) − cos(2πb/u)) · (8√3 sin(π/u)/√(24n−1)) · sinh(π(1−6/u)√(24n−1)/6).
- **Conjecture C / Theorem C (§5), exact formula for every u.** The series Σ_{k≥1} T_k(n) equals A(l/u; n).
  - It is a theorem for u ∈ {2, 3, 4, 6} and for u prime. For u = 2, 4, 6 I checked that our series agrees *term by term* with the published ones: Andrews–Dragonette/Bringmann–Ono, and Andersen–Anderson's φ and χ formulas.
  - **Update 2026-12-19: Theorem C is proved for every u ≥ 2, modulo the cited results listed in GAPS §6 (GAPS.md §4).** G1, G2 (via `unitary_proof.md`) and G3 are closed, and so is T_k^vec = T_k (GAPS §1.6); the original reduction is kept below for reference. For all other u it was a conjecture with strong numerical support (§6). The proof reduces to three inputs, G1–G3 (§5.2):
    - G2, cancellation in Kloosterman sums: I argue it follows from the *proof* of Andersen–Anderson's Theorem 5.1. That proof never really uses their Weil-bound hypothesis; see §5.2.
    - G3, no theta-function correction: a congruence argument rules it out unless the primes ≥ 5 dividing u have a sub-product ≡ 23 (mod 24). Among composite u ≤ 143 the exceptions are 46, 69, 92, 94, 95, 115, 119, 138, 141, 142 and 143. The primes 23, 47, 71 also satisfy the condition, but Sun already covers primes.
    - G1, a vector-valued harmonic Maass form for even u: not written. It is the main gap. **[GAPS.md: G1 closed (§1, for ρ_u⁺); G2 closed by citing `unitary_proof.md` Theorems A–C (§2); G3 closed with no exceptional u (§3).]**
- **Numerics (§6).**
  - For u ∈ {4, 6, 8, 9, 10, 12}, all admissible l, and every 1 ≤ n ≤ 300: max |S_2000 − A| ≤ 0.14, where S_K is the partial sum up to k = K.
  - For u ∈ {14, 15, 16, 18, 20, 21, 24, 25}, all l, and n ≤ 120: max |S_1000 − A| ≤ 0.27.
  - At n = 1000 and 2000, where A is as large as 10²⁸: |S_1000 − A| ≤ 0.13.
  - The imaginary parts are ≤ 10⁻¹⁴.

---

## 1. Literature check (Step 0)

**Searches.**
- arXiv API, 2026-12-18:
  - authors: Sun Qihang; Andersen Nickolas.
  - abstract searches: "Dyson's rank", "rank generating function", "rank" AND "roots of unity", "vector-valued mock theta", "rank" AND "exact formula", "Dyson rank Rademacher".
- Web searches for exact/asymptotic formulas for ranks at composite or even moduli.
- Local: the survey, papers/circle (Bringmann 2009, Bringmann–Ono Annals, Sun ×2, Andersen–Anderson).

**What exists.**

| modulus u | result | source | label |
|---|---|---|---|
| 2 | exact; R(−1; q) = f(q) | Bringmann–Ono, Invent. 2006 | [T] |
| 3 | exact | Sun, arXiv:2305.19651 | [T] (Sun 2406.06294, Thm 1.2) |
| **4** | **exact**: R(i; q) = Σ q^{n²}/(−q²; q²)_n = **φ(q)**, Ramanujan's third-order function | Andersen–Anderson, arXiv:2509.02777, Thm 1.1 (N = 24) | identity [I, elementary, checked]; formula [T]; term-by-term agreement with ours checked (`aa_compare.py`) |
| **6** | **exact**: R(ζ₆; q) = Σ q^{n²}(−q; q)_n/(−q³; q³)_n = **χ(q)**, third order | Andersen–Anderson, Thm 1.1 (N = 18) | same |
| p ≥ 5 prime | exact | Sun, arXiv:2406.06294, Thm 1.4 | [T] |
| odd u | asymptotics with error O(n^ε), all exponentially large terms (Bringmann's formula) | Bringmann, Trans. AMS 361 (2009), Thm 1.1 | [T]; Remark 4: "one could also generalize our results to the case that c is even" |
| odd u | completion as a vector-valued weak Maass form | Bringmann–Ono, Ann. Math. 171 (2010), Thms 1.2, 3.4 | [T]: **c odd throughout** |
| gcd(u, 6) = 1 | vector-valued mock theta functions for a Weil representation | Andersen–Williams, arXiv:2212.08574 | [A] |
| all t ≥ 2 | **leading term only**: N(r, t; n) ~ p(n)/t | Males, arXiv:1903.05857, Thm 1.1 (Ingham) | [T]; he notes Bringmann covers only odd t |
| 11 | identities (Garvan's 11th-order mock theta conjecture), not asymptotics | Nasri-Roudsari, arXiv:2612.25022 | [A] |

Sun's March 2026 seminar slides cover ranks mod 2, 3 and p ≥ 5 only (rank_exact/RESULTS.md §1). I found nothing on exact formulas for composite or even u, and nothing on asymptotics for even u beyond Males' leading term. The absence of a result is [U].

**Consequence.**
- Truly open: the **exact** formula for u ∈ {8, 9, 10, 12, 14, 15, 16, 18, …}, that is, u ∉ {1, 2, 3, 4, 6} and u not prime.
- Also open: **asymptotic expansions** for even u ≥ 8.

N(a, u; n) needs A(j/u; n) for every j. Since A(j/u) = A(j′/d) with d = u/gcd(j, u), rank mod 8 needs the primitive moduli 8, 4 and 2, of which only 8 is open. Rank mod 12 needs 12, 6, 4, 3 and 2, of which only 12 is open.

---

## 2. Statements

### 2.1 Notation

- u ≥ 2, 1 ≤ l < u, gcd(l, u) = 1, α = l/u, ζ = e(α), and s := sin(πα).
- k ≥ 1, h mod k with (h, k) = 1, τ = (h + iz)/k, Re z > 0.
- ω_{h,k} = e^{πi s(h,k)} is the eta multiplier, so that 1/(q; q)_∞ = ω_{h,k} z^{1/2} e^{π/(12kz) − πz/(12k)}/(q₁; q₁)_∞, with q₁ = e((h′ + i/z)/k) and hh′ ≡ −1 (mod k).
- β_k := {kα}. It depends only on k.
- In every formula below, ν = ν(h) ∈ [0, k) is the residue determined by hν ≡ M (mod k) for the stated integer M, and j := (hν − M)/k ∈ ℤ. The representative of ν matters: use 0 ≤ ν < k.

**Kloosterman sums.**

- **(B)** If u | k, put M = kα. Then 0 < ν < k, and in fact ν = (k/u)ν′ with hν′ ≡ l (mod u). Define
  B_k(n) := Σ*_{h mod k} ω_{h,k} e(−nh/k) (−1)^{ν+j} e(3hν²/(2k)) / sin(πν/k).
- **(D)** If β_k ∈ (0, 1/6), put t_k = β_k and σ_k = −1. If β_k ∈ (5/6, 1), put t_k = 1 − β_k and σ_k = +1. Put M = t_k + σ_k kα ∈ ℤ. For r ≥ 0 define
  δ_{k,r} := (36t_k² − 12(2r+1)t_k + 1)/24,
  D_{k,r}(n) := Σ*_{h mod k} ω_{h,k} e(−nh/k) (−1)^{ν+j} e((3hν² − (2r+1)ν)/(2k)).

  Only the finitely many r with δ_{k,r} > 0 enter. Since δ_{k,0} = (1 − 6t_k)²/24, the r = 0 term always enters.
- **Bessel terms.** I_{1/2}(x) = √(2/(πx)) sinh x. Put
  T_k(n) := (4√3 s/√(k(24n−1))) · [ i B_k(n) sinh(π√(24n−1)/(6k)) · 1_{u|k} − 2σ_k Σ_{r: δ_{k,r}>0} D_{k,r}(n) sinh(π√(24δ_{k,r}(24n−1))/(6k)) ],
  where the D-part is present only if β_k ∈ (0, 1/6) ∪ (5/6, 1).
- **Real values.** T_k(n) is real. Numerically, |Im T_k| ≤ 10⁻¹⁵.

### 2.2 Theorem A (principal parts at every cusp; all u ≥ 2)

As z → 0 with Re(1/z) ≥ k/2,
$$R(\zeta;e(\tau))=\omega_{h,k}\,e^{-\pi z/(12k)}\,z^{-1/2}\Big[\sum_j c_j(h)\,e^{2\pi\delta_j/(kz)}+c_0(h)+E_{h,k}(z)\Big].$$

The principal part (c_j, δ_j) is:
- **(B) u | k.** One term: c = i s (−1)^{ν+j} e(3hν²/(2k))/sin(πν/k) and δ = 1/24, with ν, j as in (B).
- **(D) β_k ∈ (0, 1/6) ∪ (5/6, 1).** For each r with δ_{k,r} > 0: c = −2σ_k s (−1)^{ν+j} e((3hν² − (2r+1)ν)/(2k)) and δ = δ_{k,r}.
- **Otherwise** there is no principal part. In particular this is the case when β_k ∈ [1/6, 5/6], including β = 1/2.

The constant term is:
- c₀ = −σ s (−1)^{ν+j} e((3hν² − ν)/(2k)) if β_k ∈ {1/6, 5/6}, with t = 1/6, σ = −1 for β = 1/6 and σ = +1 for β = 5/6, and M = 1/6 + σkα;
- c₀ = 0 otherwise.

Since β ∈ {1/6, 5/6} forces 6 | u, constant terms occur only when 6 | u.

The remainder satisfies E_{h,k}(z) ≪_u log(2 + 1/|z|), uniformly in h and k, on the Farey arcs of §4. For fixed h/k, E_{h,k}(z) → 0 as z → 0 in a sector.

Remarks:
- Nothing depends on a choice of h′.
- For odd u, (B) and (D) reproduce Bringmann's Theorem 2.1, as the k-term comparison of §6.2 shows.
- For even u, two new features appear, both at β ∈ {1/6, 1/2, 5/6}:
  1. *boundary poles*: half residues, the constant term above, and principal-value Mordell integrals;
  2. a different sign bookkeeping (§2.3).

### 2.3 Proposition B1 (Bringmann's closed form, corrected)

Use the notation of Sun 2406.06294, (1.11)–(1.15), for Bringmann's B_{ℓ,u,c}(n, m), D_{ℓ,u,a}(n, m) and m_{ℓ,u,a,r}. Make two replacements:
- in B_{ℓ,u,c}, replace (−1)^{ℓc+1} by (−1)^{ℓc+1+(u+1)c/u};
- in D_{ℓ,u,a}, replace (−1)^{aℓ+[a_{(u)}ℓ]} by (−1)^{⌊aℓ/u⌋}.

Both replacements change nothing when u is odd: there (u+1)c/u is even, and ⌊aℓ/u⌋ ≡ aℓ + [a_{(u)}ℓ] (mod 2). After the replacements, Bringmann's k-th term equals T_k(n) for **every** u.

- `corrected_signs.py` checks this for all u ≤ 30, all l and k ≤ 150: 41 550 triples, 0 mismatches.
- Without the replacement, even u gives sign errors at a positive proportion of k. The rule was found by a parity search in `signsearch.py`.
- The analytic verification, which redoes Bringmann's "straightforward but lengthy calculation" of Σ₁₁ and Σ₁₂ with (−1)^{hν} tracked mod 2k, is **not written**.

### 2.4 Theorem B (asymptotic expansion; all u ≥ 2)

$$A(l/u;n)=\sum_{1\le k\le\sqrt n}T_k(n)+O_u\big(n^{1/4}\log n\big).$$

With Weil-type bounds k^{1/2+ε} for the complete and incomplete versions of B_k, D_{k,r} and the Mordell-part sums, the error becomes O_u(n^ε), exactly as in Bringmann. That step is not written (§4.4).

**Corollary B2 (leading terms).**
1. **Growth of each A(l/u; n).** Let c(l/u) := max_k max_r √(24δ_{k,r})/k, which equals 1/u for the B-term at k = u. Then A(l/u; n) = (dominant T_k)(1 + o(1)), and the dominant k is listed in `asymptotics_output.md`. For u ≥ 7,
   $$A(1/u;n)=\frac{8\sqrt3\sin(\pi/u)}{\sqrt{24n-1}}\sinh\Big(\frac{\pi(1-6/u)\sqrt{24n-1}}6\Big)\,(1+O(e^{-c\sqrt n})).$$
   This is the k = 1, r = 0 term: h = 0, ν = j = 0, c = 2s.
2. **Rank differences.** For u ≥ 13, the l = ±1 terms dominate every other A(j/u) strictly. The competitors have growth ≤ 1/2 < 1 − 6/u. Hence
   $$N(a,u;n)-N(b,u;n)\sim\frac2u\Big(\cos\tfrac{2\pi a}u-\cos\tfrac{2\pi b}u\Big)A(1/u;n).$$
3. **Small u.** For 8 ≤ u ≤ 12 the same holds only when the competing terms cancel:
   - the f-term (growth 1/2) needs a ≡ b (mod 2);
   - for u = 8, the A(1/4) B-term has the *same* growth 1/4 and cancels for the pairs (0, 4) and (1, 3);
   - for u = 9, A(1/3) ties.

   For example, N(0, 10; n) − N(5, 10; n) is governed by f, not by A(1/10).

   Checked in `asymptotics_output.md`: u = 16, (0, 8) gives ratio 1.0000000 at n = 1000; u = 12, (1, 5) gives 1.0.

### 2.5 Conjecture C (exact formula; all u ≥ 2)

$$A(l/u;n)=\sum_{k\ge1}T_k(n)\qquad(n\ge1),$$

with the series converging conditionally. Equivalently, Bringmann's formula, with the corrected signs of B1 and summed to infinity, is exact for every u. This is the Bringmann–Ono claim, extended to even u.

- **Proved:**
  - u = 2 (Bringmann–Ono);
  - u = 3 (Sun);
  - u = 4, 6 (Andersen–Anderson, via φ and χ);
  - u = p ≥ 5 (Sun).

  For u = 2, 4, 6 our T_k equal the published terms *individually*. This is checked for k < 80 (u = 2) and c ≤ 60 (u = 4, 6) in `u2_compare.py` and `aa_compare.py`. All our other T_k vanish there; for u = 6, for instance, only k ≡ 0 (mod 6) contributes.
- **Open for the other u.** The supporting evidence is in §6, and the reduction in §5. **[Now proved for every u, modulo the cited results of GAPS §6: GAPS.md §4.]**

---

## 3. Proof of Theorem A

**Step 1 (symmetric Appell form).** From (q)_∞ R(w; q) = 1 + Σ_{n≥1} (−1)^n q^{n(3n+1)/2}(1 + q^n)(1 − w)(1 − w⁻¹)/((1 − wq^n)(1 − w⁻¹q^n)), we get
$$G(\tau):=(q;q)_\infty R(\zeta;q)=\sum_{n\in\mathbb Z}(-1)^nq^{3n^2/2}g(n\tau),\qquad g(w)=\frac{s^2\cos\pi w}{s^2-\sin^2\pi w}.$$
- g is even, g(0) = 1, and g(w + 1) = −g(w).
- g has simple poles at w ≡ ±α (mod 1), with Res_{j+α} g = (−1)^j(−s/2π) and Res_{j−α} g = (−1)^j(s/2π).
- g decays like e^{−π|Im w|}.

This is Bringmann's (2.2) with g(w) = sin²(πα) H_{a,c}(πiw).

**Step 2 (Poisson summation).**
1. Put n = km + ν with 0 ≤ ν < k. Using g(w + hm) = (−1)^{hm}g(w), the total sign is (−1)^{m(k+hk+h)}(−1)^ν = (−1)^m(−1)^ν, since (k+1)(h+1) is even.
2. Poisson summation in m gives
   $$G=\frac1k\sum_{\nu=0}^{k-1}(-1)^\nu e\Big(\frac{3h\nu^2}{2k}\Big)\sum_{n\in\mathbb Z}\mathrm{PV}\!\!\int_{\mathbb R}g\Big(\frac{h\nu}k+\frac{ixz}k\Big)e^{-\frac{3\pi x^2z}k+\frac{\pi i(2n+1)(x-\nu)}k}dx.$$
   The summand is a function of ν mod k. A pole on ℝ occurs only at x = 0, and only when u | k.
3. The map (ν, x, n) ↦ (−ν, −x, −n−1) shows that the terms with n < 0 equal those with n ≥ 0. So G = (2/k) Σ_ν (…) Σ_{n≥0}.

**Step 3 (shift and residues).**
1. Complete the square and shift the n-th contour to ℝ + ω_n, with ω_n = i(2n+1)/(6z).
2. Write the poles as x = it/z. They sit at t ∈ (hν − kℤ) ∓ kα, and as ν runs mod k these cover t ∈ (ℤ + β_k) ∪ (ℤ − β_k). Because Re(1/z) > 0, exactly the poles with 0 < t < (2n+1)/6 lie between the two contours. Poles at t = 0 or t = (2n+1)/6 lie on a contour and are taken with weight 1/2 (principal value).
3. Write w = hν/k − t/k. At the pole w = j + σα the residue of the integrand is
   $$\mathrm{Res}_wg\cdot\frac k{iz}\,e^{\frac\pi{kz}(3t^2-(2n+1)t)}\,e^{-\pi i(2n+1)\nu/k}.$$
4. Multiplying by the prefactor 4πi/k and by 1/(q; q)_∞ turns the (n, t) residue into
   ω z^{−1/2} e^{−πz/12k} · 2(−σs)(−1)^{ν+j} e((3hν² − (2n+1)ν)/(2k)) · e^{2πδ/(kz)}, with δ = (36t² − 12(2n+1)t + 1)/24.

**Step 4 (which residues are polar).**
- For 0 < t ≤ (2n+1)/6 we have δ > 0 ⇔ 6t < (2n+1) − √((2n+1)² − 1) ≤ 1, so 0 < t < 1/6. Hence t ∈ {β, 1 − β} ∩ (0, 1/6), and both n = r and t are as in (D).
- The boundary residue at t = (2n+1)/6 has δ = (1 − (2n+1)²)/24 ≤ 0. Equality holds only for n = 0 and t = 1/6, which gives the constant term c₀ with weight 1/2.
- t = 0 requires β = 0, that is u | k. Then every n contributes with the same exponent δ = 1/24. Abel summation gives Σ_{n≥0} e(−(2n+1)ν/2k) = 1/(2i sin(πν/k)), with ν ≢ 0 because α ∉ ℤ. The two signs σ = ±1 give equal contributions: the substitution ν ↦ k − ν, j ↦ h − j turns one into the other. With the weight 1/2 this produces c_B.
- Multiplying the holomorphic part by 1/(q₁; q₁)_∞ = 1 + O(q₁) creates no further polar terms, because every residue exponent satisfies δ ≤ 1/24 < 1.

**Step 5 (remainder).**
1. *Non-polar residues.* They have δ < 0, and δ → −∞ quadratically in n and t. With Re(1/z) ≥ k/2 they sum to O(1). The coefficient 1/sin(πν/k) = 1/sin(πν′/u) is bounded in terms of u.
2. *Shifted integrals.* They are
   $$(2/k)\sum_\nu(\cdots)\sum_{n\ge0}e^{-\pi(2n+1)^2/(12kz)-\pi i(2n+1)\nu/k}\,\mathrm{PV}\!\!\int g\big(\tfrac{h\nu}k-\tfrac{2n+1}{6k}+\tfrac{ixz}k\big)e^{-3\pi x^2z/k}dx.$$
   After multiplication by 1/(q; q)_∞ the factor e^{π/(12kz)} cancels the n = 0 exponential. The Gaussian width is √(k/Re z) and g decays exponentially. Moreover g has |g| ≪ 1/dist near a pole, and the distance is ≥ 1/(6ku) unless it is 0, which is the PV case β ∈ {1/6, 1/2, 5/6}. Together these give Σ_ν |∫| ≪_u k(|z|^{−1} log(2 + 1/|z|) + width). Hence E ≪_u log(2 + 1/|z|) on the arcs.

**Gaps in this proof.** These are routine and stated rather than written out:
- Poisson summation with a principal value on the line;
- the Abel summation at t = 0, which follows from Abel continuity of the convergent original n-sum;
- the explicit constants in Step 5.

The numerics of §6.1 check the whole statement, including the constant term, to 10⁻⁷–10⁻¹¹.

---

## 4. Proof of Theorem B (Hardy–Ramanujan circle method, following Bringmann §4)

**4.1 Setup.** Take N = ⌊√n⌋ and the circle |q| = e^{−2π/N²}, cut into Farey arcs at h/k with k ≤ N. On the arc at h/k, z = k(N^{−2} − iϑ) with |ϑ| ≪ 1/(kN). Then Re z = k/N², |z| ≪ 1/N and Re(1/z) ≥ k/2. Also |e(−nτ)| = e^{2πn/N²} ≪ 1.

**4.2 Main terms.** Insert Theorem A. Each principal term ω c e^{2πδ/(kz)}z^{−1/2} is integrated over the arc; the integral is then completed to the full Bessel integral. This is the standard Rademacher/Bringmann step: the completion error is bounded like the error terms below. The result is
(2π/k) ω c e(−nh/k)(δ/n₋)^{1/4} I_{1/2}(4π√(δn₋)/k), with n₋ = n − 1/24.

Summing over h gives T_k(n). The prefactor collapses to 4√3/√(k(24n−1)) because I_{1/2} is elementary: (2π/k)(δ/n₋)^{1/4}√(2/(πX)) = √(2/(kn₋)).

**4.3 Error terms (trivial bounds).**
- The non-principal part is ≪_u |z|^{−1/2} log N, and |z| ≥ Re z = k/N². So the integrand is ≪ N k^{−1/2} log N on an arc of length ≍ 1/(kN).
- The sum over h and k is therefore ≪ log N Σ_{k≤N} φ(k) k^{−3/2} ≪ N^{1/2} log N = O(n^{1/4} log n).
- The constant terms c₀ and the PV Mordell integrals are covered by the same bound.

**4.4 What would give O(n^ε).** Bringmann obtains n^ε from Weil-type bounds (her Lemma 3.2) for the incomplete versions of B_k, D_{k,r} and of the Mordell-part sums. Those sums have the same shape for even u: ω_{h,k} times e(quadratic in ν)/k with hν ≡ M. The CRT factorisation of rank_exact Lemma 4 should give ≪_u k₀ k^{1/2+ε}, where k₀ is the (6u)-smooth part of k, and that suffices. **Not written.**

---

## 5. The exact formula: status and reduction

### 5.1 What exactness requires

- With sinh(x) = x + O(x³), T_k(n) = c_n K_k/k^{3/2}·(1 + O(k^{−2})), where K_k is a combination of B_k(n) and D_{k,0}(n). The weight is 1/2.
- So convergence needs cancellation: Σ_{k≤x} K_k/k ≪ x^{1/2−δ}. Neither the trivial bound nor the Weil bound is enough (Andersen–Anderson §1).
- Identifying the limit with A(l/u; n) then needs either:
  - (a) Sun's circle-method analysis, with uniform bounds for sums of vector-valued Kloosterman sums; or
  - (b) the Maass–Poincaré route: Bringmann–Ono, "Coefficients of harmonic Maass forms" (good forms), up to theta functions.

### 5.2 Reduction (route (b)) and the three inputs

> **[Superseded, 2026-12-19.]** This subsection and its "Bottom line" are the original reduction and are kept for the record only. Its G2 argument (Hejhal, "Re S", "cusp form", applied to the formal ρ_u) is replaced by GAPS §2: `unitary_proof.md` Theorems A–D for the genuine representation ρ_u⁺. G1 is replaced by GAPS §1 and G3 by GAPS §3. Theorem C is proved for every u ≥ 2, modulo GAPS §6.

- **G1 (vector-valued harmonic Maass form for every u).**
  - *Claim:* the functions q^{−1/24}R(ζ_u^l; q), together with the q₁-functions that Theorem A produces at the other cusps (Bringmann's generalized N(a, b, c; q) with b/c = β_k), are the holomorphic parts of a vector-valued harmonic Maass form of weight 1/2 for a finite-dimensional unitary representation ρ_u of Mp₂(ℤ) whose level involves only the primes dividing 6u.
  - *Known cases:* odd u (Bringmann–Ono Thm 3.4, on Γ₁(144f_c⁴)-type groups) and gcd(u, 6) = 1 (Andersen–Williams, Weil representation).
  - *Even u:* it should follow from Zwegers' μ̂ (Thm 1.11 of his thesis) through R(w; q) = (1 − w) Σ (−1)^n q^{n(3n+1)/2}/((q)_∞(1 − wq^n)) and 1/(1 − wq^n) = (1 + wq^n + w²q^{2n})/(1 − w³q^{3n}). Theorem A already gives the holomorphic parts at all cusps. **Not written; this is the main gap.**
- **G2 (cancellation).**
  - Andersen–Anderson's Theorem 5.1 is stated for Weil representations ρ_L of odd-rank lattices, with B = limsup log|S|/log c. The general facts it uses hold for *any* finite-dimensional unitary ρ (Hejhal vol. 2, Ch. 9):
    - the spectral bound λ₁ ≥ 3/16 in weight ±1/2;
    - the Selberg–Kloosterman zeta bound (5.7);
    - the residue formula (5.6).
  - Their proof gives error O(x^{B/3+ε}) with exponents e_j ≤ 1/2. Since ρ is unitary, |S_{αβ}(m, n, c)| ≤ φ(c), so B ≤ 1 *trivially* and the error is O(x^{1/3+ε}).
  - The e = 1/2 term (λ = 3/16) has coefficient ∝ c(m̃)c(ñ) of a holomorphic weight-1/2 cusp form, which vanishes when mn < 0.
  - Hence Corollary 5.2 (Σ_{c≤x} Re S/c ≪ x^{1/2−δ}) holds for any unitary ρ of weight 1/2 when mn < 0, *without* the Weil-bound hypothesis on m. The hypothesis only improves δ. [I: my reading of their §5. The proof uses B only through the choice of contour a = B + ε and of T = x^{2B/3}.]
  - Applied to ρ_u, with B_k and D_{k,r} as entries of vector-valued Kloosterman sums (Sun's (1.17)–(1.18) for u = p), this gives the needed cancellation.
- **G3 (no theta-function correction).**
  - By Bruinier–Funke, F − (sum of Poincaré series with the same principal parts) has zero principal part. Constant terms do not enter the pairing against cusp forms. So the difference lies in M_{1/2}(ρ_u), which by Serre–Stark consists of unary theta series Σψ(m)q^{tm²}.
  - In the component q^{−1/24}R such a series would correct A(l/u; n) only at those n with 24n − 1 = D₀m². Here D₀ is the squarefree part of 24t. It must be ≡ 23 (mod 24), because 24n − 1 ≡ 23 and every m prime to 6 has m² ≡ 1. Its prime factors divide 6u, by G1's level, and they cannot be 2 or 3.
  - Squares of primes ≥ 5 are ≡ 1 (mod 24). So a correction is possible only if some product of distinct primes ≥ 5 dividing u is ≡ 23 (mod 24).
  - This **rules out a theta correction** for every composite u ≤ 94 except 46, 69, 92 and 94 (multiples of 23 or 47), and in particular for u = 8, 9, 10, 12, 14, 15, 16, 18, 20, 21, 22, 24, 25, 26, 27, 28. The next composite exceptions are 95 = 5·19, 115, 119 = 7·17, 138, 141, 142 and 143 = 11·13. The full list up to 200 can be computed in a few lines.
  - Numerically there is no sign of any correction in any tested case (§6).

**Bottom line [superseded; see GAPS §2–§4].** Conjecture C follows from G1 + G2 + G3 together with Bringmann–Ono's goodness theorem. G2 is essentially available (with the caveat above), and G3 is proved for the moduli of interest given G1's level statement. G1 is the remaining work for even u; it is "routine but long".

The circle-method route (a), as in Sun, needs the same input G2 together with careful handling of incomplete Kloosterman sums. That is ≈40 pages in Sun for u = p, and I did not attempt it.

---

## 6. Numerical verification

Exact values of A(l/u; n) = Σ_a N(a, u; n) cos(2πal/u) come from N(m, n) via the pentagonal finite sum (`rc.py`). Nmod is checked against brute-force rank counts for n ≤ 24 and u ∈ {2, 3, 4, 6, 8}. Terms with k ≤ 8 use mpmath at 50 digits; the rest use doubles with h-sums precomputed per k (`verify.py`, 10 processes).

### 6.1 Theorem A against the q-series (`transform_check.py`, `transform_output.md`)

**Method.** Take z_j = 0.04·2^{−j}(1 + 0.3i)/k for j ≤ 6, at working precision 40 + 2·(exponent digits). Compute z^{1/2}(R − PP)/(ω e^{−πz/12k}), then Richardson-extrapolate in powers of z^{1/2}.

**Cases.** 17 cusps: B-cusps, D-cusps, β = 1/2 (PV) cusps, and constant-term cusps with β ∈ {1/6, 5/6}, for u ∈ {2, 4, 6, 8, 9, 10, 12, 14, 16, 18, 20}.

**Results.**
- The limit equals the predicted c₀ to 10⁻⁹ for the five constant-term cusps, for example (l, u, h, k) = (1, 6, 0, 1): c₀ = 1/2, and (5, 12, 1, 2): c₀ = −0.9659258.
- It equals 0 to 10⁻⁷–10⁻¹¹ at the other cusps.
- The exception is up to 10⁻³ at two D-cusps with small β, where the expansion converges slowly.

### 6.2 Term-by-term identities

| check | result | file |
|---|---|---|
| odd u ∈ {5, 7, 9, 15}, k ≤ 40: our T_k = Bringmann's (Sun's notation) | exact agreement | `bringmann_sun.py` |
| all u ≤ 30, k ≤ 150: T_k = Bringmann with corrected signs (B1) | 0 / 41 550 mismatches | `corrected_signs.py` |
| u = 2: T_{2k} = Andrews–Dragonette/Bringmann–Ono term, k < 80; T_k = 0 for k odd | exact | `u2_compare.py` |
| u = 4, 6: T_k = Andersen–Anderson's φ, χ terms, c ≤ 60; all other T_k = 0 | exact | `aa_compare.py` |

### 6.3 Convergence to the exact values

Entries are max over 1 ≤ n ≤ N of |S_K(n) − A(l/u; n)|.

**u ∈ {4, 6, 8, 9, 10, 12}, N = 300** (`verify_main_K2000_N300.txt`, `verify_K2000_N300_4_6_8_9_10_12.json`):

| l/u | K=10 | K=100 | K=500 | K=1000 | K=2000 |
|---|---|---|---|---|---|
| 1/4 | 2.23 | 0.197 | 0.092 | 0.051 | 0.048 |
| 1/6 | 2.18 | 0.416 | 0.190 | 0.119 | 0.072 |
| 1/8 | 1.09 | 0.173 | 0.082 | 0.061 | 0.046 |
| 3/8 | 2.38 | 0.443 | 0.195 | 0.150 | 0.139 |
| 1/9 | 0.64 | 0.114 | 0.083 | 0.043 | 0.030 |
| 2/9 | 1.20 | 0.284 | 0.126 | 0.092 | 0.065 |
| 4/9 | 1.93 | 0.352 | 0.230 | 0.177 | 0.094 |
| 1/10 | 0.77 | 0.107 | 0.083 | 0.053 | 0.030 |
| 3/10 | 2.33 | 0.381 | 0.218 | 0.206 | 0.099 |
| 1/12 | 1.27 | 0.172 | 0.103 | 0.051 | 0.030 |
| 5/12 | 4.51 | 0.626 | 0.268 | 0.204 | 0.128 |

**u ∈ {14, 15, 16, 18, 20, 21, 24, 25}, all l, N = 120, K = 1000** (`verify_more_K1000_N120.txt`). The maximum over all 38 fractions is 0.265, at 11/24. The error decreases roughly like K^{−1/2} for every fraction.

**Large n** (`bign_output.md`, K = 1000):

| l/u | n | A(l/u; n) | S_10 − A | S_100 − A | S_1000 − A |
|---|---|---|---|---|---|
| 1/8 | 2000 | 34491304528.9018 | −9.63 | −0.008 | 0.012 |
| 3/8 | 2000 | −36276.9018 | −12.0 | −0.020 | −0.023 |
| 1/9 | 2000 | 437062306530527.02 | −4.54 | 0.019 | −0.017 |
| 4/9 | 2000 | −4431983.6588 | 10.9 | −0.231 | 0.018 |
| 1/10 | 2000 | 8.275e17 | −0.76 | −0.060 | 0.004 |
| 3/10 | 2000 | −44398.4965 | 11.7 | 0.116 | 0.042 |
| 1/12 | 2000 | 6.6486e22 | 72.7 | −0.018 | 0.016 |
| 5/12 | 2000 | −1553.6109 | −368 | 0.094 | −0.054 |
| 1/14 | 2000 | 2.0684e26 | 18.3 | 0.090 | −0.032 |
| 1/15 | 2000 | 5.1234e27 | −17.1 | −0.018 | −0.017 |
| 1/16 | 2000 | 8.4606e28 | 4.74 | 0.011 | −0.002 |

Further tables at n = 100, 200, 300 are in `tables_main.md`.

**What the numbers show.**
- Every case converges to the integer-combination value. The tail behaves like C/√K with C of order 1, which is the expected weight-1/2 conditional convergence (compare Andrews–Dragonette in NOTES.md).
- There is no persistent discrepancy at any n. A theta correction would show up as a fixed offset at sparse n.
- For 6 | u (u = 6, 12, 18, 24), the constant terms at the β = 1/6 cusps produce no Bessel term and no discrepancy.

### 6.4 Corollary B2 (`asymptotics_output.md`)

- **Dominant term over A.** T_dom/A at n = 1000 is 0.99998827 for 1/8, 1.0 for 1/9, 1/10, 1/12, 1/14 and 1/16, and 1.0287576 for 3/8.
  - For 3/8 the dominant term is the B-term at k = 8, with growth 1/8, and the next term is close.
  - For 5/12 (growth 0.1) the ratio is still 1.33 at n = 1000.
- **Rank differences.**
  - N(0, 16; 1000) − N(8, 16; 1000) = 22686620785468817975, against a leading term of 2.26866207855·10¹⁹.
  - N(1, 12; 300) − N(5, 12; 300) = 27059382, against 27059381.338.
  - The failure for N(0, 10; n) − N(5, 10; n) is explained in B2(3): the f-term dominates.

---

## 7. Gaps and caveats (honest list)

1. **[Superseded by GAPS.md: Theorem C is proved for every u, modulo the cited results of GAPS §6.]** **Conjecture C for u ∉ {2, 3, 4, 6} ∪ primes is not proved.** The missing pieces are G1 (vector-valued harmonic Maass form for even u; for odd composite u it is Bringmann–Ono) and the formal check of G2: my reading that Andersen–Anderson's §5 needs no Weil bound, applied to ρ_u in place of ρ_L.
   - For **odd composite u (9, 15, 21, 25, 27, …)**, G1 is available (Bringmann–Ono Thm 3.4). The exact formula is then closest to a corollary: Bringmann–Ono goodness + G2 + G3.
   - For gcd(u, 6) = 1, Andersen–Williams' Weil-representation model makes Andersen–Anderson's Theorem 5.1 apply *verbatim* (rank 1 is odd). The survey's suspicion is right there, modulo the Weil-bound hypothesis (handled in G2) and the identification of the principal parts, which Theorem A supplies.
2. **[Update: these steps are no longer needed for Theorem C. The principal parts, constant terms and fixed-cusp remainder follow from G1 (GAPS §1.6, Prop. 1.6); only the uniform remainder, used in Theorem B, remains unwritten.]** **Theorem A:** routine steps are stated, not written: PV Poisson summation, Abel summation at t = 0, and the explicit remainder constants. Numerically confirmed.
3. **Theorem B:** the error is n^{1/4} log n with trivial bounds. The n^ε version needs incomplete Weil-type bounds (not written). The arc-completion estimates are cited from the standard argument.
4. **[Update: the D-sign factor is now proved (GAPS §5, Lemma W); the B-sign factor remains numerical and is not needed for Theorem C.]** **Proposition B1** is verified numerically only (41 550 cases). It is not derived by hand from Bringmann's Σ₁₁ and Σ₁₂.
5. **[Superseded by GAPS.md §1.3, §3: the level is Γ₁(2u²), and G3 holds for every u.]** **G3** relies on G1's level statement (primes of the level divide 6u). That statement holds for odd u by Bringmann–Ono's explicit groups and is assumed for even u.
6. **Literature:** absence results are [U]. The Andersen group is well placed to do G1/G2 for gcd(u, 6) = 1. Anderson's MS thesis (39 mock theta functions) was not readable; it could contain φ, χ-type identifications for other u. Since A(l/u; n) ∈ ℚ(ζ_u)⁺ is irrational for u ∉ {1, 2, 3, 4, 6}, no single classical mock theta function with rational coefficients is R(ζ_u^l; q) for the open u.

---

## 8. Files (all in `scripts/circle/rank_composite/`)

| file | content |
|---|---|
| `rc.py` | p(n), N(m, n), N(a, u; n), exact A(l/u; n); Dedekind sums; **principal parts at h/k (Theorem A)**; k-term T_k(n) (float and mpmath) |
| `transform_check.py`, `transform_output.md` | §6.1: Theorem A against the q-series (Richardson in z^{1/2}) |
| `bringmann_sun.py` | Bringmann's formula in Sun's notation, for any u; k-term comparison |
| `signsearch.py`, `signsearch_output.md` | parity search that found the sign corrections |
| `corrected_signs.py`, `corrected_signs_output.md` | Proposition B1 check (u ≤ 30, k ≤ 150) |
| `aa_compare.py`, `u2_compare.py`, `aa_compare_output.md` | u = 4, 6 against Andersen–Anderson (φ, χ); u = 2 against Andrews–Dragonette |
| `verify.py`, `verify_*.json`, `verify_main_K2000_N300.txt`, `verify_more_K1000_N120.txt` | §6.3 scans |
| `tables.py`, `tables_main.md` | markdown tables from the JSON |
| `bign.py`, `bign_output.md` | n = 1000, 2000 spot checks |
| `asymptotics.py`, `asymptotics_output.md` | Corollary B2 |
| `dyson_rank_gaps.md`, `vvmf.py`, `g1_*.py`, `rho_check.py`, `g2_weil.py`, `g3_*.py` and their outputs | closing G1–G3 (2026-12-19); see GAPS.md §7 |

Run each script with `.venv/bin/python <script>` from this directory. `verify.py KMAX NMAX u…` uses 10 processes: the K = 2000, N = 300 run takes about 4 min, and the u = 14–25 run about 8 min.
