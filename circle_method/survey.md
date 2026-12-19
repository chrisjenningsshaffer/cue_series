# Survey: Fourier-coefficient formulas for mock and mixed mock modular forms

The question is which mock modular forms (and mixed, false and higher-depth relatives) have exact formulas or asymptotic expansions for their coefficients, and which natural targets are still open for a new circle-method project.

Compiled 2026-12-18. Sources: arXiv full texts (copied to `papers/circle/`, with `.txt` extracts), the article collection, arXiv abstract pages and web search.

**Verification labels**, used throughout:
- **[T]**: verified from the paper's own text (theorem statement, intro or remarks that I read).
- **[A]**: verified from the paper's abstract only.
- **[S]**: stated by a *secondary* source, i.e. another paper's literature review or a search-engine summary; not checked against the original.
- **[I]**: my inference; not stated anywhere I read.
- **[U]**: unverified or unknown. The absence of a result is always [U], because the search cannot be exhaustive.

---

## 0. The big picture (read this first)

1. **Pure weight-1/2 mock theta functions are essentially done.**
   - Andersen and Anderson (arXiv:2509.02777, 2025; Res. Number Theory 12, art. 26, 2026 [S]) prove convergent Rademacher-type exact formulas for all 17 functions of Ramanujan's last letter plus ω(q) [T].
   - Anderson's BYU MS thesis (2025) claims the same for **39** mock theta functions [A of the thesis record]. Which 39 is [U]: the PDF sits behind Cloudflare and I could not download it. Read it before choosing any classical mock theta function as a target.
   - Sun did the sixth-order γ, equivalently rank mod 3 [A, plus the footnote in 2509.02777 [T]].
   - Klein–Kupka give *algebraic* (trace) formulas for orders 2, 3, 5, 6, 7, 8 and 10 [T].
2. **What blocks exactness at weight 1/2 is convergence, not the main terms.**
   - The Bessel terms are I_{1/2}(x) ~ sinh x. The Weil bound |A_c| ≪ c^{1/2+ε} is *not* enough (2509.02777, §1 [T]).
   - One needs cancellation in Σ_{c≤x} A_c(n)/c ≪ x^{1/2−δ}. The routes so far:
     - Hooley's method: Bringmann–Ono 2006.
     - Spectral theory: Ahlgren–Dunn 2019; Ahlgren–Andersen 2016.
     - Goldfeld–Sarnak in uniform form: Sun 2023–26.
     - Goldfeld–Sarnak for Weil representations of odd-rank lattices: Andersen–Anderson 2025.
   - Bringmann–Ono's general theorem ("Coefficients of harmonic Maass forms", 2012) is unconditional only in weight ≤ 0. At weight 1/2 it is **conditional**: it assumes the form is "good", meaning each Maass–Poincaré series in its principal part converges, and the formula holds only up to theta-function coefficients [T, Thm 1.2 and remarks].
3. **Mixed mock forms of weight 0 are where the action has been since 2023.** Bridges–Bringmann (p₂(n), 2023), Mauth (1-lower-run overpartitions, 2023) and Rausch (pod₂(n), 2026) give exact formulas using the Bringmann–Mahlburg extension, Kloosterman bounds and bounds for Mordell integrals [T]. Each of these papers is a template that can be followed for other weight-0 products.
4. **Negative overall weight converges absolutely.** Bringmann–Manschot (weight −3/2, 2010/13) and Bringmann–Nazaroglu (U(3) Vafa–Witten, depth two, 2018) [A]. Bringmann–Craig–Nazaroglu say their false-indefinite machinery gives exact formulas immediately when the overall weight is < −1 [T, §8].
5. **Mixed mock forms of weight 1/2 (strongly unimodal sequences, concave compositions, parity-separated partitions) have no exact formulas.**
   - Bridges–Bringmann: "This is likely a difficult problem, as unlike for f(q) there is no theory of Poincaré series for mixed mock modular forms" [T, Remark (1) of 2304.01377].
   - Bringmann–Craig–Nazaroglu: at overall weight 1/2 "exact formulas from the Circle Method are not expected" [T].

---

## (a) Table of results obtained

Key to the "type" column:
- **lead**: leading asymptotic only.
- **exp**: asymptotic expansion, either in powers of n times the main exponential, or with a polynomial or n^ε error after the exponentially large terms.
- **exact**: convergent exact formula.
- **alg**: finite algebraic formula (traces of singular moduli).

Methods:
- **HRR**: Hardy–Ramanujan–Rademacher circle method.
- **BM-ext**: the Bringmann–Mahlburg extension for products of a modular form and a mock form.
- **Wright**: Wright's variant (major arc at q = 1 plus a minor-arc bound).
- **Ingham**: Tauberian theorem.
- **MP**: Maass–Poincaré series.
- **lift**: theta lift (Bruinier–Funke, or Millson).

### A. Classical mock theta functions, one by one

| Object | Type | Method | Reference | Label |
|---|---|---|---|---|
| 3rd order f(q) | exp: about √n exponential terms, error O(√n log n) | HRR plus Watson's transformations | Dragonette, Trans. AMS 72 (1952) | [T] (as summarized in 2509.02777) |
| 3rd order f(q) | exp, error O(n^ε); conjectured exact (Andrews–Dragonette) | HRR | Andrews, Amer. J. Math. 88 (1966) | [T] |
| 3rd order f(q) | **exact** (Andrews–Dragonette conjecture), conditionally convergent | MP (weight 1/2) plus Hooley-type Kloosterman cancellation | Bringmann–Ono, Invent. Math. 165 (2006) | [T] (from 2509.02777 and 0708.0691) |
| 3rd order f(q) | power-saving error for Andrews' truncation; the series is **not absolutely** convergent (Andrews' second conjecture) | spectral theory of half-integral weight Maass forms | Ahlgren–Dunn, Math. Ann. 374 (2019), arXiv:1806.01187 | [A] |
| f(q), ω(q) | alg | Kudla–Millson and Millson lifts | Bruinier–Schwagenscheidt, J. Algebra 478 (2017), arXiv:1607.02701 | [A] |
| 3rd order ω(q) | **exact** | MP plus a vector-valued form built from f and ω, following Bringmann–Ono | Garthwaite, IJNT 4 (2008) 1027–1042 | [S] (2509.02777 intro; Garthwaite's slides) |
| 3rd order f, ω, χ, φ, ψ | **exact**: 2π d_n^{-1/4} Σ_c A_c(n\|ϑ)/c · I_{1/2}(π√d_n/(Nc)) | Millson lift, then traces of Poincaré series; Goldfeld–Sarnak for Weil-representation Kloosterman sums (§5) | Andersen–Anderson, arXiv:2509.02777 (2025), Thm 1.1 | [T] |
| 5th order (all 10: f₀, f₁, F₀, F₁, φ₀, φ₁, ψ₀, ψ₁, χ₀, χ₁) | **exact**, N = 60 | same | 2509.02777, Thm 1.2 and Thm 4.3; χ₀, χ₁ via identities (1.9)–(1.10) | [T] |
| 7th order F₀, F₁, F₂ | **exact**, N = 42 | same | 2509.02777, Thm 1.3 | [T] |
| 6th order γ(q) = R(ζ₃; q) (rank mod 3) | **exact** | circle method plus uniform bounds for sums of half-integral-weight Kloosterman sums | Q. Sun, Forum Math. 37 (2025), arXiv:2305.19651; same-sign case arXiv:2309.05233 | [A] |
| 39 mock theta functions (list not seen; likely orders 2, 3, 6, 8 beyond the 18 above) | exact, as Andrews-type series and as traces of Poincaré series; five new vector-valued completions | as in 2509.02777 | G. Anderson, MS thesis, BYU (2025), ETD 10965/11031 | [A] for the count; [U] for which functions, which orders, and whether order 10 is included |
| 22 functions of orders 2, 3, 6, 8 (completions), plus 5, 7, 10 | alg | Millson lift | Klein–Kupka, Ramanujan J. 56 (2021), arXiv:1912.08565 (§§3.1–3.7) | [T] |
| 10th order φ, ψ, X, χ | completions and transformations only (no coefficient formula) | Hecke-type identities, Zwegers | Moore, arXiv:1207.0909 | [A] |
| 2nd order A, B, μ; 8th order S, T, U, V | radial (q → root of unity) asymptotics only, no coefficient asymptotics | — | McIntosh, Canad. Math. Bull. (2007); Gordon–McIntosh, J. London Math. Soc. (2000) | [T] (local copies, grep) |
| Weil-representation forms for (N, ε) = (10, ε₂), (22, ε₂), (46, ε₂), (70, ε₂ε₅ε₇) | the formula appears to give integers, but **no known mock theta function** matches | — | 2509.02777 §1, an open curiosity | [T] |

The identity γ(q) = R(ζ₃; q) is my own check [I, verified by computation]: (ζ₃q)_n(ζ₃^{-1}q)_n(q)_n = (q³; q³)_n.

### B. Weight-1/2 mock forms coming from partition statistics (pure mock, at roots of unity)

| Object | Type | Method | Reference | Label |
|---|---|---|---|---|
| Rank A(a/c; n), N(a, c; n), c odd | exp, error O_c(n^ε); remark: exact formulas obtainable "in principle"; even c "could be done", but is not | HRR plus the Bringmann–Ono transformation law | Bringmann, Trans. AMS 361 (2009), arXiv:0708.0691, Thm 1.1 | [T] |
| N(r, t; n), t odd | **exact up to theta coefficients, conditional on "good"** (sketch) | MP | Bringmann–Ono, "Coefficients of harmonic Maass forms", Dev. Math. 23 (2012) 23–38, Thm 1.3 | [T] |
| A(ℓ/p; n), every prime p ≥ 5 | **exact**: Bringmann's formula summed to infinity, with vector-valued Kloosterman sums | circle method plus spectral bounds | Q. Sun, Trans. AMS 379 (2026), arXiv:2406.06294 | [T] (abstract and intro) |
| A(ℓ/5; n), A(ℓ/7; n) | vanishing of Kloosterman sums gives a new proof of Dyson's conjectures | — | Q. Sun, arXiv:2406.07469 | [A] |
| Rank at roots of unity of order coprime to 6 | vector-valued mock theta functions for the Weil representation of a rank-one lattice (structural, no coefficient formula) | — | Andersen–Williams, arXiv:2212.08574 | [A] |
| N(m, n), rank fixed at m | lead/exp, uniform for \|m\| ≤ √n log n/(π√6) | Wright, extended | Dousse–Mertens, Acta Arith. 168 (2015), arXiv:1406.6848 | [A] |
| M(m, n), crank fixed at m (Dyson's crank-distribution conjecture) | asymptotics uniform in m | Wright, inverse theta | Bringmann–Dousse, Trans. AMS 368 (2016) | [A] |
| Overpartition rank N̄(a, c; n), all c ≥ 2 | exp (Bringmann-style); equidistribution | HRR | Ciolan, JMAA (2020), arXiv:1904.07055 | [A]; [U] for the exact error term |
| Overpartition rank and M₂-rank differences at c = 2 | **exact**, in Hurwitz class numbers (weight 3/2: f̄(−q) = −16H(q) − Θ³/3) | Zagier–Eisenstein series | Bringmann–Lovejoy, IMRN (2007), arXiv:0712.0631 | [T] |
| M₂-rank of overpartitions N̄₂(a, c; n) | **lead** only | Ingham | Zhang–Zhong, arXiv:2206.02167 | [A] |
| M₂-rank of partitions without repeated odd parts | asymptotics | circle method | R. Mao, J. Number Theory 166 (2016) | [A] (local) |
| M₂-rank (same partitions): moments, and values at roots of unity | exp (several exponential terms) | HRR plus BM-ext | Jennings-Shaffer–Reihill, Ramanujan J. 52 (2020), arXiv:1805.11319 | [T] |
| M_d-rank of overpartitions (d ≥ 1) | weight-1/2 harmonic Maass form with exact transformations; **no asymptotics** | — | Jennings-Shaffer–Swisher, JMAA 466 (2018) | [T]; absence of asymptotics [U] |
| spt(n) | exp | circle method | Bringmann, Duke Math. J. (2008) | [S] (1504.02500 intro) |
| spt(n) | **exact**, conditionally convergent; Bessel terms I_{1/2} − I_{3/2} | Bruinier–Funke lift, plus Goldfeld–Sarnak for weight-1/2 Kloosterman sums | Ahlgren–Andersen, Adv. Math. 289 (2016), arXiv:1504.02500 | [A] |
| spt(n) | effective error term | explicit Kloosterman bounds | O. González, J. Number Theory (2022), arXiv:2006.15504 | [A] |
| Rank and crank moments | exp | HRR | Bringmann–Mahlburg–Rhoades, arXiv:0903.1297 | [A] |
| Rank and crank moments | exp | HRR | Bringmann–Mahlburg–Rhoades, Math. Proc. Camb. Phil. Soc. 157 (2014) | [A] |
| Positive rank and crank moments | exp | HRR | Bringmann–Mahlburg, Trans. AMS (2014), arXiv:1205.2155 | [A] |
| Higher (Garvan T-) rank moments | exp | HRR | Waldherr, IJNT 9 (2013) | [A] |
| Overpartition rank moments | exp | circle method | R. Mao, IJNT 10 (2014) | [U] (title only) |
| Positive overpartition moments; ospt | exp | circle method | Zapata Rolón, arXiv:1402.0398 | [A] |
| spt-crank | exp | Wright | R. Mao, JMAA 460 (2018) | [A] |
| Generalized spt (difference of second moments) | lead | probabilistic | Rhoades, JCTA 120 (2013) | [A] |

### C. Mixed mock, mixed false and higher-depth objects

| Object (weight of the product) | Type | Method | Reference | Label |
|---|---|---|---|---|
| p₂(n), partitions without sequences (weight 0: η-quotient × χ(q)) | exp, error O(log n) | BM-ext (introduced here) | Bringmann–Mahlburg, Amer. J. Math. 133 (2011) | [S] (2304.01377) |
| p₂(n) | **exact**: "first exact formula for a mixed mock modular form of weight 0" | BM-ext plus Kloosterman bounds | Bridges–Bringmann, Q. J. Math. 75 (2024), arXiv:2304.01377 | [T] |
| p₂(n) | log-concavity (uses the exact formula) | — | Mauth, arXiv:2306.07459 | [A] |
| G_k(q), partitions without k-sequences | behaviour as q → 1 (the Andrews–Zagier asymptotics) | — | Bringmann–Rhoades–Parry, arXiv:1511.07855 | [A] |
| Distinct-part partitions without sequences | asymptotics | — | Bringmann–Mahlburg–Nataraj, arXiv:1501.02305 | [A] |
| 1-lower-run overpartitions (weight 0) | growth (probabilistic) | — | Bringmann–Holroyd–Mahlburg–Vlasenko, Q. J. Math. 64 (2013) | [T] |
| 1-lower-run overpartitions | **exact** | BM-ext, following Bridges–Bringmann | Mauth, arXiv:2307.10441 | [T] |
| pod₂(n) (weight 0: η-quotient × ρ(q), 3rd order) | **exact** | same | Rausch, arXiv:2604.18241 (2026); the generating function is from Banerjee–Bringmann (to appear) | [T] |
| h_j/η⁶: class numbers over η⁶, rank-2 sheaves on P², SU(2) Vafa–Witten (weight −3/2) | **exact**; the shadow contributes Bessel-integral terms | BM-ext, "generalized Rademacher expansion" | Bringmann–Manschot, Amer. J. Math. 135 (2013), arXiv:1006.0915 | [T] (NOTES) |
| U(3) Vafa–Witten on P² (depth two) | **exact** (absolutely convergent) | circle method at depth two | Bringmann–Nazaroglu, Trans. AMS 372 (2019), arXiv:1803.09270 | [A] |
| Vafa–Witten invariants of K3 surfaces (η-quotients, modular) | exact | Rademacher | Johnston–Males, arXiv:2204.05465 | [A] |
| SU(3) Vafa–Witten on P² | modular anomaly through iterated integrals; no coefficient formula | — | Manschot, arXiv:1709.10098 | [A] |
| Unimodal sequences u(n) (mixed false; weight −1/2) | **exact** | false-theta completion plus circle method | Bringmann–Nazaroglu, arXiv:1904.05377 | [A] |
| u(n) | log-concavity | — | Bridges–Bringmann, Res. Number Theory (2023), arXiv:2307.05120 | [A] |
| u(n) | effective asymptotic expansion; higher Turán inequalities | — | Banerjee–Bringmann–Kane, arXiv:2505.15236 | [A] |
| Stacks, convex compositions, Auluck's diagrams | exp | Wright, saddle point | Wright (1971); Bringmann–Mahlburg, arXiv:1308.6813 | [A] |
| Mixed congruence stacks | exp | Wright | Frnka, arXiv:1705.03904 | [A] |
| F_{j,N}/η, singlet-algebra characters (weight-0 mixed false) | **exact**, with a new Kloosterman bound | circle method | Cesana, arXiv:2303.14025 | [T] |
| Strongly unimodal u*(n) (weight 1/2 mixed mock) | exp, error O(n^{1+ε}) | BM-ext | Rhoades, IMRN 2014 no. 3 | [T] |
| Strongly unimodal sequences: rank, peak positions | distributions | — | Bringmann–Jennings-Shaffer–Mahlburg(–Rhoades), arXiv:1806.03217 and others | [A] |
| Concave compositions V(n) (weight 3/2 mock × η⁻², etc.) | exp: leading exponential times a power series; a polynomial error is "possible" but not done | BM-ext | Andrews–Rhoades–Zwegers, Algebra Number Theory 7 (2013) | [T] |
| Concave compositions of even and odd length | exp | Wright | Mainka, Ramanujan J. 39 (2016) | [T] |
| Restricted overpartitions and concave compositions | **lead** (main terms) only | — | Banerjee–Bringmann–Dixit, arXiv:2601.03998 | [A] |
| Partitions separated by parity (8 functions) | **lead** only | Ingham | Bringmann–Craig–Nazaroglu, arXiv:2403.00635 | [A] |
| p^{eu}_{od}(n) (false-indefinite theta / Maass form × η; weight 1/2) | all exponentially growing terms | new circle-method machinery | Bringmann–Craig–Nazaroglu, arXiv:2409.17818 | [T] |
| Further parity-separated variants (weight-3/2 mock representations) | — | — | Punia–Kumar, arXiv:2610.18319 | [A] (abstract snippet only) |
| Schur–Andrews gap partitions (universal mock theta g₃) | exp; asymptotic inequalities | Wright | Bringmann–Mahlburg, arXiv:1307.1800 | [A] |
| Two Bailey-pair mixed mock forms (Lovejoy–Osburn) | exp | Wright plus Tauberian | Garnowski, arXiv:2101.03136 | [A] |
| Unimodal rank generating functions (partial theta) | asymptotic inequalities | Wright, extended | Bringmann–Kim, arXiv:1412.7379 | [A] |
| Kac–Wakimoto characters, s(m\|1)^ | exp, arbitrarily many terms; the non-holomorphic part drives the lower terms | completion plus circle method | Bringmann–Folsom, Proc. AMS 141 (2013) | [T] |
| Kac–Wakimoto characters, sl(m\|n)^ | explicit asymptotic expansion | almost harmonic Maass forms | Bringmann–Folsom, arXiv:1112.4726 | [A] |
| Inverse theta coefficients a_{m,k}(n) (negative-index Jacobi forms) | exp (all polynomial corrections to the leading exponential) | Wright | Bringmann–Manschot, arXiv:1304.7208 | [T] |
| K3 elliptic genus: massive N = 4 multiplicities | **exact** | Maass–Poincaré | Eguchi–Hikami, CNTP 3 (2009), arXiv:0904.0911 | [A] |
| Mathieu moonshine H_g | **exact**: H_g = −2 × Rademacher sum of weight 1/2; convergence through the Selberg–Kloosterman zeta function (§9) | Rademacher sums | Cheng–Duncan, arXiv:1110.3859 | [T] (grep) |
| Rademacher sums of arbitrary weight (review) | exposition | — | Cheng–Duncan, arXiv:1210.3066 | [A] |
| Umbral moonshine H_g^{(ℓ)} | Rademacher-sum identities **conjectured**; module existence proved by Duncan–Griffin–Ono (arXiv:1503.01472) | — | Cheng–Duncan–Harvey, arXiv:1204.2779 | [A]; proof status of the exact formulas in all lambencies [U] |
| Vector-valued Rademacher sums | convergence proved **only for weight w ≤ 0** | — | Whalen, arXiv:1406.0571 | [T] |
| 1/4-BPS dyons on K3 × T² (mixed mock Jacobi forms of negative weight) | "exact asymptotic expansion" | BM-ext / Bringmann–Manschot | Ferrari–Reys, arXiv:1702.02755 | [A] |
| Higher-depth false modular forms (W⁰(p)_{A_n} characters, Ẑ-invariants) | completions only; no coefficient formula found | — | Bringmann–Kaszian–Milas–Nazaroglu, arXiv:2109.00394 and 2101.02902 | [A]; absence of coefficient formulas [U] |

I was asked about Waldherr and Bringmann–Hikami–Lovejoy. I found no coefficient formulas for individual mock theta functions from either [U]. The Waldherr paper I found is on moments of higher ranks.

---

## (b) Open or partially open targets, ranked

Ranking = (how likely a clean new theorem is) × (how natural or citable it is). The first four look best.

1. **Exact formulas (and, first, full asymptotics) for the overpartition M₂-rank N̄₂(a, c; n) and the M_d-rank of overpartitions.**
   - Known: the overpartition rank (d = 1) has Ciolan's asymptotics [A]. The M₂-rank has only Ingham's leading term (Zhang–Zhong) [A]. For the M_d-rank with d ≥ 3 I found no asymptotics [U]. Jennings-Shaffer–Swisher already give the *exact* transformation laws of the weight-1/2 harmonic Maass forms [T].
   - Step 1, a Bringmann-2009-style O(n^ε) expansion, is routine circle method on a pure mock form and almost certain to work.
   - Step 2, exactness, needs cancellation in sums of the resulting vector-valued Kloosterman sums, as in Sun 2406.06294 or Andersen–Anderson §5. Step 2 is the research content.
   - These are Jennings-Shaffer's own objects (Jennings-Shaffer–Swisher; Jennings-Shaffer–Reihill).

2. **Exact formulas for Dyson's rank at composite and even moduli: A(ℓ/u; n) with u composite, or u even ≥ 4.**
   - Known: Sun covers primes p ≥ 5 [T], u = 3 [A] and u = 2 (Bringmann–Ono). Bringmann's asymptotic is only for odd u, and she says even u "could" be done [T]. The Bringmann–Ono general claim is conditional on goodness [T].
   - Andersen–Williams (2212.08574) place R(ζ_u; q) for gcd(u, 6) = 1 in the Weil representation of a rank-one lattice [A]. Andersen–Anderson prove exactly the needed Goldfeld–Sarnak bound for Weil representations of odd-rank lattices [T].
   - So u composite and coprime to 6 may be nearly a corollary [I]. u divisible by 2 or 3 needs new work. The even-u *asymptotics* are themselves apparently unpublished [U].
   - Risk: the Andersen group is ideally placed to do this. Check arXiv before starting.
   - The same applies to the M₂-rank of partitions without repeated odd parts at roots of unity, where Jennings-Shaffer–Reihill give asymptotics [T].

3. **Exact formulas for the fixed-rank and fixed-crank counts N(m, n) and M(m, n), and more generally the inverse-theta and Kac–Wakimoto coefficients.**
   - Σ_n N(m, n)qⁿ = (q)_∞^{-1} Σ_{n≥1} (−1)^{n−1} q^{n(3n−1)/2+|m|n}(1 − qⁿ), and similarly for the crank with q^{n(n−1)/2}. Each is η^{-1} × (partial/false theta of weight 1/2), so a **weight-0 mixed false** form [I, standard identities].
   - That is exactly Cesana's setting [T], and the Bringmann–Nazaroglu false-theta framework applies [I].
   - Only asymptotics are known: Dousse–Mertens, Bringmann–Dousse, Bringmann–Manschot [A/T]. I found no exact formula [U].
   - Needs: the theta functions twisted by (−1)ⁿ, a Kloosterman bound as in Cesana, and uniformity in m if possible.
   - For the higher inverse-theta powers 1/θ^k, the coefficients are negative-index Jacobi coefficients related to partial theta functions (Bringmann–Rolen–Zwegers) [A]. Their exact modular nature for k ≥ 2 (depth, quasi-modularity) is [U] and should be checked first.

4. **Exact formulas for the weight-0 mixed mock members of Andrews' parity-separated family and of the Banerjee–Bringmann(–Dixit) restricted-partition and overpartition families.**
   - Bringmann–Craig–Nazaroglu write that for seven of the eight parity functions "the technology for deriving exact formulas is already developed" [T], yet only Ingham main terms are published [A].
   - The pod₂ paper (Rausch) shows that one function from Banerjee–Bringmann is a template exercise [T].
   - First compute the overall weight of each generating function. Only weight ≤ 0 ones are suitable; weight-1/2 ones belong under item 7.
   - High tractability, moderate novelty. Good for a first project or a student.

5. **Exact formulas for the overpartition and other spt analogues: s̄pt(n), s̄pt₁, s̄pt₂, M2spt(n), ospt, and the spt functions of Andrews–Dixit–Yee.**
   - These are weight-3/2 mock forms whose shadows are theta or eta quotients (Bringmann–Lovejoy–Osburn; Ahlgren–Bringmann–Lovejoy) [S].
   - I found no exact formula [U]. Leading asymptotics follow from the moment asymptotics [I].
   - The Ahlgren–Andersen route (theta lift plus spectral Kloosterman bounds) should adapt at level 2 and level 16 [I].
   - A circle-method route also works for asymptotic expansions. For exactness, the issue is the same as for spt: weight-1/2 Kloosterman cancellation.

6. **Vafa–Witten beyond U(2) and U(3) on P²: U(N ≥ 4) on P² (depth N − 1), and U(2) or U(3) on Hirzebruch surfaces and blow-ups.**
   - The negative weight gives absolute convergence, and the Bringmann–Manschot and Bringmann–Nazaroglu machinery extends [I].
   - Heavy bookkeeping; the novelty is in the higher-depth Mordell integrals. I found no exact formulas beyond U(2) and U(3) on P² and K3 [U].
   - Related: class-number generating functions over other powers of η. Exponent 3 gives weight 0 and needs Cesana/Bridges-style Kloosterman bounds; exponent 2 gives weight 1/2, which is hard.

7. **Weight-1/2 mixed mock: concave compositions V(n), strongly unimodal u*(n), and similar.**
   - Achievable now:
     - Rhoades-type expansions with polynomial error for V(n). ARZ prove only the leading exponential times a power series, remarking that a polynomial error "is possible" [T].
     - The same for the restricted families of Banerjee–Bringmann–Dixit (main terms only [A]).
   - Exact formulas are a long-term, high-risk goal. Both Bridges–Bringmann and BCN flag them as not expected or difficult [T].

8. **Depth-two false modular forms (sl₃ false theta / W⁰(p)_{A₂} characters / Ẑ-invariants, divided by η^k): exact formulas by the circle method.**
   - Completions exist (Bringmann–Kaszian–Milas–Nazaroglu [A]). The Cesana and Bringmann–Nazaroglu step at depth one is done [T/A].
   - Choose characters of negative overall weight first.

9. **Kac–Wakimoto characters: exact formulas.**
   - Only asymptotic expansions are known (Bringmann–Folsom) [T/A]. The characters are mixed (almost harmonic) of negative weight. An absolutely convergent Rademacher-type formula seems plausible [I].

10. **Precision asymptotics or exact formulas for the Bailey-type mixed mock forms (Garnowski: Wright only) and the Schur–Andrews families (Bringmann–Mahlburg: Wright).** Natural follow-ups, with modest interest.

11. **The remaining classical mock theta functions:**
    - order 2: A, B, μ;
    - order 6, except γ;
    - order 8: S, T, U, V;
    - order 10;
    - Watson's third-order ν, ρ, ξ, σ;
    - McIntosh's h and k families and Hickerson–Mortenson's lists.

    Transcendental formulas are very likely in Anderson's MS thesis (39 functions) [A/U], so the novelty is low; read the thesis first. The unidentified integer-valued forms for (N, ε) = (10, ε₂), (22, ε₂), (46, ε₂), (70, ε₂ε₅ε₇) are an amusing side question [T].

12. **The universal mock theta functions g₂ and g₃ as two-variable objects.** Every rational specialization is a weight-1/2 mock theta function, covered by items 2 and 11 [I]. I found no coefficient asymptotics for the two-variable objects [U]. Low priority.

Not recommended:
- Exact formulas for higher rank and crank moments. They are quasimock of positive weight, so the coefficients are not Rademacher-type. N₂(n) is already exact through N₂(n) = 2n p(n) − 2 spt(n) together with Ahlgren–Andersen [I].
- Isolated classical mock theta functions (see item 11).

### Where convergence blocks exact formulas

| Overall weight | Status |
|---|---|
| < 0 | Absolutely convergent once the principal parts and Mordell integrals are bounded. Examples: Rademacher–Zuckerman, Bringmann–Manschot, U(3), Bringmann–Nazaroglu's u(n). |
| = 0 | Needs a Weil- or Salié-type bound for the (often non-standard) Kloosterman sums, as in Rademacher's j(τ), Bridges–Bringmann, Mauth, Rausch and Cesana. A typical paper proves one new Kloosterman bound. |
| = 1/2, pure mock | Conditionally convergent. Needs cancellation in Σ_c A_c/c: Hooley (BO 2006); spectral (Ahlgren–Dunn; Sun); Goldfeld–Sarnak for Weil representations (Andersen–Anderson). Without this, Bringmann–Ono 2012 is conditional. |
| = 1/2, mixed (mock or false-indefinite × modular) | No Poincaré-series theory. The circle method gives all exponentially growing terms with polynomial error (Rhoades; BCN), but an exact formula would need cancellation in sums of Kloosterman sums twisted by Mordell-integral data. Open, and called difficult. |
| = 3/2, mock (spt type) | Exact formulas exist through lifts whose convergence reduces to weight-1/2 Kloosterman cancellation (Ahlgren–Andersen). Overpartition analogues are open. |
| > 3/2 or quasimock | Not Rademacher-type. |

---

## (c) References (arXiv ids verified on arxiv.org where given; otherwise the journal)

- G. E. Andrews, On the theorems of Watson and Dragonette for Ramanujan's mock theta functions, Amer. J. Math. 88 (1966).
- N. Andersen, G. Anderson, Transcendental formulas for the coefficients of Ramanujan's mock theta functions, arXiv:2509.02777. Res. Number Theory 12 (2026) art. 26 [S].
- G. Anderson, Transcendental formulas for the coefficients of Ramanujan's mock theta functions, MS thesis, BYU (2025), ScholarsArchive ETD 10965/11031. Not downloadable here because of Cloudflare.
- N. Andersen, G. Anderson, A. Woodall, The Weil bound for generalized Kloosterman sums of half-integral weight, Forum Math. 37 (2025).
- N. Andersen, C. Williams, An infinite family of vector-valued mock theta functions, arXiv:2212.08574.
- S. Ahlgren, N. Andersen, Algebraic and transcendental formulas for the smallest parts function, Adv. Math. 289 (2016), arXiv:1504.02500.
- S. Ahlgren, A. Dunn, Maass forms and the mock theta function f(q), Math. Ann. 374 (2019), arXiv:1806.01187.
- G. E. Andrews, R. C. Rhoades, S. Zwegers, Modularity of the concave composition generating function, Algebra Number Theory 7 (2013).
- K. Banerjee, K. Bringmann, A. Dixit, Restricted overpartitions and concave compositions: their modularity and asymptotics, arXiv:2601.03998.
- K. Banerjee, K. Bringmann, B. Kane, A generic approach to proving Turán-type inequalities…, arXiv:2505.15236.
- W. Bridges, K. Bringmann, A Rademacher-type exact formula for partitions without sequences, Q. J. Math. 75 (2024), arXiv:2304.01377.
- W. Bridges, K. Bringmann, Log-concavity for unimodal sequences, arXiv:2307.05120.
- K. Bringmann, Asymptotics for rank partition functions, Trans. AMS 361 (2009), arXiv:0708.0691.
- K. Bringmann, On the explicit construction of higher deformations of partition statistics, Duke Math. J. 144 (2008).
- K. Bringmann, W. Craig, C. Nazaroglu, On the asymptotic behavior for partitions separated by parity, arXiv:2403.00635.
- K. Bringmann, W. Craig, C. Nazaroglu, Precision asymptotics for partitions featuring false-indefinite theta functions, arXiv:2409.17818.
- K. Bringmann, J. Dousse, On Dyson's crank conjecture and the uniform asymptotic behavior of certain inverse theta functions, Trans. AMS 368 (2016).
- K. Bringmann, A. Folsom, On the asymptotic behavior of Kac–Wakimoto characters, Proc. AMS 141 (2013).
- K. Bringmann, A. Folsom, Almost harmonic Maass forms and Kac–Wakimoto characters, arXiv:1112.4726.
- K. Bringmann, A. E. Holroyd, K. Mahlburg, M. Vlasenko, k-run overpartitions and mock theta functions, Q. J. Math. 64 (2013).
- K. Bringmann, J. Kaszian, A. Milas, C. Nazaroglu, Higher depth false modular forms, arXiv:2109.00394.
- K. Bringmann, J. Kaszian, A. Milas, C. Nazaroglu, Integral representations of rank two false theta functions…, arXiv:2101.02902.
- K. Bringmann, B. Kim, On the asymptotic behavior of unimodal rank generating functions, arXiv:1412.7379.
- K. Bringmann, J. Lovejoy, Overpartitions and class numbers of binary quadratic forms, arXiv:0712.0631.
- K. Bringmann, J. Lovejoy, Dyson's rank, overpartitions, and weak Maass forms, IMRN (2007).
- K. Bringmann, K. Mahlburg, An extension of the Hardy–Ramanujan circle method and applications to partitions without sequences, Amer. J. Math. 133 (2011).
- K. Bringmann, K. Mahlburg, Asymptotic formulas for stacks and unimodal sequences, arXiv:1308.6813.
- K. Bringmann, K. Mahlburg, Schur's partition theorem and mixed mock modular forms, arXiv:1307.1800.
- K. Bringmann, K. Mahlburg, Asymptotic inequalities for positive crank and rank moments, arXiv:1205.2155.
- K. Bringmann, K. Mahlburg, K. Nataraj, Distinct parts partitions without sequences, arXiv:1501.02305.
- K. Bringmann, K. Mahlburg, R. Rhoades, Asymptotics for rank and crank moments, arXiv:0903.1297.
- K. Bringmann, K. Mahlburg, R. Rhoades, Taylor coefficients of mock-Jacobi forms and moments of partition statistics, Math. Proc. Camb. Phil. Soc. 157 (2014).
- K. Bringmann, J. Manschot, From sheaves on P² to a generalization of the Rademacher expansion, Amer. J. Math. 135 (2013), arXiv:1006.0915.
- K. Bringmann, J. Manschot, Asymptotic formulas for coefficients of inverse theta functions, arXiv:1304.7208.
- K. Bringmann, C. Nazaroglu, An exact formula for U(3) Vafa–Witten invariants on P², Trans. AMS 372 (2019), arXiv:1803.09270.
- K. Bringmann, C. Nazaroglu, A framework for modular properties of false theta functions, arXiv:1904.05377.
- K. Bringmann, K. Ono, The f(q) mock theta function conjecture and partition ranks, Invent. Math. 165 (2006).
- K. Bringmann, K. Ono, Dyson's ranks and Maass forms, Ann. of Math. 171 (2010).
- K. Bringmann, K. Ono, Coefficients of harmonic Maass forms, in Partitions, q-Series, and Modular Forms, Dev. Math. 23 (2012) 23–38.
- K. Bringmann, R. Rhoades, D. Parry, On the Andrews–Zagier asymptotics for partitions without sequences, arXiv:1511.07855.
- K. Bringmann, L. Rolen, S. Zwegers, On the Fourier coefficients of negative index meromorphic Jacobi forms, Res. Math. Sci. 3 (2016).
- J. H. Bruinier, M. Schwagenscheidt, Algebraic formulas for the coefficients of mock theta functions and Weyl vectors of Borcherds products, J. Algebra 478 (2017), arXiv:1607.02701.
- G. Cesana, Fourier coefficients of weight zero mixed false modular forms, arXiv:2303.14025.
- M. Cheng, J. Duncan, On Rademacher sums, the largest Mathieu group, and the holographic modularity of moonshine, arXiv:1110.3859.
- M. Cheng, J. Duncan, Rademacher sums and Rademacher series, arXiv:1210.3066.
- M. Cheng, J. Duncan, J. Harvey, Umbral moonshine, CNTP 8 (2014), arXiv:1204.2779.
- A. Ciolan, Ranks of overpartitions: asymptotics and inequalities, arXiv:1904.07055.
- J. Dousse, M. Mertens, Asymptotic formulae for partition ranks, Acta Arith. 168 (2015), arXiv:1406.6848.
- L. Dragonette, Some asymptotic formulae for the mock theta series of Ramanujan, Trans. AMS 72 (1952).
- J. Duncan, M. Griffin, K. Ono, Proof of the umbral moonshine conjecture, arXiv:1503.01472.
- T. Eguchi, K. Hikami, Superconformal algebras and mock theta functions 2: Rademacher expansion for K3 surface, CNTP 3 (2009), arXiv:0904.0911.
- F. Ferrari, V. Reys, Mixed Rademacher and BPS black holes, arXiv:1702.02755.
- R. Frnka, Asymptotic formulae for mixed congruence stacks, arXiv:1705.03904.
- T. Garnowski, Asymptotics for Bailey-type mock theta functions, arXiv:2101.03136.
- S. Garthwaite, The coefficients of the ω(q) mock theta function, IJNT 4 (2008) 1027–1042.
- O. González, Effective estimates for the smallest parts function, arXiv:2006.15504.
- C. Jennings-Shaffer, D. Reihill, Asymptotic formulas related to the M₂-rank of partitions without repeated odd parts, Ramanujan J. 52 (2020), arXiv:1805.11319.
- C. Jennings-Shaffer, H. Swisher, Mock modularity of the M_d-rank of overpartitions, JMAA 466 (2018).
- D. Johnston, J. Males, Exact formulae and Turán inequalities for Vafa–Witten invariants of K3 surfaces, arXiv:2204.05465.
- D. Klein, J. Kupka, Completions and algebraic formulas for the coefficients of Ramanujan's mock theta functions, Ramanujan J. 56 (2021), arXiv:1912.08565.
- R. Mainka, On some asymptotic formulas in the theory of concave compositions, Ramanujan J. 39 (2016).
- J. Manschot, Vafa–Witten theory and iterated integrals of modular forms, arXiv:1709.10098.
- R. Mao, Asymptotic formulas for M₂-ranks of partitions without repeated odd parts, J. Number Theory 166 (2016).
- R. Mao, Asymptotic formulas for spt-crank of partitions, JMAA 460 (2018).
- L. Mauth, Exact formula for 1-lower run overpartitions, arXiv:2307.10441.
- L. Mauth, Log-concavity for partitions without sequences, arXiv:2306.07459.
- W. Moore, Modular transformations of Ramanujan's tenth order mock theta functions, arXiv:1207.0909.
- N. Punia, R. Kumar, Untrodden pathways in the study of partitions with parts separated by parity, arXiv:2610.18319.
- K. Rausch, A Rademacher exact type formula for pod₂(n), arXiv:2604.18241.
- R. C. Rhoades, Asymptotics for the number of strongly unimodal sequences, IMRN 2014 no. 3, 700–719.
- R. C. Rhoades, Soft asymptotics for generalized spt-functions, JCTA 120 (2013).
- Q. Sun, Uniform bounds for Kloosterman sums of half-integral weight with applications, Forum Math. 37 (2025), arXiv:2305.19651. Same-sign case: arXiv:2309.05233.
- Q. Sun, Exact formulae for ranks of partitions, Trans. AMS 379 (2026), arXiv:2406.06294.
- Q. Sun, Vanishing properties of Kloosterman sums and Dyson's conjectures, arXiv:2406.07469.
- M. Waldherr, Asymptotics for moments of higher ranks, IJNT 9 (2013).
- D. Whalen, Vector-valued Rademacher sums and automorphic integrals, arXiv:1406.0571.
- H. W. J. Zhang, Y. Zhong, Asymptotic formula for the M₂-ranks of overpartitions, arXiv:2206.02167.
- J. M. Zapata Rolón, Asymptotics of higher order ospt-functions for overpartitions, arXiv:1402.0398.

### Files added to `papers/circle/` in this pass

These are arXiv PDFs plus `.txt` extracts:

| Paper | arXiv id |
|---|---|
| Andersen–Anderson | 2509.02777 |
| Sun | 2406.06294 |
| Sun | 2305.19651 |
| Bridges–Bringmann | 2304.01377 |
| Mauth | 2307.10441 |
| Rausch | 2604.18241 |
| Bringmann–Nazaroglu | 1904.05377 |
| Bringmann–Nazaroglu | 1803.09270 |
| Cesana | 2303.14025 |
| Ahlgren–Andersen | 1504.02500 |
| Ahlgren–Dunn | 1806.01187 |
| Klein–Kupka | 1912.08565 |
| Bringmann–Craig–Nazaroglu | 2409.17818 |
| Bringmann–Craig–Nazaroglu | 2403.00635 |
| Garnowski | 2101.03136 |
| Cheng–Duncan | 1110.3859 |
| Whalen | 1406.0571 |
| Banerjee–Bringmann–Dixit | 2601.03998 |
| Banerjee–Bringmann–Kane | 2505.15236 |

These were copied from the article collection, with extracts:
- Mainka
- Rhoades
- Bringmann–Holroyd–Mahlburg–Vlasenko
- Mao (M₂-rank)
- Bringmann–Folsom
- Bringmann–Dousse
- Andrews–Rhoades–Zwegers
- Jennings-Shaffer–Swisher
- the two Bringmann–Lovejoy papers
- Bringmann–Mahlburg–Rhoades (Taylor coefficients)
- Waldherr

The existing extract `coefficients_of_harmonic_maass_forms.txt` is empty: the PDF is a scan, and I read pages 1–8 as images.
