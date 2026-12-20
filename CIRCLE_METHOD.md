# Exact formulas by the circle method

This folder records exact-formula results for coefficients of mock and
mixed false modular forms, obtained by the Hardy–Ramanujan–Rademacher circle
method and its extensions. Each was checked by an independent referee, whose
report is committed beside it. The headline claims below follow the referees'
verdicts, including where they found the significance modest.

| file | content |
|---|---|
| [circle_method/rank_exact_N6.md](circle_method/rank_exact_N6.md) | exact formula for N(m,n) at fixed rank m; Cesana's case N = 6 |
| [circle_method/cesana_family.md](circle_method/cesana_family.md) | Cesana's formula on the whole excluded family N = 6M², and for every N ≥ 2 |
| [circle_method/overpartition_spt.md](circle_method/overpartition_spt.md) | exact formulas for the overpartition spt functions and M2spt |
| [circle_method/overpartition_spt_gaps.md](circle_method/overpartition_spt_gaps.md) | closing the two gaps (G1), (G2) in the proof of Theorems 2–3 |
| [circle_method/bcc.md](circle_method/bcc.md), [circle_method/bcc_gaps.md](circle_method/bcc_gaps.md) | asymptotic and exact formula for the Bringmann–Cossaboom–Craig function P̄(q²)φ(q) |
| [circle_method/dyson_rank.md](circle_method/dyson_rank.md), [circle_method/dyson_rank_gaps.md](circle_method/dyson_rank_gaps.md) | Dyson's rank at every modulus u: principal parts, asymptotics, and the exact formula for every u ≥ 2 |
| [circle_method/m2_rank.md](circle_method/m2_rank.md), [circle_method/m2_rank_gaps.md](circle_method/m2_rank_gaps.md) | the overpartition M₂-rank modulo odd c: asymptotics and the exact formula |
| [circle_method/unitary_proof.md](circle_method/unitary_proof.md), [circle_method/unitary_audit.md](circle_method/unitary_audit.md) | Andersen–Anderson-type cancellation, Poincaré series at s = 3/4 and Bruinier–Funke vanishing for any unitary representation; audit of the citations it replaces |
| `circle_method/referee_*.md` | the referee reports (for the BCC result, a summary of three rounds) |
| [circle_method/survey.md](circle_method/survey.md), [circle_method/notes.md](circle_method/notes.md) | literature survey of circle-method results for mock forms, and background notes |
| `scripts/circle/` | the scripts behind every numerical claim |
| `tests/test_circle_method.py` | runs the fast checks (about 2 min; one more with `--runslow`) |

The write-ups call each other by their working names: "RESULTS" is the main
write-up of each project (`rank_exact_N6.md`, `cesana_family.md`,
`overpartition_spt.md`), and "GAPS" is `overpartition_spt_gaps.md`. The
referees' own scripts are not in the repository; only their reports are.

## 1. Cesana's false theta quotients for every N, and the rank at fixed m

Cesana (arXiv:2303.14025) proved an exact formula for the coefficients
a_{j,N}(n) of the weight-0 mixed false modular forms

```
A_{j,N} = F_{j,N} / eta,   F_{j,N}(tau) = sum_{n = j mod 2N} sgn(n) q^(n^2/4N),
```

under the hypothesis sqrt(N/6) ∉ Z. She asked, as her open question (1),
whether the excluded family N = 6M² can be treated.

**Theorem F** (`cesana_family.md`). The exact formula holds for every N ≥ 2
and every n with n̂ = n + j²/4N − 1/24 > 0. It is a single absolutely
convergent series whose k-th term is Rademacher's Kloosterman sum A_k at
integer shifts times a principal-value integral of a sine kernel against an
I_1 Bessel function. So the excluded family N = 6M² is covered, which answers
her question. It also covers n = 0 when n̂ > 0.

The proof makes the split of the Mordell integral continuous at the endpoint
("subtract 1"). The poles on the boundary of the principal interval, which
caused the exclusion, then cancel. The Kloosterman bound is a short
CRT-plus-Weil argument with classical Kloosterman sums.

**N = 6 and the rank** (`rank_exact_N6.md`). N = 6 is the case the rank needs.
N(m,n), the number of partitions of n with rank m, is a finite combination of
a_{j,6}-type coefficients and a few shifted p(n+s). So Theorem F gives a
single absolutely convergent circle-method series for N(m,n) at fixed m. Its
k = 1 term recovers the Dousse–Mertens asymptotic N(m,n) ~ (β/4) p(n) at fixed
m.

**How much this adds (from the referees).**
- The mathematics is correct in both cases: Theorem F for every N ≥ 2 with
  n̂ > 0, and the N(m,n) formula.
- *The trivial formula.* a_{j,N}(n) is a finite sum of partition numbers, and
  so are N(m,n) and Garvan's N_T(m,n). Substituting Rademacher's series for p
  already gives a single exact series in k, and that series converges faster.
  The value of Theorem F is structural: a circle-method formula for a mixed
  false modular form. It is not a better way to compute.
- For generic N, Theorem F is the same series as Cesana's, in a cleaner form:
  the Kloosterman sums agree in 7505 cases, and all 45 entries of her Table 1
  match. Termwise equality needs one finite identity, which is checked
  numerically but not proved.
- What is new is the family N = 6M², the case n = 0 with n̂ > 0, and the
  Weil-based Kloosterman bound. The referee called it "a correct, modest,
  clean note".
- The application to Garvan's higher rank N_27(m,n), the first statistic in
  the excluded family after the rank, is checked numerically. It inherits the
  trivial-formula caveat.
- Not covered: n̂ = 0 (n = 0, j = M).

Numerical checks: for m = 0, 1, 2, 5 and n ≤ 600, the N(m,n) partial sums at
k ≤ 300 are within 0.01 of the integers. For 363 values of a_{j,N}(n) with
N ∈ {24, 54, 96, 150} and n ≤ 400, they are within 0.0085. The transformation
laws agree with the q-series to 10⁻²⁵ at 63 cusps.

## 2. Overpartition smallest parts functions

The functions are spt̄, spt̄₁ and spt̄₂ (smallest part odd or even), counting
only overpartitions whose smallest part is not overlined, as in arXiv:1402.5098
and 1311.3680; Bringmann–Lovejoy–Osburn's values are twice these. The fourth
function is M2spt.

**Theorem 1** (proved; `overpartition_spt.md` §2). Each function is a class
number term plus a finite divisor-sum convolution of p̄ (or of p_do, the number
of partitions without repeated odd parts). For example,

```
spt̄₂(n) = p̄_o(n) / 4,
spt̄₁(n) = ε(n) + (n/2 + 1/8) p̄(n) − 3 Σ_{k≥1} σ(k) p̄(n − 2k),
M2spt(n) = (−1)^n H(8n − 1) + n p_do(n) − 3 Σ_{k≥1} σ(k) p_do(n − 2k),
```

where p̄_o(n) counts the overpartitions of n with odd rank, and
ε(n) = (−1)^n (2H(n) + r_3(n)/24). Zuckerman's series for p̄ then gives
absolutely convergent exact formulas and full asymptotics. Theorem 1 assembles
published identities (Bringmann–Lovejoy 2009; Bringmann–Lovejoy–Osburn 2010;
Ahlgren–Bringmann–Lovejoy 2011). Its novelty is modest. spt̄₂ = p̄_o/4 seems never
to have been stated, but it follows in two lines from BLO 2010. It answers the
question of 1402.5098 §1.2 for k = 1 only.

**Theorems 2–3** (Ahlgren–Andersen-type formulas; proved modulo cited
results). With S_n(k) the Salié-type sum over the roots of 4y² + n ≡ 0 (mod k),

```
spt̄₁(n) = (π / 4√2) n^(1/4) Σ_{k odd} (K̄_k(n)/k) (I_{1/2} − I_{3/2})(π√n / k),
K̄_k(n) = √k S_n(k),
```

with no class-number term: the class numbers cancel exactly. M2spt has the
same shape with Zagier's sums S_D(c), 16 | c, plus a leftover (−1)^n H(8n−1)/2.
The series converge conditionally, as in Ahlgren–Andersen. The two gaps of the
first proof were closed and refereed (`overpartition_spt_gaps.md`):
- (G1), the power-saving cancellation, reduces through a new exact identity to
  Andersen–Anderson, arXiv:2509.02777, Cor. 5.2, for the Weil representation of
  the lattice L(4).
- (G2) is the Γ₀(2)-modularity of the completed form, checked to 10⁻⁴⁰.

The referee found no remaining mathematical gap. Known minor items:
- AA Cor. 5.2 is a preprint and the only cited route for Theorem 2's (G1).
  Hejhal, App. E, should be cited alongside it. Theorem 3 also has a published
  route, through Ahlgren–Andersen Prop. 7.
- Lemma 4 (the multiplier identity ω²_{h,k}/ω_{2h,k}) is a classical Gauss-sum
  computation, but here it is verified only numerically. It is load-bearing for
  Theorem 2.
- The boxed Bessel form of Theorem 3 needs the p_do formula written out. It
  follows in three lines; the sinh form does not need it.
- There are small errors in GAPS: the sign of λ in Lemma 4 (fixed
  numerically), "k = −1/2 ≡ 3/2", and a garbled coset sentence.

Numerical checks: Theorem 1 holds in exact arithmetic for n ≤ 1000. Theorems
2–3 hold for 1 ≤ n ≤ 600 at truncation k ≤ 2·10⁵, with maximum errors 0.013 and
0.052.

**Literature errors found along the way.**
- Zapata Rolón, arXiv:1402.0398 v3, Thm 1.3(ii): the constant δ_r is off by a
  factor of about 4.3–4.8 for r = 2, 4, 6. For r = 2, Theorem 1 gives the true
  constant 1/(8π) against his 0.1905. The published version (Ann. Comb. 2016)
  was not checked.
- Ahlgren–Bringmann–Lovejoy 2011: ḡ(8τ) should be ḡ(τ) in the M2spt identity.
  This is a harmless typo, confirmed in the published PDF.

## 3. An overpartition parity function of Bringmann–Cossaboom–Craig

Bringmann–Cossaboom–Craig (arXiv:2507.16769; Can. Math. Bull. 69 (2026)),
Thm 1.2(1), show that their modified overpartition parity function has
generating function

```
F(q) = P̄(q²) φ(q) = Σ c(n) q^n,   P̄(q) = (−q;q)_∞/(q;q)_∞,   φ(q) = Σ q^(n²)/(−q²;q²)_n,
```

with φ Ramanujan's third-order mock theta function. F is a weight-0 mixed mock
modular form. The published version of their paper asks for the asymptotics
of these functions (§5, Question (1)).

**Theorem A** (proved; `bcc.md`).

```
c(n) = (3 + (−1)^n)/(12n) · e^(π√(n/2)) · (1 + O(n^(−1/2))).
```

Only the cusps q = ±1 contribute to the leading term, and the ratio 2 : 1
between even and odd n comes from φ(1⁻) = 2 and φ(−1⁺) = 2/3. Corollary C
gives the full asymptotic expansion. It is checked against exact c(n) up to
n = 6000.

**Theorem B** (proved, modulo published results; `bcc.md`, `bcc_gaps.md`).
c(n) is a single, absolutely convergent Rademacher-type series with three
families of terms: odd k, k ≡ 2 mod 4, and 4 | k. The 4 | k terms are pure
I-Bessel terms that come from the singularities of φ at q = ±i. The cited
inputs are:
- Andrews' 1966 transformation laws for the third-order mock theta functions;
- Rademacher's formula for the eta multiplier;
- Weil's bound and Estermann's device;
- Bringmann–Mahlburg's Mordell-integral bounds.

New here are a cancellation of spurious principal parts at k ≡ 2 mod 4 and a
CRT lemma that reduces every Kloosterman sum to a classical one, giving
twisted Weil bounds for all k. At K = 50 the partial sums round to c(n) for
every n ≤ 500. At n = 2000, where c(n) ≈ 10³⁹, the error at K = 320 is below
0.002.

**How much this adds (from the referee).**
- The result is new but routine: it applies the Bridges–Bringmann / Mauth /
  Rausch extension of the circle method. Mauth's lower 1-run overpartition
  function is F(q)(−q;q)_∞.
- *The trivial formula.* c(n) = Σ p̄(m) a_φ(n−2m) is already an exact formula,
  from Zuckerman's series for p̄ and the known formula for the coefficients of
  φ. But it is a double sum, and the formula for a_φ converges only
  conditionally. Theorem B's real advantages are absolute convergence and the
  asymptotics.
- BCC's printed Thm 1.2(2)–(4) disagree with brute-force counts under their own
  definitions; see `bcc.md` §6. Our classification of those families is
  numerical only.

## 4. Kloosterman-sum cancellation for unitary representations

Sections 5 and 6 need three analytic inputs for vector-valued harmonic Maass
forms of weight ±1/2 whose representation is unitary but not a Weil
representation. The literature states them for Weil representations, and the
citations originally used do not cover the case needed (`unitary_audit.md`):
- Whalen's preprint proves only the case of two positive indices.
- The L² continuation arguments do not apply to Poincaré series that grow.
- Andersen–Anderson's §5 (arXiv:2509.02777, an unrefereed preprint) is a sketch.

`unitary_proof.md` proves them for every finite-dimensional unitary ρ of
Mp₂(Z) with ρ(Z) = e(−k/2), k = ±1/2:
- **Theorem A.** For indices of opposite sign, Σ_{c≤x} S_ρ(m,n,c)/c is a
  finite sum of terms x^{2s_j−1} with s_j < 3/4, plus O(x^{1/3+ε}). The term from
  the eigenvalue 3/16 vanishes. Only the trivial bound |S| ≤ c is used. For a
  non-congruence ρ the power saving exists but is not effective.
- **Theorem B.** The harmonic Maass–Poincaré series with a negative principal
  part continues to s = 3/4 with no pole, and its coefficients are the
  Kloosterman–Bessel series.
- **Theorem C.** A Bruinier–Funke-type vanishing.

The theta-correction step in sections 5 and 6 also needs a congruence kernel;
§5 of the file proves that both representations have one. Refereed in two
rounds (`referee_unitary.md`, `referee_unitary_2.md`), with verdict "accepted".

## 5. Dyson's rank at every modulus

Let A(l/u; n) be the coefficients of R(ζ_u^l; q), the rank generating function at
a root of unity. Exact Rademacher-type formulas were known for u = 2
(Bringmann–Ono), u = 3 and primes (Sun), and u = 4, 6 (Andersen–Anderson).

**Theorem C** (`dyson_rank.md`, `dyson_rank_gaps.md`). For every u ≥ 2, l prime to u
and n ≥ 1, A(l/u; n) = Σ_{k≥1} T_k(n), with T_k the explicit closed form of
`dyson_rank.md` §2.1. The series converges in order of increasing k. This
includes the formerly open moduli 8, 9, 10, 12, 14, 15, … and the formerly
exceptional ones 46, 69, 92, 94, 95, 115, 119, ….

The proof has three parts:
- **G1.** The completed rank functions at all u-torsion points form one
  vector-valued harmonic Maass form for an explicit monomial representation
  ρ_u⁺, induced from Garvan's character on Γ₁(u) and restricted to the
  (−i)-eigenspace.
- **Analytic input.** Section 4 applied to ρ_u⁺. The circle-method sums are
  exactly the Kloosterman sums of ρ_u⁺.
- **G3.** A new argument, via Serre–Stark and Shimura's theta inversion, shows
  M_{1/2}(ρ_u⁺) = 0, so there is no theta correction for any u.

T_k^vec = T_k is proved by algebra, so the closed form does not depend on the
unwritten steps of Theorem A. The proof is modulo cited results: Zwegers'
transformation law, Shimura, Serre–Stark, Bruinier's constant, Roelcke and
Duke–Friedlander–Iwaniec (listed in `dyson_rank_gaps.md` §6). Also proved:
- principal parts at every cusp;
- corrected signs in Bringmann's 2009 formula for even u, as an extension of her
  odd-modulus theorem (one sign factor is proved, the other only checked);
- Weil-type bounds.

Theorem B, the asymptotic expansion with error O(n^{1/4} log n), is still a
sketch.

Numerics:
- For u ∈ {4, 6, 8, 9, 10, 12}, all l and n ≤ 300, the partial sums at K = 2000
  are within 0.14 of A.
- At n ≤ 3000, where A ≈ 10³⁴, they are within 0.045.
- The principal parts agree with Theorem A at 210,726 cusps, for u ≤ 120.

Refereed in two rounds (`referee_dyson_rank.md`, `referee_dyson_rank_2.md`),
with no mathematical gap found. No exact formula for composite u other than 4
and 6 was found in the literature through December 2026.

## 6. The overpartition M₂-rank modulo odd c

The generating function of the overpartition M₂-rank at a root of unity is a
single weight-1/2 Appell–Lerch sum; the theta quotient cancels.
- **Theorem 2.** Principal parts at every cusp.
- **Theorem 3** (now unconditional). An asymptotic expansion with error
  O(n^{1/4}). Its missing lemma is proved by an exact period-integral
  representation of the non-holomorphic remainder. This error is weaker than
  what Ciolan's method gives for odd c.
- **Theorem 4** (`m2_rank.md`, `m2_rank_gaps.md`). The exact Rademacher-type
  formula for N̄₂(a, c; n) holds for every odd c ≥ 3.

The proof of Theorem 4 rests on four steps:
- The completed functions form one harmonic Maass form for a monomial
  representation ρ_V.
- ρ_V embeds in the Weil representation of the lattice L(4c²), via an injective
  shadow map. This gives level 16c², and it is proved independently in
  `unitary_proof.md` §5.
- Andersen–Anderson's Theorem 5.1 then applies as stated, for the real parts of
  basis-pair sums. The combinations used are real.
- A Serre–Stark argument excludes a theta correction.

Even c and an O(n^ε) error term remain open.

Numerics: for c = 3, …, 15 and n ≤ 300, the partial sums converge to the exact
values. At n ≤ 2000, where the values reach about 10⁶¹, the errors are ≤ 0.24.

Refereed in two rounds (`referee_m2_rank.md`, `referee_m2_rank_2.md`). No
secondary-term asymptotics or exact formula for the overpartition M₂-rank (or
Dyson rank) was found in the literature. Some scripts in
`scripts/circle/overpartition_rank/` read `data_mod.json`; regenerate it first
with `data_mod.py`.

