# Exact formulas by the circle method

This folder records two exact-formula results for coefficients of mock and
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
| `circle_method/referee_*.md` | the four referee reports |
| [circle_method/survey.md](circle_method/survey.md), [circle_method/notes.md](circle_method/notes.md) | literature survey of circle-method results for mock forms, and background notes |
| `scripts/circle/` | the scripts behind every numerical claim |
| `tests/test_circle_method.py` | runs the fast checks (about 30 s) |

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
