# Truncated theta series and product formulae for sequences of squares

This file records results around two papers:
- M. Merca, *Truncated theta series and Rogers–Ramanujan functions*, Exp. Math. 30
  (2021) 364–371, doi:10.1080/10586458.2018.1542642;
- C. Krattenthaler, M. Merca and C.-S. Radu (KMR), *Infinite product formulae for
  generating functions for sequences of squares*, Springer Proc. Math. Stat. 373
  (2021) 193–236, arXiv:1912.04658.

Each result was checked by an independent referee, whose report is committed beside
it. The claims below follow the referees' verdicts.

| file | content |
|---|---|
| [merca_series/literature.md](merca_series/literature.md) | literature survey: status of the open conjectures of Merca and KMR |
| [merca_series/c615.md](merca_series/c615.md) | Merca's Conjecture 6.15(iii), for all 1 ≤ S < R |
| [merca_series/small.md](merca_series/small.md) | Ding–Sun Conjecture 7.1; Merca 2022 for S ≥ R/2; Zhou's conjecture; Weierstraß identities |
| [merca_series/second_class.md](merca_series/second_class.md) | the "second class" of KMR's product formulae: structure, search, conjectured sporadicity |
| `merca_series/referee_*.md` | the two referee reports |
| `scripts/merca/` | the scripts behind every claim |
| `tests/test_merca_series.py` | runs the checks (about 40 s, two more with `--runslow`) |

Local copies of papers and the referees' own scripts are not in the repository.

## 1. Status of the open conjectures (literature.md)

- **Merca's Conjecture 5.7 = KMR Conjecture 42** (non-negativity of truncated
  series over the Rogers–Ramanujan products, S = 1, …, 6). It is proved for every
  S and both denominators by Y. Chen and O. X. M. Yao, J. Combin. Theory Ser. A 210
  (2025) 105956, by the Pólya–Szegő method.
- **KMR Conjecture 40** is proved for k ≥ 2 by N. H. Zhou (JCTA 208 (2024)), and
  is false as stated at k = 1. Conjecture 41 follows.
- **Merca's 4.1–4.3** are proved: Zhou, Ding–Sun, and an independent proof by Zhou.

## 2. Merca's Conjecture 6.15(iii) (c615.md)

**The sign.** Merca states that T₋ + T₊, a truncation of Watson's quintuple
product series, has non-positive coefficients. Ballantine–Feigon (arXiv:2401.04019
v1, §7, p. 18) misquote this as non-negative, and their version is false; for
R = 5, S = 1, k = 1 the series is −q³ − q⁴ − ⋯.

**Theorem A.** For every 1 ≤ S < R and k ≥ 1, −(T₋ + T₊) has non-negative
coefficients. With x = q^S and u = q^{R−S}, it is a monomial times a power series
in x and u with non-negative coefficients. The method is H. Wu's (Zenodo preprint,
doi:10.5281/zenodo.23828966, unrefereed), who proved the case S < R/2. His
restriction only keeps the exponents positive, so the extension to S ≥ R/2 is a
modest one.

**Theorem B (new).** For k ≥ 2, the exact set of exponents at which the coefficient
vanishes. In particular, the coefficients are strictly positive for all large
exponents when gcd(R, S) = 1.

**Open.** For k = 1, the exact zero set is proved only to contain an explicit
set; that there are no others is checked numerically. Unimodality is conjectured.

## 3. Ding–Sun Conjecture 7.1, and Merca 2022 (small.md)

- **Ding–Sun Conjecture 7.1** (arXiv:2411.13818v3, p. 42; doubly truncated
  series) holds for all k > ℓ ≥ 1, under both readings of the printed formula.
  It follows from Mao's asymptotic (Appl. Math. Comput. 2025, Thm 1.3), so the
  threshold N is not effective. The hypothesis k ≥ 4 is unnecessary.
- **Merca, *On two truncated quintuple series theorems*, Exp. Math. 31 (2022).**
  The asymmetric inequality D′ ≤ 0 holds for every 1 ≤ S < R, by Wu's §4 argument
  rewritten in two variables. Merca states the inequality, and Wu proves it, for
  S < R/2. With Theorem A, both halves of Merca's 2022 conjecture extend to all
  1 ≤ S < R.
- **Zhou's finite-d conjecture** (JCTA 2024, Conj. 4). Both its positivity and its
  unimodality parts are claimed in unrefereed preprints by H. Wu (Zenodo
  23889398 and 24152756). We give numerics and a partial argument only.
- **KMR Theorems 14, 15, 17, 20.** We give a bijective proof of Weierstraß's
  relation at the level of lattice sums; this is classical in substance. A natural
  partition bijection is still open.

## 4. The second class of KMR's formulae (second_class.md)

KMR prove identities Σ (−1)^{t(n)} q^{a_n} = (theta product), with a_n running over
the m ≥ 0 for which Km + b² is a square. In their "second class" (Theorems 1–10,
K = 840 and 240), the left side is a sum of four theta products.

- **Structure (proved for Theorems 1–10).**
  - The sign patterns are characters: χ₋₄ε₃ε₅ε₇ at K = 840 and ε₃ε₅ at K = 240.
  - The four products correspond to the local signs at the two "big" primes.
  - Whether a pattern gives a product does not depend on b, so the six 840
    theorems are one theorem, and the four 240 theorems are another.
- **Search (a conditional finite computation).**
  - In sign period 2h (and 4h for K ≤ 2000), with product exponents bounded by 6
    (12 for K ≤ 3000), an exhaustive search over every K ≤ 20000 found only KMR's
    Theorems 1–10, their q → −q images, and 2-adic rescalings.
  - An exact cusp-order test, at sign period 2h, extends this for patterns of
    character form.
  - The search space excludes other sign periods (KMR-type products exist at
    period 8h for K = 120, 60, 30), larger exponents and mixed square classes.
    The referee's extra searches at periods 3h–16h found no new second-class
    identity.
- **Sporadicity.** It is conjectured, with a heuristic: the needed cusp order is
  supplied asymptotically only in the proportion c₂ = 23/54 when two root classes
  compete. Only (p, r) = (5, 7) closes the gap.
- **No new identities.** The identities found beyond KMR's list are rewritings:
  q → −q images, and the quintuple product at z = ±q^c. They are confirmed by the
  valence formula.
