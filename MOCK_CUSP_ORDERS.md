# Orders at cusps of Zwegers' μ̃: a corrected lower bound

This note corrects the lower bound for the order of `q^α μ̃(u₁τ+u₂, w₁τ+w₂; τ)`
given as Proposition 5.1 of Jennings-Shaffer, *The generating function on the
M2-rank of partitions as harmonic Maass forms* (arXiv:1601.06674), which cites
it as Corollary 6.2 of Jennings-Shaffer, *Overpartition rank differences modulo
7 by Maass forms*, J. Number Theory 163 (2016) 331–358. The printed bound is too
large when `|{u₁} − {w₁}| > 1/2`. The test file
[tests/test_mock_cusp_orders.py](tests/test_mock_cusp_orders.py) checks the
corrected bound against q-expansions built from Zwegers' definitions. A drop-in LaTeX
version of the corrected proposition, with the proof of the `R` term in
comments, is [MOCK_CUSP_ORDERS.tex](MOCK_CUSP_ORDERS.tex).

Notation is Zwegers' thesis (*Mock theta functions*, Utrecht 2002):
`μ̃(u, v; τ) = μ(u, v; τ) + (i/2) R(u − v; τ)` (Theorem 1.11), where `R` is defined
in Section 1.3 and `q = e^{2πiτ}`. For real `t` write `t = ⌊t⌋ + {t}`
with `0 ≤ {t} < 1`.

## The corrected statement

If `f(τ) = q^α μ̃(u₁τ+u₂, w₁τ+w₂; τ)` with real `uᵢ, wᵢ`, then the lowest power of
`q` in the holomorphic part of `f` is at least `α + ν̃(u₁, w₁)`, where

```
ν̃(u, w) = ½(⌊u⌋ − ⌊w⌋)² + (⌊u⌋ − ⌊w⌋)({u} − {w}) + k({u}, {w}),

k(u, w) = ν(u, w)            if |u − w| < 1/2,
          ½|u − w| − 1/8     if |u − w| ≥ 1/2,

ν(u, w) = (u + w)/2 − 1/8    if u + w ≤ 1,
          7/8 − (u + w)/2    if u + w > 1.
```

Only `k` differs from the printed version, which has `k = ν` except
`k = min(1/8, ν)` when `|u − w| = 1/2`. The two agree when `|u − w| ≤ 1/2`.
With `a = {u} − {w}` the corrected bound has the closed form

```
ν̃(u, w) = ½(u − w)² − ½a² + ν({u}, {w})    if |a| < 1/2,
          ½(u − w)² − ½(|a| − ½)²          if |a| ≥ 1/2.
```

## Proof of the correction

*Reduction.* The elliptic transformation of μ̃ (Zwegers, Theorem 1.11(1)) with
`k = ⌊u⌋`, `m = ⌊w⌋` writes `μ̃(uτ+v, wτ+x)` as a root of unity times
`q^{(k−m)²/2 + (k−m)({u}−{w})} e^{2πi(k−m)(v−x)} μ̃({u}τ+v, {w}τ+x)`. This gives
the first two terms of `ν̃`, so it is enough to take `0 ≤ u, w < 1`.

*The μ part.* For `0 ≤ u, w < 1` the lowest exponent of `μ(uτ+v, wτ+x)` is at
least `ν(u, w)` (Proposition 6.1 of the overpartition paper; this part is right).

*The R part, which the printed proof gets wrong.* Put `a = u − w ∈ (−1, 1)` and
`b = v − x`. By the proof of Zwegers' Lemma 1.8, the holomorphic part of
`(i/2) R(aτ + b; τ)` is

```
(i/2) Σ_{ν ∈ ½+ℤ} (sgn ν − sgn(ν + a)) (−1)^{ν−½} q^{−ν²/2 − νa} e^{−2πiνb}.
```

Since `|a| < 1`, a term survives only for `ν = −sgn(a)/2`, and only when
`|a| ≥ 1/2`. At `|a| = 1/2` it carries weight 1/2, because `sgn 0 = 0`. That
term is a nonzero multiple of `q^{|a|/2 − 1/8}`. The printed proof asserts that
`R` adds to the holomorphic part only when `a = ±1/2`. In fact it does so for
every `|a| ≥ 1/2`, and for `|a| > 1/2` the exponent `|a|/2 − 1/8` is below
`ν(u, w)`. Indeed `ν(u, w) − (|a|/2 − 1/8)` is `min(u, w)` or `1 − max(u, w)`,
by the case of `ν`, and both are `≥ 0`. So `k = |a|/2 − 1/8` when `|a| ≥ 1/2`.

Example: `μ̃(τ/12 + v, 2τ/3 + x)` has lowest exponent 1/6, while the printed
formula gives 1/4.

## Numerical check

`tests/test_mock_cusp_orders.py` builds the holomorphic part of
`μ̃(uτ+v, wτ+x; τ)` as a truncated q-series from the definitions of `μ`, `ϑ` and `R`.
It then reads off the lowest exponent, for random `v, x`:

- for all `(u, w)` in `[0,1)²` with denominator 12, the corrected `k` equals the
  lowest exponent in every case; the printed `k` is too large in 20 cases, all
  with `|u − w| > 1/2`;
- for random `(u, w)` in `[−3/2, 2)²` with denominator 8, the corrected `ν̃`
  equals the lowest exponent in every case;
- the elliptic shift `μ̃(u+τ, v) = −e^{2πi(u−v)+πiτ} μ̃(u, v)` holds on the
  holomorphic parts only when the `R` term above is included.

The bound is attained for generic `v, x`. It is strict only when `u + w = 1` and
`v + x ≡ 1/2 (mod 1)`. For example, `(u, w) = (5/8, 3/8)` has lowest exponent 3/4.

## Typos in the original

- Overpartition paper, proof of Cor. 6.2: in the displayed reduction, the
  integer parts `⌊u⌋ − ⌊v⌋` should be `⌊u⌋ − ⌊w⌋` and `{v}τ − w` should be
  `{w}τ − x`. In the next line, `μ({u}τ + v, {w}τ) + x; τ)` should be
  `μ({u}τ + v, {w}τ + x; τ)`, and `{u} − {v} = ±½` should read `{u} − {w} = ±½`.
- 1601.06674, proof of Prop. 4.2: the second arguments `(−mCτ − s)/4` and
  `(mCτ + s)/4` should be `(−mCτ − n)/4` and `(mCτ + n)/4`, since
  `LCτ = (mCτ + n)/(rCτ + s)`. This changes only a constant in the elliptic
  variable, not the orders.

## Consequences

Propositions 5.2 (`R̃2`) and 5.3 (`S̃`) of 1601.06674 follow from Proposition
5.1 by derivations that are otherwise correct. They inherit the change in `k`. In
the proof of Theorem 2.2 of 1601.06674, on Γ₀(196) ∩ Γ₁(28), the corrected
bounds on the mock terms are lower at 7 of the 120 cusps: 1/16 and 1/12
(width 49), and 51/196, 67/196, 69/196, 75/196, 81/196 (width 1). Whether this
changes the number of coefficients the proof needs depends on the eta-quotient
terms at those cusps, which this note does not check.
