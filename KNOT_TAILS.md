# The tail of the colored Jones polynomial of 8_5 is not modular

The tail of the colored Jones polynomial of the alternating knot 8_5 is

```
Phi(q) = (q;q)_oo^2 sum_{a,b >= 0} q^(a^2+a+b^2+b) (q;q)_{a+b} / ((q;q)_a^2 (q;q)_b^2)
       = 1 - 2q + q^2 - 2q^4 + 3q^5 - 3q^8 + q^9 + ...
```

(Hajij; Beirne-Osburn; Osburn-Storzer (5.5)). Keilthy-Osburn (arXiv:1407.3482)
left its evaluation open; Beirne-Osburn found its modular properties unclear;
Osburn-Storzer (arXiv:2504.18060, Section 5) proved it is not a finite product of
the theta functions h_b, conjectured the limit (5.6) below numerically, and asked
which alternating knots have modular tails (their Question 5.3).

Throughout, X = 0.5436890126... is the real root of `x^3 + x^2 + x - 1` (its
reciprocal is the tribonacci constant), q = e^(-h), and L is Rogers'
dilogarithm.

## Results

**Theorem 1 (leading asymptotic; Osburn-Storzer's (5.6)).** As h -> 0+,
`h log Phi(e^-h) = V1 + O(h log(1/h))` with
`V1 = L(X^2) - 4 L(X) + pi^2/6 = -1.3529368591870582612...`.
The saddle-point equations of the sum reduce to the cubic for X.

**Theorem A (full real-ray expansion).** For every M,

```
Phi(e^-h) = C h^(-1/2) e^(V1/h) (1 + c_1 h + ... + c_M h^M + O(h^(M+1))),
log Phi(e^-h) = V1/h - (1/2) log h + log C + d_1 h + d_2 h^2 + O(h^3),
```

with `C = X/(1-X) sqrt(2 pi/(4X^2 + 8X + 10)) = 0.7578220346...`,
`d_1 = 0.6130718765...` and

```
d_2 = 6309/85184 + (2575/42592) X + (3819/85184) X^2 = 0.1201855535553159631...
```

All d_m lie in Q(X). The proof covers positive generalized Nahm sums satisfying
a strict concavity and nondegeneracy hypothesis: localization, Euler-Maclaurin
for log (q)_n uniformly with all derivatives, Poisson summation, and Laplace's
method.

**Theorem B (non-modularity).** For no complex c is `q^c Phi(q)` a weakly
holomorphic modular form, of any weight, on any finite-index subgroup of
SL_2(Z), with any multiplier.

*Proof.* Such a form f satisfies `f(i h/2pi) = A h^(-k) e^(-lambda/h)(1 + O(e^(-c'/h)))`,
by its expansion at the cusp 0. So `log(q^c Phi(e^-h))` would have no h^2 term.
Matching with Theorem A forces k = 1/2, c = d_1 and d_2 = 0; but d_2 > 0, since
every coefficient of its exact expression is positive and X > 0. QED.

This uses only the h^2 coefficient on the real ray. Neither the transcendence
of V1 nor any complex-ray asymptotic is needed.

**Theorem B'.** `q^c Phi` is not a finite sum of weakly holomorphic quasimodular
forms with unitary multipliers and spread at most 6. Here spread is
max k_j - min(k_j - depth_j). Six resultants are certified nonzero.

**Pretzel knots P(2k+1, 2u+1, 2).** 8_5 = P(3,3,2) is the first of this family.
For all k, u >= 1 the Hessian of the saddle function is negative definite on
the open orthant, so Theorem A holds for the whole family with exponent -1/2.
The tail is proved not modular, in the sense of Theorem B, for
(k,u) = (1,1), (1,2), (2,2), (1,3), (2,3), (1,4), (3,3): in each case d_2 is
certified nonzero.

**The Bloch element.** `xi = [X^2] - 4[X]` is non-torsion in B(Q(X)): its
Bloch-Wigner value at the complex place is enclosed in
[3.17729327860032597635382762494, 3.17729327860032597635382762495].

## What is open

- Mock modular forms, and quasimodular sums of larger spread, are not excluded.
  The complex-ray asymptotic `h log Phi -> V2` (non-real), which is supported
  numerically, would exclude them.
- Non-modularity for all pretzel knots P(2k+1, 2u+1, 2).
- The Calegari-Garoufalidis-Zagier theorem (a modular Nahm sum has a torsion
  Bloch element) does not apply as stated, because Phi has a squared and a
  numerator Pochhammer symbol; no genuine Nahm form was found.
- A quantum modular description. Numerically, Phi has the features of the
  Garoufalidis-Zagier picture: asymptotic coefficients in the field, a second
  saddle with Stokes constant -1, and growth e^(V1/(N^2 eps)) near roots of
  unity of order N.

## Review

Theorem 1 was refereed independently; the only correction was an error multiple
of 7, not 6. Theorems A and B were refereed twice: by a referee of the original
write-up, and by an independent referee
([knot_tails/referee_report_part2.md](knot_tails/referee_report_part2.md)). The
independent referee rederived d_1 and d_2 exactly in Q(X) with separate code.
Direct summation at 55 digits for h = 1/40, ..., 1/800, with extrapolation,
agrees with C, d_1 and d_2 to more than 30 digits. The four minor corrections it
found are made in the write-up.

## Files

- [knot_tails/part1_leading_asymptotics.md](knot_tails/part1_leading_asymptotics.md):
  the saddle point, the proof of Theorem 1, numerics on complex rays and at roots
  of unity, and the Nahm form.
- [knot_tails/part2_nonmodularity.md](knot_tails/part2_nonmodularity.md):
  Theorems A, B and B', the concavity proposition and the pretzel family.
- `scripts/knot_tails/`:
  - `laplace_generic.py`: the asymptotic constants for any generalized Nahm sum,
    in interval arithmetic.
  - `certify_85.py`: every certificate for 8_5, in about 5 s.
  - `pretzel_table.py`: the pretzel family.
  - `perturbative.py`: the exact d_m over Q(X).
  - `exact_d2_independent.py`: the referee's independent derivation.
- [tests/test_knot_tails.py](tests/test_knot_tails.py) runs these and checks the
  results.
