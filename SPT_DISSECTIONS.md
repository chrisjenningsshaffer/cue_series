# The modular classes of the 5- and 7-dissections of spt

Let `a(n) = 12 spt(n) + (24n - 1) p(n)`, following Ono and Garvan. For a
prime `l` and a residue `k`, put

```
G_k(tau) = sum_n a(ln + k) q^(n + (24k-1)/(24l)).
```

Bringmann showed that `alpha(tau) = sum a(n) q^(n - 1/24)` is the holomorphic
part of a harmonic Maass form of weight 3/2. In Garvan's normalization
(*Congruences for Andrews' spt-function modulo powers of 5, 7 and 13*, Trans.
AMS 364 (2012), Theorem 2.1) this form is `A(tau)`, it has multiplier
`1/nu_eta` on SL_2(Z), and its non-holomorphic part has terms only at
exponents `-m^2/24` with `gcd(m, 6) = 1`.

## Which classes are modular

`G_k` is the class-k projection of `alpha`: it is
`(1/l) sum_j w^(-j(24k-1)) alpha((tau+j)/l)` with `w = e^(2 pi i/(24l))`. The
same projection of `A` keeps exactly the non-holomorphic terms with
`m^2 = 1 - 24k (mod l)`. So when `-(24k-1)` is a non-residue mod `l`, the
projection of `A` is `G_k` itself and `G_k` is holomorphic on H. For `l = 5`
these are `k = 1, 2`; for `l = 7`, `k = 1, 3, 4`. The other classes are mock
(`l = 5`: `k = 0, 3`; `l = 7`: `k = 0, 2, 6`) or Garvan's special class
`24k = 1 (mod l)`.

## Theorem

```
sum a(5n+1) q^n = (q^5;q^5)^10/(q;q)^7 (35 R^-8 + 1360 q R^-3 - 1105 q^2 R^2 + 130 q^3 R^7),
sum a(5n+2) q^n = (q^5;q^5)^10/(q;q)^7 (130 R^-7 + 1105 q R^-2 + 1360 q^2 R^3 - 35 q^3 R^8),
```

with `R = (q, q^4; q^5)_oo / (q^2, q^3; q^5)_oo`. For `l = 7` each of
`sum a(7n+k) q^n`, `k = 1, 3, 4`, is an explicit sum of nine terms
`c q^s (q^7;q^7)^A (q;q)^B prod_r (q^r, q^(7-r); q^7)_oo^(e_r)`. The terms are
listed in [tests/test_spt_dissections.py](tests/test_spt_dissections.py).
Subtracting `(24n - 1) p(n)`, whose classes are known products and their
derivatives, gives the corresponding formulas for `spt(ln + k)`.

## Proof

1. **Multiplier.** Take `g = (a b; c d)` in Gamma_1(l). Then
   `(1 j; 0 l) g = g_j (1 j'; 0 l)` with `g_j` in Gamma_0(l) and
   `j' = j + b (mod l)`. Also `c' tau' + d' = c tau + d` exactly, so the branch of
   `(c tau + d)^(3/2)` is the same on both sides. Hence
   `G_k(g tau) = chi(g) (c tau + d)^(3/2) G_k(tau)`, with `chi(g)` an explicit
   combination of `nu_eta(g_j)`. On generators of Gamma_1(l) this equals the
   multiplier of every term of the right side, which is computed from the
   transformation of generalized eta functions. So each term divided by the
   first is a modular function on Gamma_1(l), and so is `G_k` divided by the
   first term. As a check, the same computation for `1/eta` reproduces
   Ramanujan's `sum p(5n+4) q^n = 5 (q^5;q^5)^5/(q;q)^6`.
2. **Orders at the cusps.** For `s = a/c`, `G_k(g_s tau)` is a combination of
   `A((a' tau + b')/d')` with `a'd' = l`; here `a' = l` exactly when `l | a + jc`.
   The non-holomorphic parts cancel, because `G_k` is holomorphic. Each
   holomorphic part has lowest exponent `-a'/(24 d')`. So the invariant order of
   `G_k` at `s` is at least `-l/24` if `l` does not divide `c`, and at least
   `-1/(24l)` if `l | c`. The orders of the right side's terms are exact.
3. **Valence formula.** Let `F = (G_k - RHS)/E`, where `E` is the first term.
   It is a modular function on Gamma_1(l), holomorphic on H. If it is not zero,
   its order at infinity is at most minus the sum of its orders at the other
   cusps. That bound is 17/5 and 16/5 for `l = 5`, and 7, 47/7, 53/7 for `l = 7`.
   The expansions vanish well beyond it, so `F = 0`.

## Mock classes, and the modular classes for l = 13

Every class of the 5- and 7-dissections is now proved. With
`G_k(q) = sum_n a(ln+k) q^n`, `Pi3 = (q^5;q^5)^10/(q;q)^7`, `R` as above and the
double-pole Appell sums
`A_{b,c}(q) = sum_m (-1)^m q^(l m(3m+1)/2 + bm) / (1 - q^(lm+c))^2`,

```
G_0 = Pi3 (-R^-9 + 909 q R^-4 + 1373 q^2 R - 273 q^3 R^6) + (114 q A_{5,1} - 6 q A_{5,4})/(q^5;q^5),
G_3 = Pi3 (273 R^-6 + 1373 q R^-1 - 909 q^2 R^4 - q^3 R^9) + (-78 q A_{5,2} + 42 q A_{5,3})/(q^5;q^5).
```

For `l = 7` each mock class (7n, 7n+2, 7n+6) is two Appell sums plus nine
products, listed in `scripts/spt_mock/identities7.txt`. For `l = 13` the six
modular classes satisfy `N_k G_k W_k = (polynomial in the weight-1 Eisenstein
series E(q^r; q^13))`, with explicit generalized eta quotients `W_k`
(`scripts/spt_mock/l13_integral.json`); these formulas are not pretty, as one
expects in genus 2. The 13-dissection's mock classes are not done.

**Proof of the mock classes.** Andrews' identity
`(q;q)_oo sum a(n) q^n = 12 D(q) + 36 sigma(q) - 1` and Euler's pentagonal
dissection give one equation per residue class, tying the mock classes to the
proved ones and to Appell sums; for `l = 7` the three equations in the three
mock classes have determinant `-2q(q^7;q^7)^3`. Each `A_{b,c}` is
`(1 + z d/dz)` of a level-3 Appell sum, which splits into Hickerson-Mortenson
sums `m(x, q^(3l), z)` and their x-derivatives. Rewriting with HM's identities
and their x-derivatives (identities of meromorphic functions) brings everything
to canonical sums; the coefficient of each canonical sum is a theta identity
proved by the valence formula, so the mock parts cancel. What remains is a
weight-2 form on `Gamma_1(6 l^2)`, holomorphic on H (poles at cusps are allowed
for, through the valence bound): it vanishes beyond the bounds 2525, 2520
(`l = 5`, Gamma_1(150)) and about 12200 (`l = 7`, Gamma_1(294)).

**Review.** An independent referee re-derived the class equations, the
differentiated identities and the bounds, re-proved all 20 cancellation identities
with separate code, checked the `l = 13` multipliers by a separate route, and
reran the proofs: correct, with two wording fixes (made). The one part checked
only numerically rather than independently re-derived is the symbolic
rewriting code `scripts/spt_mock/dmock.py` (about 250 lines): each rule is a cited
identity, the referee read it line by line, and its outputs match the defining
series to O(q^200). Details: [spt_dissections/mock_classes_proof.md](spt_dissections/mock_classes_proof.md)
and [spt_dissections/referee_report.md](spt_dissections/referee_report.md);
tests in `tests/test_spt_mock_classes.py` (the `l = 7` proof takes about 9 minutes
and is marked slow).
