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

The mock classes need the completion of the double-pole Appell sums that carry
their shadows. That is the next step, and it is not done here.
