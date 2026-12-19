# Automatic proofs of mock theta function identities

`cue_series.mock` decides whether a combination of Appell-Lerch sums,
Hecke-type double sums, Ramanujan's universal mock theta function `g(x, q)`,
and theta products is identically zero, and when it is, proves it. The tests
in [tests/test_mock.py](tests/test_mock.py) use it to prove six of
Ramanujan's ten fifth order identities, the mock theta conjectures, starting
from Andrews' Hecke-type double sums.

## Notation

The notation is that of Hickerson and Mortenson, *Hecke-type double sums,
Appell-Lerch sums, and mock theta functions (I)*, Proc. LMS 109 (2014),
arXiv:1208.1421, cited as HM:

```
j(x; q)          = (x; q)_oo (q/x; q)_oo (q; q)_oo,       J_{a,m} = j(q^a; q^m),  J_m = J_{m,3m}
m(x, q, z)       = 1/j(z; q) * sum_r (-1)^r q^(r(r-1)/2) z^r / (1 - q^(r-1) x z)
f_{a,b,c}(x,y,q) = sum_{sg(r) = sg(s)} sg(r) (-1)^(r+s) x^r y^s q^(a C(r,2) + b r s + c C(s,2))
g(x, q)          = x^-1 (-1 + sum_n q^(n^2) / ((x)_{n+1} (q/x)_n))
```

Every argument is a signed integer power of q, `Mono(sign, e)`; an identity
with fractional powers is first rescaled `q -> q^D`. A theta product is
stored in a canonical form, `c q^e prod_k (1 - q^k)^E[k mod M]`, so two theta
products are equal exactly when their stored forms are equal.

## The method

1. **Hecke-type sums and `g` to Appell-Lerch sums.** `f_{n,n+p,n}` with
   `gcd(n, p) = 1` and n odd is rewritten with HM's Theorem 1.3 (z = -1), and
   `g(x, q)` with HM's Proposition 4.1. No other Hecke shapes are implemented
   yet.
2. **One canonical sum per shadow.** Appell-Lerch sums with a negative base are
   split (HM Theorem 3.5, k = 2) to a positive base. Bases are grouped by the
   squarefree part of their exponent, and each sum is split up to the common
   top base of its group. At the top base, `x` is moved into `0 <= a <= N/2` by
   the functional equations (HM (3.2)), and `z` to a fixed value by the change
   of z (HM Theorem 3.3). A sum whose `x` is its own reflection (`x = -1` or
   `+-q^(N/2)`) is a theta product, and is replaced by one. Each step adds
   explicit theta products.
3. **Cancel the mock parts.** The theta-product coefficients of each canonical
   Appell-Lerch sum must add to zero. If they are not identical as products,
   their sum is a theta identity to prove. A sum that does not cancel is
   reported.
4. **Prove the theta identities.** Dividing by one term turns every term into a
   generalized eta quotient of weight 0. Robins' criterion (*Generalized
   Dedekind eta-products*, Contemp. Math. 166 (1994)) finds a level N where
   all of them are modular functions on Gamma_1(N). It agreed with the exact
   multiplier computation in 400 random tests, and the exact check is the
   fallback. At each cusp other than infinity the sum has order at least the
   least order of its terms. If the sum is not zero, the valence formula bounds
   its order at infinity, so the identity holds once the expansion vanishes
   that far. Theta products are expanded exactly as the exponential of their
   logarithm, which takes seconds even for tens of thousands of coefficients.

Every step is an identity between functions, so a successful run is a proof.
The inputs that are not proved here are the Hecke-type forms themselves:
Andrews obtained them from Bailey pairs, and the tests check them numerically.

## The fifth order mock theta conjectures

With Andrews' Hecke-type forms (*The fifth and seventh order mock theta
functions*, Trans. AMS 293 (1986), Theorem 9) rewritten in HM's notation, for
example

```
J_1 f_0(q) = f_{3,7,3}(q^2, q^2, q) + q^3 f_{3,7,3}(q^7, q^7, q),
(q^2; q^2)_oo / (-q; q^2)_oo * phi_0(q) = f_{1,4,1}(q^3, q^5, q^4) + q^7 f_{1,4,1}(q^13, q^15, q^4),
```

and Ramanujan's identities in HM's form (HM (5.x)), for example
`f_0(q) = J_{5,10} J_{2,5} / J_1 - 2 q^2 g(q^2, q^10)`, the prover gives:

| function | theta identity left | level | valence bound | time |
|---|---|---|---|---|
| f_0 | 25 terms | Gamma_1(480) | 9272 | 30 s |
| f_1 | 25 terms | Gamma_1(480) | 9273 | 17 s |
| F_0 | 40 terms | Gamma_1(960) | 37329 | 4 min |
| F_1 | 40 terms | Gamma_1(960) | 37329 | 2 min |
| phi_0 | 23 terms | Gamma_1(360) | 5046 | 14 s |
| psi_1 | 21 terms | Gamma_1(180) | 1053 | 2 s |

In each case all Appell-Lerch sums cancel exactly.

The conversion for phi_0 and psi_1 splits Andrews' sum over `n >= 0,
|j| <= n` by the parity of `r = n + j`, `s = n - j`. For psi_1 it gives
`(q; q)_oo / (-q; q)_oo * psi_1(q) = f_{1,4,1}(q^2, q^3, q^2) + q^4 f_{1,4,1}(q^7, q^8, q^2)`.

## Not done yet

- **phi_1:** Andrews' sum carries the factor `(1 + q^(2n+1))`. Under the
  reflection `(r, s) -> (-1-s, -1-r)` this gives the two halves of the double
  sum the same sign, so it is not an `f_{a,b,c}`; it needs another of HM's
  forms.
- **psi_0:** Andrews' formula has a partial theta series beside the double sum.
- **chi_0, chi_1:** Andrews has no Hecke form for these. Garvan (arXiv:1907.04803)
  gives ones with constraints `-j <= 3m <= j`, which still have to be converted.
- HM's Theorem 1.3 for even n, and their Theorem 1.4.
- The independent check by orders at cusps: bound the harmonic Maass form
  directly with the corrected cusp-order formula of
  [MOCK_CUSP_ORDERS.md](MOCK_CUSP_ORDERS.md).
