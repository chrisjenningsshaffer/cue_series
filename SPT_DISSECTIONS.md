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
(`l = 5`: `k = 0, 3`; `l = 7`: `k = 0, 2, 6`) or Garvan's class
`24k = 1 (mod l)` (`5n+4`, `7n+5`, `13n+6`), which holds Andrews' congruences.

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
expects in genus 2. The mock classes of the 13-dissection are proved too; see
the section below. Every class of the 5-, 7- and 13-dissections now has a proved
formula, including Garvan's classes `5n+4`, `7n+5` and `13n+6` (see the last section).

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

## The mock classes of the 13-dissection

For `k = 0, 1, 4, 8, 11, 12`,

```
G_k(q) = (lambda_1 q^(s_1) A_{b_1,c_1} + lambda_2 q^(s_2) A_{b_2,c_2}) / (q^13;q^13)_oo
         + q^(-s0_k) P_k(e_1, ..., e_6) / (416 W_k),
```

where `e_r = 26 E(q^r; q^13)` are weight-1 Eisenstein series, `P_k` is an integer
polynomial of degree 8 (about 140 terms, coefficients at most 97), and `W_k` is a
generalized eta quotient; the data are in `scripts/spt_mock/l13m_integral.json`. The Appell parts are

| k | Appell part |
|---|---|
| 0 | 12 A_{0,2} + 300 q^2 A_{13,2} |
| 1 | q^4 (102 A_{13,8} - 210 A_{13,5}) |
| 4 | q^4 (174 A_{13,6} - 138 A_{13,7}) |
| 8 | q^3 (246 A_{13,4} - 66 A_{13,9}) |
| 11 | -84 q^-1 A_{0,1} - 228 A_{13,1} |
| 12 | q^2 (30 A_{13,10} - 282 A_{13,3}) |

They sit at `c = +-2 c_0 (mod 13)` rather than `+-c_0` as for `l = 5, 7`: the
level-3 splitting contributes `36 c^2` to the shadow, and `36 = 1` mod 5 and 7 but
not mod 13.

**Proof.** Euler's pentagonal 13-dissection (seven theta identities on
Gamma_1(39)) and Andrews' identity give class equations for `t = 1, 3, 4, 9, 10, 12`;
these avoid Garvan's class 13n+6, so no `E_2` terms appear, and the 6 x 6 system in
the mock classes has determinant `-2q^2 + O(q^3)`. The reduction and cancellation
work as for `l = 5, 7`, with canonical point `z_0 = q^13` in base `q^39`. The
valence step runs on Gamma_H(507), `H = {d = 1 mod 39}`, of index 8736 (39 times
smaller than Gamma_1(1014)): the weight-2 remainders vanish beyond bounds of
7055 to 7485, with poles at the cusps counted.

**Review.** An independent referee re-proved all 72 cancellation identities and
the Euler dissection with separate code, recomputed Gamma_H(507) by coset
enumeration (index, cusps, and that the generators generate it), checked every
multiplier exactly and numerically, recomputed the valence bounds, and reran the
proof; three wording fixes, no gaps. As for `l = 5, 7`, the reduction code is
checked numerically (to 45 digits, including a non-degenerate bridge test) rather
than re-derived. Details: [spt_dissections/mock_classes_13_proof.md](spt_dissections/mock_classes_13_proof.md)
and [spt_dissections/referee_report_13.md](spt_dissections/referee_report_13.md).
Tests: `tests/test_spt_mock_classes.py` (the class equations in seconds; the full
proof, about 9 minutes, marked slow).

## Garvan's classes 5n+4, 7n+5, 13n+6 (a reproof of Garvan's results)

For the class `24k = 1 (mod l)` (`k = 4, 5, 6` for `l = 5, 7, 13`), put
`E_l = (l E_2(q^l) - E_2(q)) / (l - 1)` and `X_l = q (q^l;q^l)^e / (q;q)^e` with
`e = 24/(l - 1)`. Then

```
q G_k(q) - chi_12(l) l sum a(n) q^(ln) = E_l / (q^l;q^l)_oo * Phi_l(X_l),
Phi_5  = -5 + 5^4 X,
Phi_7  = -7 + 3*7^3 X + 7^5 X^2,
Phi_13 = 13 + 11*13^2 X + 108*13^3 X^2 + 190*13^4 X^3 + 140*13^5 X^4
         + 54*13^6 X^5 + 11*13^7 X^6 + 13^8 X^7.
```

These identities, and the congruences below, are Garvan's (*Congruences for
Andrews' spt-function modulo powers of 5, 7 and 13*, Trans. AMS 364 (2012),
arXiv:1011.1955: Theorem 2.2, (2.23), and Theorems 3.1, 3.11, 3.20 with `a = 1`;
arXiv numbering). Here they are reproved with the tools of the sections above.

**Proof.** In this class the projection of Garvan's form `A` keeps exactly the
non-holomorphic terms with `l | m`, and they cancel against `chi_12(l) l A(l tau)`
(Garvan, Theorem 2.2(i)). So the difference of the two sides, times `eta(l tau)`,
is a weight-2 form on Gamma_1(l) with trivial multiplier (checked exactly on
generators). `E_l` is in M_2(Gamma_0(l)), holomorphic at the cusps, and away from
infinity the left side has order at least `-l/24`. The valence formula on
Gamma_1(l) (index 12, 24, 84) gives bounds 4, 10, 56, and the difference vanishes
through 35, 41 and 87 coefficients.

**Congruences.** Reducing mod `l` gives Andrews' `spt(5n+4) = 0 (mod 5)`,
`spt(7n+5) = 0 (mod 7)`, `spt(13n+6) = 0 (mod 13)`. The terms `q^(lm)`, with
`E_l = E_2 (mod l)`, give Garvan's `spt(25n-1) + 5 spt(n) = 0 (mod 25)`,
`spt(49n-2) + 7 spt(n) = 0 (mod 49)` and `spt(169n-7) - 13 spt(n) = 0 (mod 169)`.

**Review.** An independent referee re-derived the multipliers and checked them
on its own generators, checked the cancellation numerically, confirmed the
identities to q^3998, q^2855 and q^1537 with spt computed from its definition,
checked the congruences to about 10^5, and checked every citation against
Garvan's paper: no errors, minor wording fixes (made). Tests:
`tests/test_spt_garvan.py` (about 5 s). In the article this is Section 4.2.9.
