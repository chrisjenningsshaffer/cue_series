# Congruence families found with the localization method

This file records congruence families found and proved with the localization
tools of `cue_series` (`cue_series.localization`, `prove_U_identity`). Each
result is a computer-assisted proof: the argument is written out here, and every
computation it uses is carried out in the test named with it, from identities
proved by the valence formula. The arguments follow the localization method of
N. A. Smoot (arXiv:2111.07131) and K. Banerjee and N. A. Smoot
(arXiv:2208.07065, arXiv:2306.15594). They have not been refereed.

Notation: `(a; q)` is `(a; q)_oo`, `v_5` is the 5-adic valuation, and
`d_k(n)` is the number of k-elongated plane partition diamonds of n (Andrews
and Paule):

```
sum_{n >= 0} d_k(n) q^n = (q^2; q^2)^k / (q; q)^(3k+1).
```

## 1. d_1(n) modulo powers of 5

**Theorem 1.** Let `n, a >= 1` with `12 n = 1 (mod 5^a)`. Then

```
d_1(n) = 0 (mod 5^floor(a/2)).
```

Tested in `tests/test_congruence_d1_mod5.py` (all checks, about 3 seconds).

*Literature.* Not found in: Andrews–Paule (2022), da Silva–Hirschhorn–Sellers
(Discrete Math. 2022), Baruah–Das–Talukdar (2022), Banerjee–Smoot (Math. Z.
2025, arXiv:2208.07065; Canad. J. Math., arXiv:2306.15594), Smoot (J. Number
Theory 2022), Guadalupe (arXiv:2504.08627), Chen–Xu–Yin (Ramanujan J. 2026,
arXiv:2508.09723). These give only congruences with a fixed modulus for
d_1, such as `d_1(25n + 23) = 0 (mod 5)` (Baruah–Das–Talukdar), which is the
case a = 2 here, and `d_1(125n + 23) = 0 (mod 25)` (Guadalupe), on a
different progression. 'Not found' is not a claim of novelty.

*Size of the power.* The exact power of 5 dividing the numerator of L_alpha
(below) is 5^0, 5^1, 5^1, 5^2, 5^3 for alpha = 1, ..., 5 (alpha <= 4 in
`test_conclusion_small_alpha`; alpha = 5 computed once, in about 25 minutes, and
not in the tests). Over the first 25 to 40
values of each progression, the least power of 5 dividing d_1(n) is

| a | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| least v_5(d_1(n)), 12n = 1 mod 5^a | 0 | 1 | 1 | 2 | 3 | 3 | 3 | 4 |
| floor(a/2) | 0 | 1 | 1 | 2 | 2 | 3 | 3 | 4 |

so floor(a/2) is sharp for every a <= 8 except a = 5, where one more power of 5
occurs.

### 1.1 Setup

The curve is X_0(10), of genus 0, with the four cusps infinity, 1/2, 1/5, 0. Let

```
x = eta(2t) eta(10t)^3 / (eta(t)^3 eta(5t)) = q (q^2;q^2)(q^10;q^10)^3 / ((q;q)^3 (q^5;q^5)),
z = eta(2t)^5 eta(5t) / (eta(t)^5 eta(10t)),
A = eta(2t) eta(25t)^4 / (eta(t)^4 eta(50t)) = q^2 D_1(q) / D_1(q^25).
```

x and z are modular functions on Gamma_0(10) whose only pole is a simple pole at
the cusp 0, and **z = 1 + 5x**; A is a modular function on Gamma_0(50). Since
x = q + O(q^2) has integer coefficients, z is a unit in Z[[q]] congruent to 1
modulo 5. The operators are `U^(1) = U_5` and `U^(0)(f) = U_5(A f)`, where
`U_5(sum a(n) q^n) = sum a(5n) q^n`. With `lambda_1 = 3`,
`lambda_(2b) = lambda_(2b-1) + 4 * 5^(2b-1)` and
`lambda_(2b+1) = lambda_(2b) + 2 * 5^(2b)` (by induction, 12 lambda_a - 1 is
7 * 5^a for odd a and 11 * 5^a for even a, since 7 * 5^(2b-1) + 48 * 5^(2b-1) =
11 * 5^(2b) and 11 * 5^(2b) + 24 * 5^(2b) = 7 * 5^(2b+1); so 12 lambda_a = 1 mod
5^a and 0 < lambda_a < 5^a; `test_step0_lambda`), let

```
L_(2b-1) = (1 / D_1(q^5)) sum_{n >= 0} d_1(5^(2b-1) n + lambda_(2b-1)) q^(n+1),
L_(2b)   = (1 / D_1(q))   sum_{n >= 0} d_1(5^(2b) n + lambda_(2b)) q^(n+1).
```

Then `L_1 = U^(0)(1)` and `L_(a+1) = U^(a mod 2)(L_a)`, by the same index shift
as in Smoot's Lemma 2.13: `U_5(f(q^5) g(q)) = f(q) U_5(g(q))` gives
`U_5(L_(2b-1)) = L_(2b)` and `U_5(A L_(2b)) = L_(2b+1)`. Each L_a is a modular
function on Gamma_0(10), and the prefactors are units of Z[[q]]. (Checked
against the values of d_1 for a <= 3 in `test_step0_L_alpha_matches_d1`.)

Proved by the valence formula (`test_setup_identities`, `fundamental_relation`):

- `z = 1 + 5x`;
- the modular equation `x^5 + sum_{j=0}^{4} a_j(x(5t)) x^j = 0`, with

  ```
  a_0 = -(x + 20x^2 + 150x^3 + 500x^4 + 625x^5)
  a_1 = -(15x + 305x^2 + 2325x^3 + 7875x^4 + 10000x^5)
  a_2 = -(85x + 1750x^2 + 13525x^3 + 46500x^4 + 60000x^5)
  a_3 = -(215x + 4475x^2 + 35000x^3 + 122000x^4 + 160000x^5)
  a_4 = -(205x + 4300x^2 + 34000x^3 + 120000x^4 + 160000x^5);
  ```
- the ten fundamental relations `U^(1)(x^j)` and `z^2 U^(0)(x^j)` in Z[x] for
  0 <= j <= 4 (Appendix), each by `prove_U_identity`: U_5 of an eta quotient on
  Gamma_0(50) has its order at each cusp of Gamma_0(10) bounded below by the
  orders at the cusps above it.

Substituting x = (z - 1)/5 turns the modular equation into
`sum_{k=0}^{5} B_k(z(5t)) z^k = 0` with B_5 = 1 and **B_0 = -z(5t)^5**.
Writing B_k(z) for its value at z = 1 + 5x as a polynomial in x, let

```
w(k) = B_k(z) (1 + 5x)^(5(k-1)) in Z[x],   1 <= k <= 5.
```

Then for n >= 6, since z^(-n) = z(5t)^(-5) sum_{k=1}^{5} B_k(z(5t)) z^(k-n),

```
(R_n)  U^(i)(x^m / z^n) = z^(-5) sum_{k=1}^{5} B_k(z) U^(i)(x^m / z^(n-k)),
```

and for m >= 5, from the modular equation,

```
(R_m)  U^(i)(x^m / z^n) = - sum_{j=0}^{4} a_j(x) U^(i)(x^(m-5+j) / z^n).
```

### 1.2 Theorem A: the action of U^(i)

Let `kappa_0 = 2`, `kappa_1 = 0`, and

```
pi_1(m, r) = max(0, floor((5r - m - 1)/6))   (m >= 1),   pi_1(0, r) = max(0, floor((5r + 4)/6)),
pi_0(m, r) = max(0, floor((5r - m - 10)/6)),
r_1(m) = ceil(m/5),   r_0(m) = ceil((m + 2)/5).
```

**Theorem A.** For i in {0, 1}, m >= 0 and n >= 1, there are integers
h_i(m, n, r) with

```
U^(i)(x^m / z^n) = z^(-(5n + kappa_i)) sum_{r >= r_i(m)} h_i(m, n, r) 5^(pi_i(m, r)) x^r.
```

*Proof.* Write `U^(i)(x^m / z^n) = z^(-(5n+kappa_i)) P_(m,n)(x)`. The claim is
that P_(m,n) is in Z[x], has no terms below x^(r_i(m)), and that its
coefficient of x^r has v_5 >= pi_i(m, r).

1. *Base cases* 0 <= m <= 4, 1 <= n <= 5: computed exactly from the fundamental
   relations (`test_step1_base_cases`).
2. *Induction on m, for 1 <= n <= 5,* by (R_m): P_(m,n) = -sum_j a_j(x)
   P_(m-5+j,n). Each a_j has a_j(0) = 0 and its coefficient of x^l has
   v_5 >= floor((5l + j)/6) (`test_step1_modular_equation_valuations`). Since
   r_i(m - 5 + j) + 1 >= r_i(m), the lowest term is right. With
   `A = 5r - m + eps` (eps = -1 for i = 1, eps = -10 for i = 0), the bound for
   x^(r-l) in P_(m-5+j,n) is
   max(0, floor((A - 5l + 5 - j)/6)), and
   `floor(A/6) - floor((A - t)/6) <= floor((t + 5)/6)` with t = 5l - 5 + j
   gives pi_i(m, r) <= pi_i(m-5+j, r-l) + floor((5l + j)/6). (The clamp at 0
   only helps, and for i = 1 the bound for m' = 0 is larger than the general
   formula, which is what the step uses.)
3. *Induction on n, for all m,* by (R_n): P_(m,n) = sum_{k=1}^{5} w(k)
   P_(m,n-k) for n >= 6. Each coefficient of x^l in w(k) has
   v_5 >= floor((5l + 5)/6) (`test_step1_z_equation_valuations`), and
   pi_i(m, r) - pi_i(m, r - l) <= floor((5l + 5)/6). The base cases n <= 5 come
   from step 2. []

### 1.3 The spaces and the induction

Let

```
theta_1(m) = max(0, floor((5m - 13)/6)),   theta_0(m) = max(0, floor((5m - 10)/6)),
V^(i)_n = { z^(-n) sum_{m >= 1} s(m) 5^(theta_i(m)) x^m : s(m) in Z, finitely many nonzero },
Omega(f) = s(1) + s(2) + s(3)   (mod 5),   for f in V^(1)_n.
```

**Lemma B (inequalities).** For m >= 1:

- for r >= r_1(m), `theta_1(m) + pi_1(m, r) >= theta_0(r) + 1`, except
  exactly at (m, r) = (1, 1), (2, 1), (3, 1), where the left side is 0;
- for r >= r_0(m), `theta_0(m) + pi_0(m, r) >= theta_1(r)`.

*Proof.* Use floor(a/6) + floor(b/6) >= floor((a + b - 5)/6) and that each max(0, .)
is at least its argument. First line, m >= 4: if r = 1 (so m <= 5), the left
side is theta_1(m) >= 1 = theta_0(1) + 1; if r >= 2,
floor((5m-13)/6) + floor((5r-m-1)/6) >= floor((5r + 4m - 19)/6) >=
floor((5r - 4)/6) = floor((5r - 10)/6) + 1 = theta_0(r) + 1. For m <= 3, theta_1(m) = 0 and
floor((5r - m - 1)/6) >= floor((5r - 4)/6), which is theta_0(r) + 1 for r >= 3;
at r = 2 it is 1 = theta_0(2) + 1, and at r = 1 it is 0. Second line, m >= 3:
the left side is at least floor((5r + 4m - 25)/6) >= floor((5r - 13)/6), and
it is at least 0, so it is at least theta_1(r); for m <= 2, theta_0(m) = 0 and
pi_0(m, r) = max(0, floor((5r - m - 10)/6)) >= max(0, floor((5r - 13)/6)). []
(`test_step2_inequalities` checks both on a range.)

**Lemma C (periodicity in n).** Write c_i(m, n, r) for the coefficient of x^r in
P_(m,n). For n >= 6, c_i(m, n, r) = c_i(m, n-5, r) mod 5, and
`c_i(m, n, r) = 5c(n-1) - 10c(n-2) + 10c(n-3) - 5c(n-4) + c(n-5) (mod 25)`
(writing c(n) for c_i(m, n, r)), so c_i(m, n, r) mod 25 depends only on n mod 25.

*Proof.* w(1), ..., w(4) are 0 mod 5, and w(5) = 1 mod 5; mod 25 every coefficient
of x^l, l >= 1, of each w(k) vanishes, and the constant terms are 5, -10, 10, -5, 1,
the coefficients of 1 - (1 - X)^5 (`test_step3_recurrences_mod_5_and_25`). The
companion matrix of that recurrence has order dividing 25 modulo 25
(`test_step3_period_25`). []

**Proposition D (U^(1) step).** If n = 2 (mod 5), f is in V^(1)_n and
Omega(f) = 0, then U^(1)(f) / 5 is in V^(0)_(5n).

*Proof.* By Theorem A, the coefficient of x^r in z^(5n) U^(1)(f) is
sum_m s(m) h_1(m, n, r) 5^(theta_1(m) + pi_1(m, r)), and r >= r_1(m) >= 1. By
Lemma B every term is divisible by 5^(theta_0(r) + 1), except for r = 1 and
m <= 3, where the terms sum to sum_{m <= 3} s(m) c_1(m, n, 1). Now
c_1(m, 2, 1) = 131, -24, 6 for m = 1, 2, 3, all = 1 mod 5
(`test_step3_deviant_coefficients`), so by
Lemma C, c_1(m, n, 1) = 1 mod 5 for n = 2 mod 5, and the sum is
Omega(f) = 0 mod 5. []

**Proposition E (U^(0) step).** If g is in V^(0)_n, then U^(0)(g) is in
V^(1)_(5n+2). (Theorem A and the second line of Lemma B; no exceptions.)

**Proposition F (stability).** If n = 2 (mod 5), f is in V^(1)_n with Omega(f) =
0, and f' = U^(0)(U^(1)(f)) / 5 (in V^(1)_(25n+2) by D and E), then
Omega(f') = 0.

*Proof.* Let g = U^(1)(f)/5 = z^(-5n) sum t(r) 5^(theta_0(r)) x^r. The
coordinates s'(w), w <= 3, of f' are sum_r t(r) 5^(theta_0(r)) c_0(r, 5n, w),
since theta_1(w) = 0; modulo 5 only r <= 3 contributes (theta_0(r) >= 1 for
r >= 4). For r <= 3, theta_0(r) = 0 and
t(r) = (1/5) sum_m s(m) 5^(theta_1(m)) c_1(m, n, r), where only m <= 5r <= 15
occurs. So Omega(f') mod 5 is a linear form in s(1), ..., s(15) whose
coefficients depend only on c_1(m, n, r) mod 25 (m <= 15, r <= 3) and on
c_0(r, 5n, w) mod 5 (r, w <= 3); by Lemma C these depend only on n mod 25.
For each of n = 2, 7, 12, 17, 22, `test_step4_kernel_is_stable` computes this
form on the kernel of Omega, parametrized by s(1) = 5u - s(2) - s(3), and finds
every coefficient 0 mod 5. []

### 1.4 Conclusion

L_1 = U^(0)(1) = z^(-2) (36x + 2153x^2 + 48396x^3 + ...) is in V^(1)_2, and
Omega(L_1) = 36 + 2153 + 48396 = 50585 = 0 (mod 5) (`test_step4_base_case`).
Let psi(1) = 2, psi(2b) = 5 psi(2b-1), psi(2b+1) = 5 psi(2b) + 2 (so
psi(a) = floor(5^(a+1)/12) and psi(2b-1) = 2 mod 5). By induction with
Propositions D, E and F,

```
L_(2b-1) / 5^(b-1) in V^(1)_(psi(2b-1)) with Omega = 0,     L_(2b) / 5^b in V^(0)_(psi(2b)).
```

So `L_a = 5^floor(a/2) z^(-psi(a)) P_a(x)` with P_a in Z[x]. Since z and the
prefactor of L_a are units of Z[[q]], `d_1(5^a n + lambda_a) = 0 mod
5^floor(a/2)` for all n >= 0, which is Theorem 1. (`test_conclusion_small_alpha`
follows the induction directly for a <= 4.)

### 1.5 Appendix: the fundamental relations

```
U^(1)(x^0) = 1

U^(1)(x^1) = 32000 x^5 + 24000 x^4 + 6800 x^3 + 860 x^2 + 41 x

U^(1)(x^2) = 5120000000 x^10 + 7680000000 x^9 + 5056000000 x^8 + 1907200000 x^7 + 450720000 x^6 + 68384000 x^5 + 6534800 x^4 + 366600 x^3 + 10195 x^2 + 86 x

U^(1)(x^3) = 819200000000000 x^15 + 1843200000000000 x^14 + 1904640000000000 x^13 + 1195008000000000 x^12 + 506956800000000 x^11 + 153192960000000 x^10 + 33821312000000 x^9 + 5502096000000 x^8 + 656205600000 x^7 + 56283680000 x^6 + 3343692000 x^5 + 128688900 x^4 + 2836265 x^3 + 27495 x^2 + 51 x

U^(1)(x^4) = 131072000000000000000 x^20 + 393216000000000000000 x^19 + 553779200000000000000 x^18 + 485949440000000000000 x^17 + 297365504000000000000 x^16 + 134544588800000000000 x^15 + 46561935360000000000 x^14 + 12574269440000000000 x^13 + 2679038592000000000 x^12 + 452174745600000000 x^11 + 60349364480000000 x^10 + 6319880448000000 x^9 + 511802288800000 x^8 + 31314949600000 x^7 + 1396773180000 x^6 + 42958434000 x^5 + 831492275 x^4 + 8579260 x^3 + 32674 x^2 + 12 x

(1+5x)^2 U^(0)(x^0) = 51200000 x^9 + 76800000 x^8 + 49920000 x^7 + 18304000 x^6 + 4118400 x^5 + 577040 x^4 + 48396 x^3 + 2153 x^2 + 36 x

(1+5x)^2 U^(0)(x^1) = 8192000000000 x^14 + 18432000000000 x^13 + 18944000000000 x^12 + 11750400000000 x^11 + 4893440000000 x^10 + 1439321600000 x^9 + 306032000000 x^8 + 47283360000 x^7 + 5253672000 x^6 + 408073200 x^5 + 20980060 x^4 + 643833 x^3 + 9449 x^2 + 33 x

(1+5x)^2 U^(0)(x^2) = 1310720000000000000 x^19 + 3932160000000000000 x^18 + 5521408000000000000 x^17 + 4815257600000000000 x^16 + 2918031360000000000 x^15 + 1302263808000000000 x^14 + 442489446400000000 x^13 + 116695884800000000 x^12 + 24123852800000000 x^11 + 3919359040000000 x^10 + 498480784000000 x^9 + 49093946400000 x^8 + 3672640960000 x^7 + 202335790000 x^6 + 7816574000 x^5 + 195253615 x^4 + 2720280 x^3 + 15220 x^2 + 10 x

(1+5x)^2 U^(0)(x^3) = 209715200000000000000000 x^24 + 786432000000000000000000 x^23 + 1399848960000000000000000 x^22 + 1572339712000000000000000 x^21 + 1249620787200000000000000 x^20 + 746794188800000000000000 x^19 + 348124479488000000000000 x^18 + 129587273728000000000000 x^17 + 39110767616000000000000 x^16 + 9662252349440000000000 x^15 + 1964120942080000000000 x^14 + 329038652032000000000 x^13 + 45345585710080000000 x^12 + 5114038672640000000 x^11 + 467735286320000000 x^10 + 34220239215200000 x^9 + 1963307453200000 x^8 + 85846575820000 x^7 + 2743737359500 x^6 + 60134280275 x^5 + 813710625 x^4 + 5591066 x^3 + 12308 x^2 + x

(1+5x)^2 U^(0)(x^4) = 33554432000000000000000000000 x^29 + 150994944000000000000000000000 x^28 + 325477990400000000000000000000 x^27 + 447196692480000000000000000000 x^26 + 439639605248000000000000000000 x^25 + 329081893683200000000000000000 x^24 + 194851144990720000000000000000 x^23 + 93597011804160000000000000000 x^22 + 37113402785792000000000000000 x^21 + 12296513341030400000000000000 x^20 + 3432844977192960000000000000 x^19 + 811953511579648000000000000 x^18 + 163217766314598400000000000 x^17 + 27913553126348800000000000 x^16 + 4057699017152000000000000 x^15 + 499939840161920000000000 x^14 + 51948833754880000000000 x^13 + 4519255908250880000000 x^12 + 325807479060096000000 x^11 + 19197937975764000000 x^10 + 907508709375000000 x^9 + 33552398146000000 x^8 + 936510397565000 x^7 + 18750366296125 x^6 + 249025621450 x^5 + 1925623005 x^4 + 6748840 x^3 + 5705 x^2
```

## 2. d_1(n) modulo powers of 7

**Theorem 2.** Let `n, a >= 1` with `12 n = 1 (mod 7^a)`. Then

```
d_1(n) = 0 (mod 7^floor(a/2)).
```

Tested in `tests/test_congruence_d1_mod7.py` (with `--runslow`, about 30
seconds; the fundamental relations dominate).

*Literature.* Not found in the sources listed for Theorem 1, nor in Smoot's
conjectural classification of congruence families (arXiv:2403.10681), which
mentions the elongated partition diamonds only in general. Baruah–Das–Talukdar
give `d_1(49n + j) = 0 (mod 7)` for j in {17, 31, 38, 45}; j = 45 is the case
a = 2 here.

*Size of the power.* The exact power of 7 dividing the numerator of L_alpha is
7^0, 7^1, 7^1 for alpha = 1, 2, 3, and the least power of 7 dividing d_1(n) over the
first 20 to 40 values of each progression is floor(a/2) for every a <= 7.

### 2.1 Setup

The curve is X_0(14), of genus 1, with four cusps. As in Banerjee and Smoot's
proof for d_2 (arXiv:2306.15594, reproduced in
`tests/test_localization_genus1.py`), let

```
z  = eta(2t)^7 eta(7t) / (eta(t)^7 eta(14t)),     x = (z - 1)/7,
y0 = eta(2t)^4 eta(7t)^8 / (eta(t)^8 eta(14t)^4),  y = (y0 - 1)/8,
```

so that the functions with a pole only at the cusp 0 are Q[x] + y Q[x], and x, y
are in q Z[[q]]. The degree 14 modular equation
`x^14 + sum_{j=0}^{13} a_j(x(7t)) x^j = 0` is theirs (proved again in that test
file). The only new ingredient is

```
A1 = eta(2t) eta(49t)^4 / (eta(t)^4 eta(98t)) = q^4 D_1(q) / D_1(q^49),
```

a modular function on Gamma_0(98) (`test_setup_A1`). The operators are
`U^(1) = U_7` and `U^(0)(f) = U_7(A1 f)`. With `lambda_1 = 3`,
`lambda_(2b) = lambda_(2b-1) + 6 * 7^(2b-1)` and
`lambda_(2b+1) = lambda_(2b) + 2 * 7^(2b)`, one has `12 lambda_a - 1 = 5 * 7^a`
for odd a and `11 * 7^a` for even a (`test_step0_lambda`), so 12 lambda_a = 1
mod 7^a and 0 < lambda_a < 7^a. Let

```
L_(2b-1) = (1 / D_1(q^7)) sum_{n >= 0} d_1(7^(2b-1) n + lambda_(2b-1)) q^(n+1),
L_(2b)   = (1 / D_1(q))   sum_{n >= 0} d_1(7^(2b) n + lambda_(2b)) q^(n+1).
```

The same index shift as before gives `L_1 = U^(0)(1)` and
`L_(a+1) = U^(a mod 2)(L_a)` (checked against d_1 for a <= 3 in
`test_step0_L_alpha_matches_d1`).

The 56 fundamental relations `U^(i)(y^b x^j)`, 0 <= j <= 13, b in {0, 1}, are
found and proved by the valence formula; the 28 for U^(1) are Banerjee and
Smoot's, and the 28 for U^(0) are new. Their denominators are z^0 for U^(1) and
z^2 for U^(0). Substituting x = (z - 1)/7 gives
`sum_{k=0}^{14} B_k(z(7t)) z^k = 0` with B_14 = 1 and **B_0 = z(7t)^14**, and
`w(k) = -B_k(z) z^(7k - 14)` is a polynomial in x for 1 <= k <= 14 (B_1 is
divisible by z^7). Then

```
(R_n)  P_(m,n) = sum_{k=1}^{14} w(k) P_(m,n-k)            (n >= 15, all m),
(R_m)  P_(m,n) = - sum_{j=0}^{13} a_j(x) P_(m-14+j,n)     (m >= 14, all n >= 1),
```

where `U^(i)(y^b x^m / z^n) = z^(-(7n + kappa_i)) P_(m,n)`, with kappa_0 = 2,
kappa_1 = 0, and P_(m,n) has two components (the coefficients of 1 and y).

### 2.2 Theorem A'

Write P_(m,n) = sum_g y^g sum_r c^(i)_(b g)(m, n, r) x^r. Let pi^(1)_(b g) be the
functions of Banerjee and Smoot's Appendix, and

```
pi^(0)_(b g)(m, r) = max(0, floor((7r - m + eps_(b g))/9)),
eps_00 = -14, eps_01 = 0, eps_10 = -18, eps_11 = -4.
```

**Theorem A'.** For i, b, g in {0, 1}, m >= 1 - b, n >= 1, the coefficients
c^(i)_(b g)(m, n, r) are integers, vanish for r < 1 - g, and have
v_7 >= pi^(i)_(b g)(m, r).

*Proof.* As for Theorem A.

1. *Base cases* m <= 13, n <= 14, all blocks (`test_step1_base_cases`),
   including the auxiliary case b = 0, m = 0 that (R_m) uses as an input. Its
   bounds hold except that U_7(1/z^n) has a constant term (the coefficient of
   x^0, not of y x^0), which is only an integer; in (R_m) it occurs only
   multiplied by a_0, and a_0(0) = 0.
2. *Induction on m* by (R_m): each coefficient of x^l in a_j has
   v_7 >= floor((7l + j - 6)/9) (`test_step1_modular_equation_valuations`),
   which is exactly what `floor(A/9) - floor((A - t)/9) <= floor((t + 8)/9)`
   with t = 7l - 14 + j needs when the inputs m' = m - 14 + j have bounds of
   the form max(0, floor((7r - m' + eps)/9)). This is so for all inputs when
   m >= 18 (then m' >= 4). For m = 14, ..., 17 some inputs have m' <= 3, where
   Banerjee and Smoot's pi^(1) are not of that form, and for b = 1, m' = 0 two of
   them are one *smaller* (pi^(1)_10(0, 8) = pi^(1)_11(0, 6) = 5, and these are
   attained); there the floor bound on a_0 is not enough, but its actual
   valuations are (v_7(a_0[2]) = 1, v_7(a_0[11]) = 9).
   `test_step1_m_induction_small_inputs` checks the step for m = 14, ..., 17
   with the actual valuations of all a_j (it fails with the floor bound
   alone, exactly at those inputs). Both sides are floor-linear in r with slope
   7/9 for r - l >= 12, so r < 60 covers all r.
3. *Induction on n* by (R_n): w(7) and w(14) have unit constant terms (25398809
   and -1), the other w(k) have constant terms divisible by 7, and every
   coefficient of x^l, l >= 1, has v_7 >= floor((7l + 17)/9)
   (`test_step1_z_equation_valuations`). For each pi, pi(m, r) - pi(m, r - l) is
   at most floor((7l + 17)/9) for l >= 1 and at most 0 for l = 0 (for the forms
   max(0, floor((7r + M)/9)) by the same floor estimate, and for the
   exceptional m directly, `test_step1_pi_differences`). []

### 2.3 Spaces, Omega and the induction

Let theta^(i)_b(m) = max(0, floor((7m + C_(i b))/9)) with

```
C_10 = -18,  C_11 = -4,  C_00 = -12,  C_01 = 2,
V^(i)_n = { z^(-n) sum_b y^b sum_{m >= 1-b} s_b(m) 7^(theta^(i)_b(m)) x^m },
Omega(f) = s_0(1) - s_0(2) + s_0(3) + s_1(0) - s_1(1)   (mod 7),  f in V^(1)_n.
```

**Lemma B' (inequalities).** In the U^(1) step,
theta^(1)_b(m) + pi^(1)_(b g)(m, r) >= theta^(0)_g(r) + 1 for all b, g,
m >= 1 - b, r >= 1 - g, except exactly at g = 0, r = 1 and (b, m) in
{(0, 1), (0, 2), (0, 3), (1, 0), (1, 1)}, where the left side is one short. In the
U^(0) step, theta^(0)_b(m) + pi^(0)_(b g)(m, r) >= theta^(1)_g(r) always.

*Proof.* For m >= 11, floor(a/9) + floor(b/9) - floor(d/9) >= floor((a + b - d - 16)/9),
and the constants (the source theta constant C >= -18, eps >= -18 for every pi
of the general form, including Banerjee and Smoot's 0, 16, -2, 12, and the
target theta constant C' <= 2) give a deficit of at least
floor((6m - 54)/9) - 1 >= 0; a clamped theta'(r) = 0 is covered by
theta(m) >= 1. For m < 30, every term is, for r >= 12, of the form
floor((7r + const)/9), so the deficit is periodic in r with period 9, and
`test_step2_inequalities` checks all r < 45. []

**Lemma C' (periodicity).** For n >= 15 each coefficient satisfies, modulo 49,
the scalar recurrence `c(n) = sum_{k=1}^{14} w(k)_0 c(n - k)` (every
coefficient of x^l, l >= 1, of each w(k) is divisible by 49), whose companion
matrix has order dividing 343 modulo 49 (`test_step3_scalar_recurrence`). So
c(n) mod 49 for all n follows from n <= 14.

**Proposition D'.** If n = 2 (mod 7), f is in V^(1)_n and Omega(f) = 0, then
U^(1)(f)/7 is in V^(0)_(7n). (By Lemma B', only the coefficient of x^1 is in
question; it is sum over the five deviant (b, m) of s_b(m) c^(1)_(b 0)(m, n, 1),
and these coefficients are 1, -1, 1, 1, -1 mod 7 for every n = 2 mod 7:
`test_step4_deviant_coefficients`, using Lemma C'.)

**Proposition E'.** If g is in V^(0)_n, then U^(0)(g) is in V^(1)_(7n+2)
(Theorem A' and Lemma B').

**Proposition F'.** If n = 2 (mod 7), f is in V^(1)_n with Omega(f) = 0, and
f' = U^(0)(U^(1)(f))/7, then Omega(f') = 0.

*Proof.* The coordinates of f' in Omega have theta^(1) = 0, and modulo 7 they
receive contributions only from the coordinates t_0(1), t_0(2), t_1(0) of
g = U^(1)(f)/7 (the only ones with theta^(0) = 0). In turn
t = (1/7) sum s_b(m) 7^(theta^(1)_b(m)) c^(1), and only the nine coordinates with
theta^(1)_b(m) <= 1, namely s_0(1..5) and s_1(0..3), matter modulo 7. So
Omega(f') mod 7 is a linear form in those nine coordinates, determined by
c^(1) modulo 49 and c^(0)(., 7n, .) modulo 7, which by Lemma C' depend only on
n mod 343. For each of the 49 values n = 2 mod 7 below 343,
`test_step4_kernel_is_stable` finds every coefficient of the form on the kernel
of Omega (s_0(1) = 7u + s_0(2) - s_0(3) - s_1(0) + s_1(1)) to be 0 mod 7. []

### 2.4 Conclusion

L_1 = U^(0)(1) = z^(-2) ((26072 x + 1347213 x^2 + 30087696 x^3 + ...) +
y (-26036 - 1313862 x - 28423024 x^2 - ...)) is in V^(1)_2 with
Omega(L_1) = 30054381 = 7 * 4293483 (`test_step4_base_case`). With psi(1) = 2,
psi(2b) = 7 psi(2b-1), psi(2b+1) = 7 psi(2b) + 2 (so psi(a) = floor(7^(a+1)/24)
and psi(2b-1) = 2 mod 7), Propositions D', E', F' give by induction

```
L_(2b-1) / 7^(b-1) in V^(1)_(psi(2b-1)) with Omega = 0,     L_(2b) / 7^b in V^(0)_(psi(2b)),
```

and, since z and the prefactors are units of Z[[q]], Theorem 2.
(`test_conclusion_small_alpha` follows the induction for a <= 3.)

Unlike Banerjee and Smoot's d_2, no non-integral "anomalous" term appears, and
the kernel condition is a single linear form modulo 7 rather than an ideal
modulo 49.

## 3. Candidates

Other candidates from the same numerical scan, with only first-power
congruences in the literature found: d_2 and d_11 modulo powers of 11, and d_3
modulo powers of 13 (on X_0(22) and X_0(26), of genus 2).
