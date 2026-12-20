# cue_series

Exact q-series, integer partitions and modular forms in plain Python.

The arithmetic runs on [FLINT](https://flintlib.org) through `python-flint`, so
there is no dependency on SageMath. PARI/GP is an optional extra for spaces of
modular forms.

## Install

```sh
python3 -m venv .venv
.venv/bin/pip install -e ".[dev,pari]"
.venv/bin/python -m pytest
```

Leave out `pari` if you do not need `cue_series.modular`.

## Expressions and series

`q` is a SymPy symbol, so an expression keeps its algebraic form until you ask
for an expansion. `series(f, n)` expands through the `q^n` term.

```python
>>> from cue_series import q, series, qpochhammer
>>> f = 1 / (1 - q)
>>> f
1/(1 - q)
>>> series(f, 10)
1 + q + q^2 + q^3 + q^4 + q^5 + q^6 + q^7 + q^8 + q^9 + q^10 + O(q^11)
```

`qpochhammer(a, base, n)` is the unevaluated symbol `(a; base)_n`, and leaving
out `n` gives the infinite product.

```python
>>> p = 1 / qpochhammer(q, q)
>>> p
1/qpochhammer(q, q, oo)
>>> series(p, 8)
1 + q + 2*q^2 + 3*q^3 + 5*q^4 + 7*q^5 + 11*q^6 + 15*q^7 + 22*q^8 + O(q^9)
>>> series(p.subs(q, q**2) * q**-1, 5)
q^-1 + q + 2*q^3 + 3*q^5 + O(q^6)
```

Expressions are ordinary SymPy objects: `subs`, `simplify`, `latex` and the
rest work on them. `series` handles rational numbers, `q`, sums, products,
integer powers and `qpochhammer`, and says so when it meets anything else.
Write fractions as `q/2`, not `0.5*q`.

## Working with an expansion

`series` returns a `QSeries`: exact integer or rational coefficients, stored in
FLINT, with the precision attached.

```python
>>> s = series(p, 100)
>>> s[100]
190569292
>>> (s.sift(5, 4) % 5).is_zero()              # p(5n+4) = 0 mod 5
True
```

A `QSeries` supports `+ - * / **`, `sift(m, r)` (the series of `a(m*n + r)`),
`dilate(k)` (`q -> q^k`), `theta()` (`q d/dq`), `f % m`, `f(x)` for numerical
evaluation and `to_sympy()`. `f == g` means that f and g agree on every
coefficient both of them know.

`prodmake` and `etamake` recognise products. Here they find the product side
of the first Rogers-Ramanujan identity from its sum side:

```python
>>> from cue_series import prodmake
>>> total = sum(q**(n * n) / qpochhammer(q, q, n) for n in range(5))
>>> prodmake(series(total, 19))
{1: -1, 4: -1, 6: -1, 9: -1, 11: -1, 14: -1, 16: -1, 19: -1}
```

The result `{k: e_k}` means `prod (1 - q^k)^(e_k)`.

Some common series are built directly, to a precision given as `O(q^prec)`:
`etaq`, `eta_quotient`, `jacprod`, `theta3`, `theta4`, `psi`,
`partition_series` and `qpochhammer_series`. `qbinomial` is exact.

```python
>>> from cue_series import eta_quotient
>>> eta_quotient({1: -2, 2: 5, 4: -2}, prec=10)   # theta_3
1 + 2*q + 2*q^4 + 2*q^9 + O(q^10)
```

## Eta quotients

`EtaQuotient({d: r_d})` is `prod eta(d*tau)^(r_d)`, kept symbolically.

```python
>>> import math
>>> from fractions import Fraction
>>> from cue_series import EtaQuotient, gamma0_cusps
>>> theta3 = EtaQuotient({1: -2, 2: 5, 4: -2})
>>> print(theta3)
eta(2*tau)^5 / (eta(tau)^2 * eta(4*tau)^2)
>>> theta3.weight
Fraction(1, 2)
>>> series(theta3, 9)
1 + 2*q + 2*q^4 + 2*q^9 + O(q^10)
```

`order_at_cusp(cusp)` is the invariant order at the cusp `a/c`, the sum of
`gcd(c, d)^2 * r_d / (24 * d)`. With `level=N` it is the order in the local
uniformizer of Gamma_0(N), which is the invariant order times the cusp width
`N / gcd(c^2, N)`. A cusp is an integer, a `Fraction`, a pair `(a, c)` or
`math.inf`.

```python
>>> f = EtaQuotient({1: 2, 11: 2})
>>> f.order_at_cusp(math.inf)
Fraction(1, 1)
>>> f.order_at_cusp(0)
Fraction(1, 11)
>>> f.order_at_cusp(0, level=11)
Fraction(1, 1)
>>> theta3.order_at_cusp(Fraction(1, 2))
Fraction(1, 4)
```

`at_cusp(cusp, N)` gives the eta quotient near a cusp of Gamma_0(N) as a
constant times another eta quotient in the local parameter
`exp(2*pi*i*tau / w)`, where `w` is the width of the cusp.
`expansion_at_cusp` expands that, and `cusp_expansions` does so at every cusp,
in the order of `gamma0_cusps`.

```python
>>> t = EtaQuotient({1: 8, 4: -8})
>>> t.at_cusp(0, 4)
(256, EtaQuotient({1: -8, 4: 8}))
>>> t.expansion_at_cusp(Fraction(1, 2), 4, prec=3)
-16 + 256*q - 2048*q^2 + O(q^3)
>>> gamma0_cusps(4)
[Fraction(0, 1), Fraction(1, 2), inf]
>>> t.cusp_expansions(4, prec=3)
(256*q + 2048*q^2 + O(q^3), -16 + 256*q - 2048*q^2 + O(q^3), q^-1 - 8 + 20*q + O(q^3))
```

What is expanded at the cusp `a/c` is `f((a*tau + b) / (c*tau + d))`, divided
by `(c*tau + d)^k` for weight `k`, where `gamma0_cusp_map(cusp, N)` gives
`(a, b, c, d)`. The map is a matrix of SL_2(Z) followed by a shift of `tau` by
a half integer, chosen to keep the coefficients in as small a field as
possible. They are rational, up to one constant factor, at the cusps `a/c`
with `gcd(c, N/c)` equal to 1 or 2. Those are all the cusps when N is 1, 2, 4
or 8 times an odd squarefree number.

At the other cusps the coefficients lie in a cyclotomic field
`Q(zeta_m)`, with `zeta_m = exp(2*pi*i/m)`. There `expansion_at_cusp` returns
a `CyclotomicSeries`, and `at_cusp` raises `ValueError`, because the result
is not an eta quotient. On Gamma_0(9) the cusps 1/3 and 2/3 need cube roots
of unity:

```python
>>> h = EtaQuotient({1: 3, 9: -3})
>>> for s in h.cusp_expansions(9, prec=3):
...     print(s)
27*q + 81*q^2 + O(q^3)
-6 - 3*zeta3 + 27*q + 81*zeta3*q^2 + O(q^3)
-3 + 3*zeta3 + 27*q + (-81 - 81*zeta3)*q^2 + O(q^3)
q^-1 - 3 + 5*q^2 + O(q^3)
```

The values at 1/3 and 2/3 are the two roots of `y^2 + 9*y + 27`. A square
root in the constant factor, from a weight that is not 0 or from a character,
also gives a `CyclotomicSeries`. The result is a `QSeries` whenever its
coefficients are rational.

Products, quotients and integer powers of eta quotients are eta quotients.
Sums and multiples become SymPy expressions in q, which `series` expands, so
an identity can be checked to any order:

```python
>>> theta4_to_4 = EtaQuotient({1: 8, 2: -4})
>>> theta2_to_4 = 16 * EtaQuotient({2: -4, 4: 8})
>>> series(theta3**4 - theta4_to_4 - theta2_to_4, 100)
O(q^101)
```

## Proving eta quotient identities

`gamma0_cusps(N)`, `gamma0_cusp_width(cusp, N)` and `gamma0_index(N)` describe
Gamma_0(N).

```python
>>> from cue_series import gamma0_cusps, gamma0_cusp_width, gamma0_index
>>> gamma0_cusps(12)
[Fraction(0, 1), Fraction(1, 2), Fraction(1, 3), Fraction(1, 4), Fraction(1, 6), inf]
>>> [gamma0_cusp_width(cusp, 12) for cusp in gamma0_cusps(12)]
[12, 3, 4, 3, 1, 1]
>>> gamma0_index(12)
24
```

An eta quotient knows whether Newman's conditions make it modular on
Gamma_0(N), the least such N, and its character `(D / .)`:

```python
>>> g = EtaQuotient({1: 1, 23: 1})
>>> g.is_modular(23), g.minimal_level(), g.character()
(True, 23, -23)
```

`prove_eta_identity` takes a linear combination as `(coefficient, eta quotient)`
pairs and decides whether it is zero. It checks that the terms are modular of
one weight and character on a common Gamma_0(N), bounds the order at infinity
of a nonzero combination by the valence formula, and expands that far.

```python
>>> from cue_series import prove_eta_identity
>>> result = prove_eta_identity([
...     (1, theta3**4),
...     (-1, EtaQuotient({1: 8, 2: -4})),      # theta_4^4
...     (-16, EtaQuotient({2: -4, 4: 8})),     # theta_2^4
... ])
>>> result.holds
True
>>> result.level, result.weight, result.bound
(4, 2, Fraction(1, 1))
```

The result also carries the lower bounds used at each cusp (`cusp_orders`) and,
when the identity is false, the exponent of the first nonzero coefficient
(`order`).

Terms of half-integral weight, or with a fractional power of q, do not meet
Newman's conditions as they stand. By default the prover then finds an eta
quotient to multiply the identity through by, and reports it. Here it proves
`theta_3(q) + theta_4(q) = 2 theta_3(q^4)`, of weight 1/2:

```python
>>> result = prove_eta_identity([
...     (1, theta3),
...     (1, EtaQuotient({1: 2, 2: -1})),
...     (-2, EtaQuotient({4: -2, 8: 5, 16: -2})),
... ])
>>> result.holds
True
>>> print(result.multiplier)
eta(tau)^2 / eta(2*tau)
>>> result.weight, result.level
(1, 16)
```

The level, weight, bound and orders in the result describe the multiplied
identity. Pass `multiplier=` an eta quotient to choose it yourself, or
`multiplier=None` to require the terms to qualify as given.

## Algebraic relations between modular functions

`modular_polynomial(F, G)` finds a polynomial `p` with `p(F, G) = 0` and proves
the relation. It is the MultiSamba algorithm of Hemmecke, Paule and Radu
(RISC Report 25-09).

A modular function is given by its expansions at the cusps: a tuple with one
`QSeries` or `CyclotomicSeries` for each cusp of the group, each in the local parameter of its cusp.
For an eta quotient that tuple is `cusp_expansions`, and sums, products and
quotients are taken cusp by cusp. `F` must have a pole at every cusp. On
Gamma_0(2), with cusps 0 and infinity, take `t = (eta(tau) / eta(2*tau))^24`
and the Klein invariant `j = (t + 256)^3 / t^2`:

```python
>>> import sympy
>>> from cue_series import modular_polynomial, samba
>>> G = EtaQuotient({1: 24, 2: -24}).cusp_expansions(2, prec=20)  # t at 0 and oo
>>> F = tuple((s + 256) ** 3 / s**2 for s in G)                  # j at 0 and oo
>>> p = modular_polynomial(F, G)
>>> sympy.collect(p, sympy.Symbol("y"))
y**3 + y**2*(768 - x) + 196608*y + 16777216
```

Here `x` stands for `F` and `y` for `G`. The relation is a proof because the
algorithm stops only when `p(F, G)` has a zero at every cusp, and a modular
function with no poles and a zero is zero. That needs the functions to be
holomorphic on the upper half plane and the tuples to cover every cusp.

`samba(F, G1, ..., Gr)` computes a basis of the algebra `C[F, G1, ..., Gr]` as
a module over `C[F]`. The basis decides whether another function lies in the
algebra, and writes it as a polynomial if it does:

```python
>>> basis = samba(F, G)
>>> basis.polynomials
(1, -x*y + y**2 + 768*y, -x + y)
>>> basis.express(tuple(1 / s for s in G))                      # 1/t
x*y/16777216 - y**2/16777216 - 3*y/65536 - 3/256
>>> samba(F).express(G) is None                                 # t is not a polynomial in j
True
```

The series are truncated, so a computation can run out of known terms. It then
raises `PrecisionError`; give more terms and run it again.

Expansions over cyclotomic fields work the same way. The relation is then
proved at every cusp. Its coefficients are rational whenever the functions
have rational coefficients at some cusp, such as infinity, and the
polynomial has the least possible degree. Here is j in terms of the
Hauptmodul `h` of Gamma_0(9). `level_one_cusp_expansions` gives the
expansions of a function on SL_2(Z), such as j, at the cusps of Gamma_0(N):

```python
>>> from cue_series import eta_quotient, level_one_cusp_expansions
>>> from cue_series.series import q
>>> t = q**-1 * eta_quotient({1: 24, 2: -24}, prec=42)
>>> j = ((t + 256) ** 3 / t**2).O(40)
>>> H = h.cusp_expansions(9, prec=40)
>>> p = modular_polynomial(level_one_cusp_expansions(j, 9), H)
>>> x, y = sympy.symbols("x y")
>>> sympy.factor(sympy.solve(p, x)[0])
(y + 9)**3*(y**3 + 243*y**2 + 2187*y + 6561)**3/(y**9*(y**2 + 9*y + 27))
```

Elements of the basis from `samba` can have coefficients in the cyclotomic
field even then; SymPy shows them in powers of `exp(2*I*pi/m)`.

Functions that are not built from eta quotients can be used too, if you supply
their expansions at the cusps yourself, with the maps of `gamma0_cusp_map`.

## Cyclotomic numbers and series

`zeta(m, k)` is the root of unity `zeta_m^k`. A `CyclotomicNumber` is an
element of `Q(zeta_m)`, in the basis `1, zeta_m, ..., zeta_m^(d-1)` with
`d = phi(m)`. Numbers from different fields combine in the smallest field
that contains both.

```python
>>> from cue_series import zeta, sqrt_rational, twist
>>> from cue_series.series import O
>>> w = zeta(3)
>>> w**2 + w + 1
0
>>> 1 / (1 - w)
2/3 + 1/3*zeta3
>>> sqrt_rational(-3)
1 + 2*zeta3
>>> (zeta(3) + zeta(4)).modulus
12
```

A `CyclotomicSeries` is `f_0 + zeta_m*f_1 + ... + zeta_m^(d-1)*f_(d-1)`, with
each part `f_j` a `QSeries`. So it has the same interface and precision rules
as `QSeries`, and the arithmetic still runs in FLINT. A product costs about
`d^2` products of `QSeries`. Rational series and numbers mix with it freely.

```python
>>> f = 1 + w * q + O(q**4)
>>> 1 / f
1 - zeta3*q + (-1 - zeta3)*q^2 - q^3 + O(q^4)
>>> f.conjugate(2)                                  # zeta3 -> zeta3^2
1 + (-1 - zeta3)*q + O(q^4)
>>> twist(1 + q + q**2 + O(q**3), Fraction(1, 4))   # q -> zeta4 * q
1 + zeta4*q - q^2 + O(q^3)
```

`shrink()` rewrites a number or series in the smallest cyclotomic field that
contains it, and `to_qseries()` turns a rational `CyclotomicSeries` into a
`QSeries`.

## Generalized eta quotients and Gamma_1(N)

For `0 < g < delta` the generalized eta function is

    eta_{delta,g}(tau) = q^(delta*P_2(g/delta)/2) * prod over m = +-g mod delta of (1 - q^m),

with `P_2(t) = {t}^2 - {t} + 1/6`. A `GeneralizedEtaQuotient` is a product
of these and of ordinary `eta(delta*tau)`, from `{(delta, g): r}`. A key
`(delta, 0)`, or just `delta`, means `eta(delta*tau)`. The
Ramanujan-Goellnitz-Gordon continued fraction is
`R(q) = q^(1/2) (q, q^7; q^8)_oo / (q^3, q^5; q^8)_oo`:

```python
>>> from cue_series import GeneralizedEtaQuotient, gamma1_cusps, gamma1_index
>>> R = GeneralizedEtaQuotient({(8, 1): 1, (8, 3): -1})
>>> R.order_at_cusp(math.inf)
Fraction(1, 2)
>>> R.is_modular(8), (R**2).is_modular(8)
(False, True)
>>> gamma1_cusps(8)
[Fraction(0, 1), Fraction(1, 2), Fraction(1, 3), Fraction(1, 4), Fraction(3, 8), inf]
>>> [(R**2).order_at_cusp(c, 8) for c in gamma1_cusps(8)]
[Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(-1, 1), Fraction(1, 1)]
```

`is_modular(N)` decides exactly whether the quotient is invariant under
Gamma_1(N). It computes the multiplier of every factor on a set of
generators of the group (`gamma1_generators`) from the transformation
formulas. `gamma1_cusps`, `gamma1_cusp_width` and `gamma1_index` describe the
group, with widths and index taken in PSL_2(Z).

`expansion_at_cusp` and `cusp_expansions` work as for `EtaQuotient`, with the
cusps and maps (`gamma1_cusp_map`) of Gamma_1(N). The expansions come from the
transformation of Siegel functions, since
`eta_{delta,g}(tau) = -g_(g/delta, 0)(delta*tau)`, and usually have
cyclotomic coefficients. `R^2` has a single simple pole, so it is a
Hauptmodul of Gamma_1(8), and j is a rational function of it.
`level_one_cusp_expansions(j, N, group="Gamma1")` gives j at the cusps:

```python
>>> T = (R**2).cusp_expansions(8, prec=40)
>>> F = level_one_cusp_expansions(j, 8, group="Gamma1")
>>> p = modular_polynomial(F, T)
>>> sympy.factor(sympy.solve(p, x)[0])
(y**8 + 232*y**7 + 732*y**6 - 1192*y**5 + 710*y**4 - 1192*y**3 + 732*y**2 + 232*y + 1)**3/(y*(y - 1)**2*(y + 1)**4*(y**2 - 6*y + 1)**8)
```

`GeneralizedEtaQuotient.from_series(f, N)` writes a q-series as
`c * q^e * quotient` when its product exponents are periodic modulo N and
symmetric. `prove_gamma1_identity` decides whether a linear combination of
modular functions on Gamma_1(N) is zero, by the valence formula, the same way
`prove_eta_identity` does on Gamma_0(N). Here is Alladi's identity
`G(-q^2) - q H(-q^2) = (q; q^2)_oo / (-q^2; q^2)_oo` for the
Goellnitz-Gordon functions `G = 1/(q, q^4, q^7; q^8)_oo` and
`H = 1/(q^3, q^4, q^5; q^8)_oo`, on Gamma_1(32):

```python
>>> from cue_series import QSeries, qpochhammer_series, prove_gamma1_identity
>>> def poch(a, b, c=1):
...     return qpochhammer_series(a, b, c=c, prec=200)
>>> def at_minus_q2(f):                                    # f(-q^2)
...     terms = {2 * n: (-1) ** (n % 2) * c for n, c in f.terms().items()}
...     return QSeries.from_dict(terms, prec=200)
>>> G = at_minus_q2(1 / (poch(1, 8) * poch(4, 8) * poch(7, 8)))
>>> H = at_minus_q2(1 / (poch(3, 8) * poch(4, 8) * poch(5, 8)))
>>> _, e1, g = GeneralizedEtaQuotient.from_series(G, 32)
>>> _, e2, h = GeneralizedEtaQuotient.from_series(q * H, 32)
>>> rhs = EtaQuotient({1: 1, 4: -1})                       # (q; q^2) / (-q^2; q^2)
>>> e1 == e2 == -rhs.order_at_cusp(math.inf)
True
>>> result = prove_gamma1_identity([(1, g / rhs), (-1, h / rhs), (-1, GeneralizedEtaQuotient())])
>>> result.holds, result.level, result.bound
(True, 32, Fraction(8, 1))
```

### Finding an identity, then proving it

Linear algebra on q-expansions suggests identities, and the valence formula
then proves them. For example, among quotients of `eta_{9,g}`, the function

    t = eta_{9,4}^2 / (eta_{9,1} * eta_{9,2}) = q^-1 (q^4, q^5; q^9)^2 / ((q, q^8; q^9) (q^2, q^7; q^9))

has a single simple pole on Gamma_1(9), so it is a Hauptmodul. Both `t(tau)`
and `t(2*tau)` have degree 3 on Gamma_1(9) ∩ Gamma_0(18), so they satisfy a
relation of bidegree at most (3, 3). A kernel computation finds it:

```python
>>> from flint import fmpz_mat
>>> t = GeneralizedEtaQuotient({(9, 4): 2, (9, 1): -1, (9, 2): -1})
>>> t2 = GeneralizedEtaQuotient({(18, 8): 2, (18, 2): -1, (18, 4): -1})   # t(2*tau)
>>> u, v = t.series(200), t2.series(200)
>>> monomials = [(i, k) for i in range(4) for k in range(4)]
>>> columns = [u**i * v**k for i, k in monomials]
>>> matrix = fmpz_mat(159, 16, [int(c[n]) for n in range(-9, 150) for c in columns])
>>> kernel, nullity = matrix.nullspace()
>>> nullity
1
>>> c = [int(kernel[i, 0]) for i in range(16)]
>>> c = [ci // c[monomials.index((3, 2))] for ci in c]
>>> P = sum(ci * x**i * y**k for ci, (i, k) in zip(c, monomials))
>>> sympy.collect(sympy.expand(P), x)
x**3*y**2 + x**2*(-y**2 - 4*y - 1) + x*(-y**3 - 4*y**2 - 4*y) - y**3 - 2*y**2 - y
```

That is `u^3 v^2 - u^2 (v^2 + 4v + 1) - u v (v + 2)^2 - v (v + 1)^2 = 0` for
`u = t(tau)` and `v = t(2*tau)`. Each monomial `u^i v^k` is a generalized
eta quotient, and they are all modular functions on Gamma_1(18), so the
valence formula proves the relation:

```python
>>> terms = [(ci, t**i * t2**k) for ci, (i, k) in zip(c, monomials) if ci]
>>> result = prove_gamma1_identity(terms)
>>> result.holds, result.level, result.bound
(True, 18, Fraction(5, 1))
```

In the notation of S. Cooper, *Ramanujan's Theta Functions* (Springer, 2017),
Chapter 9, Exercise 2, `t = alpha * beta^2`. That exercise gives relations
between alpha, beta and gamma at the same argument, as does Ramanujan's
Entry 2 (vi)-(viii) in Chapter 20 of B. C. Berndt, *Ramanujan's Notebooks,
Part III* (Springer, 1991). The relation between `t` at `tau` and `2*tau` is in
neither book.

The same search and proof give modular equations of other degrees. With the
Hauptmoduln

    t_7 = eta_{7,2}^2 eta_{7,3} / eta_{7,1}^3 = q^-1 (q^2, q^5; q^7)^2 (q^3, q^4; q^7) / (q, q^6; q^7)^3
    t_9 = eta_{9,2} eta_{9,4} / eta_{9,1}^2   = q^-1 (q^2, q^7; q^9) (q^4, q^5; q^9) / (q, q^8; q^9)^2

of Gamma_1(7) and Gamma_1(9) (here `t_9 = t + 1`), and `u = t_N(tau)`,
`v = t_N(p*tau)`:

| N | p | modular equation |
|---|---|---|
| 7 | 2 | `u^3 (v-1)^2 - u^2 (6v^2 - 6v + 1) - u v (v^2 - 6v + 3) - v = 0` |
| 7 | 3 | `u^4 v^3 + u^3 (-10v^3 + 6v + 1) + 3u^2 v^2 (8v - 7) - u v (v^3 + 12v^2 - 18v + 6) + v (v-1)^3 = 0` |
| 9 | 2 | `u^3 (v-1)^2 - u^2 (2v-1)^2 - u v (v^2 - 4v + 1) - v = 0` |
| 9 | 3 | `(u^3 - v)(v^2 - v + 1) = 3 u v (u - 1)(2v - 1)` |

The equations of degree 5, of bidegree (6, 6), are in
`tests/test_generalized_eta.py`, each proved on Gamma_1(Np), together with a
degree 2 equation at level 11 (for a function of degree 2 on Gamma_1(11),
which has genus 1) and one at level 13.

At level 13 the function is
`t_13 = eta_{13,4} eta_{13,6} / (eta_{13,1} eta_{13,5})`, a Hauptmodul of the
group Gamma_H(13) with H = {±1, ±5}, of index 3 in Gamma_0(13). Gamma_1(7),
Gamma_1(9) and Gamma_H(13) are the cyclic triple covers of genus 0 of the
curves X_0(N), and they form one family. With `x_N = (eta(N tau)/eta(tau))^r`
the Hauptmodul of Gamma_0(N), for r = 4, 3, 2, and `a = 2r - 2`:

    x_N = t_N (t_N - 1) / (t_N^3 - (a + 2) t_N^2 + (a - 1) t_N + 1),

whose denominator is Shanks' simplest cubic in `-t_N`, and the three degree 2
modular equations are

    u^3 (v-1)^2 - u^2 (a v^2 - a v + 1) - u v (v^2 - a v + a - 3) - v = 0.

The equations of degrees 3 and 5 do not follow such a simple pattern.
None of these level 7 and level 9 modular equations is in the two books
above, nor in R. J. Evans, *Theta function identities* (J. Math. Anal. Appl.
147, 1990), W. Duke, *Continued fractions and modular functions* (Bull. AMS 42,
2005), where `t_7` is the function h, or Z.-G. Liu, *On certain identities of
Ramanujan* (J. Number Theory 83, 2000); these give relations at a single
argument only. The same search at levels 10 and 12 reproduces known modular
equations exactly: degrees 2 and 5 for `k = 1/t_10` in Y. Lee and Y. K. Park
(Open Math. 18, 2020, Proposition 3.6), and degrees 3 and 5 for `h = 1/t_12`
in M. S. Mahadeva Naika, B. N. Dharmendra and K. Shivashankara (Cent. Eur.
J. Math. 6, 2008, Theorems 3.5 and 3.6).

## Groups between Gamma_1(N) and Gamma_0(N)

For a subgroup H of (Z/N)^*, the group Gamma_H(N) consists of the matrices
of Gamma_0(N) whose lower right entry lies in H modulo N. H is given by
generators, and -1 is always included, so `[]` gives Gamma_1(N) and all units
give Gamma_0(N). `gammaH_subgroups`, `gammaH_cusps`, `gammaH_cusp_width`,
`gammaH_index` and `gammaH_genus` describe these groups, and
`is_modular(N, H=...)` and `order_at_cusp(cusp, N, H=...)` work on them.

```python
>>> from cue_series import gammaH_genus, gammaH_cusps
>>> gammaH_genus(13, []), gammaH_genus(13, [5]), gammaH_genus(19, [7])
(2, 0, 1)
>>> t13 = GeneralizedEtaQuotient({(13, 4): 1, (13, 6): 1, (13, 1): -1, (13, 5): -1})
>>> t13.is_modular(13, H=[5])
True
>>> [t13.order_at_cusp(c, 13, H=[5]) for c in gammaH_cusps(13, [5])]
[Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(1, 1), Fraction(-1, 1)]
```

Up to level 100 there are 24 groups Gamma_H(N) of genus 0 and 24 of genus 1.
Those strictly between Gamma_1(N) and Gamma_0(N) are:

| genus | N | index in Gamma_0(N) | remark |
|---|---|---|---|
| 0 | 13 | 2 | Hauptmodul 1/R, Cooper and Ye's level 13 function |
| 0 | 13 | 3 | Hauptmodul `t_13` above; the triple cover of X_0(13) |
| 0 | 16 | 2 | Gamma_1(8) ∩ Gamma_0(16) |
| 0 | 25 | 2 | conjugate to Gamma(5) |
| 1 | 15, 20, 24, 27, 32 | 2, 2, 2, 3, 2 | Gamma_1(M) ∩ Gamma_0(Mp) |
| 1 | 17 | 2 and 4 | |
| 1 | 19 | 3 | the triple cover of X_0(19) |
| 1 | 21 | 2 | |

Each of these carries a generalized eta quotient of degree 1 (genus 0) or 2
(genus 1), found by solving for exponents, constant on the orbits of H, whose
divisor is a given divisor of cusps. On the curves of genus 1 at levels 17
and 19, two such functions satisfy a cubic relation, a model of the curve:

    x = eta_{17,2} eta_{17,8} / (eta_{17,1} eta_{17,4}),  y = eta_{17,6} eta_{17,7} / (eta_{17,2} eta_{17,8}):
        x^2 y - x y^2 - x y + y + 1 = 0,

    x = eta_{19,1} eta_{19,7} eta_{19,8} / (eta_{19,2} eta_{19,3} eta_{19,5}),
    y = eta_{19,4} eta_{19,6} eta_{19,9} / (eta_{19,1} eta_{19,7} eta_{19,8}):
        x^2 y - x y^2 + 2 x y + 1 = 0.

`tests/test_gammaH.py` proves these and modular equations of degrees 2, 3
and 5 for the functions on the groups at levels 13, 17, 19 and 21, for
example, for `u = 1/R(q)` and `v = 1/R(q^2)`,

    u^3 v^2 - u^2 (2v^2 + 2v + 1) - u v (v^2 - 2v + 2) - v = 0.

The equations of degree 3 and 5 are marked slow; run them with
`pytest --runslow`.

Every identity found this way, including models and modular equations of the
curves of genus 2 to 7 up to level 100 and the least degrees of eta quotients
on 144 intermediate groups (65 primitive), most of genus 8 or more, is listed
in full in [IDENTITIES.md](IDENTITIES.md), with
the group it is proved on, the test that proves it, and where it was looked
for in the literature. That file is generated from the tests by
`scripts/make_identities.py`.

## U_ell and the localization method

`prove_U_identity(f, ell, terms, N)` proves identities of the form
`U_ell(f) = sum c_i g_i`, where `U_ell` sends `sum a(n) q^n` to
`sum a(ell n) q^n` (it is `QSeries.sift(ell)`), f is an eta quotient of weight
0 on Gamma_0(ell N) with ell dividing N, and the g_i are eta quotients of weight
0 on Gamma_0(N). The order of `U_ell(f)` at each cusp of Gamma_0(N) is bounded
below from the orders of f at the cusps above it
(`u_operator_order_bound`), and the valence formula does the rest. Ramanujan's
`sum p(5n + 4) q^n = 5 (q^5; q^5)^5 / (q; q)^6` is

```python
>>> from cue_series import prove_U_identity
>>> prove_U_identity(
...     EtaQuotient({1: -1, 25: 1}), 5, [(5, EtaQuotient({1: -6, 5: 6}))], 5
... ).holds
True
```

`cue_series.localization` adds the tools of Smoot's localization method for
congruence families (arXiv:2111.07131). `u_polynomial` writes `U_ell(f)` as a
polynomial in a Hauptmodul and proves it, and `GenusZeroLocalization` applies
the operators `U_ell` and `U_ell(A * .)` to any `P(x) / (1 + c x)^n`, from a
modular equation for x and their values on `1, x, ..., x^(d-1)`. For Smoot's
Hauptmodul x of Gamma_0(6):

```python
>>> from cue_series import u_polynomial
>>> x = EtaQuotient({1: -5, 2: 1, 3: -1, 6: 5})
>>> u_polynomial(x, 3, x, 6)
{1: 19, 2: 360, 3: 1728}
```

`Localization` does the same on `Q[x] + y Q[x] + ...`, for curves of positive
genus, and `prove_U_identity` also accepts a linear combination of eta
quotients on the left, since there x and y are combinations of eta quotients.

`tests/test_localization.py` reproduces the computations of Smoot's proof that
`d_2(n) = 0 mod 3^(2 floor(a/2) + 1)` when `8n = 1 mod 3^a`: the modular
equation, the six fundamental relations, the recurrence bounds of his
Theorem 3.4 and the main theorem for `a <= 6`. `tests/test_localization_genus1.py`
does the same for Banerjee and Smoot's genus 1 proof that
`d_2(n) = 0 mod 7^floor(a/2)` when `8n = 1 mod 7^a` (arXiv:2306.15594), on
X_0(14): the modular equation of degree 14, the 56 fundamental relations, their
Theorems 3.1 and 3.4, the congruence ideal and its stability, and the main
theorem for `a <= 3`.

New congruence families proved with these tools,
`d_1(n) = 0 mod 5^floor(a/2)` when `12n = 1 mod 5^a` and
`d_1(n) = 0 mod 7^floor(a/2)` when `12n = 1 mod 7^a`, and computer-assisted
families for `d_15`, `d_19` and `d_25` modulo powers of 5, are written up in
[LOCALIZATION_CONGRUENCES.md](LOCALIZATION_CONGRUENCES.md), with the tests that
carry out their computations.

Every class of the 5-, 7- and 13-dissections of the spt function has a proved
formula in [SPT_DISSECTIONS.md](SPT_DISSECTIONS.md), including Garvan's classes
`5n+4`, `7n+5` and `13n+6`, which hold Andrews' congruences (a reproof of Garvan's
results). They are checked in `tests/test_spt_dissections.py`,
`tests/test_spt_mock_classes.py` and `tests/test_spt_garvan.py`.

A list of mathematical typos in the author's arXiv articles, found and checked
with this library, is in
[THE_MANY_ERRORS_OF_JENNINGS_SHAFFER.md](THE_MANY_ERRORS_OF_JENNINGS_SHAFFER.md).

A proof that the tail of the colored Jones polynomial of the knot 8_5 is not
modular, with its full asymptotic expansion and results for a pretzel family, is
in [KNOT_TAILS.md](KNOT_TAILS.md), certified by `tests/test_knot_tails.py`.

Modular combinations of rank-two Nahm sums for the family
`A_g = [[8g, 4g-1],[4g-1, 2g]]`, including one of Storzer's open matrices, are proved
in [NAHM_FAMILY.md](NAHM_FAMILY.md), checked by `tests/test_nahm_family.py`.

Exact circle-method formulas for Cesana's false theta quotients at every `N`
(including her excluded family `N = 6M^2`, and so the rank `N(m,n)` at fixed
`m`), for the overpartition spt functions, for Dyson's rank at every modulus and
for the overpartition M2-rank at odd moduli, are in
[CIRCLE_METHOD.md](CIRCLE_METHOD.md), checked by `tests/test_circle_method.py`.

Results on truncated theta series around Merca's conjectures (including
Conjecture 6.15(iii) for all `1 <= S < R` and Ding–Sun's Conjecture 7.1) and on the
"second class" of Krattenthaler–Merca–Radu product formulae are in
[MERCA_SERIES.md](MERCA_SERIES.md), checked by `tests/test_merca_series.py`.

A corrected lower bound for the orders of Zwegers' mu~ at cusps (fixing
Prop. 5.1 of arXiv:1601.06674 when `|{u} - {w}| > 1/2`) is in
[MOCK_CUSP_ORDERS.md](MOCK_CUSP_ORDERS.md), checked in `tests/test_mock_cusp_orders.py`.

## Mock theta functions

`cue_series.mock` works with Appell-Lerch sums `m(x, q, z)`, Hecke-type double
sums `f_{a,b,c}(x, y, q)` and theta products in the notation of Hickerson and
Mortenson, and proves identities among them: it rewrites everything as
canonical Appell-Lerch sums plus theta products, requires the Appell-Lerch sums
to cancel, and proves the theta identities left over by the valence formula on
Gamma_1(N). Ramanujan's identity for the third order `f(q)`:

```python
>>> from cue_series.mock import J, Mono, Term, appell_lerch, expand, jtheta, theta_const
>>> rhs = [appell_lerch(Mono(-1, 1), Mono(1, 3), Mono(1, 1), theta_const(4)),
...        Term(jtheta(Mono(1, 3), Mono(1, 6)) ** 2 / J(1))]
>>> expand(rhs, 8)
1 + q - 2*q^2 + 3*q^3 - 3*q^4 + 3*q^5 - 5*q^6 + 7*q^7 + O(q^8)
```

[MOCK_THETA.md](MOCK_THETA.md) describes the method and its proofs of six of
the ten fifth order mock theta conjectures from Andrews' Hecke-type sums.

## Partitions

```python
>>> from cue_series import partition_count, partition_series, partitions, crank
>>> partition_count(1000)
24061467864032622473692149727991
>>> partition_series(6)
1 + q + 2*q^2 + 3*q^3 + 5*q^4 + 7*q^5 + O(q^6)
>>> [crank(p) % 11 for p in partitions(6)]
[6, 0, 4, 10, 3, 1, 8, 2, 9, 7, 5]
```

## Modular forms

```python
>>> from cue_series.modular import modular_forms_basis
>>> modular_forms_basis(11, 2, 6, space="cusp")
[q - 2*q^2 - q^3 + 2*q^4 + q^5 + O(q^6)]
```

This calls PARI's `mf` package and returns q-expansions as `QSeries`, for
Gamma_0(N) with trivial character.

## Not here yet

- A second variable: `series` expands in q only, so the rank and crank
  generating functions in z and q are not supported.
- Symbolic forms of the theta functions; for now they are written with
  `qpochhammer` or `EtaQuotient`, or built directly as series.
- Expansions with cyclotomic coefficients. They are needed at the cusps `a/c`
  of Gamma_0(N) with `gcd(c, N/c) > 2`, so `cusp_expansions` does not yet work
  when N is divisible by 16 or by the square of an odd prime.
- Proofs on Gamma_1(N), and for identities with terms that are not eta
  quotients.
- Fractional powers of q. `series` expands an eta quotient only when its
  leading power of q is an integer; `eta_quotient(f.exponents, prec=n)` gives
  the product without that power.
- Riemann surfaces.
