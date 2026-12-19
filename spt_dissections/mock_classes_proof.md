# Proofs of the mock-class identities for l = 5, 7 and the modular classes for l = 13

All commands run from the repository root with `.venv/bin/python`. Nothing outside
`scripts/spt_mock/` was edited.

## What is proved

With `a(n) = 12 spt(n) + (24n-1) p(n)` and `G_k(q) = sum_n a(ln+k) q^n`:

1. **l = 5, classes 5n and 5n+3.** The two identities stated in SPT_DISSECTIONS.md,

   ```
   G_0 = Pi3(-R^-9 + 909 q R^-4 + 1373 q^2 R - 273 q^3 R^6) + (114 q A_{5,1} - 6 q A_{5,4})/(q^5;q^5),
   G_3 = Pi3(273 R^-6 + 1373 q R^-1 - 909 q^2 R^4 - q^3 R^9) + (-78 q A_{5,2} + 42 q A_{5,3})/(q^5;q^5),
   ```

   with `Pi3 = (q^5;q^5)^10/(q;q)^7`, `R = (q,q^4;q^5)/(q^2,q^3;q^5)`, and
   `A_{b,c}(q) = sum_m (-1)^m q^{l m(3m+1)/2 + bm}/(1 - q^{lm+c})^2`. Script: `prove5.py` (25 s).
2. **l = 7, classes 7n, 7n+2, 7n+6.** The three identities in `scripts/spt_mock/identities7.txt`
   (each has two Appell sums and nine products). Script: `prove7.py` (9 min).
3. **l = 13, classes k = 2, 3, 5, 7, 9, 10.** For each class there is an explicit weight-adjusting
   generalized eta quotient `W_k` such that `G_k W_k` is a polynomial of degree K in the six
   weight-1 Eisenstein series of Gamma_1(13). The polynomials are in `scripts/spt_mock/l13_integral.json`
   (integer coefficients; a rational-basis form was also computed but is not stored). Scripts: `l13_W.py`,
   `l13_fit.py`, `l13_integral.py` (about 1 min each).

With the classes already proved in `tests/test_spt_dissections.py` (5n+1, 5n+2, 7n+1, 7n+3,
7n+4) and Garvan's special classes 5n+4 and 7n+5, every class of the 5- and 7-dissections of a(n)
is now proved. The spt versions follow from `T_k = (A_k - 24 l theta(P_k) - (24k-1) P_k)/12`
together with the p(n) dissections.

Garvan's special classes were not used. The proofs for 5 and 7 use the proved modular classes
(5n+1, 5n+2; 7n+1, 7n+3, 7n+4) as inputs.

## Notation

Hickerson-Mortenson (HM, arXiv:1208.1421):
`j(x;q) = (x)_oo (q/x)_oo (q)_oo`,
`m(x,q,z) = j(z;q)^-1 sum_r (-1)^r q^{r(r-1)/2} z^r / (1 - q^{r-1} x z)`. New objects:

```
Dm(x,q,z) = x d/dx m(x,q,z),
L(y;Q)    = y d/dy log j(y;Q)
          = -sum_{n>=0} y Q^n/(1 - y Q^n) + sum_{n>=1} (Q^n/y)/(1 - Q^n/y),
E(y;Q)    = L(y;Q) + r/N - 1/2        for y = s q^r, s = +-1, Q = q^N, 0 < r < N.
```

`sigma^{(t)}_l(q) = sum_{n = t mod l} sigma(n) q^n`.

## Lemma 1: A_{b,c} through level-1 Appell-Lerch sums

Let c not be 0 mod l, put `Q3 = q^{3l}`, `w = q^{3c}` and `y_s = q^{b+ls-l}`. Then

```
A_{b,c}(q) = sum_{s=0}^{2} q^{cs} [ (1+s) S_s(w) + 3 w S_s'(w) ],
S_s(w) = sum_m (-1)^m Q3^{m(m+1)/2} y_s^m / (1 - w Q3^m),
S_s    = -y_s^{-1} j(y_s;Q3) m(w/y_s, Q3, y_s)                if y_s is not a power of Q3,
S_s    = (-1)^k Q3^{-k(k+1)/2} J_1^3 / j(w Q3^{-k}; Q3)      if y_s = Q3^k   (J_1 = (Q3;Q3)_oo).
```

*Proof.* Put `x = z q^{lm}` and `z = q^c`. Then `1/(1-x)^2 = (1 + z d/dz) 1/(1-x)`, and
`1/(1-x) = (1 + x + x^2)/(1 - x^3)`. Also `l m(3m+1)/2 = 3l m(m+1)/2 - lm`. Together these give
`A_{b,c} = [(1 + z d/dz) sum_s z^s S_s(z^3)]` at `z = q^c`. The first form of S_s is the definition
of m with r = m+1. The second comes from shifting m by k and using HM's reciprocal identity
`sum_n (-1)^n q^{n(n+1)/2}/(1 - z q^n) = J_1^3/j(z;q)` (HM Section 2). Every series converges
absolutely, and `j(w Q3^-k) != 0` because c is not 0 mod l. QED

`test_reduce.py` checks Lemma 1 together with the normal form below in 1146 cases
(`l = 5, 7`, every `b` in `[-3l, 3l]`, `c = +-1..+-(l-1), c + l`), each to O(q^100).

## Lemma 2: rewriting rules (identities of meromorphic functions)

For `Q = q^N`, generic `x` and `z`, and a fixed `z0`:

* HM Proposition 3.1 gives `m(Qx) = 1 - x m(x)` and `m(x,z) = x^-1 m(x^-1, z^-1)`. Applying
  `x d/dx` gives `Dm(Qx) = -x m(x) - x Dm(x)` and
  `Dm(x,z) = -x^-1 m(x^-1,z^-1) - x^-1 Dm(x^-1,z^-1)`. Iterating, `m(Q^k x)` and `Dm(Q^k x)` become
  explicit Laurent monomials in x plus multiples of `m(x)` and `Dm(x)`; the x-degrees are tracked.
* HM Theorem 3.3: `m(x,z) - m(x,z0) = Theta(x) = z0 J_1^3 j(z/z0) j(x z z0)/(j(z0) j(z) j(x z0) j(x z))`.
  Applying `x d/dx`: `Dm(x,z) - Dm(x,z0) = Theta(x) [L(x z z0) - L(x z0) - L(x z)]`.
* From `j(Qy) = -y^-1 j(y)` and `j(1/y) = -y^-1 j(y)`: `L(Qy) = L(y) - 1`, `L(1/y) = 1 - L(y)`,
  `L(-1) = 1/2`, and `L(+-q^{N/2}) = 0`. So every `L(+-q^e)` is a constant plus
  `+-E(+-q^r)` with `0 < r < N/2`.

The canonical forms are `m(q^a, q^N, -1)` and `Dm(q^a, q^N, -1)` with `0 <= a <= N/2`, and
`E(+-q^r; q^N)` with `0 < r < N/2`. `dmock.normalize` applies the rules, and `dmock.appell_A` applies
Lemma 1. Since every rule is an identity of meromorphic functions in x and z, the normal form equals
the input as a q-series.

## Lemma 3: E(y;Q) is a holomorphic modular form of weight 1

Let `y = s q^r` with `0 < r < N`, `Q = q^N`, and `b = 0` (s = 1) or `b = 1/2` (s = -1). Then
`E(s q^r; q^N)` lies in `M_1(Gamma_1(2N))`, and in `M_1(Gamma_1(N))` if s = 1. At every cusp its
order is >= 0.

*Proof.* Let `theta(u;t) = -i e(t/8) e(-u/2) j(e(u); e(t))`. This is the odd Jacobi theta function,
a Jacobi form of weight 1/2 and index 1/2. Put
`psi(u,t) = (2 pi i)^-1 d/du log theta(u;t) + Im(u)/Im(t)`. Then psi is invariant under
`u -> u + lambda t + mu`, and `psi(u/(ct+d), gamma t) = (ct+d) psi(u,t)` for gamma in SL_2(Z). This is
the usual non-holomorphic correction of the elliptic derivative of a Jacobi form; the two factors of
index m contribute `-4 pi i m lambda` and `4 pi i m c u/(ct+d)`, and both cancel against the
`Im u / Im t` term.

Now `E(tau) = psi(r tau + b, N tau)`, because
`(2 pi i)^-1 d/du log theta = -1/2 + L(e(u); e(t))` and `Im(u)/Im(t) = r/N`. Take gamma in
Gamma_1(2N), and use `N gamma tau = gamma'(N tau)` with `gamma' = (A, NB; C/N, D)`. The torsion point
`(r/N, b)` goes to `((rA + bC)/N, rB + bD)`, which is `(r/N, b)` modulo `Z^2`. So
`E(gamma tau) = (C tau + D) E(tau)`.

E is holomorphic on H, because `(r/N, b)` is not in `Z^2` and theta vanishes only on the lattice.
At a cusp, `E|gamma` is again a function of this type, possibly expanded in fractional powers e(tau/D') (corrected after review). After an elliptic shift
the relevant point has a in [0, 1), and its expansion is `a - 1/2 + L(e(b) q^a; q)`. All its exponents are
>= 0, so E is holomorphic at every cusp. QED

`check_E_modular.py` confirms `E(g tau) = (c tau + d) E(tau)` numerically, with relative error
1e-26, for five torsion points and two elements of Gamma_1(2N) each.

## Lemma 4: the sigma classes

For a prime l and `t != 0 mod l`, `sigma^{(t)}_l(tau)` lies in `M_2(Gamma_1(l^2))`.

*Proof.* `sigma^{(t)}_l = (1/l) sum_j e(-tj/l) (1 - E_2(tau + j/l))/24`. For gamma in Gamma_1(l^2),
`T^{j/l} gamma T^{-j/l}` is integral and has the same lower row action
(`c(tau + j/l) + d - cj/l = c tau + d`). So the quasi-modular anomaly `6c(c tau + d)/(pi i)` of each
`E_2(tau + j/l)` is the same for every j, and it cancels in the sum because
`sum_j e(-tj/l) = 0`. QED

## Theorem 1: l = 5, classes 0 and 3, and l = 7, classes 0, 2 and 6

The identities in "What is proved" hold.

*Proof.*

**Step 1: the class equations.** By Andrews, `(q;q)_oo S(q) = sigma(q) + D(q)` with
`D(q) = sum_{n != 0} (-1)^n q^{n(3n+1)/2}/(1-q^n)^2`. Since `theta(1/(q)_oo) = sigma(q)/(q)_oo`,

```
(q;q)_oo sum_n a(n) q^n = 12 D(q) + 36 sigma(q) - 1.
```

Euler's pentagonal theorem gives the dissections

* `(q;q)_oo = (q^25;q^25)_oo (a(q^5) - q - q^2/a(q^5))` with `a = 1/R`;
* `(q;q)_oo = sum_{s in {0,1,2,5}} q^s e_s(q^7)` with `e_0 = (q^7;q^7) f_2/f_1`,
  `e_1 = -(q^7;q^7) f_3/f_2`, `e_2 = -(q^7;q^7)`, `e_5 = (q^7;q^7) f_1/f_3`, where
  `f_r = (q^r, q^{7-r}; q^7)_oo`.

Writing `n = lm + j` and `1/(1-x)^2 = (1 + ... + x^{l-1})^2/(1 - x^l)^2` gives the exact
dissection `D(q) = sum_t q^t D_t(q^l)`, with
`D_t = sum (-1)^j c_i q^{(j(3j+1)/2 + ij - t)/l} A_{3j+i-(l-1)/2, j}` over
`|j| <= (l-1)/2`, `0 <= i <= 2l-2` and `j(3j+1)/2 + ij = t mod l`, where
`c_i = min(i+1, 2l-1-i)`. For `t != 0` no A_{b,0} occurs.

Taking the class t, for `t != 0`, of the displayed identity gives, in the class variable:

* l = 5, t = 2: `(q^5;q^5)[G_2/R - G_1 - R G_0] = 12 D_2 + 36 sigma_2`;
* l = 5, t = 3: `(q^5;q^5)[G_3/R - G_2 - R G_1] = 12 D_3 + 36 sigma_3`;
* l = 7, t = 1, 2, 4: `sum_s e_s q^{[s+k >= 7]} G_{(t-s) mod 7} = 12 D_t + 36 sigma_t`.

Here `sigma_t(q) = sum_n sigma(ln+t) q^n`. `mp_setup5.py` and `mp_setup7.py` check every one of
these numerically against a(n).

For l = 5, the t = 2 equation determines G_0 from the proved G_1 and G_2, and t = 3 determines G_3.
For l = 7 the equations t = 1, 2, 4 involve only the mock classes 0, 2, 6 and the proved classes
1, 3, 4. Suppose two triples (G_0, G_2, G_6) both satisfy all three. Their difference solves a
homogeneous linear system whose determinant is `q(e_0 e_1 e_5 + e_2^3) = -2q (q^7;q^7)^3`, which
is not 0. So the claimed formulas are proved once they satisfy the three equations. Write `Z_t`
for the left side minus the right side after the claimed and proved formulas are substituted. It
remains to show `Z_t = 0`.

**Step 2: reduction.** Apply Lemma 1 to every A_{b,c} in Z_t (from D_t and from the claimed mock
class), then normalize with Lemma 2. This writes Z_t as an exact identity of q-series:

```
Z_t = sum_a P_a m(q^a, Q3, -1) + sum_a Q_a Dm(q^a, Q3, -1) + sum_y C_y E(y;Q3) + T - 36 sigma_t,
```

where `P_a`, `Q_a` and `C_y` are sums of theta products, and T is a sum of theta products.
`check_normal_forms.py` checks, for all five equations, that the normal form of the Appell part
equals the Appell part computed directly from the definition of A_{b,c}, to O(q^200).

**Step 3: the Appell-Lerch sums cancel.** Every `P_a` and `Q_a` is identically 0. Each is a sum of
3 theta products, or empty, and the library's `prove_theta_identity` proves it zero by the valence
formula on Gamma_1(15) (l = 5) or Gamma_1(21) (l = 7), with bounds between 1 and 4. The canonical
sums that occur are:

| case | canonical sums with nonempty coefficients |
|---|---|
| l=5, k=0 (t=2) | m, Dm at `q^2`, `q^7` (base `q^15`) |
| l=5, k=3 (t=3) | m, Dm at `q^1`, `q^4` |
| l=7, t=1 | m, Dm at `q^4`, `q^10` (base `q^21`) |
| l=7, t=2 | m, Dm at `q^2`, `q^5` |
| l=7, t=4 | m, Dm at `q^1`, `q^8` |

No pure theta term of weight other than 2 is left: the constants produced by Lemma 2 cancel exactly.

**Step 4: the weight-2 remainder.** What is left is
`sum_y C_y E(y;Q3) + T - 36 sigma_t = 0`. It has 28 theta products plus the sigma term for
l = 5, and 45 plus the sigma term for l = 7; `reduced_identities.txt` lists them. Substitute
`q -> q^l` and multiply by `q^t`. Every term becomes a modular form of weight 2 on
`Gamma_1(6 l^2)`, holomorphic on H but possibly with poles at the cusps (the valence bound below accounts for them; corrected after review), which is Gamma_1(150) or Gamma_1(294):

* each theta product of T is a generalized eta quotient of weight 2 with offset 0;
* each term of `C_y E(y)` is a generalized eta quotient H of weight 1 with offset 0, times
  `E(y^l; q^{3l^2})`, which lies in `M_1(Gamma_1(6l^2))` by Lemma 3;
* `sigma^{(t)}_l` lies in `M_2(Gamma_1(l^2))` by Lemma 4.

The exact multiplier computation for generalized eta quotients (Kubert-Lang, as implemented in
`GeneralizedEtaQuotient._transform`) shows that every eta quotient involved satisfies
`H(g tau) = (c tau + d)^{wt} H(tau)` on all generators of Gamma_1(6 l^2): 14054 generators for 150
and 54636 for 294. Let T0 be one of the weight-2 eta quotients, and put `F = sum Y_i / T0`. Then F
is a modular function on Gamma_1(6 l^2), holomorphic on H.

E and sigma have order >= 0 at every cusp. So at each cusp s other than infinity,
`ord_s F >= min_i ord_s(H_i) - ord_s(T0)`. If F is not 0, the valence formula gives
`ord_oo F <= -sum_{s != oo} ord_s F`:

| case | group | cusps | bound | must vanish through | vanishes |
|---|---|---|---|---|---|
| l=5, k=0 | Gamma_1(150) | 224 | 2525 | q^2527 | yes |
| l=5, k=3 | Gamma_1(150) | 224 | 2520 | q^2523 | yes |
| l=7, t=1 | Gamma_1(294) | 480 | 12201 | q^12216 | yes |
| l=7, t=2 | Gamma_1(294) | 480 | 12194 | q^12210 | yes |
| l=7, t=4 | Gamma_1(294) | 480 | 12201 | q^12212 | yes |

So `Z_t = 0`. QED

Remark. The weight-1 mock parts of the individual `A_{b,c}/(q^l;q^l)`, which are the `m` terms,
cancel in exactly the same way as the weight-3/2 parts, the `Dm` terms. Two Appell sums per mock
class are needed for this.

## Theorem 2: l = 13, the modular classes

Write `eta_{13,g}(tau) = q^{13 P_2(g/13)/2} (q^g, q^{13-g}; q^13)_oo`. For
`k in {2, 3, 5, 7, 9, 10}`, let G_k be the class function with its natural power,
`G_k(tau) = sum_n a(13n+k) q^{n + (24k-1)/312}`. Take W_k from the table:

| k | K | W_k |
|---|---|---|
| 2 | 9 | eta(tau)^15 eta_{13,5} / (eta_{13,1} eta_{13,4}) |
| 3 | 9 | eta(tau)^15 eta_{13,4} / (eta_{13,1} eta_{13,3}) |
| 5 | 9 | eta(tau)^13 eta(13 tau)^2 eta_{13,6} / eta_{13,2}^2 |
| 7 | 8 | eta(tau)^13 eta_{13,5} / eta_{13,1} |
| 9 | 9 | eta(tau)^15 eta_{13,5} / (eta_{13,1} eta_{13,2}) |
| 10 | 9 | eta(tau)^15 eta_{13,6} / (eta_{13,1} eta_{13,2}) |

Then `G_k W_k` lies in `M_K(Gamma_1(13))`, and

```
N_k G_k W_k = sum_m c_m e_{m_1} e_{m_2} ... e_{m_K},    e_r = 26 E(q^r; q^13)   (r = 1..6),
```

where `e_r` has integer coefficients and constant term `2r - 13`. The integers `N_k`
(1664, 1664, 21632, 832, 1664, 1664) and `c_m` are in `l13_integral.json`. There are 133 to 137
terms, and every `|c_m|` is at most 653. `l13_results.json` gives an equivalent form in a basis of
7K - 1 monomials, with rational coefficients whose denominators are `5 * 233^7` (`5 * 233^6` for k = 7).

*Proof.* The multiplier of G_k on Gamma_1(13) is `class_multiplier(13, k, g)` from the tests (the
argument of SPT_DISSECTIONS.md, step 1). W_k was chosen by solving the multiplier congruence with
PARI's `matsolvemod` (`l13_lattice.py`, `l13_W.py`). The solutions form a coset of a lattice of
index 312 in Z^8, and the search kept the smallest K compatible with the cusp conditions.
`l13_fit.py` checks that the phases of G_k and W_k cancel on every generator of Gamma_1(13), using
inverses rather than negatives because K can be odd. So `G_k W_k` has trivial multiplier, and its
weight is the integer K.

At every cusp, `ord(W_k)` plus the lower bound for G_k from SPT_DISSECTIONS.md is >= 0. The bound
is -13/24 at cusps with 13 not dividing c, -1/312 at the other finite cusps, and exactly
(24k-1)/312 at infinity. So `G_k W_k` is holomorphic at the cusps.

By Lemma 3 (with s = 1, N = 13), every `e_r` lies in `M_1(Gamma_1(13))`, so the right side lies in
`M_K(Gamma_1(13))`. The difference of the two sides is a holomorphic form of weight K on
Gamma_1(13). The image of Gamma_1(13) in PSL_2(Z) has index 84, so a nonzero such form has
exactly 7K zeros. The two sides agree through q^83 (q^76 for K = 8), which is past 7K = 63 (56),
so they are equal. QED

The 7K - 1 independent degree-K monomials in `e_1, ..., e_6` span `M_K(Gamma_1(13))`; this is the
dimension `(K-1)(g-1) + 6K` for genus 2 and 12 regular cusps. That is consistent with
Borisov-Gunnells, but the proof does not need it.

## Gaps and what the proofs rely on

* **Code as part of the proof.** The rewriting in Steps 2-3 is done by `dmock.py`, built on
  `cue_series.mock` (Mono, Theta, `jtheta`, `_change_z`, `_safe_z`). Each rule is a cited identity
  or its x-derivative. The implementation is checked numerically, but the checks are not formal
  verification:
  - `test_reduce.py`: 1146 cases of Lemma 1 plus the normal form, to O(q^100);
  - `check_normal_forms.py`: the five full Appell combinations, to O(q^200);
  - the final remainder, at the valence precision (thousands of coefficients).

  A mistake in a rule would almost certainly show up as a numerical failure.
* **Library facts.** The proofs rely on the multipliers and cusp orders of generalized eta
  quotients (Robins; Kubert-Lang, in `GeneralizedEtaQuotient`), the generators, cusps and widths of
  Gamma_1(N) (`cue_series.gamma1`), and `prove_theta_identity` for the vanishing of the `P_a` and
  `Q_a`. These are the same tools that prove the modular classes in the tests.
* **Cited theorems.**
  - HM Proposition 3.1 and Theorem 3.3, and the reciprocal identity of HM Section 2;
  - Andrews' generating function for spt;
  - Euler's pentagonal theorem;
  - the transformation law of the Jacobi theta function, behind Lemma 3 (Lemma 3's argument is
    written out above; it is the standard construction of Hecke's weight-1 Eisenstein series at
    torsion points);
  - the cusp lower bound for G_k at l = 13, which reuses SPT_DISSECTIONS.md step 2 and Garvan's
    Theorem 2.1.
* **Inputs taken as proved.** G_1 and G_2 for l = 5, and G_1, G_3, G_4 for l = 7, are proved in
  `tests/test_spt_dissections.py`. The l = 7 formulas are read from `identities7.txt`, and they
  match the tests' L7 terms.
* **Not done.** The mock classes for l = 13 (k = 0, 1, 4, 8, 11, 12). Garvan's special classes
  were cited, not reproved, but they were not needed.

## How to run

```
.venv/bin/python scripts/spt_mock/mp_setup5.py           # class equations, l = 5 (numerical)
.venv/bin/python scripts/spt_mock/mp_setup7.py           # class equations, l = 7 (numerical)
.venv/bin/python scripts/spt_mock/test_reduce.py         # Lemma 1 + normal form, 1146 cases
.venv/bin/python scripts/spt_mock/check_normal_forms.py  # normal forms of the five equations
.venv/bin/python scripts/spt_mock/check_E_modular.py     # Lemma 3, numerically
.venv/bin/python scripts/spt_mock/prove5.py              # Theorem 1, l = 5 (25 s)
.venv/bin/python scripts/spt_mock/prove7.py              # Theorem 1, l = 7 (9 min)
.venv/bin/python scripts/spt_mock/dump_identities.py     # writes reduced_identities.txt
.venv/bin/python scripts/spt_mock/l13_W.py               # W_k for l = 13 (1.5 min)
.venv/bin/python scripts/spt_mock/l13_fit.py             # Theorem 2, rational basis form
.venv/bin/python scripts/spt_mock/l13_integral.py        # Theorem 2, integral form
```

## Files

- `dmock.py`: Lemma 1 (`appell_A`); the normal form (`normalize`) with m, Dm, L and E; expansions
  (`Dm_series`, `L_series`, `E_series`).
- `valence.py`: generators of Gamma_1(N) with c >= 0 (by inversion), the multiplier check, and the
  valence bound.
- `mp_prove.py`: `reduce_identity` (Steps 2-3) and `prove_remainder` (Step 4), for any l.
- `mp_setup5.py`, `mp_reduce5.py`, `prove5.py`, `check_rem5.py`: l = 5.
- `mp_setup7.py` (parses `identities7.txt`), `prove7.py`: l = 7.
- `check_normal_forms.py`, `test_reduce.py`, `check_E_modular.py`: independent checks.
- `reduced_identities.txt`: the canonical-sum bookkeeping and the weight-2 remainders.
- `l13_search.py` (data: generators, phases, orders), `l13_lattice.py` (PARI multiplier lattice),
  `l13_W.py` (W_k; output `l13_W.json`), `l13_fit.py` (proof; `l13_results.json`),
  `l13_integral.py` (LLL integral form; `l13_integral.json`).

## Next step: the l = 13 mock classes

The same proof applies once candidate formulas exist. Two things are needed: a class equation
from the 13-dissection of `(q;q)_oo` (seven terms), or a system of such equations whose
determinant is nonzero, and fitted formulas for the mock classes. Fitting is now feasible. For a
mock class k with `c0^2 = 1 - 24k mod 13`, guess the Appell part `lambda_1 A_{13,c0} +
lambda_2 A_{13,-c0}` over `(q^13;q^13)`, multiply `G_k` minus that part by a suitable W, and fit the
result in `M_K(Gamma_1(13))` with E-monomials, solving for the lambdas at the same time.


## Repository note

The scripts needed for the proofs are in `scripts/spt_mock/` (the exploratory ones listed above that are not there were not added). `scripts/spt_mock/verify13.py` re-checks Theorem 2 from the stored polynomials without PARI. The independent referee report is `spt_dissections/referee_report.md`.
