# The l = 13 mock classes of a(n) = 12 spt(n) + (24n-1) p(n)

The classes 13n + k for k = 0, 1, 4, 8, 11, 12 are found and proved. The proof avoids
Gamma_1(1014). It runs on Gamma_H(507) with H = {d = 1 mod 39}, which has index 8736 in
PSL_2(Z), and the whole proof takes about 7 minutes. Everything is in `scripts/spt_mock/`.
The commands run from the repository root with `.venv/bin/python`.

## Theorem

Let `G_k(q) = sum_n a(13n+k) q^n`, put `A_{b,c}(q) = sum_m (-1)^m q^{13 m(3m+1)/2 + bm}/(1 - q^{13m+c})^2`,
and let `e_r = 26 E(q^r; q^13)`, `r = 1..6`, be the weight-1 Eisenstein series of Gamma_1(13),
with integer coefficients (constant term 2r - 13). For each mock class k,

```
G_k(q) = (lam_1 q^{s_1} A_{b_1,c_1}(q) + lam_2 q^{s_2} A_{b_2,c_2}(q)) / (q^13;q^13)_oo
         + q^{-s0_k} P_k(e_1, ..., e_6) / (416 * W_k~(q)),
```

where the data are in this table:

| k | c0 | Appell part | s0_k | W_k (weight 13/2, K = 8) |
|---|---|---|---|---|
| 0 | 1 | `12 A_{0,2} + 300 q^2 A_{13,2}` | 0 | eta(tau)^13 eta_{13,4} / eta_{13,2} |
| 1 | 4 | `q^4 (102 A_{13,8} - 210 A_{13,5})` | 1 | eta(tau)^13 eta_{13,3} / eta_{13,5} |
| 4 | 3 | `q^4 (174 A_{13,6} - 138 A_{13,7})` | 2 | eta(tau)^13 eta_{13,1} / eta_{13,6} |
| 8 | 2 | `q^3 (246 A_{13,4} - 66 A_{13,9})` | 1 | eta(tau)^13 eta_{13,5} / eta_{13,4} |
| 11 | 6 | `-84 q^-1 A_{0,1} - 228 A_{13,1}` | 1 | eta(tau)^13 eta_{13,2} / eta_{13,1} |
| 12 | 5 | `q^2 (30 A_{13,10} - 282 A_{13,3})` | 1 | eta(tau)^13 eta_{13,6} / eta_{13,3} |

In the table:

* `W_k~ = W_k / q^{ord_oo W_k}` is the plain product. For example, for k = 0 it is
  `(q;q)^13 (q^4,q^9;q^13)/(q^2,q^11;q^13)`.
* `P_k` is a homogeneous polynomial of degree 8 with about 140 integer coefficients, all of size at
  most 97. It is stored in `l13m_integral.json`.
* `l13m_candidates.json` holds the same modular part as fitted: 55 rational coefficients in a
  monomial basis of `M_8(Gamma_1(13))`. `l13m_integral.py` checks that the two forms agree through
  q^76, which is past the Sturm bound 56.

Remarks on the shape of the formulas:

* The Appell sums sit at `c = +-2 c0 (mod 13)`, with `b = 0 mod 13`, not at `+-c0` as they do for
  l = 5 and 7. The reason is that the level-3 structure contributes `36 c^2` to the shadow, and
  `36 = 1 mod 5, mod 7` but `36 = 10 mod 13`.
* As for l = 7 class 0, the classes with `2c0 = +-1, +-2` (k = 11 and k = 0) use the pair
  `(0, c), (13, c)`. The other classes use `(13, c), (13, 13 - c)`.
* The pairs are unique among `b in {0, 13, 26, 39}`, `c in {+-2c0}`, for k = 0 and k = 11. For the
  other classes eight pairs work; they differ by modular forms. The table shows the `(13, +-c)`
  pair.

The candidates were fitted with 106 coefficients and then checked through q^1499
(`l13m_candidates.py`).

## Proof

The method is that of RESULTS.md, Theorem 1.

**1. The 13-dissection of Euler's product.**
`(q;q)_oo = sum_{s in S} q^s e_s(q^13)` with `S = {0, 1, 2, 5, 7, 9, 12}` and, writing
`f_g = (q^g, q^{13-g}; q^13)_oo`,

```
e_0 = (q^13) f_4/f_2,    e_1 = -(q^13) f_6/f_3,   e_2 = -(q^13) f_2/f_1,   e_5 = (q^13) f_5/f_4,
e_7 = (q^13),            e_9 = q (q^13) f_1/f_6,  e_12 = -(q^13) f_3/f_5.
```

By Jacobi's triple product, each `e_s` is a sum of one or two `j(q^{19+3j}; q^39)`; this is a
theta identity. `prove_euler_dissection` proves all seven by the valence formula on Gamma_1(39).

**2. Class equations.** Andrews' identity `(q;q)_oo sum a(n) q^n = 12 D(q) + 36 sigma(q) - 1` and
the exact dissection of D give, for each class t, the equation
`sum_{s in S} e_s q^{[s+k >= 13]} G_{(t-s) mod 13} = 12 D_t + 36 sigma_t`.

Use `t in {1, 3, 4, 9, 10, 12}`. These are exactly the classes t != 0 whose equations avoid
Garvan's special class 6, so neither the A_{b,0} sums nor E_2 appear. Each equation involves three
mock classes and four proved modular classes 2, 3, 5, 7, 9, 10; their formulas are
`l13_integral.json`, proved in RESULTS.md, Theorem 2.

The 6x6 determinant in the mock classes is `-2q^2 + O(q^3)`, which is nonzero. So the six
equations, with the candidates substituted, force the candidates. `l13m_checks.py` checks all six
equations numerically against a(n).

**3. Reduction.** Every A_{b,c} is put in normal form with Lemma 1 and the HM rules of RESULTS.md.
The canonical point is `z0 = q^13` in the base `q^39` instead of -1, so every theta product and
every Eisenstein series that occurs has a positive argument. Checks:

* `l13m_test_reduce.py`: 2844 cases, every `b in [-39, 39]` and `c in +-{1..12}, c + 13`, to O(q^100);
* `l13m_checks.py`: the Appell part of each of the six equations, against the direct series, to O(q^150).

**4. The mock parts cancel.** In each equation the canonical `m` and `Dm` with nonempty
coefficients are the six keys of the three mock classes involved. For mock class k the keys are
`a in [0, 19]` with `2a = +-c0 (mod 13)` and `3 not | a`. Every coefficient is a 3-term theta
identity, proved by the valence formula on Gamma_1(39), with bounds 10 to 14.

**5. The weight-2 remainder (valence formula).** What remains is 634 to 778 terms plus `-36 sigma_t`.
Substitute `q -> q^13` and multiply by `q^t`. Each term is then `c H X`, where H is a generalized
eta quotient with offset 0 and X is one of the following:

* X = 1, with wt H = 2;
* X = `E(q^{13r}; q^507)`, with wt H = 1. By Lemma 3 (b = 0) this is in M_1 of
  `{gamma in Gamma_0(507): a = 1 mod 39}`, because the torsion condition is `r(A-1)/39 in Z`;
* X = a product of K = 8 or 9 factors `E(q^{13r}; q^169)` (8 for the mock classes; 8 or 9 for the
  proved modular classes), with wt H = 2 - K. These lie in M_1 of `{Gamma_0(169), a = 1 mod 13}`;
* X = `sigma^{(t)}_13`, with H = 1. It lies in M_2 of `Gamma_0(169) cap {d = +-1 mod 13}`. The
  proof of Lemma 4 carries over: for gamma in Gamma_0(169),
  `sigma(gamma tau + j/13) = sigma(gamma_j(tau + j d^2/13))` with the same automorphy factor, so
  `sigma^{(t)}` goes to `sigma^{(t d^-2)}`.

All these groups contain `Gamma_H(507) = {gamma in Gamma_0(507): d = 1 mod 39}` (H cyclic of
order 13, generated by 40).

**Multipliers.** Every H (30 to 33 distinct ones per equation) satisfies
`H(g tau) = (c tau + d)^{wt} H(tau)` exactly on all 16624 Schreier generators of Gamma_H(507).
These are built from S and T over the 17472 cosets (`gammaH_generators`), and every generator is
asserted to lie in Gamma_H. So `F = sum c H X` is a weight-2 form on Gamma_H(507), holomorphic on H.
Because the weight is even, F is also invariant under `+-Gamma_H`, which is the group the library's
cusps and widths describe.

**Valence with poles at the cusps.** If F is not 0, then
`sum over cusps of ord_s F <= 2 * 8736/12 = 1456`; interior zeros only make the left side smaller.
At each cusp `ord_s F >= min_i ord_s(H_i)`, since every X has order >= 0 at every cusp. These
minima are often negative: the `1/W_k` factors and some Appell theta coefficients have poles. They
enter the bound with their sign. So `ord_oo F <= 1456 - sum_{s != oo} min_i ord_s(H_i)`, summed
over the 335 finite cusps of the 336, in local parameters (`order_at_cusp(cu, 507, H=[40])`):

| t | mock classes | remainder terms | bound | class-variable coefficients checked | vanishes |
|---|---|---|---|---|---|
| 1 | 0, 1, 12 | 772 | 7476 | 577 | yes |
| 3 | 1, 4, 11 | 767 | 7166 | 553 | yes |
| 4 | 4, 8, 12 | 770 | 7466 | 576 | yes |
| 9 | 0, 4, 8 | 634 | 7055 | 544 | yes |
| 10 | 1, 8, 11 | 770 | 7485 | 577 | yes |
| 12 | 0, 11, 12 | 778 | 7383 | 569 | yes |

The expansion includes the negative powers. So `F = 0`, every `Z_t = 0`, and by step 2 all six
candidates are proved. QED

## Cost, and why Gamma_1(1014) was not needed

With `z0 = -1` (as for l = 5, 7) the signs force Gamma_1(2 * 3 * 13^2) = Gamma_1(1014), whose index
is 340704. Two changes bring the group down:

* `z0 = q^13` removes the 2, giving Gamma_1(507) with index 113568;
* every term is a class-variable form at `13 tau`, which only needs `d = 1 mod 39`, giving
  Gamma_H(507) with index 8736.

The proof (`l13m_prove.py`) takes about 7 minutes: 65 to 85 s per equation. The generators take
1 s.

## Gaps and dependencies

These are as in RESULTS.md:

* **Code.** The reduction code is checked numerically, not formally verified.
* **Library.** The proof relies on the library's eta-quotient multipliers and cusp orders, the
  Gamma_H cusps and widths, and `prove_theta_identity`.
* **Cited results.** HM Proposition 3.1 and Theorem 3.3, Andrews' identity, and Jacobi's triple
  product (for the form of each e_s).
* **Inputs.** The proved l = 13 modular classes.

New code:

* `gammaH_generators`, a Reidemeister-Schreier construction. Its output is checked for membership
  in Gamma_H, and `S` and `T` generate SL_2(Z).
* The monkeypatched canonical `z0`. Its normal forms are checked in the 2844 cases above.

Garvan's class 6 was not used, so the classification of all 13 classes is now proved except that
class 6 remains Garvan's theorem.

## How to run

```
.venv/bin/python scripts/spt_mock/l13m_keys.py          # shadow keys and Appell candidates (30 s)
.venv/bin/python scripts/spt_mock/l13m_pairs.py         # which Appell pairs fit (2 min)
.venv/bin/python scripts/spt_mock/l13m_candidates.py    # fit and check to q^1499 (1.5 min)
.venv/bin/python scripts/spt_mock/l13m_integral.py      # integral forms of P_k (3 min)
.venv/bin/python scripts/spt_mock/l13m_checks.py        # class equations, normal forms (4 s)
.venv/bin/python scripts/spt_mock/l13m_test_reduce.py   # 2844 reduction cases (45 s)
.venv/bin/python scripts/spt_mock/l13m_prove.py         # the proof, all six equations (7 min)
```

## Files

- `l13m_keys.py`: the shadow keys, the Appell sums carrying them, and the natural q-shift
  (`shift`) of `q^s A_{b,c}/(q^13;q^13)`.
- `l13m_fit.py`: the fit of `(G_k - Appell part) W_k` in M_K(Gamma_1(13)) through e-monomials
  (fixed: Laurent terms are kept).
- `l13m_pairs.py`, `l13m_pairs_all.json`: all fitting pairs.
- `l13m_candidates.py`, `l13m_candidates.json`: the six formulas (rational P_k).
- `l13m_integral.py`, `l13m_integral.json`: the integral P_k (N = 416).
- `l13m_euler.py`: identification of the e_s.
- `l13m_prove.py`: the proof (Euler dissection, determinant, Gamma_H generators, reduction,
  valence). Output: `l13m_proof_1_3_4_9_10_12.json`.
- `l13m_checks.py`, `l13m_test_reduce.py`: independent checks.


## Repository note

The proof scripts and data are in `scripts/spt_mock/` (`l13m_prove.py`, about 9 minutes; `l13m_checks.py`, the class equations and normal forms). The exploratory fitting scripts are not included. The independent referee report is `spt_dissections/referee_report_13.md`; its three wording corrections (cancellation bounds are 10 to 14; the case X = 1 of weight 2 does not occur; each e-factor, not their product, lies in M_1) are noted here.
