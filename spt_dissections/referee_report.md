# Referee report: the mock-class identities for l = 5, 7 and the l = 13 modular classes

Subject: `scripts/spt_mock/RESULTS.md` and the scripts in that folder.
All referee code is in this folder (`(referee scripts, not in the repository) `), and no existing file was
edited. Except for two small adapters, the referee scripts import neither `cue_series` nor the
author's scripts. They use their own series arithmetic, cusp enumeration, Robins cusp orders and
criterion, Schreier generators, and mpmath/numpy evaluators:

* `r_dump.py` exports the author's reduced identities as plain data (`reduced_data.json`). These
  identities are the object under test.
* `r6_L7_match.py` reads the tests' `L7`.

Outputs are in the `*.out` files next to the scripts. `rlib.py` and `rnum.py` were themselves
tested in `r0_selftest.py`: the cusp counts match the formula, the widths sum to the index, the
Robins order formula matches the numerical decay rate, and Robins' criterion matches numerical
invariance, including a negative control.

## Verdict

**The mock-class identities for (l, k) = (5,0), (5,3), (7,0), (7,2), (7,6) are proved, given that
`dmock.normalize`/`appell_A` are implemented correctly. The six l = 13 modular-class identities are
proved.** There are no gaps in the logic. There are two wording errors (items 4a and 2b below).
Neither affects correctness.

For l = 5, 7, the only part of the proof that rests on code I could not re-derive independently is
the symbolic rewriting in `dmock.py` (about 250 lines). It takes Z_t to the canonical form
sum P_a m + sum Q_a Dm + (E terms) + (theta terms). Everything downstream of that output I
re-proved with my own code: the cancellation of every P_a and Q_a, and the full weight-2 valence
proof (modularity, cusp orders, bounds, and exact vanishing of the expansions to the bound). The
dmock step is checked well enough, in my judgment:

* I checked every rewriting rule against the mathematics by hand and read the implementation
  line by line.
* I tested every rule numerically at random complex x, z, q to about 1e-39.
* I evaluated the author's normal forms of all five full Appell parts at two values of q with my
  own evaluators of m, Dm, E and theta products. They agree with A_{b,c} computed from its
  definition to relative error about 1e-29, and every P_a, Q_a is about 1e-28 there.
* The author also checks the same normal forms as series to O(q^200).

A wrong rule or a bookkeeping bug would not survive these checks. It is still a numerical check of
a symbolic computation, not a formal certificate. If a fully formal proof is wanted, dmock should
log its rule applications so that a separate small checker can replay them.

## 1. Class equations: correct

* Andrews' identity. I computed spt(n) by brute force over partitions (n <= 25) and from the
  smallest-part generating function (n < 400). Both `(q;q) S = sigma + D` and
  `(q;q) sum a(n) q^n = 12 D + 36 sigma - 1` hold to q^399. The derivation
  `sum (24n-1)p(n) q^n = (24 sigma - 1)/(q;q)` is correct (`r1.out`).
* The Euler 5- and 7-dissections hold to q^2999.
* The D_t formula. Write n = lm + j. Then 1/(1-x)^2 = (1+...+x^{l-1})^2/(1-x^l)^2, which gives
  b = 3j + i - (l-1)/2 and c = j. I re-derived this by hand. It agrees with the class of D computed
  directly, for every t != 0 and l = 5, 7. j = 0 contributes only to t = 0, so no A_{b,0} occurs.
* The class equations hold with the true G_k: l = 5, t = 2, 3 and l = 7, t = 1, 2, 4.
* The l = 7 system in the unknowns (G0, G2, G6) has these rows:
  * t=1: [e1, 0, q e2]
  * t=2: [e2, e0, 0]
  * t=4: [0, e2, q e5]

  Its determinant is q(e0 e1 e5 + e2^3). Since e0 e1 e5 = -(q^7;q^7)^3 and e2^3 = -(q^7;q^7)^3,
  this is -2q(q^7;q^7)^3. I also checked this as series. It is a nonzero Laurent series, so the
  difference of two solutions vanishes. For l = 5, R != 0 lets each equation be solved for G0 and
  G3 respectively.
* Inputs. The l = 5 formulas for G1 and G2 in `mp_setup5.py` are those of SPT_DISSECTIONS.md. The
  l = 7 formulas for 7n+1, 3, 4 in `identities7.txt` are termwise identical to the tests' `L7`
  (`r6.out`). As a sanity check, all claimed formulas match a(ln+k) to q^399 (`r1.out`). (7n+5, the
  Garvan class, was not parsed and is not used.)
* The construction of Z_t in `mp_reduce5.build` and `prove7.py` has the right signs and factors.

The logic is valid: Z_t = 0 together with the proved modular classes gives the stated identities.

## 2. Lemma 1 and the differentiated HM rules: correct, with one wording imprecision

**a. The rules are correct.** Lemma 1 holds:
* (1 + z d/dz)(1/(1-x)) = 1/(1-x)^2 for x = z q^{lm}.
* l m(3m+1)/2 + l m s = 3l m(m+1)/2 + m(b + ls - l).
* The m-form of S_s holds with r = m+1, and the reciprocal-sum form holds when y_s = Q3^k: the
  shift gives Q3^{-k(k+1)/2}, and w S' = -S L(w Q3^{-k}).

I re-derived all of these. The x-derivatives of HM Proposition 3.1 and Theorem 3.3 and the L rules
are correct, including L(+-Q^{1/2}) = 0 (from j(Q/y) = j(y)) and the reflection for r > N/2.

These are identities of meromorphic functions in (x, z), so differentiating in x at fixed z is
legitimate. Every specialization avoids the poles:
* x z = q^{3c} times a power of Q3, and this is never a power of Q3 because c != 0 mod l.
* Inversion and shifts preserve this.
* `_change_z` raises an error if j(z0), j(z), j(x z0) or j(x z) vanishes.
* The canonical z0 = -1 is safe.

I checked the implementation of `_shift_poly`, including the x-degree bookkeeping for Dm, and of
the inversion, change of z and L branches in `normalize`. They implement exactly these rules.

Numerically (`r2.out`, mpmath, 40 digits, random complex x, z, q), every rule holds to about 1e-39:
* m(qx) = 1 - x m(x); the inversion rule; m(x, qz) = m(x, z);
* Dm(qx) and Dm inversion;
* Dm = x dm/dx, against a finite difference;
* HM Theorem 3.3 and its x-derivative;
* L(Qy), L(1/y), L = y d/dy log j, L(-1), L(+-Q^{1/2});
* the reciprocal identity.

Lemma 1 holds for 14 (b, c, l) at three values of q, including y_s = Q3^k cases. The author's
normal forms of single A_{b,c} agree with the definition to 1e-28.

**b. Minor wording issue.** Lemma 3's proof sketch says that at a cusp, E|gamma "is psi at another
torsion point". For gamma not in Gamma_0(N), N gamma tau = gamma''((A'tau + B')/D') with A'D' = N,
so the expansion is in fractional powers e(tau/D'). The conclusion (all exponents >= 0) is
unaffected.

## 3. Cancellation of the canonical m and Dm coefficients: correct

There are 20 nonempty coefficients P_a, Q_a, each a 3-term theta identity. I re-proved all of them
with my own code (`r3.out`):
* the conversion to generalized eta quotients, with equal offsets;
* Robins' criterion, giving Gamma_1(15) or Gamma_1(21);
* my own cusps, widths and Robins orders;
* the valence bound;
* my own series.

The bounds agree with the author's: 2, 1, 2, 1, 2, 1, 2, 1 for l = 5, and 2, 4, 2, 4 / 4, 3, 4, 3 /
4, 3, 4, 3 for l = 7. Each identity vanishes past its bound.

Independently of Robins' theorem, every ratio is numerically invariant on a full Schreier
generating set: 44 generators for Gamma_1(15) and 82 for Gamma_1(21). The empty coefficients cancel
exactly as canonical theta products, which is legitimate because the exponent sequence of
prod (1-q^k)^{a_k} is unique.

## 4. The weight-2 remainder: correct, with one wording error

**Modularity.**
* After q -> q^l and multiplication by q^t, every term is a generalized eta quotient with offset 0.
  It has weight 2 if it is a T term and weight 1 if it multiplies an E.
* Every E level divides 6l^2.
* All weight-2 ratios T_i/T0 and weight-1 ratios H_i/H1 satisfy Robins' criterion on
  Gamma_1(6l^2), checked with my implementation.
* The reference terms have trivial multiplier on full Schreier generating sets:
  * l = 5: T0 on Gamma_1(25) (130 generators), H1 on Gamma_1(75) (818);
  * l = 7: T0 on Gamma_1(49) (443), H1 on Gamma_1(147) (3090).
* As a cross-check of Robins, all ratios are numerically invariant on 40 sampled Schreier
  generators of Gamma_1(150) and Gamma_1(294), with |c| up to 26166 (`r4_l5.out`, `r4_l7.out`,
  `r7.out`).

**Lemmas 3 and 4.** I re-derived the transformation psi(u/(ct+d), gamma t) = (ct+d) psi(u, t),
since c u + Im(u(c t̄ + d))/Im t = (ct+d) Im u/Im t at u = alpha t + beta. I also re-derived the
torsion-point bookkeeping for Gamma_1(2N): (rA + bC)/N = r/N mod 1 and rB + bD = b mod 1. Lemma 3
holds for every 0 < r < N.

For Lemma 4, the conjugate T^{j/l} g T^{-j/l} is integral for g in Gamma_1(l^2), and the E_2
anomaly cancels because sum_j e(-tj/l) = 0. The forms are holomorphic at the cusps.

Numerically:
* E(+-q^{lr}; q^{3l^2}) transforms correctly on 150 Schreier generators of each of Gamma_1(150) and
  Gamma_1(294).
* The six e_r transform correctly on all 48 generators of Gamma_1(13).
* The sigma classes transform correctly on 60 generators each of Gamma_1(25) and Gamma_1(49).
  A negative control with a = 2 mod l fails, as it should.

A note on the E checks: in double precision some points fail spuriously, because E is about 1e-20
there, near a cusp where it vanishes. The final check uses mpmath. The author's
`check_E_modular.py` tests only two group elements per torsion point, so these checks strengthen
it.

**Cusps and bounds.** These need care, and they change one claim in the write-up.

**a. Wording error.** RESULTS.md Step 4 says "Every term becomes a holomorphic form of weight 2".
That is false. Many eta-quotient terms have poles at cusps. The total width-weighted pole orders
are:

| equation | total pole order |
|---|---|
| l=5, k=0 | 1327 |
| l=5, k=3 | 1323 |
| l=7, t=1 | 7512 |
| l=7, t=2 | 7506 |
| l=7, t=4 | 7508 |

So the premise "all terms holomorphic, so the Sturm bound applies" does not hold. The plain Sturm
bound (k/12)[SL2(Z) : ±Gamma_1(N)] is 1200 for N = 150 (index 7200) and 4704 for N = 294
(index 28224), and it is not sufficient on its own.

The author's argument does not actually use holomorphy at the cusps. It applies the valence
formula to F = sum Y_i / T0 with the lower bounds min_i ord_s(H_i) - ord_s(T0), using only the
facts that E and sigma have order >= 0 at every cusp. That argument is correct.

Fix: replace "holomorphic form" with "a weight-2 form on Gamma_1(6l^2), holomorphic on H,
possibly with poles at the cusps other than infinity".

**b. The bounds are computed correctly.** I recomputed them with my own cusps (224 and 480),
widths N/gcd(c, N) and Robins orders. They are 2525, 2520, 12201, 12194, 12201, the author's
numbers exactly.

They also agree with the corrected Sturm bound. Every weight-2 eta quotient T0 satisfies
sum_s w_s ord_s T0 = (2/12)[PSL2 : Gamma_1(N)]. So the author's bound plus ord_oo(T0) equals the
Sturm bound plus the total pole order:

| equation | Sturm + poles | author's bound + ord_oo(T0) |
|---|---|---|
| l=5, k=0 | 1200 + 1327 = 2527 | 2525 + 2 |
| l=5, k=3 | 1200 + 1323 = 2523 | 2520 + 3 |
| l=7, t=1 | 4704 + 7512 = 12216 | 12201 + 15 |
| l=7, t=2 | 4704 + 7506 = 12210 | 12194 + 16 |
| l=7, t=4 | 4704 + 7508 = 12212 | 12201 + 11 |

These are exactly the stated "must vanish through" exponents.

**c. Vanishing.** With my own exact integer arithmetic (theta products, 6l·E series and sigma), all
five remainders vanish through the required exponent:
* l = 5: through q^2532 and q^2528;
* l = 7: through q^12223, q^12217 and q^12219

(`r4_l5_series.out`, `r4_l7_series.out`).

## 5. The author's scripts, re-run: confirmed

`prove5.py` ran in 22 s. Gamma_1(150) has 14054 generators and 224 cusps. Both classes have weights
{1 (E terms), 2}, trivial multipliers, bounds 2525 and 2520, and vanishing through q^2527 and
q^2523 (class precision 507 and 506).

`prove7.py` ran in 8 min 34 s. Every nonempty m and Dm coefficient was proved on Gamma_1(21), with
the same bounds as in item 3. The remainders have 45 terms each, weights and multipliers OK, bounds
12201, 12194, 12201, need 12217, 12211, 12213, and `proved: True` for t = 1, 2, 4
(`prove5.out`, `prove7.out`). All of this matches the tables in RESULTS.md.

## 6. l = 13: correct

I checked k = 7 fully, and then all six classes (`r5_all.out`).

* **Multiplier, by an independent route.**
  * G_k and P_k := sum p(13n+k) q^{n+(24k-1)/312} are the same class projection of functions with
    multiplier 1/nu_eta, namely Garvan's completed A and 1/eta. (c_j tau' + d_j) = (c tau + d)
    exactly, so the branches agree.
  * Hence G_k/P_k transforms with weight 2 and trivial multiplier on Gamma_1(13). So G_k W_k has
    trivial multiplier if and only if P_k W_k does.
  * P_k = (1/13) sum_j e(-j(24k-1)/312)/eta((tau+j)/13) can be evaluated anywhere. I tested it on
    the full Schreier generating set of Gamma_1(13): 48 generators, |c| <= 169, maximum
    |ratio - 1| between 3e-12 and 2e-10.
  * A negative control (a mismatched W) gives |ratio - 1| = 1.98.
  * This bypasses `class_multiplier`, `_eta_multiplier` and Kubert-Lang entirely.
* **Cusps.** I computed ord(W_k) at all 12 cusps with my own Robins orders and added the G_k lower
  bound (-13/24 when 13 does not divide c, -1/312 when 13 | c, (24k-1)/312 at infinity). The sum is
  >= 0 at every cusp for all six k. At the cusps with 13 not dividing c it is exactly 0, so W_k
  exactly absorbs the -13/24.
* **Sturm bound.** [PSL2 : Gamma_1(13)] = 84. Gamma_1(13) is torsion-free with only regular cusps,
  so the valence count K·84/12 = 7K is valid for odd K too.
* **Coefficients.** I computed a(n) independently and the e_r = 26 E(q^r; q^13) myself.
  N_k G_k W_k equals the integral polynomial in `l13_integral.json` through q^83 (q^76 for K = 8),
  past 7K = 63 (56). The leading power s0 is an integer: 0, or 1 for k = 5.
* **Which classes are modular.** 1 - 24k is a non-residue mod 13 for exactly k = 2, 3, 5, 7, 9, 10,
  so these are the modular classes.

## Remaining dependencies

* **Cited, not re-proved.** HM Proposition 3.1, Theorem 3.3 and the reciprocal identity (all
  numerically verified here); Andrews' generating function (verified to q^399); Garvan's
  Theorem 2.1 (multiplier 1/nu_eta of A, and the shape of its non-holomorphic part); Robins'
  theorem and order formula (both numerically confirmed here).
* **Unverified code.** Only `dmock.normalize`/`appell_A`, checked as described in the verdict.
  `prove_theta_identity`, the `GeneralizedEtaQuotient` multipliers and cusp orders, the
  `cue_series.gamma1` cusps and generators, `Theta.series` and `class_multiplier` were all
  independently replaced in this report.
* **Cosmetic.** The Remark after Theorem 1 calls the m-terms "weight-1 mock parts". As stated, the
  weight labels are loose; it does not matter for the proof.
