# Referee report: the l = 13 mock classes of a(n) = 12 spt(n) + (24n-1) p(n)

Subject: `scripts/spt_mock/RESULTS13.md` and the scripts `l13m_*.py`. All referee code and
output is in this folder. No existing file was edited. The author's main script was re-run from a
copy (`rerun_l13m_prove.py`) whose only change is the output path, so the committed
`l13m_proof_1_3_4_9_10_12.json` was not overwritten.

## Verdict

**The six identities for G_k, k = 0, 1, 4, 8, 11, 12, are proved, given that `dmock.appell_A` and
`dmock.normalize` (with the patched canonical point z0 = q^13) are implemented correctly.** I found
no gap in the logic. There are three wording errors, all minor (items 4, 5a and 5d). None affects
correctness.

**What still rests on unverified code.** Only the symbolic Appell reduction: `dmock.appell_A` and
`normalize`, about 250 lines that were refereed for l = 5, 7, plus the 8-line `_canon_z13` patch. I
checked it numerically, and more thoroughly than before:

* 180 single A_{b,c} agree with their normal forms to relative error 2e-40.
* The full Appell list of each of the six equations agrees with its normal form to 1e-45.
* A new "bridge" test (item 3) checks that the author's assembly of Z_t (the `equation`,
  `class_terms` and `D_t` functions) matches Z_t computed directly from the definitions. It compares
  the Appell part and the modular part separately. Both parts are nonzero, so this is not a 0 = 0
  test.

Everything downstream of the reduction I re-did with my own code (`r13lib.py`, which imports
neither `cue_series` nor the author's scripts):

* the cancellation identities;
* the Euler dissection;
* the coset enumeration, cusps, widths and orders of Gamma_H(507);
* the multipliers;
* the valence bounds;
* the exact vanishing of all six remainders through the bound, negative powers included.

**Cited theorems** (not re-proved):

* Robins' modularity criterion and order formula. The orders pass an exact global check (item 5d).
* The valence formula and Schreier's lemma.
* Hickerson–Mortenson Proposition 3.1 and Theorem 3.3 (inside dmock).
* Andrews' identity, which I verified to q^399 against spt computed by brute force.
* The modularity of the weight-1 Eisenstein series E(q^r; q^N) and of sigma^(t). I re-derived both
  arguments and checked them numerically.

The l = 13 modular classes are an input. They were refereed before.

## 1. Class equations and linear algebra: correct

Script `r1_class_equations.py`, output `r1.out`. It uses my own a(n), e_s, E-series, A_{b,c} and
D(q).

* **The classes in each equation.** Equation t involves the classes k = (t - s) mod 13 for s in
  S = {0, 1, 2, 5, 7, 9, 12}. So t uses class 6 exactly when t is in 6 + S = {0, 2, 5, 6, 7, 8, 11}.
  The t != 0 that avoid class 6 are exactly {1, 3, 4, 9, 10, 12}. Each such equation has 3 mock and
  4 modular classes:

  | t | mock classes | modular classes |
  |---|---|---|
  | 1 | 0, 1, 12 | 2, 5, 7, 9 |
  | 3 | 1, 4, 11 | 2, 3, 7, 9 |
  | 4 | 4, 8, 12 | 2, 3, 5, 10 |
  | 9 | 0, 4, 8 | 2, 7, 9, 10 |
  | 10 | 1, 8, 11 | 3, 5, 9, 10 |
  | 12 | 0, 11, 12 | 3, 5, 7, 10 |

* **No A_{b,0} sums and no E_2.** For t != 0:
  * The constant -1 is in class 0 only.
  * D_t contains only c = j != 0, because j = 0 forces r = 0.
  * In sigma_t = sum_{n = t (13)} sigma(n) q^n the E_2 anomaly cancels, because sum_j e(-jt/13) = 0.
* **The equations hold numerically.** I computed a(n) for n < 8320 from Andrews' identity. It agrees
  with spt computed from its own generating function and by brute force (n <= 20). With the true
  G_k, all six equations hold through q^599 in the class variable.
* **The candidates agree with a(n).** All six stated formulas (the RESULTS13 table, the integral P_k
  over 416, and the W_k) equal sum_n a(13n+k) q^n on [q^{-s0}, q^599]. A perturbed control is
  detected. The s0_k = 0, 1, 2, 1, 1, 1 are integers and match the table. The JSON data match the
  table: Appell pairs, shifts, lambdas and W.
* **Integral P_k = rational P_k.** The proof uses the rational P_k (`l13m_candidates.json`). The
  theorem states the integral ones. Both are in M_8(Gamma_1(13)), whose Sturm bound is
  8 * 84/12 = 56. They agree through q^604. (137 to 141 terms, max |c| = 97, as stated.)
* **The determinant.** The matrix has rows t and columns k = 0, 1, 4, 8, 11, 12:

  ```
  t= 1: e1   e0   0     0    0     e2 q
  t= 3: 0    e2   e12 q 0    e5 q  0
  t= 4: 0    0    e0    e9 q 0     e5 q
  t= 9: e9   0    e5    e1   0     0
  t=10: 0    e9   0     e2   e12 q 0
  t=12: e12  0    0     0    e1    e0
  ```

  17 permutations contribute. The determinant is -2q^2 + O(q^3), as claimed. (It is not
  -2q^2 (q^13;q^13)^6; the ratio is -2q^2 + 2q^4 - 4q^5 + ... The leading term is all that matters.)
* **The logic.** The true G and the candidates C both satisfy M X = R. Here R contains the proved
  modular classes, D_t and sigma_t. The candidates satisfy it because Z_t = 0 is proved; G
  satisfies it by Andrews and Euler. det M is a nonzero formal Laurent series, so adj(M) M (G - C) = 0
  gives G = C. This is valid.

## 2. Euler's 13-dissection: correct

* **By hand.** Put j = 13m + r in the pentagonal series. Then
  (13m+r)(3(13m+r)-1)/2 = 13[39m(m-1)/2 + m(19+3r)] + r(3r-1)/2. So the residue-r part is
  (-1)^r q^{r(3r-1)/2} j(q^{13(19+3r)}; q^{13*39}), and in the class variable it is
  (-1)^r q^{(r(3r-1)/2 - s)/13} j(q^{19+3r}; q^39). That is the author's formula. Two residues give
  the same class iff r + r' = 9 (mod 13), since 3^{-1} = 9. So each class has two residues, except
  r = 11 (class 7). There e_7 = -q^13 j(q^52; q^39) = j(q^13; q^39) = (q^13;q^13).
* **Numerically.** The stated products for e_s reproduce the pentagonal series through q^38999. The
  six classes outside S vanish.
* **Proof** (`r2_theta_identities.py`, own code). Each identity e_s = sum_j ... is 3 theta products,
  except the trivial s = 7. The steps:
  * equal offsets;
  * every ratio passes Robins on Gamma_1(39);
  * my own 48 cusps and widths, with Robins orders;
  * valence bound 14;
  * exact vanishing past the bound.

  All seven are proved. This agrees with the author's `prove_euler_dissection` (bound 14, and
  s = 7 "trivially zero").

## 3. The reduction with z0 = q^13: correct as far as numerics can show

* **The patch.** `_canon_z13` returns z0 = q^13 only for base q^39. It checks that j(z0) and j(x0 z0)
  are nonzero, and otherwise raises an error. For x0 = q^a with 0 <= a <= 19, x0 z0 = q^{a+13} is
  never a power of q^39, so the change-of-z rule (HM Thm 3.3) is always applicable. All L-arguments
  are positive powers of q, which is why only E(q^r; q^39) with 0 < r < 19.5 occur. In every
  canonical key of every case below, z0 = q^13 and the base is q^39.
* **Single sums** (`r3_reduction_numeric.py`, `r3.out`). I used my own mpmath evaluators (45 digits)
  of A_{b,c} from the definition, of m and x d/dx m (HM's sum), of E(y; Q) and of theta products. I
  tested 180 cases at 2 complex values of q:
  * all 12 Appell sums of the formulas;
  * every D_t pair for t in TS;
  * 30 random cases with b in [-60, 60] and c in +-[1,12] + {0, 13, -26}.

  The maximum relative error is 1.9e-40.
* **Full Appell part of each equation.** It agrees with its normal form to 1e-45. Every canonical m
  and Dm coefficient is about 1e-41, against coefficient sizes 1e3 to 1e5.
* **Bridge test** (`r7_bridge.py`, `r7.out`). I computed directly from definitions and data files,
  at 2 values of q:
  * the Appell part of Z_t, that is sum_s e_s q^[..] (Appell part of C_k) - 12 D_t, with D_t from
    the series of D;
  * the modular part, that is sum_s e_s q^[..] q^{-s0} P_k(e)/(N W~_k), over all seven classes in
    the equation.

  The author's normal form of the Appell list matches the first to 1e-38. The author's combined
  P-terms (the "P" remainder terms) match the second to 1e-29. Both parts are of size 10 to 900.
  This checks `equation`, `class_terms`, `D_t` (the exact dissection of D) and the combining of
  P-terms. It is the step that turns "the reduced object is 0" into "Z_t(C) = 0".

## 4. Cancellation theta identities on Gamma_1(39): correct, with one minor wording error

* **Which keys are nonempty.** In every equation, exactly 12 of the 18 canonical m/Dm keys are
  nonempty. The nonempty m-keys are exactly a in [0, 19] with 2a = +-c0 (mod 13) and 3 not dividing
  a, over the three mock classes involved, as stated in Step 4.
* **All 72 identities re-proved** (`r2.out`). Each has 3 terms and was proved with my own code
  (Robins on Gamma_1(39), my own cusps and orders, the valence bound, exact series past it). This
  covers every one, not a sample.
* **Minor error.** RESULTS13 Step 4 says "bounds 11 to 14". The bounds are 10 to 14: bound 10 occurs
  for t = 3 (a = 16), t = 4 (a = 17) and t = 9 (a = 8). The author's own output JSON contains
  "bound 10" six times. Fix: "with bounds 10 to 14".

## 5. Gamma_H(507), the valence step: correct, with two minor wording errors

### a. Modularity of every term: correct

I exported the remainders from the author's reduction (`r_dump13.py`, `reduced13.json`). The counts
are 772, 767, 770, 634, 770 and 778, as stated. After q -> q^13 and multiplication by q^t, every
term is a generalized eta quotient with offset 0 and all delta dividing 507. Its weight is 1 for the
E terms and 2 - K = -6 or -7 for the P terms (`r4.out`).

* **Minor error (vacuous case).** The case "X = 1, wt H = 2" listed in Step 5 does not occur: no
  pure theta remainder survives. Also, "These lie in M_1 of {Gamma_0(169), a = 1 mod 13}" should say
  that each factor lies in M_1. The product of K factors lies in M_K.

**The X factors.**

* **E(q^{13r}; q^507).** This is E(q^r; q^39) at 13 tau, which is in M_1(Gamma_1(39)). For gamma in
  Gamma_0(507), F(13 gamma tau) = F(gamma'(13 tau)) with gamma' = (a, 13b; c/13, d) in Gamma_0(39),
  and c/13 * 13 tau + d = c tau + d. So the condition is d = 1 mod 39.
* **e_r(13 tau).** By the same argument with Gamma_1(13), the condition is d = 1 mod 13.
* **sigma^(t).** I re-derived the author's sketch. For gamma in Gamma_0(169),
  T^{j/13} gamma T^{-j'/13} is integral iff j' = d^2 j (mod 13), and its lower row gives the same
  factor c tau + d. The E_2* anomaly cancels for t != 0. So sigma^(t) goes to sigma^(t d^{-2}), and
  it is invariant when d = +-1 mod 13.

All three conditions hold on Gamma_H(507). They are holomorphic at every cusp (Eisenstein series, or
translates of E_2 whose 1/y parts cancel). Numerically (`r5b.out`), all three transform correctly on
the 400 Schreier generators with |c| <= 7098, to 1e-9. A control element with d = 2 mod 39 fails.

**Eta-quotient multipliers, two independent routes.**

* **Exact.** Robins' criterion holds on Gamma_1(507) for every ratio H/H' of equal weight, and for
  H_{-6} H_1^6 and H_{-7} H_1^7, in all six equations. So on Gamma_1(507) every H has the multiplier
  chi_1^w of one weight-1 term. (A pure eta quotient cannot serve as an absolute reference here: the
  two Ligozat conditions mod 3 force sum r = 0 mod 3. So no weight-1 or weight-2 eta quotient of
  level 507 satisfies them.)
* **Numerical, on a full generating set.** I evaluated chi_H(gamma) = H(gamma tau)/((c tau+d)^w H(tau))
  in log space for all 185 distinct H over the six equations, on all 16624 generators. The phases
  m*a/c mod 1 were computed exactly in integers. The largest |c| is 1656369, and the maximum
  |chi - 1| is 7.9e-12. (A first double-precision attempt that computed gamma tau directly had
  noise up to 5e-4. That came from cancellation in a tau + b, and the exact-phase version removes
  it.)
* **Negative control.** Elements of Gamma_0(507) with d = 2 or 41 mod 507 give |chi - 1| > 1e-3 for
  every H.
* **Why the numerics decide.** Multiplier values of generalized eta quotients of level 507 are roots
  of unity of bounded order (Kubert–Lang / Robins–Yang), so 7.9e-12 decides chi = 1. This route does
  not use the library's `_transform`.

So yes: every term is modular on Gamma_H(507) with trivial multiplier, and F is a weight-2 form on
Gamma_H(507), holomorphic on H. Since the weight is even, it is invariant under +-Gamma_H.

### b. "A class-variable form at 13 tau only needs d = 1 mod 39": correct as a statement about the group

* **Why it holds.** If H = h(13 tau) with h a generalized eta quotient on deltas dividing 39, then
  gamma in Gamma_0(507) sends eta_{13 delta, 13 g} to eta_{13 delta, 13 a g}. This is the same
  function when a = d^{-1} = 1 mod 39.
* **What it does not give.** It leaves a root-of-unity multiplier that the heuristic does not
  control. The proof does not rely on the heuristic: the multiplier is checked for every H, by the
  author and by me (item 5a).
* **sigma^(t).** It is not of the form x(13 tau). It is covered separately by its own lemma
  (d = +-1 mod 13).

### c. Index and generators: correct

Script `r5a_generators.py`, output `r5a.out`.

* **The group.** H = <40> mod 507 = {d : d = 1 mod 39} has 13 elements and does not contain -1.
* **Coset count.** My own coset enumeration (bottom rows mod 507 modulo H) gives 17472 cosets in
  SL2(Z) and 8736 in PSL2(Z). This equals [SL2 : Gamma_1(507)]/13 = 227136/13.
* **Torsion, cusps, genus.** No +-coset is fixed by S or by ST, so e2 = e3 = 0 and Gamma_H is
  torsion-free. There are 336 cusps (T-orbits), the widths sum to 8736, and infinity has width 1.
  The genus is 561. The Gamma_1(1014) and Gamma_1(507) indices in "Cost" (340704 and 113568) are
  right.
* **My own generators.** My own Schreier generators come from a BFS spanning-tree transversal.
  There are 5059 distinct ones, all in Gamma_H.
* **The author's generators.** All 16624 lie in Gamma_H (my membership test). I rebuilt the author's
  transversal and recomputed its Schreier set with my own code. This gives 17190 nontrivial elements,
  and 16624 after the author's normalization y -> y^{-1} when c < 0. That set equals the author's
  set exactly.
* **Why they generate.** The transversal covers all 17472 cosets, its identity-coset representative
  is I, and S and T generate SL2(Z). So by Schreier's lemma the author's generators generate
  Gamma_H(507). The skipped `continue` branch is unreachable, because a = d = -1 would need
  -1 in H.

### d. Valence bound and vanishing: correct, with one wording note

Script `r4_valence.py`, outputs `r4.out` and `r4_summary.json`.

* **Cusp data.** Own cusps and widths of +-Gamma_H(507), with Robins orders times the width.
* **Consistency check.** For each of the 185 eta quotients, sum_s width * ord_s = w * 8736/12
  exactly (`r6.out`), as it must be for a function with no zeros or poles in H. This is an exact
  global check of the cusps, widths and order formula together.
* **The bound.** With min over {1} and all H_i at each finite cusp (the 1 accounts for the sigma
  term), bound = 1456 - sum_{s != oo} min_i ord_s:

  | t | my bound | author | lowest single-cusp minimum | F checked (class exps) | through q^ | vanishes |
  |---|---|---|---|---|---|---|
  | 1 | 7476 | 7476 | -108 | [-1, 576] | 7489 | yes |
  | 3 | 7166 | 7166 | -87 | [-1, 552] | 7179 | yes |
  | 4 | 7466 | 7466 | -108 | [-2, 575] | 7479 | yes |
  | 9 | 7055 | 7055 | -66 | [-2, 543] | 7068 | yes |
  | 10 | 7485 | 7485 | -105 | [-1, 576] | 7498 | yes |
  | 12 | 7383 | 7383 | -90 | [-1, 568] | 7396 | yes |

* **The expansion.** It is exact (python-flint), with my own theta-product series, E(q^r; q^39),
  e_r = 26 E(q^r; q^13), and sigma_t. It starts at the lowest exponent of any term, so negative
  powers are included.
* **The valence argument.** F is holomorphic on H and torsion-free. Even weight makes every cusp
  regular for +-Gamma_H. The X factors have order >= 0 at every cusp. So if F != 0,
  ord_oo F <= 1456 - sum_{s != oo} ord_s F <= bound. F vanishes past the bound, so F = 0.
* **Wording note.** The multiplier claim "exactly on all 16624 Schreier generators" is a statement
  about the library's `_transform`. I confirm it by the independent route in item 5a.

## 6. Re-run of l13m_prove.py: confirmed

`rerun_l13m_prove.py` (identical except for the output path) took 9 min wall clock (472 s CPU, run
alongside other jobs). Output is in `rerun_prove.out` and `rerun_l13m_proof_1_3_4_9_10_12.json`.

* Euler dissection: all True.
* Determinant: valuation 2, leading coefficient -2.
* Gamma_H(507): 17472 cosets, 16624 generators.
* For each t: mock_ok, weights_ok, multipliers_ok, vanishes, proved: all True.

Apart from the timings, the results are identical, key by key, to the committed JSON (bounds 7476,
7166, 7466, 7055, 7485, 7383; class precisions 577, 553, 576, 544, 577, 569).

## Files

* `r13lib.py`: referee library. It contains:
  * flint series;
  * theta products, E, sigma, a(n), D, A_{b,c};
  * generalized eta quotients, Robins' criterion and orders;
  * Gamma_H cosets, cusps and Schreier generators.
* `r0_selftest.py`: self-tests of the library:
  * Gamma_1(N) cusp counts and indices against the formulas, for N = 13, 39, 25, 21;
  * Gamma_H(507) index and cusps;
  * series against brute force;
  * spt by brute force;
  * Andrews' identity.
* `r1_class_equations.py` / `r1.out`: item 1, and item 2 numerically.
* `r2_theta_identities.py` / `r2.out`: the Euler identities and the 72 cancellation identities,
  proved.
* `r3_reduction_numeric.py` / `r3.out`: the normal forms, numerically.
* `r7_bridge.py` / `r7.out`: the assembly of Z_t, numerically (non-degenerate test).
* `r4_valence.py` / `r4.out`, `r4_summary.json`: modularity (exact part), bounds, exact vanishing.
* `r5a_generators.py` / `r5a.out`: index, torsion, cusps, and the generators.
* `r5b_multipliers_numeric.py` / `r5b.out`: the multipliers on all 16624 generators, the X factors,
  and the controls. Run it with `python3` (it needs numpy).
* `r6_order_consistency.py` / `r6.out`: the global check sum width * ord = w * index/12.
* `r_dump13.py` / `reduced13.json`: adapter. It runs the author's reduction and exports the object
  under test.
* `distinct_H.json`, `generators.json`: intermediate data.
