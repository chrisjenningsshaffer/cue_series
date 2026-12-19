# Modular combinations of rank-2 Nahm sums: Storzer's open cases (thesis Section 6.3, eq. (6.45))

Conventions are Storzer's (3.7): f_{A,b,c}(q) = sum_{n>=0} q^{n^T A n/2 + b.n + c} / ((q)_{n1} (q)_{n2}).
The three open matrices are A = [[11,9],[9,8]], [[24,19],[19,16]], and (1/3)[[8,1],[1,2]]
(the exact form in (6.45) is "1/3 (8 1; 1 2)").

## Summary

| matrix | outcome |
|---|---|
| (1/3)[[8,1],[1,2]] | **Modular combinations found.** f_{(0,0)} - f_{(1,0)} + f_{(1,1)} = q^{1/28} (chi_10 - chi_4 + 2 chi_3), where the chi_a are the M(2,21) / Andrews-Gordon characters. Checked exactly through q^397. A second combination also works (see below). |
| [[11,9],[9,8]] | Nothing found. The only kernel vectors in the whole search space are the trivial relations coming from (3.9). |
| [[24,19],[19,16]] | Nothing found (same caveat). A partial structure exists: a 3-term family kills one of the two non-torsion orbits. |

A by-product for the third matrix: it belongs to a one-parameter family
A_gamma = [[8 gamma, 4 gamma - 1], [4 gamma - 1, 2 gamma]]. The family contains the Andrews-van Ekeren-Heluani matrix
(gamma = 1) and is closed under inversion. The **same** combination f_{(0,0)} - f_{(1,0)} + f_{(1,1)} has
"modular" asymptotics for every gamma = 1/n, n = 1, ..., 7 (details in the Patterns section).

## Method

1. **Nahm solutions, Galois orbits and Bloch-Wigner values** (`solutions.py`, `asym.py`). For A = M/d we solve in the
   variables z = Q^{1/d}: 1 - z_i^d = prod_j z_j^{M_ij}. These are the saddle-point equations of f_{A,b}, which
   become a Nahm sum in q^{1/d}. Orbits are the irreducible factors of a resultant, split further over number fields
   where needed (PARI `nffactor`/`rnfequation`). Torsion means sum_i D(Q_i) = 0 at every embedding, checked to
   50 digits.
2. **Exact h-series** (`hseries.py`). This implements Storzer Lemma 4.2.2 / (4.10)-(4.12): the formal Gaussian
   integral of the expansion of the summand around the saddle w = -log Q, with Atilde = A + diag(Q/(1-Q)). It is
   computed in PARI over the orbit's number field with b = (b1,b2) symbolic. The output is
   Phi_b^(Q)(h) = Q^b (1 + c_1(b) h + c_2(b) h^2 + ...), with c_k in K[b1,b2], up to b-independent factors.
   It reproduces Storzer's (6.31) for [[8,5],[5,4]] exactly, up to the common factor e^{h/12}.
3. **Necessary condition for modularity.** A combination sum a_{s,j} q^j f_{A,b0+s} that is modular, q^c G, must have
   h-series that vanish identically at every non-torsion orbit. At each torsion orbit it must be C_Q exp(kappa h)
   with the same rational kappa for every Q in the orbit; then c = kappa - 1/12. For fixed b0 these are exact linear
   conditions over Q, one per (orbit, h-order, coordinate in the number field).
   - "Trivial" combinations, which are identically 0 by (3.9), are recognised as the kernel of *all* orbits'
     conditions. Only the quotient ker(non-torsion) / ker(all) counts as nontrivial.
   - `search.py`: grid over b0 in (1/D)Z^2 (or (1/(dD))Z^2), unknowns indexed by a box of shifts s and a set of
     q-powers j.
   - `sparse.py` and `sparse_j.py`: enumerate small supports S (normalised by translation). The order-0 condition
     sum a_s Q^s = 0 does not depend on b0. The order-1 condition is *linear* in b0 (and in free rational q-shifts j_s),
     so b0 is solved for exactly over **all real b0**, not just a grid. Higher orders are then tested.
4. **Confirmation by q-expansions** (`qser.py`, exact integer arithmetic). Candidates are identified with `prodmake`
   and by exact linear fitting against products of the form (q^a, q^{P-a}, q^P; q^P)_inf / (q;q)_inf (`ident21.py`).

## Calibration (both reproduced)

- A = [[8,5],[5,4]]. The non-torsion orbit x^4 - x^3 + 3x^2 - 3x + 1 lies on Q1^4 Q2^3 = -1, which gives
  1 - Q2 + Q1 Q2 = 0. The torsion orbit x^4 + x^3 + 3x^2 - 3x - 1 contains the real solution.
  - The search returns exactly f_{(-1,-1)} - f_{(-1,0)} + f_{(0,0)}; the continuous-b0 search finds the whole line
    b0 = (1,0) + t(2,1), which is Theorem 6.3.1.
  - The torsion h-series of this combination is const * exp(h/15) through order 6, so c = 1/15 - 1/12 = -1/60, as
    in (6.23).
  - The q-expansion equals G(q).
- A = [[8,3],[3,2]] (AvEH, (6.44)). The orbits are: non-torsion deg 2 (Q1 = Q2 = e^{+-i pi/3}); torsion deg 2
  (Q1 = e^{i pi/3}, Q2 = e^{-i pi/3}); torsion deg 4.
  - The unique solution is f_{(0,0)} - f_{(1,0)} + f_{(1,1)}, with kappa = 1/16, so c = -1/48.
  - Its q-expansion is 1/prod_{n = +-2,+-3,+-4,+-5 mod 16}(1-q^n) = sum q^{2m^2}/(q)_{2m}.
  - The search also finds two further modular combinations for this matrix. Both are checked by `prodmake` to about
    q^95. I did not check whether AvEH already contain them.
    - f_{(-1,0)} - f_{(0,0)} + f_{(1,0)} = 1/(q;q^2)_inf, with c = 1/24.
    - f_{(2,0)} - f_{(2,1)} + f_{(3,1)} = 1/prod_{n = +-1,+-4,+-6,+-7 mod 16}(1-q^n), with c = 23/48.

## Setup for the three open matrices (solutions of Nahm's equation)

**A = [[11,9],[9,8]]** (det 7). The nonzero solutions fall into two Galois orbits:
- Torsion, deg 4: Q1 is a root of x^4 - 8x^3 + 3x^2 + 2x + 1, and the orbit contains the real solution
  (0.905877, 0.867834).
  - (Q1 Q2)^2 satisfies y^2 + y - 1 = 0, so the field contains sqrt 5.
  - -V/4pi^2 = 1/80, so c_eff = 3/10 and the predicted prefix is q^{-1/80}.
- Non-torsion, deg 8: x^8 - x^7 + 8x^6 - 9x^5 - x^4 + 2x^3 + 3x^2 - 3x + 1, with max |D| = 1.23.
  - No monomial Q^v is a root of unity on this orbit.
  - Every primitive Q^v has degree 8 on it. (Q1 Q2)^2 has degree 4: y^4 + y^3 + y^2 + 1.

**A = [[24,19],[19,16]]** (det 23).
- Torsion, deg 4: x^4 + 5x^3 + 6x^2 - 10x - 1, containing the real solution (0.949107, 0.913238).
  - c_eff = 1/5, so the predicted prefix is q^{-1/120}.
  - X = Q1^4 Q2^3 satisfies X^2 + X - 1 = 0, i.e. 1 - X = X^2.
- Non-torsion, deg 6: x^6 - x^5 + 5x^4 - 10x^3 + 10x^2 - 5x + 1. It lies on Q1^6 Q2^5 = -1, hence on
  1 - Q2 + Q1 Q2 = 0 (the same relation as for [[8,5],[5,4]]).
- Non-torsion, deg 14: x^14 - 4x^13 + 10x^12 - ... (max |D| = 1.81). On this orbit X = Q1^4 Q2^3 has degree 7.

**A = (1/3)[[8,1],[1,2]]**. In the z = Q^{1/3} system (the one that governs the asymptotics):
- Non-torsion, deg 6: z^6 - z^3 + 1. On it Q1 = Q2 = e^{+-i pi/3} and D = +-2.03.
- Torsion, deg 18. The Q-field has degree 6, x^6 + x^5 - 2x^3 + 2x - 1, and contains cos(2 pi/7).
  - It contains the real solution (0.700221, 0.466143), with c_eff = 6/7.
- The Q-system (1-Q_i)^3 = prod Q_j^{M_ij} has one more non-torsion orbit, of degree 16. It has **no** lift to the
  z-system: M = [[2,1],[1,2]] mod 3 is singular, so each Q has 0 or 3 lifts. That orbit therefore never occurs in the
  asymptotics of f_{A,b}, and only the e^{+-i pi/3} orbit has to be cancelled.

## Results

### (1/3)[[8,1],[1,2]]: two modular combinations

Let chi_a = q^{(21-2a)^2/168 - 1/24} (q^a, q^{21-a}, q^{21}; q^{21})_inf / (q;q)_inf, for a = 1..10. These are the
Andrews-Gordon products, i.e. the characters of the M(2,21) minimal model (c_eff = 6/7). Then:

**(I)** q^{-1/28} ( f_{A,(0,0)} - f_{A,(1,0)} + f_{A,(1,1)} ) = chi_10 - chi_4 + 2 chi_3, that is

    f_{A,(0,0)} - f_{A,(1,0)} + f_{A,(1,1)}
      = [ (q^10,q^11,q^21;q^21)_inf - q (q^4,q^17,q^21;q^21)_inf + 2 q^{4/3} (q^3,q^18,q^21;q^21)_inf ] / (q;q)_inf .

**(II)** q^{1/84} ( f_{A,(2/3,1/3)} - f_{A,(-1/3,1/3)} - f_{A,(1/3,-1/3)} ) = -(chi_2 + chi_5 + 2 chi_9), that is

    f_{A,(-1/3,1/3)} + f_{A,(1/3,-1/3)} - f_{A,(2/3,1/3)}
      = [ 2 (q^9,q^12,q^21;q^21)_inf + q^{2/3} (q^5,q^16,q^21;q^21)_inf + q^{5/3} (q^2,q^19,q^21;q^21)_inf ] / (q;q)_inf .

- **Checks.**
  - Both identities hold exactly through q^397 (`verify_third.py`, exact integers). The fit uses all ten chi_a and has
    nullity 1, so the right-hand sides are unique.
  - Asymptotically, the non-torsion h-series vanishes through order 8, and the torsion h-series is pure, with
    kappa = 1/21 (I) and 2/21 (II), so c = -1/28 and 1/84. These match the q-exponents of chi_10 and chi_9.
  - Each chi_a is a modular function, so (I) and (II) are modular. They are linear combinations of components of the
    vector-valued M(2,21) character, as in Storzer's (6.34) for [[8,5],[5,4]].
  - The identities are numerically verified, not proved. The combinations have exponents in two classes mod 1 (0 and
    1/3), just as the AvEH right-hand side mixes q^{1/2}-classes when written in q^{1/2}.
- **Other candidates.** A third candidate, b0 = (-5/3,-1/3) with S = {(0,0),(0,1),(4/3,-1/3)}, equals q^{-1/3}
  times (I), so it is not new.
- **Exhaustiveness.** Every other 3-term support in the box |s| <= 4/3 (step 1/3), at any real b0, is either
  non-pure at the torsion orbit or trivial. So components chi_1, chi_6, chi_7, chi_8 are not reached by 3-term
  combinations.

### [[11,9],[9,8]]: no nontrivial combination in this search space

Everything below uses the exact asymptotic conditions for the deg-8 non-torsion orbit, with K = h-order.

- **Grid, constant coefficients** (`out_grid*_11998_*`):
  - box 5x5 (25 unknowns), b0 in (1/D)Z^2 for D = 2, 4, 6, 7, 10, 12, 14, K = 8;
  - box 7x7, D = 1..8, K = 8;
  - box 9x9 (81 unknowns, 88 conditions), D = 1..7, K = 10.
- **Grid, q-polynomial coefficients** (`out_gridj_11998_*`):
  - j in {0,1}, box 6x6 (72 unknowns), D = 1..6, K = 10;
  - j in {0,1/2,1}, box 4x4, D = 4, K = 8.
- **Half-integer lattice** (mixing the cosets b0 + (1/2)Z^2, via z = Q^{1/2}): box of side 5 in steps of 1/2
  (100 unknowns), b0 in (1/2D)Z^2 for D = 1, 2, 3, K = 8.
- **Sparse supports, any real b0** (`out_11998_k78.txt`, `out_11998_sparse_R6.txt`):
  - all supports of <= 8 shifts in [0,3]x[-3,3], and of <= 5 shifts in [0,6]x[-6,6].
  - There are 2266 nontrivial order-0 relations (some with coefficients like 3, -4). **Every one fails the order-1
    condition for every b0.**
- **Sparse supports with free rational q-shifts** j_s as well as real b0 (`out_11998_sj_R*.txt`):
  - supports of <= 7 shifts in R = 3 and <= 5 shifts in R = 6;
  - some have a unique order-1 solution, e.g. b0 = (-5/22, -8/11), but all fail at order 2.
  - For 8 shifts the order-1 system is underdetermined and was not followed further.
- **Targeted diagonal relation.** The minimal polynomial of (Q1Q2)^2 gives the order-0 relation
  f_{b0} + f_{b0+(4,4)} + f_{b0+(6,6)} + f_{b0+(8,8)}. It fails at order 1 (constant coefficients) and at order 2
  (with q-shifts).
- **Inverse (1/7)[[8,-9],[-9,11]].** All 3-term supports in steps of 1/7 within [0,2]x[-2,2], any b0
  (`out_sparse_inv11998.txt`): only the two (3.9) relations appear.

**In every run the only kernel vectors were the (3.9)-trivial ones.** Within this space this is evidence against
Guess 6.3.2 for this matrix: nothing like the 3-term identities above exists, with small support, small q-shifts and
b0 of denominator <= 14 (any real b0 for sparse supports). It does not exclude combinations with large support,
q-power coefficients of high degree, or exotic b0.

### [[24,19],[19,16]]: no nontrivial combination, but partial structure

**Grid** (`out_grid*_2419_*`, `out_gridj_2419_*`):
- constant coefficients: box 6x6 with D = 1..4; box 12x12 (144 unknowns, 180 conditions) with D = 1..3; K = 8;
- j in {0,1/2,1}, box 4x4; j in {0,1}, box 8x8, D = 1..3;
- half-integer lattice, box 10 in steps of 1/2.

**Sparse, any real b0:**
- <= 6 shifts in R = 3, and <= 4 shifts in R = 6, constant coefficients;
- <= 4 shifts in R = 6 with free q-shifts.
- Only the (3.9) relations appear; e.g. (0,0),(1,0),(5,3),(5,4) is two (3.9) relations whose q-powers cancel.

**Partial structure** (`NDEG=6 sparse.py`): g_t = f_{b(t)} - f_{b(t)+e2} + f_{b(t)+e1+e2}, with
b(t) = (2/3, 0) + t(4,3), kills the deg-6 orbit identically (through order 6) for every t.
- This is the exact analogue of Theorem 6.3.1. The direction (4,3) is the torsion monomial X = Q1^4 Q2^3 with
  1 - X = X^2, just as (2,1) is for [[8,5],[5,4]].
- It does not kill the deg-14 orbit. Because X has degree 7 on that orbit, any combination of the g's needs >= 8 of
  them spread along (4,3), i.e. support of size ~ (28,21).
- I searched that structured space: all f's on {m(4,3) + w : 0 <= m <= 8, w in {0,1}^2}, b0 on the line with
  t in (1/12)Z, q-shifts j in {0,1,2} (108 unknowns, 180 conditions; `custom.py`). Only trivial relations appear.
- For general t, the torsion part of g_t is not pure either.

## Patterns

1. **All the modular combinations found have 3 terms with coefficients +-1.**
   - The supports are translates of {(0,0),(1,0),(1,1)} or {(0,0),(0,1),(1,1)}, or for fractional A things like
     {(0,0),(2/3,-2/3),(1,0)}.
   - At leading order they say that a simple polynomial vanishes on the non-torsion orbit: 1 - Q2 + Q1Q2
     ([[8,5],[5,4]]), or 1 - Q1 + Q1Q2 ([[8,3],[3,2]] and the third matrix).
   - The non-torsion orbits there are "degenerate": a monomial equals a root of unity (Q^{(4,3)} = -1, or
     Q1 = Q2 = e^{i pi/3}).
   - The non-torsion orbits of [[11,9],[9,8]] and of the deg-14 orbit of [[24,19],[19,16]] have no such degeneracy;
     every monomial has full degree. This is plausibly why no short combination exists for them.
2. **New infinite family (the AvEH analogue of Theorem 6.3.1).** A_gamma = 2 gamma (2,1)(2,1)^T + [[0,-1],[-1,0]]
   = [[8g, 4g-1],[4g-1, 2g]].
   - It satisfies A_gamma^{-1} = A_{gamma/(8gamma-1)} up to swapping coordinates, so gamma = 1/n corresponds to
     1/(8-n).
   - The combination F = f_{(0,0)} - f_{(1,0)} + f_{(1,1)} kills all non-torsion h-series. Its torsion h-series is
     pure (through order 6) for **gamma = 1/n, n = 1, 2, ..., 7**, with c = -1/48, -7/240, -1/28, -1/24, -1/21,
     -13/240, -1/16 (c_eff = 1/2, 7/10, 6/7, 1, 8/7, 13/10, 3/2; note c_eff(n) + c_eff(8-n) = 2).
   - It fails for gamma = 2/3, 3/4, 3/2, 2, 2/5, 3/5, 2/7, 3/7.
   - The members are:
     - n = 1: AvEH;
     - n = 2: Zagier's modular [[4,1],[1,1]];
     - n = 3: Storzer's open (1/3)[[8,1],[1,2]];
     - n = 4: diag(2, 1/2);
     - n = 5: the inverse of the third matrix;
     - n = 6: the inverse of [[4,1],[1,1]];
     - n = 7: the inverse of AvEH.
   - Writing k = 2n1 + n2 gives F = sum_k q^{gamma k^2} S(k), with the same S(k) for every gamma. Unlike Theorem 6.3.1,
     S(k) does **not** collapse to a single term (`sk.py`), so a proof needs another idea.
   - For n = 5 and n = 7 I have the asymptotic evidence and q-expansions only, not identifications (they are not
     single products).
3. Inverses of known cases also carry 3-term combinations whose asymptotics look modular (`out_sparse_inv*.txt`):
   for example inv[[8,5],[5,4]] at b0 = (-3/7, 2/7) with c = 23/105, and the inverse of the third matrix at five
   different b0. These were not identified as q-series.

## Caveats

- The asymptotic tests run to h-order 6-10. The q-series identities for the third matrix are exact through q^397,
  but they are not proofs.
- "No combination" statements hold only inside the search spaces listed. The Q(q)-module question is open: does any
  rational-function combination of the f_{A,b0+s} avoid the non-torsion saddles? That would need h-series to much
  higher order (my PARI implementation runs out of stack at K = 11 in the 12-dimensional case).

## Files (all in scripts/nahm_family/)

- `solutions.py`, `monorel.py`, `rank1.py`: Nahm solutions, D values, monomial relations.
- `hseries.py`: exact h-series. `asym.py`: orbits plus condition matrices, cached in `cache/`.
- `search.py`: grid search. `sparse.py`, `sparse_j.py`: continuous-b0 sparse search. `custom.py`: structured
  supports. `targeted.py`, `family.py`, `family2.py`: the gamma-family test.
- `qser.py`: exact Nahm-sum q-expansions and prodmake. `ident21.py`, `verify_third.py`: M(2,21) identification.
  `v_*.py`: other q-series checks.
- `out_*.txt`: logs of every run quoted above.
