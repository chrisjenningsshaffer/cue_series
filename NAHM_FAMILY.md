# A family of modular combinations of rank-two Nahm sums

For a positive definite symmetric matrix A, b in Q^2 and |q| < 1, the Nahm sum is

```
f_{A,b}(q) = sum_{n in Z_{>=0}^2} q^(n^T A n / 2 + b^T n) / ((q)_{n1} (q)_{n2}).
```

Nahm's conjecture asks which Nahm sums are modular. In his 2024 thesis, Storzer
proposed a weaker version (his Guess 6.3.2): if some solutions of Nahm's
equations are torsion in the Bloch group, then some nontrivial linear
combination of Nahm sums for A is modular. He listed three rank-two matrices
for which no such combination was known, among them A = (1/3)[[8,1],[1,2]].
That matrix lies in the family

```
A_g = [[8g, 4g-1], [4g-1, 2g]],   det A_g = 8g - 1,
F_g = f_{A_g,(0,0)} - f_{A_g,(1,0)} + f_{A_g,(1,1)},
```

which contains the Andrews–van Ekeren–Heluani matrix (g = 1), Zagier's
[[4,1],[1,1]] (g = 1/2) and diag(2, 1/2) (g = 1/4). A_g is positive definite
exactly for g > 1/8, so the values g = 1/N give seven matrices, N = 1..7.

## Results

Write t = q^(1/2), J_{a,m} = (q^a, q^(m-a), q^m; q^m)_oo and J_1 = (q;q)_oo.

| N | F_{1/N} | status |
|---|---|---|
| 1 | sum q^(2m^2)/(q)_{2m}, the Ising vacuum character | Andrews–van Ekeren–Heluani (cited) |
| 2 | (-t;t^2)_oo G(-t), i.e. chi_{1,1} + chi_{3,1} of M(4,5) | proved |
| 3 | [J_{10,21} - q J_{4,21} + 2 q^(4/3) J_{3,21}] / J_1 = chi_{1,1} + chi_{5,1} + 2 chi_{3,1} of M(6,7) | proved |
| 4 | sum_k q^(5k^2/4) / (q)_oo | proved |
| 5 | an explicit sum of three theta products (Rogers' mod 14 and Rogers–Selberg identities) | proved |
| 6 | (-t;t^2)_oo [J_{7,15} - q J_{2,15} + 2 q^(2/3) J_{3,15}] / J_1 | proved |
| 7 | [(-t;t^2)_oo phi(q^(1/14)) + (t;t^2)_oo phi(-q^(1/14))] / (2 J_1) | proved |

So F_{1/N} is modular for every N = 1, ..., 7. For A = (1/3)[[8,1],[1,2]] a second combination
is proved too:
`f_{(-1/3,1/3)} + f_{(1/3,-1/3)} - f_{(2/3,1/3)} = [2 J_{9,21} + q^(2/3) J_{5,21} + q^(5/3) J_{2,21}] / J_1`.
This answers Storzer's question for that matrix, in agreement with his guess.

**Non-modularity elsewhere.** For each of the 872 rationals g = a/b in (1/8, 5]
with b <= 24 and g not of the form 1/N, no q^c F_g is a weakly holomorphic
modular form. The h^2 coefficient D_2 of log F_g(e^(-h)) is certified nonzero in
interval arithmetic, which a modular form forbids (Theorem B of
[KNOT_TAILS.md](KNOT_TAILS.md)). Numerically, D_2 vanishes exactly at
g = 1/N (to 10^-35); "every real g except 1/N" is not proved.

**The c_eff symmetry.** For every g > 1/8, c_eff(A_g) + c_eff(A_g^(-1)) = 2. The
map Q -> 1 - Q sends Nahm solutions for A to those for A^(-1), and
A_g^(-1) is A_(g/(8g-1)) with the coordinates swapped. So c_eff(N) + c_eff(8-N) = 2.

## The method (N = 3, 5, 6)

1. **Theta expansion (Lemma 1).** Expand 1/(q)_{n1} by Euler's formula and sum n1
   over Z. The triple series converges absolutely for every g > 1/8: completing the
   square in n1 shows the form is positive on the summation cone n1 in Z, j, k >= 0.
   It is not positive definite on R^3 when g <= 1/6, but its kernel points out of
   the cone. In new variables the form diagonalizes into a unary theta function
   times a Bailey-type kernel.
2. **Shift and reflect.** A half-integer shift and the reflection r -> -r collapse
   F_{1/N} to three pieces. This step is the same for every N.
3. **Finite identities and Slater's list.** The inner sums are evaluated with
   Bailey pairs: for N = 3, Slater's C1, C3, A3, A4, proved by Bailey inversion and
   Andrews' terminating sums; for N = 5 their q -> 1/q images; for N = 6,
   Rogers–Szegő polynomials. The resulting single sums are Slater's identities
   (81), (82), (118), (119) for N = 3; (61), (31) for N = 5; (79), (94) for N = 6.
4. **Theta identities.** The last step is a theta-function identity, proved by the
   valence formula on Gamma_1(252) (N = 3), Gamma_1(180) (N = 6) or Gamma_1(224) (N = 7).

Replacing q by 1/q in the finite sums maps case N to case 8 - N. This pairs
3 with 5, 2 with 6 and 1 with 7, and explains why N = 1 and N = 7 are the hard cases.

For N = 7 the method reduces the problem to two double-sum identities, D1 and D2
(`proof_n567.md` §5), proved in `proof_n7.md`. Their inner sums are a Bailey pair
whose finite sums do not factor, the q -> 1/q duals of the N = 1 sums. Inverting
only a half step of Bailey's lemma reaches the pair already used for N = 5. Then
Gauss's alternating sum, Cauchy's identity, the Jacobi triple product and Euler
give D1 = (1/2)[(-q^(1/2);q)_oo + (q^(1/2);q)_oo], the Jackson–Slater sum. The
moves are known (Bressoud–Ismail–Stanton; inverse Bailey lemmas); only their
combination here appears new, and D1, D2 were not found in the sources checked
(`literature_n7.md`).

## Review

- **N = 3:** proved by one job and refereed independently. The identities were
  checked to q^1000 and every step was re-derived; the final theta identities were
  re-proved on Gamma_1(252).
- **N = 5, 6:** refereed independently in the same way. That referee also showed
  that the N = 3 referee's one objection, a claimed convergence restriction
  g > 1/6, was mistaken.
- **N = 2, 4 and the non-modularity certificates:** refereed independently
  ([nahm_family/referee_family.md](nahm_family/referee_family.md)). The proofs are
  correct, and D_2 was recomputed by an independent saddle-point expansion and by direct
  summation with extrapolation (12 digits). The referee did not audit the rigor of the
  interval enclosures themselves; its values agree with their midpoints.
- **N = 7 (D1, D2):** refereed independently
  ([nahm_family/referee_n7.md](nahm_family/referee_n7.md)). No errors. The referee
  re-derived every step, verified the q-Zeilberger certificates as rational-function
  identities with its own code, and checked the decomposition against the Nahm sums
  to q^500. It did not re-audit the valence-formula bound of the N = 7 theta identity.

## Files

- `nahm_family/`: the full proofs (`proof_n3.md`, `proof_n567.md`, `proof_n7.md`, `family.md`),
  the referee reports, and the search that found the combinations
  (`search_results.md`).
- `scripts/nahm_family/`: the checking scripts (`n3/`, `n567/`, `n7/`, `family/`).
- `tests/test_nahm_family.py`: runs them.
