# Referee summary: the circle method for Bringmann–Cossaboom–Craig, Thm 1.2(1)

This note summarizes three rounds of independent refereeing of `bcc.md` and
`bcc_gaps.md`. In each round the referee wrote its own code from the
statements and did not import the author's scripts. The full referee reports
and their scripts are not committed; this summary records their verdicts on
the material that is.

## Round 1 (the first write-up)

| item | verdict |
|---|---|
| q-series identities, including G = F(−q) = ½ξf + ½g₂ | **Correct.** Exact to q³⁰⁰⁰. An independent c(n) for n ≤ 6000 agrees at every index. A brute-force count of BCC's overpartitions agrees for n ≤ 26. |
| Transformation laws (eta law, Lemmas 1–3) | **Correct.** Every law used holds to 10⁻³⁹–10⁻⁴⁰. Lemma 3 is Andrews' Thm 2.1 as printed, translated. |
| Theorem A, φ(1⁻) = 2, φ(−1⁺) = 2/3, Corollary C | **Correct.** Only k = 1, 2 contribute. The error term matches \|T₃+T₆\|/c (7.7·10⁻⁵¹ at n = 6000). The coefficients e₁±, e₂±, e₃± of Corollary C were reproduced to all printed digits. |
| Theorem B | **Main terms correct, proof incomplete.** Lemma 4 holds exactly for k < 400. The 4\|k terms and Lemma 5(i) are confirmed. The error terms were only sketched. |
| Numerics | **Reproduced.** For n ≤ 300 at K = 50 the maximum error is 0.0872 (n = 254), and every n rounds to c(n). |
| Novelty | **New, but a routine application** of the Bridges–Bringmann / Mauth method. F·(−q;q)_∞ is Mauth's function (arXiv:2307.10441). The new parts are small: the 4\|k pure-Bessel family and the Lemma 4 cancellation. |
| BCC Thm 1.2(2)–(4) | The author's identifications check out, but BCC's printed (2)–(4) disagree with brute-force counts under BCC's own definitions. |

Required fixes in round 1:
- Cite the published BCC paper, which asks for these asymptotics (Can. Math. Bull., §5, Question (1)).
- Label Theorem B as not yet proved.
- Several minor items: a sign convention in a table, citations, and caveats.

All were made.

## Round 2 (after the first revision, and the first version of `bcc_gaps.md`)

| item | verdict |
|---|---|
| Round-1 fixes | **All fixed correctly.** |
| Explicit odd-k constant C^odd_{h,k} | **Correct.** It matches Andrews' printed constant for all 18,233 pairs with odd k < 300. |
| Odd-k multipliers and twisted Weil/Estermann bounds, gcd(k,6) = 1 | **Correct.** The multipliers match for 13,686 pairs. The maximum ratio to the bound over all twists is 0.987, and incomplete sums over true Farey sets reach at most 0.098 of the bound. |
| Bookkeeping, given the bounds | **Correct.** It gives an error ≪ N^{−1/2+ε}. |
| gcd(k,6) > 1 | **Closable by a one-page CRT lemma.** The factorization was checked exactly for all 449 (k, multiplier) pairs with 6 ≤ k ≤ 240. |

## Round 3 (final)

| item | verdict |
|---|---|
| CRT factorization M = U_M(h mod k₀)·e(((24k₀)⁻¹h + β_M h′)/k₁) | **Correct.** Tested against the referee's own multipliers for all 573 pairs with 6 ≤ k ≤ 300. |
| General formula for β_M | **Correct.** It agrees in 573 of 573 cases and was re-derived by hand. |
| Bound 2k₀^{1/2}τ(k)gcd(24n−1,k)^{1/2}k^{1/2}, uniform in the twist | **Correct.** The maximum ratio is 0.313 over 49,320 complete sums. For incomplete sums the maximum ratio to 2log(4k) times the bound is 0.012. |
| Lift-invariance of Rademacher's formula | **True.** An exact rational check passes in 274,355 cases. It needed a proof, which is now written out in `bcc_gaps.md` §3. |
| Arc-splitting (`bcc_gaps.md` §4) | **Complete and correct**, to the standard of Mauth §4 and Rausch §4. Bringmann–Mahlburg Lemma 3.1, (3.6) and (3.9), says exactly what is claimed, checked against the rendered PDF pp. 1160–1164. |
| Final status | **Theorem B is proved, modulo published results.** These are Andrews 1966; Rademacher's formula for ω_{h,k}; Weil; Estermann; Bringmann–Mahlburg Lemma 3.1 and the arguments of their Props. 3.2–3.3; and the standard Rademacher completion. **Ready to commit** after three wording fixes. |

The three wording fixes were made:
- the lift-invariance proof is written out;
- the Bringmann–Mahlburg propositions are cited for their arguments rather than their statements;
- the status labels are updated.
