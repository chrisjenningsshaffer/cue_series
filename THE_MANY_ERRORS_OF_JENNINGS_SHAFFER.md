# The many errors of Jennings-Shaffer

This is a list of mathematical typos in the 29 mathematics articles that Chris
Jennings-Shaffer posted to arXiv from 2013 to 2021, alone or with coauthors.
Most are slips in proofs: wrong indices, signs, exponents, missing factors,
mislabelled references. Twenty-three are in the statements themselves: theorems
or conjectures that are false as printed, wrong constants, and wrong tables.
Every main theorem of every paper still holds once its typos are corrected,
apart from the false statements listed below, which have corrections.

The search was made in December 2026 with Claude Code, from the TeX sources on
arXiv. The three later articles on phylogenetics and immunology are not
included.

## How the errors were found and checked

1. **Review.** Seven reviewers read the papers in full, grouped by topic. They
   followed the computations and tested every identity they could numerically,
   with this library (`cue_series`: exact q-series, eta quotients, Appell-Lerch
   sums) or with high-precision arithmetic. A finding counts as *certain* when
   the printed formula fails a numerical check and a stated correction passes
   it, or when it is a direct algebraic slip. *Likely* findings are reported but
   less sure. Each report in [errata/reports/](errata/reports) gives, for every
   finding, the TeX line, the text as printed, the correction, the evidence and
   the confidence. Each report ends with the results that were checked and found
   correct, so a clean report can be told apart from an unread paper.
2. **Independent verification.** The 23 errors in statements were then
   recomputed by three fresh verifiers. They used their own code, and did not
   read the reviewers' reports until they had reached their own verdict. All 23
   were confirmed: in each case the printed statement is wrong and the
   correction holds. Their reports are in
   [errata/verification/](errata/verification). The several hundred proof-level
   findings had only the first review.
3. **Earlier.** The first error found, the cusp-order bound of 1601.06674
   Prop. 5.1 and 1601.06671 Cor. 6.2, is written up separately in
   [MOCK_CUSP_ORDERS.md](MOCK_CUSP_ORDERS.md) with a corrected statement and a
   test.

Line numbers refer to the TeX source of the arXiv version that was current in
December 2026. The check scripts are not in the repository.

## Errors in statements (all independently verified)

| paper | where | what is wrong | correction |
|---|---|---|---|
| 1612.08219 | Thm 4.1 iii) | The second term is wrong: R is shifted by τ/2+1/2 instead of τ/2+1/4. The printed formula is off by 0.08. | L(P̂_ω) = (e^{3πi/4}√2/π) f₁f₂ − (1/(2√2π)) f₃f₄ with f₄ = v^{1/2} η(−2τ̄)²/η(−4τ̄). It agrees to 2.5·10⁻²⁹. |
| 1806.03217 | Conjecture 1.5 | False as stated; the paper's own Table 1 gives the counterexample m = 3, n = 7. | The range should be n ≥ max(7, (\|m\|+1)(\|m\|+2)/2). There are no failures for n ≤ 250. |
| 1806.03217 | l.332, β₁ | −(2π²+9)/(2⁶√24 π) is wrong. | −(4π²+27)/(24√6 π), fitted from u(n) for n ≤ 8000. |
| 1910.10790 | Conjecture 4.3 | False: log-concavity fails at the boundary of the range. For N it first fails at n = 123, m = 51, where 609141² − 695424·533565 < 0; for M at n = 125. | Restrict to \|m\| ≤ n−73 for N and \|m\| ≤ n−72 for M. These hold for n ≤ 400. |
| 1910.10790 | l.124, Durfee unimodal sequences | The condition s ≤ c−k gives v(3) = 4, not 5. | b_s ≤ c−k. |
| 2005.13620 | k = 8 conjecture | False, first at q⁶ (2999 against 3000). | The correct identity is Thm 1.1 of 2105.05660. |
| 2105.05660 | (1.3), (1.4), (1.6), (1.7) | The introduction has wrong powers of (q)_∞ in (1.3), (1.4) and (1.7), and the sign (−1)^{n+1} in (1.6). | (q)_∞^{-2}, (q)_∞^{-3}, (q)_∞^{-3}, and (−1)^n. The proofs have them right. |
| 1706.00521 | Thm 1.1(1) | The holomorphic part has q^{b²/(c²d²)}. | q^{−b²/(c²d²)}. |
| 1706.00521 | Thm 1.2(1) | δ_{b,cd²} = 1 is stated for cd² \| b. | For cd² \| 2b; otherwise the error is exactly 1. |
| 1706.00521 | Thm 1.2(2) | For d ≡ 0 (mod 4) and c odd, S(r, c) is wrong. | S(2r, 2c), as used in the proof. |
| 1805.11319 | Thm 2.2 | ⌊2k/c⌋ in D_{a,c,k,n}; at A(3/10; 2000) the printed error is −7.7·10⁶. | ⌊2ka/c⌋, which gives an error of −0.58. |
| 1805.11319 | §7 and Table 3 | The threshold n ≥ 36 fails at n = 39, where N2(0,7,39) = N2(1,7,39) = 630. In rows 8n+j the denominator is √(8(n+j)−1). The last row's equivalent inequality is wrong. | n ≥ 40; √(8(8n+j)−1); and N2(0,10,n)+N2(3,10,n)−N2(2,10,n)−N2(5,10,n) = (2/5)[(1−cos 2π/5)A(1/10) + (1+cos π/5)A(3/10)]. |
| 1910.03036 | Thm 1.4 | The error term O_N(w^N) is wrong. | O_N(w^{N−s+1}), which is what Prop. 4.1 proves. |
| 1910.03036 | Table 2 | Every entry is wrong: about 2.5·10²³ times the true value (2.32, 4.08 and 9.51·10²³ in rows 3–5 of column 3). | Recomputed values are in the report. |
| 1907.01236 | Cor 4.1 | −½ − (q)_∞/(2(−q)_∞) has the wrong sign. | −½ + (q)_∞/(2(−q)_∞). |
| 1711.07288 | l.146–149 | The maxima of p − 4p² + 6p³ − 3p⁴ are given as 1/2 ± √2/4. | 1/2 ± √3/6, with value 1/12. |
| 1404.1883 | Thm 4.1 | M2spt(5n+3) ≡ 0 (mod 3); this fails at n = 1, where M2spt(8) = 10. | (mod 5), which is what the proof gives. |
| 1306.1521 | Thm 1.4 | β = 3 is stated for ℓ ≡ 7, 9 (mod 24). No prime is 9 mod 24. | ℓ ≡ 5, 7 (mod 24). |
| 1402.5098 | (4.3) | (n²+4n+2) fails at n = 2. | (n²+4n+3). The conclusion is unaffected. |
| 1408.5061 | Thm 1.3, B₀ | q^{15}Σ(7,10,15) is off from q⁵⁰. | q^{12}Σ(7,10,15). |
| 1501.06843 | l.891–894, l.793, Prop 5.2 and Thm 2.7 | spt_A3(5n+3) ≡ 0 (mod 5) fails, since spt_A3(3) = 2. At l.793 the vanishing terms are given as q^{5n+4}. The q² coefficient of R₁(ζ₃, q) is given as 1, which carries into Thm 2.7. | spt_A3(5n+1); q^{5n+3}; 4, which makes the q² coefficient of S_E2(ζ₃, q) equal to 2. |
| 1506.05344 | introduction | The cited Ahlgren–Bringmann–Lovejoy congruence has ℓ², which fails at m = 2. | ℓ^{2m}, as in their paper. |
| 1601.06671 | Thm 1.1, R₃ | A(−8,0−6); the same at l.2510, 2517, 2634 and 2643. | A(−8,0,−6). |
| 1812.03709 | (1.1) | The Hardy–Ramanujan constant is given as 1/(4√(3n)). | 1/(4n√3). |

## Counts by paper

*Certain* and *likely* are the reviewers' counts; the full lists are in the
linked reports. The statement-level errors above are among the certain ones.

| arXiv | year | title | certain | likely |
|---|---|---|---|---|
| [1306.1521](errata/reports/1306.1521.md) | 2013 | Hecke-type congruences for Andrews' spt-function modulo 16 and 32 | 4 | 0 |
| [1311.3680](errata/reports/1311.3680.md) | 2013 | The spt-crank for overpartitions | 8 | 3 |
| [1402.5098](errata/reports/1402.5098.md) | 2014 | Higher order spt functions for overpartitions, ... | 5 | 4 |
| [1404.1883](errata/reports/1404.1883.md) | 2014 | Rank and crank moments for partitions without repeated odd parts | 10 | 2 |
| [1406.5458](errata/reports/1406.5458.md) | 2014 | Another proof of two modulo 3 congruences and another SPT crank ... | 3 | 0 |
| [1408.5061](errata/reports/1408.5061.md) | 2014 | Congruences for partition pairs with conditions | 14 | 1 |
| [1408.5395](errata/reports/1408.5395.md) | 2014 | Exotic Bailey-Slater SPT-functions I: Group A | 17 | 3 |
| [1501.06843](errata/reports/1501.06843.md) | 2015 | Exotic Bailey-Slater SPT-functions II | 14 | 1 |
| [1504.05120](errata/reports/1504.05120.md) | 2015 | Exotic Bailey-Slater SPT-functions III | 20 | 2 |
| [1505.06467](errata/reports/1505.06467.md) | 2015 | Two partition functions with congruences modulo 3, 5, 7, and 13 | 8 | 1 |
| [1506.05344](errata/reports/1506.05344.md) | 2015 | Some smallest parts functions from variations of Bailey's lemma | 9 | 1 |
| [1506.05354](errata/reports/1506.05354.md) | 2015 | Ranks for two partition quadruple functions | 6 | 0 |
| [1601.06671](errata/reports/1601.06671.md) | 2016 | Overpartition rank differences modulo 7 by Maass forms | 18 | 2 |
| [1601.06674](errata/reports/1601.06674.md) | 2016 | The generating function of the M₂-rank ... as a mock modular form | 8 | 2 |
| [1608.08132](errata/reports/1608.08132.md) | 2016 | Higher order smallest parts functions and rank-crank moment inequalities ... | 7 | 3 |
| [1612.08219](errata/reports/1612.08219.md) | 2016 | On a modularity conjecture of Andrews, Dixit, Schultz, and Yee ... | 8 | 0 |
| [1706.00521](errata/reports/1706.00521.md) | 2017 | Mock modularity of the M_d-rank of overpartitions | 17 | 1 |
| [1711.07288](errata/reports/1711.07288.md) | 2017 | When fourth moments are enough | 3 | 0 |
| [1803.02573](errata/reports/1803.02573.md) | 2018 | A note on Andrews' partitions with parts separated by parity | 3 (trivial) | 0 |
| [1805.11319](errata/reports/1805.11319.md) | 2018 | Asymptotic formulas related to the M₂-rank ... | 17 | 1 |
| [1806.03217](errata/reports/1806.03217.md) | 2018 | Peak positions of strongly unimodal sequences | 4 | 2 |
| [1809.06089](errata/reports/1809.06089.md) | 2018 | Proofs and reductions of various conjectured partition identities of Kanade and Russell | 5 | 2 |
| [1812.03709](errata/reports/1812.03709.md) | 2018 | Unimodal sequence generating functions arising from partition ranks | 4 | 1 |
| [1907.01236](errata/reports/1907.01236.md) | 2019 | Some q-series identities extending work of Andrews, Crippa, and Simon ... | 2 | 0 |
| [1910.03036](errata/reports/1910.03036.md) | 2019 | On a Tauberian theorem of Ingham and Euler-Maclaurin summation | about 13 | — |
| [1910.10790](errata/reports/1910.10790.md) | 2019 | The asymptotic distribution of the rank for unimodal sequences | 3 | 1 |
| [2001.11368](errata/reports/2001.11368.md) | 2020 | On q-series identities for false theta series | 2 | 2 |
| [2005.13620](errata/reports/2005.13620.md) | 2020 | Further q-series identities and conjectures relating false theta functions and characters | 4 | 0 |
| [2105.05660](errata/reports/2105.05660.md) | 2021 | Graph schemes, graph series, and modularity | 11 | 3 |

About 270 certain findings in all.

## What held up

Each report lists the results that were confirmed. Among them are the
Kanade–Russell identities of 1809.06089 (all eleven conjectures and Theorem 2,
to q¹²⁰), the 28 Bailey pairs of 1608.08132, the dissections and congruences of
the Exotic Bailey–Slater papers, Theorem 1.3 of 1706.00521 (exactly through
q¹⁴⁹⁷), the R2 identities of 1601.06674 Theorem 2.2, and the overpartition rank
7-dissection of 1601.06671 (against exact rank counts through n = 321).
