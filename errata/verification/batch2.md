# Verification batch2

Scripts are in `_ignore/typos/verify/<arxivid>/`. I reached each verdict from my own code before reading the reviewers' reports.

1. **1706.00521 Thm 1.1(1), q^{b²/(c²d²)} → q^{−b²/(c²d²)}: CONFIRMED.** I computed the holomorphic part of Õ_d directly from the definition: the first term, plus the finitely many sgn(ν) − sgn(ν+A) terms of Zwegers' R, minus q^{−b²/c²d²}. The corrected statement matches it to about 1e-30 or better (dps 40–150) for (a,b,c,d) = (1,1,3,1), (1,2,5,3), (2,7,5,1), (1,−4,3,1), (1,27,3,3), (1,−13,2,3), (1,54,3,3), (1,−50,7,3). The printed statement is off by 0.62 to 1e15 in the same cases. (`1706.00521/c12.py`, `c12b.py`)

2. **1706.00521 Thm 1.2(1), δ should test cd² | 2b: CONFIRMED.** The boundary ν + A = 0 occurs exactly when 2b/(cd²) ∈ ℤ. Cases with cd² | 2b but cd² ∤ b are (1,6,3,2), (1,−6,3,2), (1,24,3,4), (1,−24,3,4), (1,40,5,4), (1,90,5,6), (1,18,3,2), (1,30,3,2) and (1,72,3,4). In all of them the printed rule leaves an error of exactly 1.0, and the cd² | 2b rule leaves an error of 1e-25 to 1e-137. (`c12.py`, `c12b.py`)

3. **1706.00521 Thm 1.2(2), d ≡ 0 (mod 4) and c odd: S(r,c) → S(2r,2c): CONFIRMED.** The identity is equivalent to (1+ζ)/(1−ζ)·O_d − Õ_d(a,0,c) = Σ ζ^{−ar}(S − S̃). I tested this with R computed from erf at two values of τ.
   - For (a,c,d) = (1,3,4), (2,5,4), (1,7,4) and (1,3,8), the printed S(r,c) gives errors of 0.09–0.18 against |LHS| of 0.08–0.15, and S(2r,2c) gives about 1e-31.
   - For c even the two forms coincide, since S(2r,2c) = S(r,c) identically.
   - For d odd and for d ≡ 2 (mod 4), the printed form is correct.
   - "S_d" is never defined in the paper; I read it as the S of (EqDefinitionOfS). (`c3.py`)

4. **1805.11319 Thm 2.2, ⌊2k/c⌋ → ⌊2ka/c⌋ in D_{a,c,k,n}: CONFIRMED.** I implemented the whole theorem, with χ obtained by evaluating η numerically, and compared it with exact A(a/c;n) computed from the Lambert series in ℤ[ℤ/c].
   - At A(3/10;2000) the printed formula's error is −7.70e6. With the fix it is −0.58.
   - Other cases, printed / fixed: A(3/10;500) −747 / −0.92; A(2/7;500) −153 / −1.0; A(3/8;2000) 974 / 12.4.
   - For a = 1 the two forms coincide; for example the error at A(1/10;2000) is 0.03. (`1805.11319/thm22.py`, `exact.py`)

5. **1805.11319 Table 3 and §7 list: CONFIRMED on all three parts.**
   - **Threshold.** N2(r,7,39) = 630, 630, 622, 617, … So N2(1,7,n) < N2(0,7,n) fails at n = 39, and also at n = 35. It holds for 40 ≤ n ≤ 3000. Every other inequality in the list holds from n ≤ 18 (its own index). "n ≥ 36" should read "n ≥ 40".
   - **Rows 8n+j.** Exact A(1/4;N), N = 8n+j, n = 350, divided by the asymptotic is 1.000000 with √(8(8n+j)−1) in the denominator. With the printed √(8(n+j)−1) it is about 0.354 (a factor of √8) for every j = 1..7.
   - **Last row.** The "equivalent inequality" (1−cos 2π/5)A(1/10) − A(3/10) > 0 is wrong. The exact identity, checked to 1e-33 for all n ≤ 3000, is
     N2(0,10,n)+N2(3,10,n)−N2(2,10,n)−N2(5,10,n) = (2/5)[(1−cos 2π/5)A(1/10;n) + (1+cos π/5)A(3/10;n)].
     This is proportional to the reviewer's (1−2cos 2π/5)A(1/10) + A(3/10). The printed expression has the wrong sign at n = 0, 1, 2. The threshold n ≥ 7 is correct (fails only at n = 3 and 6). The printed asymptotic is the leading term of the printed combination, so it has to be renormalised to whichever corrected combination is used. (`c5.py`, `c5b.py`)

6. **1910.03036 Thm 1.4: CONFIRMED.**
   - **Error term.** The error O_N(w^N) should be O_N(w^{N−s+1}), which is O(w^{N−1}) in the 2-D display. I tested with f = Π e^{−c_j x_j}. With s = 2 and N = 3, error/w^{N−s+1} is constant at 0.00381 for w = 1e-2..1e-6, while error/w^N grows tenfold per decade. The same holds for s = 3 (N = 3, 5) and for complex w = r·e^{iπ/4}. (`1910.03036/c6_thm14.py`)
   - **Table 2.** The true values are |(2π/w)^4 g_3(e^{−4π²/w})|. I checked this against direct summation of g_3(e^{−w}) at 3 points, including x = 1e-2 and 1e-3 on the x+ix^{1/3} path. Examples: at x = 1e-1 the true values are 7.3175e-80, 2.6856e-163 and 7.6124e-4, against printed 0.18293e-55, 0.67139e-139 and 1.9030e20.
   - **The 2.5e23 factor.** printed/true is 2.4999e23 for every entry of columns 1–2 and for rows 1–2 of column 3. Column 3, rows 3–5, give 2.32e23, 4.08e23 and 9.51e23, so the factor is not uniform there. All entries are still wrong, and my values agree exactly with the reviewer's table. (`c6_table.py`, `c6_path3_direct.py`)

7. **1907.01236 Cor 4.1, −1/2 − (q)_∞/(2(−q)_∞) → −1/2 + (q)_∞/(2(−q)_∞): CONFIRMED.**
   - The q-adic limit of Σ(−1)^ℓ − a_n(q) is −q + q^4 − q^9 + q^16 − …, the same for n = 60 and n = 61.
   - This equals Σ_{n≥1}(−1)^n q^{n²} and the last expression in the corollary.
   - It also equals −1/2 + (q)_∞/(2(−q)_∞). The printed −1/2 − (q)_∞/(2(−q)_∞) = −1 + q − q^4 + … (`1907.01236/c7.py`)

8. **1711.07288 ~l.146–149, maxima at 1/2 ± √3/6: CONFIRMED.**
   - E S_1^4 = pq(1−3pq) = p − 4p² + 6p³ − 3p⁴. Its derivative is (2p−1)(−6p²+6p−1), with roots 1/2 and 1/2 ± √3/6 ≈ 0.2113 and 0.7887.
   - The maximum value is 1/12 ≈ 0.08333. At the printed 1/2 ± √2/4 the value is only 0.078125. (`1711.07288/c8.py`)
