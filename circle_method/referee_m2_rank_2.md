# Referee report, round 2: revised `m2_rank_gaps.md` §3.1–3.9 and `m2_rank.md`

*Note (on committing): the referee's own scripts, outputs and downloaded papers are not in the repository; only the reports are.*

Referee run of 2026-12-19. As in round 1, all code is my own and imports nothing from the author's folder. New scripts: `ref_round2.py c K` (outputs `ref_round2_output_c{3,5,7}.txt`) and `ref_round2_rank.py` (output `ref_round2_rank_output.txt`). `ref_lib.py` gained a helper, `principal_part_torsion`; the round-1 scripts are unaffected.

## Verdict table

| # | Item | Verdict |
|---|---|---|
| 1a | Lemma 3.2(a), shadow formulas | **Correct.** I derived the exact constants from Zwegers (1.5); they match $\xi f_s$ (finite differences, 35 digits) to $10^{-15}$ for $c=3,5,7$. The author's table phases differ from the exact phases by a constant on each support, as the lemma says ("up to a nonzero constant"). The $E$-phase $e(r(2y-c)/8c^2)$ equals my round-1 $e(r(2y+c)/8c^2)$ times the constant $e(-x/c)$. |
| 1b | Lemma 3.2(b), injectivity for every odd $c$ | **Proved.** I checked each block by hand: $E$ characters, the $O/O'$ parity argument, sines at $x=0$. All steps are correct. Computationally, for every odd $c\le101$ the matrix is block-diagonal with disjoint column supports and every block has full rank mod $p$; the full rank is also checked for $c\le31$. |
| 1c | Lemma 3.2(c)–(d), slots independent, $\rho_V\cong\rho_{L(4c^2)}|_U$ | **Correct.** $\xi(f\vert_kg)=(\xi f)\vert_{2-k}g$ with the same $\phi$ holds (I rechecked the computation). With $\rho_L$ built from AA (2.1)–(2.2), $\Theta\in M_{3/2}(\rho_{L^-})$ holds numerically ($10^{-15}$). The intertwining $\bar C\rho_L(g)=\rho_V(g)\bar C$ holds to $3\cdot10^{-17}$ for $g=S,T$, $c=3,5,7$, with $\rho_V$ determined numerically and independently. |
| 1d | Lemma 3.2(e), level via Shimura Prop. 2.1 | **Correct.** I rechecked the parameters $A=N=8c^2$, $r=3$, the Legendre-symbol simplification and $\varepsilon_d=1$ against the PDF (p. 456). The step "zero shadow ⇒ zero" uses (c). |
| 2 | (3.1) as rewritten, with the eigenbasis change | **Correct.** I computed $-i\sqrt2\,e(\beta/2)\,S^{\rho_L,1/2}_{\iota P_\lambda,w_0}(\lambda/2,n,k)$ literally: $\rho_L(\tilde\gamma_h)$ from $S,T$ words, $\iota=\bar C^*(\bar C\bar C^*)^{-1}$, $w_0=\bar C^*e_{\alpha_0}$, and $P_\lambda$ from my own expansion of the slots at $\infty$. It equals $A_{k,\lambda}(\beta;n)$ from my circle-method constants to $\le1.3\cdot10^{-14}$, in 102 nonzero cases ($c=3,5,7$; 2–3 values of $\beta$ each; all $h$ for odd $k\le15$ ($\le11$ for $c=7$); $n=1,2,7$). It vanishes ($\le7\cdot10^{-15}$) for the $\lambda\notin\Lambda_k$. The conjugate form ($\rho_{L^-}$, weight $-\frac12$, indices $(\lvert\lambda\rvert/2,-n)$) agrees. |
| 3 | Literal citation of AA Thm 5.1 for $L(4c^2)^-$, $B\le1$ | **Hypotheses met, but one table row is wrong (§3 below), and the repair is two lines.** AA (4.2), correctly read, is $S_{\alpha,\beta}(c)=\overline{S_{\alpha,\beta}(-c)}$, not $S(-c)=S(c)$; numerically confirmed. So Thm 5.1 controls only $\operatorname{Re}\sum_{c>0}S_{h,h'}(c)/c$. This still suffices: $\iota P_\lambda$ and $w_0$ are odd vectors, and for odd vectors the sums are combinations of the real numbers $S_{h,h'}-S_{-h,h'}=2\operatorname{Re}S_{h,h'}$. All other hypotheses hold: lattice, weight consistency, index compatibility, first index positive, $B\le1$, $a_1=0$ (residual forms included). |
| 4 | Fixes 1, 4–9 | **Done**, with small stale remnants in RESULTS §8 item 3 and RESULTS line 17 (§4 below). |

**Is Theorem 4 now proved for every odd $c\ge3$?** **Yes.** The shadow embedding is proved for every odd $c$, the level and Lemma 3.6 follow with no numerical input, and (3.1) is a literal identity with Weil-representation Kloosterman sums of $L(4c^2)$. The cancellation step is a literal application of AA Thm 5.1, once the sign-of-$c$ row is corrected as in §3. The remaining fixes are wording-level and do not change any statement.

**Correction to my round-1 report.** Round-1 report §2 and fix 3 said GAPS (3.1) was $-i$ times the conjugate of AA's sum, "not literally AA's sum". That was wrong. `pdftotext` dropped the overlines in AA §4.1. AA's $S_{\alpha,\beta}$ is defined with $\overline{\rho_{\alpha\beta}(\tilde\gamma)}$ (checked on the rendered p. 21), so the original (3.1) *was* literally AA's sum with indices $(\lambda/2,n)$. The author's rewrite (conjugate form, first index positive) is correct and is what AA's Lemma 5.4 needs. For the same reason, the round-1 sentence "(4.2): $S(-c)=S(c)$" was wrong for basis vectors; see §3.

---

## 1. Lemma 3.2 (new §3.2)

**(a) Shadow formulas.**
- Write a slot as $\kappa_0X^{-A^2/2}\tilde\mu$ with $u-v=AT-B$ and $T=\lambda\tau$. Zwegers (1.5) gives exactly
$$\xi_\tau f=\lambda^{1/2}\tfrac{i}{\sqrt2}\bar\kappa_0\sum_{\nu\in A+\frac12+\mathbb Z}\nu\,e^{\pi i\nu^2T}\,e\big(\tfrac{\nu-A-1/2}2-(\nu-A)B\big).$$
- The author's phase $e(-\nu(B+\frac12))$ differs from this by $e(-\nu)$ times a constant, and $e(-\nu)$ is constant on $\nu\in A+\frac12+\mathbb Z$.
- With the exact constants, $\xi f_s$ computed by finite differences agrees with the formula to $8.5\cdot10^{-16}$ ($c=3$), $3.2\cdot10^{-16}$ (5) and $4.2\cdot10^{-16}$ (7).
- The author's table phases divided by the exact ones are constant on each support, to $10^{-16}$.

**(b) Injectivity.** I verified the proof step by step.
- *Block structure.* $4\mid r$ for $E$ versus $r$ odd for $O,O'$. For $x\not\equiv0$ the classes of $x$ and $-x$ are disjoint and no folding occurs inside a block. Distinct $\{\pm x\}$ give disjoint supports.
- *$E$, $x\ne0$.* $r=4(x+cm)$, $m\bmod 2c$, and each row is a constant times the character $e(m(2y-c)/2c)$. Distinct $y\bmod c$ give distinct $2y-c\bmod 2c$.
- *$O\cup O'$, $x\ne0$.* $r=r_0+2cm$, $m\bmod 4c$.
  - $(r+2c^2)^2-r^2=4c^2r+4c^4$ gives $\varphi(m+c)=\kappa(-1)^m\varphi(m)$, with $\kappa=e((2x+c+c^2)/4)=\pm1$ and $e(cm/2)=(-1)^m$ for odd $c$.
  - Subtracting the relation at $m$ and at $m+c$ kills $B$ on one parity class.
  - Since $m$ and $m+c$ have opposite parities, every residue mod $c$ is hit, so $B\equiv0$ and then $A\equiv0$.
- *$x=0$.*
  - $E_{(0,y)}$ folds to $\sin(\pi mk/c)$, with $k=c-2y$ odd and distinct up to sign. These are characters $\pm k$ of $\mathbb Z/2c$.
  - $O_{(0,y)}$ folds to $\sin(\pi(2m+1)y/c)$, which is $c$-periodic in $m$.
  - $\varphi(-r)=\varphi(r)$, so $O'$ folds compatibly, and the parity argument applies with $\kappa'=\pm1$. The antisymmetric extension $m\leftrightarrow-1-m$ makes the relation hold on all of $\mathbb Z/4c$.
- **The proof is complete for every odd $c$.**
- Computationally (`ref_round2_rank.py`), for every odd $c\le101$: the groups (family, $\pm x$) have pairwise disjoint folded column supports, and every block has full rank mod $p\equiv1\ (16c^2)$; for $c\le31$ the full matrix has rank $\dim V$. This exceeds the author's $c\le25$ full-rank check and mirrors the structure of the proof.

**(c)–(d) Intertwiner.**
- $\xi$ commutes with slashing with the same $\phi$; I rechecked the factor bookkeeping, $y^k=\operatorname{Im}(\gamma\tau)^k\phi^{2k}\bar\phi^{2k}$.
- Numerically, with AA's $\rho_L$ ($\rho_L(T)e_h=e(-h^2/16c^2)e_h$, $\rho_L(S)_{h'h}=e(\frac18)(8c^2)^{-1/2}e(hh'/8c^2)$):
  - $\theta_h(-1/\tau)=\tau^{3/2}(\overline{\rho_L(S)}\Theta)_h$ and $\theta_h(\tau+1)=(\overline{\rho_L(T)}\Theta)_h$, to $10^{-15}$. This confirms $\Theta\in M_{3/2}(\rho_{L^-})$ with $\rho_{L^-}=\overline{\rho_L}$.
  - $\bar C\rho_L(S)=\rho_V(S)\bar C$ and $\bar C\rho_L(T)=\rho_V(T)\bar C$ to $5\cdot10^{-17}$ ($c=3$), $3\cdot10^{-17}$ (5), $3\cdot10^{-17}$ (7).
- $U=(\ker\bar C)^\perp\cap{\rm odd}$ is $\rho_L$-stable and $\iota$ is an isomorphism onto it. **Correct.**

**(e) Level.**
- I checked Shimura Prop. 2.1 on the PDF. With $n=1$, $P(m)=m$ ($r=3$) and $A=N=8c^2$, the hypotheses (2.1), $b\equiv0\ (2)$ and $c_\gamma\equiv0\ (2N)$ hold on $\Gamma(16c^2)$, and the multiplier reduces to $(c_\gamma/d_\gamma)$.
- Then $f\vert s_\theta(\gamma)-f\in V$ has zero shadow, so it vanishes by (c). **Correct.**
- The independent proof in `unitary_proof.md` Thm 5.6 is cited as support only. I did not referee it.

## 2. (3.1) as rewritten

See verdict 2. Further points:
- The eigenbasis change is written out and is correct. The orbit vectors $v_t$ are $\rho_V(T)$-eigenvectors.
- $P_\lambda$ is a $\rho_V(T)$-eigenvector with eigenvalue $e(\lambda/2)$ (checked to $10^{-16}$).
- $w_0$ is $\rho_L(T)$-fixed and supported on $h\equiv0\ (4c)$.
- **Any** injective intertwiner gives the same $S_{\iota P,w_0}$, by the Riesz definition of $w_0$, so the choice $\iota=\bar C^+$ is immaterial.
- Only odd $k$ contribute: for even $k$ the circle-method side vanishes, and the $\rho_L$ side was checked to be $\le7\cdot10^{-15}$ for every $\lambda\notin\Lambda_k$.

## 3. AA Theorem 5.1 for $L(4c^2)^-$: hypotheses, and the sign-of-$c$ row

| hypothesis | status |
|---|---|
| even lattice, Weil representation | $L^-=(\mathbb Z,8c^2xy)$, literal. ✓ |
| (2.4): $k+\frac12(b^--b^+)\in\mathbb Z$ | $-\frac12-\frac12=-1$. ✓ |
| index compatibility | $\lvert\lambda\rvert/2\equiv h^2/16c^2=q_{L^-}(h)$ on the support of $\overline{\iota P_\lambda}$; $-n\equiv0$ on the support of $\overline{w_0}$. ✓ (verified through the eigenvalue checks) |
| first index $>0$ (AA Lemma 5.4) | $\lvert\lambda\rvert/2>0$, second index $-n<0$: AA Lemma 5.5's case. ✓ |
| $B\le1$ | trivial by unitarity; gives $O(x^{1/3+\varepsilon})$. ✓ |
| $e_1=\frac12$ term | $a_1\propto\sum_\ell c_{h\ell}(\tilde m)c_{h'\ell}(\tilde n)$, and $c_{h\ell}(\tilde m)=0$ for $\tilde m>0$, since every $\frac3{16}$-eigenfunction of weight $-\frac12$ is $y^{1/4}\bar F$ with $F$ holomorphic, cusp or residual. ✓ The residual forms are now mentioned explicitly. |
| **sum over $\pm c$** | **Misquoted.** GAPS writes "AA (4.2): $S(\tilde m,\tilde n,-c)=S(\tilde m,\tilde n,c)$ for Weil representations". AA (4.2), read on the rendered page, is $S_{\alpha,\beta}(m,n,c)=\overline{S_{\alpha,\beta}(m,n,-c)}$. My computation with AA's literal definition (§4.1, with $\overline{\rho_{\alpha\beta}}$) and principal lifts confirms this for basis vectors: $\lvert S(-c)-\overline{S(c)}\rvert\le3\cdot10^{-15}$, while $\lvert S(-c)-S(c)\rvert$ is as large as $0.9$, for $c=3,5,7$. |

**Consequence and repair.**
- Thm 5.1's left side for a basis pair is $\sum_{0<\lvert c\rvert\le x}S_{h,h'}(c)/\lvert c\rvert=2\operatorname{Re}\sum_{0<c\le x}S_{h,h'}(c)/c$. So it bounds only real parts of basis-vector sums. This is why AA's own Cor. 5.2 is stated for $\operatorname{Re}S$, and why they need Lemma 4.1.
- The repair:
  - From $\rho_L(Z)e_h=i\,e_{-h}$ and the principal lift of $-\gamma$, which is $Z\tilde\gamma(I,-1)$, one gets $S_{-h,h'}(c)=-\overline{S_{h,h'}(c)}$. Checked to $3.5\cdot10^{-15}$.
  - Hence for an odd vector $e_h-e_{-h}$, $S_{e_h-e_{-h},\,e_{h'}}(c)=2\operatorname{Re}S_{h,h'}(c)$ is **real**. Checked: $\lvert\operatorname{Im}\rvert\le3\cdot10^{-15}$.
  - Since $\overline{\iota P_\lambda}$ (and $\overline{w_0}$) lie in the odd part, $S^{L^-}_{\overline{\iota P_\lambda},\overline{w_0}}(c)=\sum x_h\bar y_{h'}\cdot2\operatorname{Re}S^{L^-}_{h,h'}(c)$, over $h$ in a half-system: a fixed complex combination of real sums each controlled by Thm 5.1.
  - Equivalently, on the odd part $\rho(Z)=-i$ is scalar, so $S_{v,w}(-c)=S_{v,w}(c)$. My check gives $\le3\cdot10^{-15}$ for the actual (3.1) combination.
  - This is the content of `unitary_proof.md` Remark 1.2.
- With this two-line insertion the citation is literal and complete. Without it, the row cites (4.2) for a statement it does not make. The conclusion survives either way.

So: **hypotheses all met; Theorem 5.1 applies literally after the sign-of-$c$ row is corrected.**

## 4. The other fixes

| fix (round 1) | status |
|---|---|
| 1 even-$c$ side remark | done (GAPS §3.9: solutions for $c=6,10$; none for $c=4,8,12,14$; no claim for $c\equiv2\ (4)$). ✓ |
| 4 level proved, no [N] in Lemma 3.6 | done (Lemma 3.1(4) via 3.2(e)). ✓ |
| 5 residual forms explicit | done (§3.5 table). ✓ |
| 6 stale "unproved/sketch" in RESULTS | mostly done (§5 proof now "complete, given Lemma 5"; §8.1 updated). **Remnants:** §8 item 3 still lists "A promising route … would then apply" and "one must rule out a theta-function ambiguity. The numerics show none", both now done. Line 17 still points to "GAPS §3.4" for the cancellation, which is now §3.5. |
| 7 sign convention $\widehat G=G-G_R$ | done (RESULTS line 113). ✓ |
| 8 novelty | done (RESULTS §1: Theorem 3 weaker than Ciolan + Prop. 1(iii); Theorem 4 the main new result). ✓ |
| 9 Sun 2406.06294, Williams 1708.02569 | done (literature table). ✓ |
| 2, 3 (literal route, conjugate form) | done; see §3 for the one wrong row. |

## 5. Remaining fixes

**Error in the write-up (does not affect any statement):**
1. GAPS §3.5, row "sum over $\pm c$": replace "AA (4.2): $S(-c)=S(c)$" by the correct reading $S_{h,h'}(c)=\overline{S_{h,h'}(-c)}$, so that Thm 5.1 bounds $\operatorname{Re}\sum_{c>0}S_{h,h'}/c$. Add the realness of odd-vector sums, $S_{h,h'}-S_{-h,h'}=2\operatorname{Re}S_{h,h'}$ (from $\rho_L(Z)e_h=ie_{-h}$), to conclude for the complex combination (3.1). The same caveat applies to the phrase in §3.6 "the limit $s\to\frac34^+$ … using §3.5".

**Minor:**
2. RESULTS §8 item 3: delete the two stale bullets ("promising route", "rule out a theta ambiguity").
3. RESULTS line 17: "GAPS §3.4" should be "§3.4–3.5".
4. GAPS §3.4 calls the second form "the form the referee asked for", with the referee's expression "$-i\,\overline{S^{\rm AA}_{s,\alpha_0}(\lvert\lambda\rvert/2,-n,k)}$". As noted above, my round-1 premise (no conjugate in AA's definition) was wrong. Both forms are correct; the sentence can simply be dropped.

## 6. Files (round 2)

| script | output | content |
|---|---|---|
| `ref_round2.py c K` | `ref_round2_output_c3.txt`, `_c5.txt`, `_c7.txt` | (A) shadow formulas with exact constants; (B) $\Theta\in M_{3/2}(\rho_{L^-})$ with AA's $\rho_L$; (C) intertwining; (D) (3.1) literal vs circle method; (E) sign of $c$ |
| `ref_round2_rank.py` | `ref_round2_rank_output.txt` | block structure and block ranks of the shadow matrix, odd $c\le101$; full rank $c\le31$ |
| `refs/img/aa-21.png` | – | rendered AA p. 21 (definition (4.1) with $\overline{\rho_{\alpha\beta}}$, and (4.2) with the conjugate) |
