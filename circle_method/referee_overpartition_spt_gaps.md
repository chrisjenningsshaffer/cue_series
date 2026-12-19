# Referee report on `overpartition_spt_gaps.md` (closing G1 and G2 for Theorems 2–3 of `overpartition_spt.md`)

*Note (on committing): the referee's own scripts and their `*_output.txt` files were kept out of the repository. Only the report is committed here.*

Refereed 2026-12-19. All scripts here are my own; none imports the GAPS scripts or the earlier referee's. Run from the repo root with `.venv/bin/python`. I read Andersen–Anderson (arXiv:2509.02777) §§2.1, 4.1 and 5 in the PDF (pp. 6–8, 21–29). I also downloaded Andersen–Anderson–Woodall (arXiv:2309.08528, Forum Math. 37 (2025)) to `papers/circle/aaw_2309.08528/` and read its Thms 1.1 and 2.1.

## Verdict

| item | verdict |
|---|---|
| 1. Lemma 1, Lemma 2 | **correct**. One minor imprecision: "$k=-\frac12\equiv\frac32$" (see 1.3) |
| 2. Hypotheses of AA Cor. 5.2; residual spectrum; no Selberg hypothesis | **correct**. Minor caveats about the citation (see 2.3) |
| 3. Continuation of $P(\tau,s)$ to $s=\frac34$, no pole there, Lemma 5 | **correct** at the level of a standard citation |
| 4. Lemma 3, (Z2), the $\Gamma_0(2)$-modularity of $\widehat{\overline f}$ | **correct**. (Z2) is stated correctly and holds to $10^{-47}$ |
| 5. Cusp-class argument, Lemma 4, the constants 2 and −1 | **correct**. Two minor errors: the sign of $\lambda$ in Lemma 4 is fixed only numerically (I derive it below), and the coset-bijection sentence is garbled |
| 6. Overall | **Theorems 2 and 3 are proved, modulo cited results.** No mathematical gap remains. Four minor items are listed in §6. One of them is a citation-status point: Cor. 5.2 is in a preprint, and it is the only cited route for Theorem 2's G1 |

---

## 1. Lemmas 1 and 2 (`ref_weil.py` → `ref_weil_output.txt`)

**1.1 Independent numerics.**
- **Shintani's formula, validated directly.** I implemented $\rho_{L(4)}$ from Shintani's formula. I did not stop at internal consistency checks. I validated it against the actual transformation law of the unary theta vector $\theta_h=\sum_{n\equiv h(8)}q^{n^2/16}$ of $L^-=(\mathbb Z,8xy)$, which transforms with $\overline{\rho_L}$ in weight $\frac12$. The test uses 8 matrices with $c\in\{1,5,7,9,11\}$, with $\tilde\gamma=(\gamma,\sqrt{c\tau+d})$, and checks the metaplectic branch. Max error $5\cdot10^{-16}$. $\rho(S)$ also agrees with AA (2.2).
- **The Kloosterman sum.** $S_{\alpha,\beta}$ is coded exactly as on AA p. 21, which has $\overline\rho_{\alpha\beta}$ (the bar is lost in the text extraction but present in the PDF). The sum is independent of the choice of $a$.
- **Lemma 1.** Tested for $n\in\{1,\dots,40,57,100,123\}$ and all $c\le60$:
  - odd $c$: $S_{\frac18,0}=-S_{\frac18,\frac12}=\frac{\sqrt2}4\sqrt c\,S_n(c)$, real, and $X_n(c)=\sqrt2\sqrt c\,S_n(c)$; error $6\cdot10^{-13}$;
  - even $c$: $S_{\frac18,0}=S_{\frac18,\frac12}$, so $X_n(c)=0$; error $6\cdot10^{-15}$.
- **Lemma 2.** Tested for $n\in\{1,\dots,30,50,77\}$ and $c\le40$: $Y_n(c)=\frac1{2\sqrt2}\sqrt c\,S_D(16c)$, error $1\cdot10^{-13}$. All other index-compatible $\beta$ give $0$ identically.

**1.2 The derivation.**
- **What AAW Thm 2.1 actually says.** GAPS quotes the Salié form from AA's display on p. 21, which is summed against a character $\varepsilon$ of the Hall divisors. AA only use this with $\varepsilon(N)=-1$, whereas GAPS takes $\varepsilon\equiv1$. This is harmless: AAW Thm 2.1 (rank 1, $m=1$ fundamental, $v=1$) is a **per-component** identity,
$$S_{a/\Delta,\,b/\Delta}(1,n,c)=\frac{i^{-\sigma}\sqrt c}{\sqrt{2N}}\sum_{\substack{\ell\,(2Nc),\ \ell\equiv ab\,(2N)\\ \ell^2\equiv n\,(4Nc)}}e\Big(\frac{\ell}{\Delta c}\Big),\qquad \sigma=k+\tfrac12 .$$
  I checked it per component at $k=-\frac12$ for 384 sums (error $4\cdot10^{-15}$).
- **Steps 2–4 of Lemma 1.** Substituting $b=4w$, splitting by the parity of $w$, and the cancellation $w\mapsto w+c$ for even $c$: I redid each step by hand from the per-component form. All are right.
- **Lemma 2.** The congruence forces $b\equiv\pm r\pmod 8$, and the four pairs $(\alpha,\beta)$ give each class twice. Together with $S_D(16c)=2\sum_{b\,(8c)}$ this gives exactly $\frac1{2\sqrt2}$.

**1.3 Minor imprecision.** "$k=-\frac12\equiv\frac32\pmod2$" is not quite right. $S_{\alpha,\beta}$ carries the factor $e^{-\pi i\,{\rm sgn}(c)k/2}$, so replacing $k$ by $k+2$ flips the sign of every sum. Since (2.4) fixes $k$ only mod 2, the statement should just say $k=-\frac12$. It is immaterial, because Cor. 5.2 is insensitive to a global sign.

## 2. Andersen–Anderson Cor. 5.2

**2.1 The statement** (PDF pp. 24–25). If $g$ is odd, $m=m_0v^2$ with $(v,\Delta)=1$ and $(-1)^{(g-1)/2}m_0$ a fundamental discriminant, and $mn<0$, then $\sum_{c\le x}{\rm Re}\,S_{\alpha,\beta}(m,n,c)/c\ll x^{1/2-\delta}$. Here $\delta$ depends only on $L$. GAPS quotes it correctly.

**2.2 The hypotheses**, checked one by one.

| hypothesis | Theorem 2 / Theorem 3 |
|---|---|
| $g=1$ odd | yes |
| (2.4): $k+\frac12\in\mathbb Z$ | $k=-\frac12$ |
| $\frac m{2\Delta}\in\mathbb Z+q(\alpha)$ | $-\frac1{16}\equiv q(\frac18)=q(\frac78)$ |
| $\frac n{2\Delta}\in\mathbb Z+q(\beta)$ | Theorem 2: $n'\in\mathbb Z=\mathbb Z+q(0)=\mathbb Z+q(\frac12)$. Theorem 3: $r^2\equiv1-8n\pmod{16}$ gives $r\in\{\pm1\}$ ($n$ even) or $\{\pm3\}$ ($n$ odd) |
| $m=1$, with $m_0=1$ fundamental | yes. AA use $m=1$ for their own mock theta functions, and AAW/Kohnen treat $m=1$ as fundamental |
| $mn<0$ | $1\cdot(-16n')<0$ and $1\cdot(1-8n)<0$ |
| Weil bound $B\le\frac12$ for every component, including even $c$ | AAW Thm 1.1. Numerically $\lvert S_{\frac18,\beta}\rvert\le0.36\cdot2^{\omega(c)}(16n,c)^{1/2}c^{1/2}$ for $c\le160$ |
| "Re" | $X_n$ and $Y_n$ are real $\pm1$ combinations, so $\sum X_n(c)/c=\sum\pm{\rm Re}\,S_{\alpha,\beta}/c$ |

**Residual spectrum.**
- **The argument is right.** By $\|L_ku\|^2=(\lambda-\frac3{16})\|u\|^2$, every $L^2$ eigenfunction at $\lambda=\frac3{16}$ is $y^{|k|/2}F$ or $y^{|k|/2}\overline F$, with $F$ holomorphic of weight $\frac12$. This includes the non-cuspidal unary thetas, which are $L^2$ in weight $\frac12$. Its nonzero Fourier modes therefore all have one sign. By (5.6)/(5.9), $a_1\propto\sum_\ell c_{\alpha\ell}(\tilde m)c_{\beta\ell}(\tilde n)$, and this vanishes when $\tilde m\tilde n<0$.
- **AA's wording and AA's proof.** GAPS correctly notes that AA's sentence ("present iff there is a nonzero holomorphic *cusp* form") is too narrow. AA's actual proof, however, works with the full $L^2$ eigenspaces $C(\lambda_j)$. Lemma 5.4 expands the residue over $C(\lambda_j)$, and the $u_j$ there are allowed $y^{1-s_j}$ constant terms. So the corollary is true as stated, residual spectrum included. AA themselves apply it to $L(N)$, where unary thetas are certainly present.
- **No Selberg-type hypothesis is needed.** There are finitely many $\lambda_j\in(\frac3{16},\frac14)$, each with $s_j<\frac34$, and the error term is $O(x^{1/6+\varepsilon})$. Correct.

**2.3 Caveats about the citation.** None of them is a gap.
- **(a) A sign convention in AA §5.** Prop. 5.3 says $P_{\alpha,m}\in L^2$ "when $m>0$", and Lemma 5.5 assumes $m>0>n$, both with $\tilde m=m/2\Delta$. For $L(N)$ one has $\Delta<0$, so $\tilde m<0$, and literally $P_{\alpha,m}$ would grow. GAPS's configuration is identical to AA's own application ($m=1$, $n<0$, $\Delta=-2N$), so the citation is as good as AA's own use. The clean reading is through the dual lattice. A one-line computation gives
$$\overline{S^{L}_{\alpha,\beta}(m,n,c;k)}=S^{L^-}_{\alpha,\beta}(m,n,c;-k),$$
  and in $L^-=L(-4)$ one has $\Delta=8$, $\tilde m=\frac1{16}>0>\tilde n$ and $k=\frac12$. That is exactly the configuration of Lemma 5.5. Since Re is conjugation-invariant, nothing changes. It would be worth adding this sentence.
- **(b) Status of the source.** 2509.02777 is an arXiv preprint, and its §5 "sketches" Thm 5.1, deferring to Hejhal LNM 1001, App. E. For Theorem 3 the published alternative, Ahlgren–Andersen Prop. 7, works: I checked its hypotheses ($\Gamma\ni-I$, $m=1>0$, $\beta\le\frac12$, the same residual-spectrum remark). For Theorem 2, Cor. 5.2 is the only route given. If "published" is meant strictly, cite Hejhal App. E (published) for the scalar $(0,\infty)$ sums as well, or note that the source is a preprint.
- **(c) §1.4(b), the Salié evaluation.** With the Kloosterman-sum convention $\sum\chi(\gamma)e(\cdot)$ and $\chi=(\frac cd)\varepsilon_d^{-3}=(\frac cd)\varepsilon_d$, Kohnen's identity (as quoted in AAW (2.1), with $m=v=1$) gives $S(1,-D,C,\chi)=\frac{1+i}2\sqrt C\,S_D(C)$ for $8\mid C$. I re-derived this, and checked it numerically for 300 pairs with $16\mid c\le480$: error $5\cdot10^{-12}$ (`ref_gamma16.py`). The multiplier of $\overline g$ on $\Gamma_0(16)$ is confirmed at 8 matrices (relative error $10^{-13}$).

## 3. Continuation of $P(\tau,s)$ to $s=\frac34$, and Lemma 5

**3.1 Why GAPS is right to flag this.** It is a real input that RESULTS had left implicit. Ahlgren–Andersen avoid it because they work in weight 0, at $s=1$, inside the range where the Fourier expansion converges absolutely. Here the harmonic point $s=\frac34$ is on the boundary.

**3.2 The argument is sound.**
- **Fourier expansion.** It converges absolutely for ${\rm Re}\,s>\frac34$, since $K\ll c^{1/2+\varepsilon}$. So $P(\tau,s)$ is analytic and modular there.
- **Fay/Niebur continuation.** Write $P=h+R_{s(1-s)}[\cdot]$, where $h$ is the truncated growing term. This gives meromorphy on ${\rm Re}\,s>\frac12$, with poles only at $L^2$ eigenvalues.
- **No pole at $\frac34$.** In weight $\frac32$, $\lambda\ge\frac3{16}$, with equality only for $y^{3/4}F$, $F\in S_{3/2}$. Non-cusp holomorphic forms are not $L^2$, since $\int y^{-1/2}dy$ diverges. The weight $-\frac12$ residual thetas do not raise to weight $\frac32$, because $R_{-1/2}(y^{1/4}\overline G)=0$. So there is no pole at $\frac34$ if $S_{3/2}(\Gamma_0(2),\nu)=0$.
- **Fourier coefficients at $\frac34$.** The coefficients of the continuation are analytic in $s$. At $\frac34$ they are therefore the one-sided limits, which by G1 and §1.1 equal the conditionally convergent series. This avoids any need for G1 to be uniform in $n$.
- **Harmonic point.** At $s=k/2$, $M_{-k/2,(k-1)/2}(z)=z^{k/2}e^{z/2}$. So the principal part at cusp $0$ is purely holomorphic, which is what §3.1 needs.
- **The citation.** "Fay 1977; Hejhal LNM 1001" is acceptable. Fay treats real weight and multipliers.

**3.3 Lemma 5 is correct.**
- $F\cdot\theta(\tau+\frac12)\in M_2(\Gamma_0(2))=\mathbb CE$.
- At the irregular cusp $0$ the exponents are $\ge\frac7{16}+\frac1{16}>0$.
- $E|_2S=-\frac12E(\tau/2)$ is nonzero at $0$; checked to $2\cdot10^{-46}$.
- The exponents of $\overline P|S$ lie in $-\frac1{16}+\frac12\mathbb Z$; checked numerically (`ref_g2.py`).

## 4. Lemma 3 and the $\Gamma_0(2)$-modularity of $\widehat{\overline f}$ (`ref_g2.py` → `ref_g2_output.txt`)

**4.1 Numerics.** 45 digits throughout. $\overline f$ is built from its Appell series $4\overline PV$, not from class numbers.

| check | result |
|---|---|
| Gauss–Kronecker, $n\le1600$ | exact |
| Bringmann–Lovejoy identity, to $q^{1600}$ | exact |
| (Z2): $(\hat h_0,\hat h_1)(-1/\tau)=e(\frac18)\tau^{3/2}2^{-1/2}\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)(\hat h_0,\hat h_1)(\tau)$, and $\hat h_1(\tau+1)=-i\hat h_1$ | $2\cdot10^{-47}$ and $9\cdot10^{-49}$. This is the dual Weil representation of $L(1)$, which is the right law for the plus-space Zagier series |
| Lemma 3, $\widehat{\mathcal H}|W_4=-\widehat{\mathcal H}-\theta^3/24$, checked directly at 5 points | $2\cdot10^{-47}$. Control: dropping the $-\frac1{24}\theta^3$ leaves a residual of $0.05$ |
| BL/ABL integral for $N_H$, by quadrature | matches the closed form $\frac1{2\pi\sqrt y}+\frac1{\sqrt\pi}\sum_{n\ge1}(-1)^nn\Gamma(-\frac12,4\pi n^2y)q^{-n^2}$ |
| $N_H(\tau)=4\cdot(\text{nonholomorphic part of }\widehat{\mathcal H})(\tau+\frac12)$ | $9\cdot10^{-50}$. I also derived this termwise by hand, so $\widehat{\overline f}=\Phi(\cdot+\frac12)$ is an identity, not only a numerical fact |
| $\widehat{\overline f}(U\tau)=e(\frac18)(2\tau+1)^{3/2}\widehat{\overline f}(\tau)$ | $2\cdot10^{-46}$ |
| $\overline P(U\tau)=e(\frac18)(2\tau+1)^{-1/2}\overline P(\tau)$ | $1\cdot10^{-46}$ |
| control: holomorphic $\overline f$ alone | fails by $2$ |

**4.2 The derivation.** I checked each step by hand:
- $\widehat{\mathcal H}(-\frac1{4\tau})=\sqrt2e(\frac18)\tau^{3/2}\hat h_0$;
- $(-2i\tau)^{3/2}=2^{3/2}e^{-3\pi i/4}\tau^{3/2}$, with a valid branch;
- $\hat h_0=2\widehat{\mathcal H}+\frac1{12}\theta^3$, where the even-$f$ nonholomorphic terms are exactly doubled;
- $AUA^{-1}=\left(\begin{smallmatrix}2&-1/2\\2&0\end{smallmatrix}\right)$, i.e. $w\mapsto1-\frac1{4w}$;
- $(-i(2\tau+1))^{3/2}=e^{-3\pi i/4}(2\tau+1)^{3/2}$, with a valid branch;
- $\Gamma_0(2)/\pm I=\langle T,U\rangle$, since $U=ET$ with $E=\left(\begin{smallmatrix}1&-1\\2&-1\end{smallmatrix}\right)$ elliptic;
- weight-2 slash is an action.

All correct.

**4.3 The citation for (Z2).** The vector-valued law is stated correctly. The references cited (Eichler–Zagier on $E^*_{2,1}$ with the theta decomposition; Bruinier–Funke; Funke) do contain it. Kohnen's plus-space characterization (Math. Ann. 248 (1980), the $W_4U_4$ eigen-relation) is an equivalent and perhaps more direct citation: as GAPS remarks, Lemma 3 is equivalent to $\widehat{\mathcal H}|U_4|W_4=-2\widehat{\mathcal H}$. I am quoting that eigenvalue's normalization from memory.

## 5. Identification

**5.1 Theorem 2 (§3.1).** Correct.
- Cusp $0$ of $\Gamma_0(2)$ is irregular, so it carries no constant term.
- At $\infty$ the holomorphic constant terms are $1-1-0$. The $n=0$ mode of $P$ at a different cusp is $c(s)y^{1-s-k/2}$, and this identity continues analytically to $s=\frac34$.
- The Bruinier–Funke boundary terms are handled correctly. The shadow is non-cuspidal, but in weight $\frac12$ its Petersson norm converges, and the terms involving $F^-$ are $O(Y^{-1/2})$.
- **The constant 2.** I re-derived it: $(-1)\cdot(-1)\cdot\frac n{|\tilde m|}$ times Zuckerman's $I_{1/2}$ series, with $|\tilde m|=\frac18$ and $E|_2\sigma_0=-E$. This gives $8\cdot\frac14\sum S_n\sinh$.

**5.2 Theorem 3 (§3.2).**

*The constant −1.* I re-derived it: $2\pi e^{-3\pi i/4}\cdot\frac{e^{-\pi i/4}}{\sqrt2}\cdot\frac{\sqrt c}{\sqrt2\pi D^{1/4}}\cdot D^{1/4}=-1$ per term.

*ABL (4.7).* $\overline h|W_{16}=\sqrt8\,\overline g$ holds to relative error $2\cdot10^{-45}$.

*Lemma 4,* $\widehat{\overline f}|W_{16}=16\sqrt2\,\widehat{M2}_H$. For $\widehat{M2}_H$ I used the projection of $\widehat{\mathcal H}$ onto exponents $\equiv-1\pmod8$, which is the odd-$f$ nonholomorphic terms. Its shadow is $-\frac1{8\pi}\sum q^{(2n+1)^2}$, as GAPS uses. Results:
- the identity holds to relative error $3\cdot10^{-45}$ at 4 points; the control $\lambda=-16\sqrt2$ gives relative error 2;
- $\widehat{M2}_H$ has the theta-cube multiplier on $\Gamma_0(16)$ (error $2\cdot10^{-29}$), and $\widehat{M2}_H(\tau+\frac18)=e(-\frac18)\widehat{M2}_H(\tau)$ (`ref_lemma4_sign.py`). This is the input Lemma 4 takes from ABL.

*Minor error 1: the sign of $\lambda$ is fixed only numerically.* It can be derived. For $F|_kW_N:=(-i\sqrt N\tau)^{-k}F(-1/N\tau)$, a direct computation gives
$$\xi_k(F|_kW_N)=-(\xi_kF)|_{2-k}W_N .$$
Two further facts:
- $\xi\widehat{\overline f}=\frac1\pi\theta(\tau+\frac12)$;
- $\theta(\tau+\frac12)|_{1/2}W_{16}=+2\sqrt2\sum q^{(2n+1)^2}$, by Poisson summation (checked to $2\cdot10^{-31}$).

Hence $\xi(\widehat{\overline f}|W_{16})=-\frac{2\sqrt2}\pi\sum q^{(2n+1)^2}=\lambda\cdot(-\frac1{8\pi})\sum q^{(2n+1)^2}$, which gives $\lambda=+16\sqrt2$. Insert this sentence in place of "the numerics fix the sign".

*Minor error 2: the coset-bijection sentence is garbled.* "Bottom rows $(c',d)$ of $\Gamma_0(2)$ with $2\mid c'$ correspond bijectively to bottom rows $(8c',d)$ of $\Gamma_0(16)$" does not read correctly. The correct statement is this. $W_{16}^{-1}\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)W_{16}=\left(\begin{smallmatrix}d&-c/16\\-16b&a\end{smallmatrix}\right)$, so the bottom rows of $G'$ are exactly $\{(16b',a):a\text{ odd},\ (16b',a)=1\}$. These are the bottom rows of $\Gamma_0(16)$, so $\Gamma_0(16)_\infty\backslash\Gamma_0(16)\to G'_\infty\backslash G'$ is a bijection and $P|W_{16}$ is $\sqrt8$ times the $\Gamma_0(16)$ Poincaré series. The conclusion stands.

*Cusp classes.* The ramification indices $e=w_{\Gamma_0(16)}(W c)/w_{\Gamma_0(2)}(Wc)$ are:
- $0\mapsto1$, $\frac12\mapsto1$, $\frac14\mapsto1$, $\frac34\mapsto1$, $\frac18\mapsto4$, summing to $8$;
- $\infty\mapsto8$.

This confirms GAPS's "1, 1, 1, 1, 4" and the two classes. The paragraph is commentary: the proof goes through $F=0$, $W_{16}$ and Lemma 4.

## 6. Overall

**Verdict.** Theorems 2 and 3 are now proved, modulo cited theorems. G1 and G2 are closed. The residual-spectrum, continuation and identification steps are all sound, and every load-bearing identity that I recomputed independently holds.

**Remaining minor items.** None is a mathematical gap.
1. **Citation status for Theorem 2's G1.** AA Cor. 5.2 is an arXiv preprint whose Thm 5.1 proof is sketched, following Hejhal App. E. Add the dual-lattice remark (§2.3(a)). If "published" is required, also cite Hejhal App. E directly. Theorem 3 has the published route through Ahlgren–Andersen Prop. 7.
2. **RESULTS Lemma 4 is still verified numerically only.** This is the multiplier identity $\omega_{h,k}^2/\omega_{2h,k}=\bar\varepsilon_k(\frac hk)e(\overline{16}\,\bar h/k)$. It is load-bearing for Theorem 2: it turns the Poincaré-series Kloosterman sums into $\sqrt kS_n(k)$, which is what Lemma 1 and Cor. 5.2 control. It is a classical Gauss-sum or eta-multiplier computation (Rademacher/Knopp's Jacobi-symbol formula), and GAPS §4 lists it as cited. GAPS's "vector-valued bypass" is only sketched, and it would also need the explicit isomorphism $V\cong{\rm Ind}(\nu)$, which is a finite but unwritten check.
3. **The Bessel (boxed) forms.** For Theorem 3, GAPS's "RESULTS Lemma 5 is no longer needed" holds only for the sinh form. The boxed $(I_{1/2}-I_{3/2})$ form still needs the $p_{\rm do}$ formula. That formula follows in three lines from GAPS's own coefficient formula at $k=-\frac12$, $\tilde m=-1$, with $K=\frac{1-i}2\sqrt cS_D(c)$, applied to $\eta(8\tau)/\eta(16\tau)^2\propto\overline P|W_{16}$, whose only pole is at $\infty$. The result is $\sqrt2\pi D^{-3/4}\sum S_D(c)c^{-1/2}I_{3/2}(4\pi\sqrt D/c)$, which is exactly RESULTS Lemma 5 divided by $D$. It should be written out.
4. **Small errors in the write-up.**
   - the sign of $\lambda$ in Lemma 4 (derivation above);
   - "$k\equiv\frac32$" (§1.3);
   - the coset sentence (§5.2).

## Files

| file | content |
|---|---|
| `ref_weil.py`, `ref_weil_output.txt` | Shintani's formula validated against the theta transformation; AA Kloosterman sums; AAW Thm 2.1 per component; Lemmas 1–2; Weil-bound check |
| `ref_gamma16.py`, `ref_gamma16_output.txt` | multiplier of $\overline g$ on $\Gamma_0(16)$; $S(1,-D,c,\chi)=\frac{1+i}2\sqrt cS_D(c)$ |
| `ref_g2.py`, `ref_g2_output.txt` | Gauss–Kronecker; BL identity; (Z2); Lemma 3; $N_H$ (quadrature and closed form); $\widehat{\overline f}=\Phi(\cdot+\frac12)$; the $U$-law for $\widehat{\overline f}$ and $\overline P$; ABL (4.7); Lemma 4; Lemma 5 inputs |
| `ref_lemma4_sign.py`, `ref_lemma4_sign_output.txt` | $\theta(\cdot+\frac12)|W_{16}$ (sign of $\lambda$); the $\Gamma_0(16)$ multiplier of $\widehat{M2}_H$ and its $\tau\mapsto\tau+\frac18$ law |
| `papers/circle/aaw_2309.08528/` | AAW (arXiv:2309.08528), PDF and text |
