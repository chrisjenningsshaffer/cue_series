# Referee report: overpartition $M_2$-rank modulo $c$ (`m2_rank.md`, `m2_rank_gaps.md`)

*Note (on committing): the referee's own scripts, outputs and downloaded papers are not in the repository; only the reports are.*

Referee run of 2026-12-19. All code in this folder is independent of the author's scripts: none of them is imported. I read `fast.py`, `circle.py` and `data.py` only to compare conventions. Every script writes a matching output file (§8). Run them from this folder with `../../../../.venv/bin/python <script>`.

## Verdict table

| # | Item | Verdict |
|---|---|---|
| 1a | Prop. 1.1 (period-integral form of $E_{\rm nh}$) | **Correct.** The identity-theorem proof is sound. My own check matches to $1.5\cdot10^{-24}$ in 100 cases, including even denominators. |
| 1b | Prop. 1.2 ($J\ll k^{1/2}$), Lemma 1.3, Lemma 5 | **Correct.** The proof is complete. Measured $\lvert E\rvert\lvert z\rvert^{1/2}\le 2.2$ on all Farey arcs up to $N=60$ (5 values of $\beta$), stable in $N$. |
| 1c | Theorem 3 ($O(n^{1/4})$), now unconditional | **Valid.** The completion step is cited, not written out, which is standard. The error term is weaker than what Ciolan's $O(n^\varepsilon)$ plus Prop. 1(iii) would give (§7). |
| 1d | Theorem 2 (principal parts) | **Correct.** It agrees with my own series expansion on 35 504 odd-$k$ cusps ($k\le40$, 112 values of $\beta$, $c\le29$), to $3\cdot10^{-30}$. Even $k$ carry no principal part. |
| 1e | Corollary 5 (leading terms, sign patterns) | **Correct.** Ratios tend to 1 up to $n=2000$ for $c=3,\dots,15$. |
| 2a | $\rho_V$: one harmonic Maass form, monomial, unitary, relations | **Correct.** I determined $\rho_V(S),\rho_V(T)$ purely numerically for $c=3,\dots,15$. They are monomial with entries of modulus 1, satisfy $S^2=(ST)^3=-iI$ and $S^8=I$, and act transitively (so $\rho_V$ is induced). |
| 2b | Level $16c^2$ | **True, and provable.** The shadow map $V\to\{\text{unary thetas of }L(4c^2)\}$ is injective (exact rank computation mod $p$, $c\le15$; a general-$c$ argument is in §2). So $\rho_V$ embeds in the Weil representation $\rho_{L(4c^2)}$, which has level $16c^2$ (Shimura 1973, Prop. 2.1). Numerically: trivial on $\Gamma(16c^2)$, not on $\Gamma(8c^2)$. |
| 2c | Kloosterman sums of Thm 4 = Kloosterman sums of $\rho_V$ | **Correct.** My transformation constants match $\rho_V(\tilde\gamma_h)^{-1}$ entries (from $S,T$ words) at 5 080 cusps, $c=3,\dots,15$, to $\le1.4\cdot10^{-21}$, with no slot mismatches. One cosmetic point: (3.1) is $-i\,\overline{S^{\rm AA}_{s,\alpha_0}(\lvert\lambda\rvert/2,-n,k)}$, not literally AA's sum. |
| 3 | AA Thm 5.1 / Hejhal–Fay / Bruinier–Funke for non-Weil $\rho_V$ | **Valid proof, with fixable write-up gaps.** $B\le1$ does give $x^{1/3+\varepsilon}$. The $\lambda=3/16$ term vanishes because the indices have opposite signs. No input is Weil-specific. Better still, the citation can be made literal: $\rho_V\hookrightarrow\rho_{L(4c^2)}$ (item 2b), and Sun (arXiv:2406.06294, §6) has already proved the same Goldfeld–Sarnak extension for a non-Weil unitary multiplier. |
| 4 | Lemma 3.6 (no theta correction) | **Correct.** The Serre–Stark argument is sound given the level, which item 2b now proves. My exhaustive check (odd $c\le61$, $a=4..8$, 3 940 triples) finds 0 solutions. |
| 5 | Theorem 4 numerically | **Supported.** For $c=3,\dots,15$, all $a$, $1\le n\le300$, the error decreases steadily in $K$. At $K=400$ the largest errors are $0.06$ ($c=3$) to $0.51$ ($c=11$, $n=47$; it falls to $0.265$ at $K=1000$). For $n\in\{500,1000,1500,2000\}$ (values up to $10^{61}$) they are $\le0.24$. Convergence is slow, as the author warns. |
| 6 | Literature / novelty | No asymptotic with secondary terms, and no exact formula, for the overpartition $M_2$-rank found up to Dec 2026. No exact formula for the overpartition Dyson rank either. Theorem 3 itself is close to derivable from Ciolan; **Theorem 4 appears new.** |

**Overall verdict.** The mathematics is right.
- Theorem 2, Lemma 5, Theorem 3 and Corollary 5 are proved.
- Theorem 4 (the exact formula for every odd $c\ge3$) is proved modulo presentation. The one step labelled [C\*] is legitimate. It can be upgraded to a literal citation of Andersen–Anderson Thm 5.1 for the lattice $L(4c^2)$, via the shadow embedding $\rho_V\hookrightarrow\rho_{L(4c^2)}$ that I verify in §2. Sun 2024 is a published precedent for the same move.
- I found **no mathematical error** that affects a stated theorem. The required changes are presentational and bibliographic (§9), plus one false side remark about even $c$.

---

## 1. Lemma 5, Propositions 1.1–1.2, Theorems 2 and 3, Corollary 5

**My derivation of the transformation.** I derived the cusp transformation independently (`ref_lib.transform_data`).
- Write $\widehat G=G-G_R=i\,e(-\beta/2)q^{-1/4}\tilde\mu(\beta,-\tau;2\tau)$ and $w=CT+D$. Then $e^{-\pi iT/4}e^{\pi iC(u-v)^2/w}=e^{\pi i[D/(4C)+b_0+Cb_0^2/w]}$ with $b_0=\beta-D/(2C)$, so the $z$-dependence cancels exactly. With $1/w=A-CT'$ and Zwegers Thm 1.11(1),(2):
$$\widehat G(\tau)=\mathrm{Pref}\cdot w^{-1/2}X^{-\alpha_0^2/2}\tilde\mu(u_0,v_0;T').$$
- This agrees with Lemma 3. Note that the sign is $G=\widehat G+G_R$, not $G=\widehat G-G_R$.
- `ref_transform.py`: 232 random (β, cusp, z) cases, max error $1.4\cdot10^{-29}$; general $\gamma$, $5\cdot10^{-31}$.
- The Dedekind-sum eta multiplier is checked against direct $\eta$ evaluation, and Prop. 1(ii) to $5\cdot10^{-31}$.

**Prop. 1.1.** I checked the proof line by line.
- Step 1 extends Thm 1.16(1) to arbitrary real $a$. It is right: the termwise integral $\int_{-\bar\tau}^{i\infty}e^{\pi i(\nu+a)^2w}(-i(w+\tau))^{-1/2}dw$ reproduces exactly the non-holomorphic summand for each $\nu$ with $\nu+a\neq0$, and the holomorphic leftovers are the $\operatorname{sgn}\nu-\operatorname{sgn}(\nu+a)$ terms.
- The change of variables $w'=\gamma^*w$ is right: the weights $-2+\tfrac32+\tfrac12=0$ cancel.
- The $\partial_{\bar T}$ / totally-real argument is sound: $F(T,-\bar T)=0$ on $\mathbb H$ forces $F\equiv0$ on $\mathbb H^2$.
- Numerically (`ref_lemma5.py` (A)), $E_{\rm nh}$ computed as $G$ minus the transformed holomorphic part minus $\tfrac12$ equals $\tfrac i2J$ to $1.45\cdot10^{-24}$. This covers 100 cases: $\beta\in\{\frac13,\frac25,\frac17,\frac14,\frac38\}$, 10 cusps with $k\le9$, two $z$ each. I computed $J$ myself, by quadrature with a Poisson-summed $g$ near the cusp.

**Prop. 1.2.** The proof is complete.
- The three ranges are right: $t\ge1$, $k^{-2}\le t\le1$ using $\sup y^{3/4}\lvert g\rvert<\infty$, and $t\le k^{-2}$ via $\sigma$ with $\operatorname{Im}\sigma w=1/(k^2t)\ge1$.
- So is the substitution $t=u/k^2$, which gives exactly $k^{1/2}$.
- Cuspidality of $g$ at every cusp holds because every $g_{a,b}$ has zero constant term.
- Numerically ((B), $N=60$): $\max\lvert J\rvert/k^{1/2}=2.26$ for $\beta=\tfrac13$ and $3.05$ for $\tfrac25$. There is no growth across the dyadic $k$-ranges: 2.19, 2.26, 2.10, 1.61 and 3.05, 2.72, 1.92, 1.68. Also $\max\lvert J\rvert\lvert z\rvert^{1/2}\le1.47$.

**Lemma 1.3 and Lemma 5.**
- $\operatorname{Re}(1/z)\ge k/2$ is correct, and I checked Bringmann–Mahlburg (3.3) on p. 1160. It gives $\operatorname{Im}T'\ge\frac14$ (odd $k$) or $\ge1$ (even $k$).
- I checked Lemma 5 **directly**: $E=G-(\text{principal part})$ on every Farey arc of order $N$, three points per arc. Here $G=\widehat G+G_R$ is evaluated by the verified transformation with adaptive precision; for $N\le20$ it is also cross-checked against the $q$-series to $5\cdot10^{-25}$. The principal part comes from my own series expansion.

| β | N=10 | N=20 | N=40 | N=60 |
|---|---|---|---|---|
| 1/3 | 0.76 | 1.04 | 1.03 | 1.02 |
| 2/5 | 0.73 | 0.97 | 1.03 | 1.00 |
| 1/7 | 0.74 | 1.24 | 1.18 | 1.18 |
| 3/13 | 0.98 | 1.46 | 2.14 | 2.17 |
| 1/4 | 0.79 | 0.93 | 0.98 | 0.99 |

(entries: $\max\lvert E\rvert\lvert z\rvert^{1/2}$, stable in $N$, as Lemma 5 asserts.)

**Theorem 3.**
- With Lemma 5 the remainder bound $\sum_k\sum_h\int\lvert E\rvert\ll\sqrt N$ is right; I rechecked $\int\lvert z\rvert^{-1/2}d\phi\le4/(k\sqrt N)$.
- The completion to full Ford circles is cited (Bringmann 2009, pp. 3494–3497), which is standard.
- I verified the Bessel normalization $(2\pi/k)(m/n)^{1/4}I_{1/2}(4\pi\sqrt{mn}/k)=\sqrt2\sinh(\cdot)/\sqrt{kn}$ algebraically. It is also confirmed by item 5: the formula reproduces exact data.
- **Theorem 3 holds unconditionally.**

**Theorem 2** (`ref_principal.py`).
- (a) My series expansion of $\mathrm{Pref}\,X^{-\alpha_0^2/2}[\mu+\tfrac i2R_{\rm hol}]$ agrees with direct evaluation to $O(\lvert X\rvert^2)$ on 406 cusps.
- (b) I re-implemented the closed form of Theorem 2 from the text of RESULTS.md (not from `fast.py`). It agrees with my expansion on **35 504 odd-$k$ cusps**: $k\le40$, all $h$, 112 values of $\beta$ with denominators $3,\dots,29$.
  - There are 0 exponent-set mismatches, and the max coefficient difference is $3.1\cdot10^{-30}$.
  - This includes 3 722 cusps with more than one exponent ($c\ge13$), so the $ja_k$ and $j(1-a_k)$ rows of the table are confirmed.
- (c) Even $k$: no principal part at any cusp.

**Corollary 5** (`ref_cor5.py`, exact data $n\le2000$).
- The $k=1$ term $\operatorname{sgn}(\tfrac12-\beta)\frac{i}{2\sqrt n}\sinh(\pi\lvert1-2\beta\rvert\sqrt n)$ is confirmed from my principal parts.
- Odd $c\ge5$: $\max_a\lvert\text{ratio}-1\rvert$ at $n=2000$ is $9\cdot10^{-24}$ ($c=5$), $4\cdot10^{-17}$ (7), $3\cdot10^{-13}$ (9), $1\cdot10^{-10}$ (11), $7\cdot10^{-9}$ (13), $1.4\cdot10^{-7}$ (15).
- $c=3$, $\kappa_n\in\{\frac13,\frac56\}$: ratio $0.99964$ at $n=100$, then $1\pm5\cdot10^{-7}$ at $n=400..402$, then 1 to 10 digits at $n\ge1000$.
- Sign chains: the last failure up to $n=2000$ is at $n=c-3$ for $c=5,\dots,15$. There is none for $c=3$.

## 2. The representation $\rho_V$

`ref_rhoV.py c K`, for $c=3,5,7,9,11,13,15$. The slot functions $E,O,O'$ are as in GAPS 3.1, with $\tilde\mu$ from my own implementation.

**Construction, monomiality, unitarity, relations.**
- I did **not** use Zwegers' transformation algebra here. Instead I evaluated all slot functions at three points and found, for each slot $s$, the unique slot $t$ with $f_s(-1/\tau)/(\sqrt\tau f_t(\tau))$ constant (to $\le5\cdot10^{-24}$), and likewise for $\tau+1$.
- Results, for every $c$:
  - both matrices are permutations times unimodular scalars ($\lvert\lvert v\rvert-1\rvert\le2\cdot10^{-24}$);
  - $\rho(S)^2=(\rho(S)\rho(T))^3=-iI$ and $\rho(S)^8=I$;
  - the order of $\rho(T)$ is exactly $16c^2$;
  - the action on slots is transitive, so $\rho_V$ is induced from a character;
  - $\dim V=12,36,72,108,180,252,288$.
- Lemma 3.1(1) ($\widehat G_\beta=-i\,e(\beta/2)E_{(0,j)}$) holds; it enters the check in (d) below.

**Level: a proof.** This is new relative to GAPS.
1. $\xi_{1/2}$ of a slot function is a constant times a unary theta series in the basis $\theta_h=\sum_{r\equiv h\,(8c^2)}r\,q^{r^2/16c^2}$, $h\in\mathbb Z/8c^2$. These are exactly AA's $\theta_{N,a}$ with $N=4c^2$. Explicitly:
   - $E_{(x,y)}$: support $r\equiv4x\ (4c)$, coefficient $r\,e(r(2y+c)/8c^2)$;
   - $O_{(x,y)}$: support $r\equiv2x+c\ (2c)$, coefficient $r\,e(ry/2c^2)$;
   - $O'$: the $O$ coefficient times $e(r^2/16c^2)$.

   I checked these numerically: $\xi f_s/\Theta_s$ is constant to $10^{-14}$, limited by finite differences.
2. The $\dim V\times(4c^2-1)$ shadow matrix (after $\theta_{-h}=-\theta_h$) has full rank $\dim V$. I computed this **exactly modulo a prime** $p\equiv1\ (16c^2)$ with $\zeta_{16c^2}\mapsto$ an element of order $16c^2$. Rank over $\mathbb F_p$ is at most rank over $\mathbb Q(\zeta)$, so the shadow map is injective. This is done for $c\le15$.
   - A general-$c$ argument: $E$-supports ($4\mid r$) and $O$-supports ($r$ odd) are disjoint, and supports for distinct $\pm x$ are disjoint.
   - Within one $x\neq0$, the $E$ or $O$ rows are distinct characters $m\mapsto e(my/c)$.
   - The $O'$ rows carry the extra factor $\varphi(m)=e(r_0m/4c+m^2/4)$, with $\varphi(m+c)=\kappa(-1)^m\varphi(m)$, $\kappa=\pm1$. Since $c$ is odd, $m$ and $m+c$ have opposite parity, which forces any dependence to vanish.
   - $x=0$ is similar, with sines.
3. Hence (unitarity) $\rho_V\cong$ a subrepresentation of $\overline{\rho_\Theta}=\rho_{L(4c^2)}$, AA's lattice $\mathbb Z$ with $\langle x,y\rangle=-8c^2xy$. On $\Gamma(16c^2)$ the $\theta_h$ transform by $(c/d)(c\tau+d)^{3/2}$. This is Shimura 1973, Prop. 2.1, with $A=N=8c^2$: the factor is $e(ab\,h^2/16c^2)\,(8c^2/d)(2c/d)\varepsilon_d^{-1}=(c/d)$.
4. So $\rho_V(\gamma,(c/d)\sqrt{c\tau+d})=I$ on $\Gamma(16c^2)$, and the level is exactly $16c^2$ because $\rho(T)$ has that order. **Lemma 3.1(4) is true and now proved, for $c\le15$ rigorously and in general by the argument in step 2.**

Numerically: $\rho_V(\tilde\gamma)=(c/d)I$ for 12 of 12 random $\gamma\in\Gamma(16c^2)$, but only 3–8 of 12 random $\gamma\in\Gamma(8c^2)$, for every $c$.

**Kloosterman sums.**
- I computed $\rho_V(\tilde\gamma_h)$ for $\gamma_h=(2A,B;k,-h)$ from $S,T$ words, tracking the metaplectic sign numerically. Row $\alpha_0$ of the inverse always points to the slot predicted by the circle method: $O_{(ca_u,cb_u)}$, up to the $(x,y)\sim(-x,-y)$ normalization.
- $-i\,e(\beta/2)[\rho_V(\tilde\gamma_h)^{-1}]_{\alpha_0t}$ equals my $\mathrm{Pref}$ at 38 + 548 + 822 + 822 + 950 + 1140 + 760 cusps (odd $k\le9,25,25,25,21,21,21$ for $c=3,\dots,15$), to $\le1.4\cdot10^{-21}$.
- A direct functional check, $E_{\alpha_0}(\tau)=(k\tau-h)^{-1/2}[\rho^{-1}]_{\alpha_0t}f_t(\gamma_h\tau)$, holds to $10^{-22}$.
- So the termwise identity behind (3.1) holds, and $A_{k,\lambda}$ is a Kloosterman sum of $\rho_V$.
- Precisely: GAPS (3.1) uses $\overline{\rho_{s\alpha}}$ with phase $e^{-\pi i/4}$, and $\overline{(3.1)}=i\,S^{\rm AA}_{s,\alpha_0}(\lvert\lambda\rvert/2,\,-n,\,k)$ for $(\rho_V,k=\tfrac12)$. First index positive, second negative: exactly the setting of AA's Lemma 5.5.
- The slot basis is not a $\rho(T)$-eigenbasis. As the author says, a fixed unitary change within each $T$-orbit fixes this. It is a presentational point.

## 3. The main risk: AA Theorem 5.1 for $\rho_V$

I read AA §5 (pp. 24–29 of arXiv:2509.02777) line by line.

- **Trivial bound $B\le1$.**
  - In the proof of Thm 5.1, $B$ enters only through the Perron abscissa $a=B+\varepsilon$ (where $\sum S(c)/c^{1+s}$ converges absolutely) and the Phragmén–Lindelöf interpolation $\lvert t\rvert^{1/2-\sigma/2B}$ between $\operatorname{Re}s=\varepsilon$ (Prop. 5.7) and $\operatorname{Re}s=B+\varepsilon$.
  - The error is $O(x^{B+\varepsilon}/T+T^{1/2}x^\varepsilon)$, and $T=x^{2B/3}$ gives $x^{B/3+\varepsilon}$.
  - Any upper bound $B'\ge B$ may be used in place of $B$. With $\lvert S\rvert\le\varphi(c)$ (unitarity), $B'=1$ gives $x^{1/3+\varepsilon}<x^{1/2}$.
  - **Yes, sufficient.** This is also Goldfeld–Sarnak's original exponent, and the one Sun obtains for his non-Weil multiplier (arXiv:2406.06294, Thm 6.1).
- **The $\lambda=3/16$ term.**
  - $a_j$ in (5.9) is $\propto\sum_\ell c_{\alpha\ell}(\tilde m)c_{\beta\ell}(\tilde n)$ over the $\lambda_j$-eigenspace.
  - For weight $\tfrac12$ that eigenspace is $\{y^{1/4}F:F\in M_{1/2}(\rho)\}$. This includes the non-cuspidal (residual) holomorphic forms, which AA's remark ("present iff a holomorphic **cusp** form exists") glosses over.
  - Every such $F$ has vanishing negative-index coefficients. With $\tilde m>0>\tilde n$ (the conjugated form of (3.1)), $a_1=0$.
  - **Absent.** Exceptional eigenvalues in $(3/16,1/4)$ are finitely many and give $e_j<\tfrac12$.
- **Weil-specific inputs.**
  - Prop. 5.3 uses Hejhal Ch. 9, "Version C": an arbitrary finite-dimensional unitary multiplier system of real weight. AA's own vector-valued application already requires this generality.
  - Lemma 5.4 uses only unitarity (stated explicitly in the proof).
  - Lemma 5.5 is the Bruinier Thm 1.9 computation, which uses only the matrix entries.
  - Prop. 5.7 uses the Hislop–Sigal resolvent bound (abstract self-adjointness) and Stirling.
  - Perron's formula is generic.
  - Whalen-type bounds are not used; Whalen (arXiv:1406.0571, Thm 5) is in any case stated for arbitrary unitary $\rho$ on finite-volume Fuchsian groups.
  - The only Weil-specific inputs in AA are the Weil bound (AAW), which is needed only for $B=\tfrac12$ and not used here, and Corollary 5.2's fundamental-discriminant hypothesis, also not needed.
- **Literal citation.**
  - By §2, $\rho_V\hookrightarrow\rho_{L(4c^2)}$. Replace the intertwiner by an isometric one (polar decomposition). Each $\rho_V$-Kloosterman sum in a $T$-eigenbasis is then a fixed linear combination of AA sums $S^{L(4c^2)}_{\gamma,\delta}(\tilde m,\tilde n,k)$ with the same $(\tilde m,\tilde n)$.
  - AA Thm 5.1 then applies **verbatim**, with $L=L(4c^2)$: the family of lattices AA themselves use.
  - The same embedding makes the Poincaré-series inputs (§3.5: Bruinier LNM 1780 Thm 1.9, the $s\to\frac34$ limit, the Bruinier–Funke pairing) literal for a Weil representation. $W$-valued Poincaré series with $W=\Phi(V)$ stay $W$-valued, because $W$ is $\rho_L$-stable.

**Verdict on item 3: valid proof.** As written in GAPS it is a correct argument whose key citation is applied outside its literal hypotheses, with the justification "the proof uses only unitarity". That justification is accurate, I checked every step, and there is a published precedent (Sun 2024, §6 and Cor. 6.2, including the $x^{1/3+\varepsilon}$ error and the removal of the $x^{1/2}$ term by the sign of $\tilde m$). The embedding above removes the [C\*] entirely.

Two small inaccuracies in GAPS §3.4:
- AA's proof of Thm 5.1 needs the **first** index positive (Lemma 5.4 needs $P_{\alpha,m}\in L^2$). GAPS states the case as "$\tilde m<0<\tilde n$". That is fine after the conjugation in §2, but it should be said.
- The suggested literal route via "the torsion module of the index-$\left(\begin{smallmatrix}-1&1\\1&-1\end{smallmatrix}\right)$ Jacobi form and Nikulin" is unnecessary. The rank-one lattice $L(4c^2)$ suffices.

## 4. Lemma 3.6 (no theta correction)

- **Step 1.** The $S$-image of $\alpha_0=E_{(0,j)}$ is the single slot $O_{(j,0)}\sim O_{(c-j,0)}$ (`ref_rhoV.py` (e), every $j$, $c\le15$).
- **Step 2.** $\rho(T)^{2c}$ fixes $s_*$, and the measured scalar gives exponents in $-(c-2j)^2/16c^2+\frac1{2c}\mathbb Z$ (difference an integer to $10^{-25}$ for all $j$, $c\le15$).
- **Step 3.** I checked the $\Gamma(L)\to\Gamma_1(L^2)$ step: $(a,Lb;c/L,d)\in\Gamma(L)$, and the multiplier ratio $(L/d)=(16c^2/d)=1$. Serre–Stark Theorem A gives $t\mid L^2/4$. Sun uses the same pattern (2406.06294, Lemma 3.4 in his talk).
- **Step 4.** The arithmetic is correct: $tn^2\equiv7\ (8)$ forces $t\equiv7\ (8)$; $t\mid c^4$ is odd; every prime $p\mid t$ would divide $j$. So $t=1$, which is a contradiction.
- `ref_theta.py`: an exhaustive search over odd $c\le61$, $\gcd(j,c)=1$, $a=4..8$, all $t\mid L^2/4$ and $n$ mod $2^{a-1}c$ finds **0 solutions in 3 940 triples**.
- The lemma depended on the level. With §2 it is now fully proved for $c\le15$, and in general given the injectivity argument of §2.

**Side remark in GAPS §3.8 is wrong as stated.** It says "the congruence has solutions for $c\equiv2\pmod4$". This is true for $c=6,10$ but **false for $c=14$**: 0 solutions for $j\in\{1,3,5,9,11,13\}$ and $a=4,6$. This uses the same odd-$c$ exponent class, which may not be the right class for even $c$. Even $c$ is outside the claims, so this is minor.

## 5. Theorem 4 numerically (my own implementation)

`ref_exact.py`. For every reduced $\beta=j/c'$ ($c'\mid c$, $j<c'/2$; 24 values of $\beta$), I computed the Theorem 4 series from **my own** principal parts (series algebra, not the Theorem 2 closed form), then $\overline N_2(a,c;n)$ by (3.1) of RESULTS.
- I used $g_{1-\beta}=-g_\beta$ for $n\ge1$. It follows from $G_{1-\beta}=1-G_\beta$, which I proved by $n\mapsto-n$.
- Exact data come from `ref_data.py`: my own brute force (equal to the generating function for $n\le12$), checked against Lovejoy–Osburn (1.5)–(1.6) for all $n\le2000$ and against the author's $\overline N_2(a,3;100)$.

Max over $a$ and $1\le n\le300$ of $\lvert S_K-\overline N_2(a,c;n)\rvert$ (exact $\overline p$):

| c | K=25 | 50 | 100 | 200 | 300 | 400 | Zuckerman $\overline p$, K=400, $n\in\{1,2,3,10,50,100,200,300\}$ |
|---|---|---|---|---|---|---|---|
| 3 | 0.386 | 0.264 | 0.190 | 0.120 | 0.075 | **0.060** | 0.040 |
| 5 | 0.716 | 0.612 | 0.368 | 0.250 | 0.190 | **0.149** | 0.050 |
| 7 | 0.874 | 0.726 | 0.419 | 0.302 | 0.238 | **0.182** | 0.089 |
| 9 | 1.08 | 0.732 | 0.556 | 0.363 | 0.318 | **0.264** | 0.079 |
| 11 | 1.33 | 0.928 | 0.750 | 0.647 | 0.558 | **0.508** | 0.258 |
| 13 | 1.09 | 0.961 | 0.544 | 0.474 | 0.350 | **0.326** | 0.089 |
| 15 | 1.11 | 0.756 | 0.682 | 0.546 | 0.444 | **0.414** | 0.069 |

- The error decreases with $K$ in every row.
- The per-$\beta$ errors $\lvert S_{400}(\beta;n)-g_\beta(n)\rvert$, $n\le300$, are $\le0.19$ for all 24 values of $\beta$.
- The largest $\overline N_2$ error ($c=11$: 0.508, attained at $n=47$) is an amplification by $\frac2c\sum_j\lvert\tan(\pi j/c)\rvert$ of per-$\beta$ errors of about 0.15. It is not a failure.
- **Large $n$** ($n=500,1000,1500,2000$, 90 digits, `ref_exact_output_K400_N1.txt`). At $K=400$:
  - max over $a$ and these $n$ of $\lvert S_K-\overline N_2\rvert$: 0.028 ($c=3$), 0.066 (5), 0.21 (7), 0.044 (9), 0.24 (11), 0.19 (13), 0.13 (15). The values have up to 61 digits.
  - per-$\beta$ errors are $\le0.10$.
  - at $n=1$ the errors are $\le0.10$ (from the same run).
  - *Note:* the "extra $n$" column of `ref_exact_output_K400_N300.txt` is **invalid** for $n\ge1500$. At 50 digits both the series and the Fourier inversion of the $10^{60}$-size exact data lose all accuracy.
- The worst case is $c=11$, $n=47$. Pushed to $K=1000$ (`ref_exact_output_K1000_N50_c11.txt`), its error falls monotonically: $0.874$ ($K=25$), $0.724$ (100), $0.508$ (400), $0.384$ (600), $0.309$ (800), $0.265$ (1000). Per-$\beta$ errors at $K=1000$ are $\le0.093$.

The numerics are consistent with convergence at a slow, $n$-dependent rate, which is exactly what the theorem asserts. They cannot by themselves distinguish "converges to the exact value" from "converges to the exact value $+\,o(1)$". The proof does that.

## 6. Other checks of GAPS/RESULTS text

- Prop. 1(ii) and the $G_R$ constant $\tfrac12$: confirmed.
- RESULTS §8 item 1 still reads "Lemma 5 is unproved" (annotated "Closed"). RESULTS §5 still says "Proof sketch" and "the open part is …". These are stale.
- GAPS §3.1: "dimension $\frac32\#\{\text{primitive pairs}\}$" is confirmed (12, 36, 72, 108, 180, 252, 288). "Induced from a character" is confirmed (transitive).
- GAPS §3.3: "Even $k$ … vanish" is consistent with §1(c): no principal parts at even $k$.

## 7. Literature and novelty (searched to Dec 2026)

Searches: web, and the arXiv API for abs:overpartition AND abs:rank (43 hits, newest 2610.03437).
- **$M_2$-rank of overpartitions.**
  - Zhang–Zhong 2206.02167 gives the leading term only (Ingham).
  - Lovejoy–Osburn 0908.0882, Williams 1708.02569 (vector-valued mock Eisenstein series, rank *differences*), Ji–Zhang–Zhao 1805.03780 (mod 6, 10) and Jennings-Shaffer–Swisher 1706.00521 (mock modularity) give generating-function identities, with no asymptotics.
  - Lovejoy–Osburn 2307.03418 and Allen–Osburn–Storzer 2511.16396 give rank deviations via Appell–Lerch sums, with no asymptotics.
  - **No secondary-term asymptotic, and no exact formula, found.**
- **Overpartition Dyson rank.** Ciolan 1904.07055 (asymptotic, $O(n^\varepsilon)$), Ciolan 2011.02984 (inequalities), 2206.12833 (log-subadditivity). **No exact (Rademacher-type) formula found.**
- **Nearest exact-formula works.** These concern other objects: Sun 2305.19651 and 2406.06294 (Dyson rank of partitions; the latter uses a non-Weil vector-valued unitary multiplier, the closest methodological precedent), Andersen–Anderson 2509.02777 (mock theta functions), and cubic overpartitions 2509.23151.
- **Novelty assessment.**
  - Theorem 4 (exact formula, every odd $c$) appears new.
  - Theorem 3's error $O(n^{1/4})$ is *weaker* than what Prop. 1(iii) plus Ciolan's theorem would give for odd $c$, as the author concedes. Its value is the explicit closed-form principal parts and Kloosterman sums.
  - The leading constants and sign patterns (Corollary 5) are new to my knowledge. Zhang–Zhong have only equidistribution.
  - Search absence is not proof of absence.

## 8. Files (all in `referee/`)

| script | output | content |
|---|---|---|
| `ref_lib.py` | – | Zwegers $\vartheta,\mu,R,\tilde\mu$; eta multiplier; $G_\beta$ $q$-series; my transformation (`transform_data`) and principal-part series algebra |
| `ref_data.py` | `ref_data_output.txt`, `ref_data.json` | brute force ($n\le12$); exact $\overline N_2(a,c;n)$, $c=3..15$ odd, $n\le2000$; Lovejoy–Osburn (1.5),(1.6) |
| `ref_transform.py` | `ref_transform_output.txt` | eta multiplier, Prop. 1(ii), transformation law at 232 cusps |
| `ref_principal.py` | `ref_principal_output.txt` | Theorem 2 vs my expansion (35 504 cusps), even $k$ |
| `ref_lemma5.py` | `ref_lemma5_output.txt` | Prop. 1.1 (100 cases), Lemma 5 directly on Farey arcs ($N\le60$), Prop. 1.2 ($J/k^{1/2}$) |
| `ref_cor5.py` | `ref_cor5_output.txt` | Corollary 5 and sign chains ($n\le2000$) |
| `ref_rhoV.py c K` | `ref_rhoV_output_c{3,…,15}.txt` | $\rho_V$ numerically; relations; transitivity; level; Kloosterman identification; Lemma 3.6 slot; shadow embedding (exact rank) |
| `ref_theta.py` | `ref_theta_output.txt` | Lemma 3.6 congruence, odd $c\le61$; even $c$ |
| `ref_exact.py K N [n…]` | `ref_exact_output_K400_N300.txt` (+ `.json`), `ref_exact_output_K400_N1.txt`, `ref_exact_output_K1000_N50_c11.txt` | Theorem 4 partial sums vs exact data |
| `refs/` | – | copies of AA 2509.02777, Zwegers' thesis, Bringmann 2009, Bringmann–Mahlburg, Bruinier–Funke, Shimura 1973, Whalen, Sun 2406.06294, Ahlgren–Andersen, Sun's 2026 slides (`refs/dl_sun/`) |

Not checked against the PDF, because it was not available locally: Serre–Stark (LNM 627), Fay 1977, Hejhal LNM 1001, Bruinier LNM 1780. For these I relied on their use in AA and Sun (Sun quotes Serre–Stark Thm A / Cor. 1 verbatim as his Thm 3.2).

## 9. Required changes

**Errors.** None affecting a stated theorem. One false side statement:
1. GAPS §3.8(1): "the theta-exclusion congruence has solutions for $c\equiv2\pmod4$" is false for $c=14$. Restrict it to "for $c=6,10$".

**Gaps in the write-up, which should be fixed before the result is called proved:**
2. GAPS §3.4: replace the [C\*] by the literal route. $\rho_V\hookrightarrow\rho_{L(4c^2)}$ through the injective shadow map, with the proof of §2 here (rank argument and Shimura Prop. 2.1). Then cite AA Thm 5.1 for $L(4c^2)$. Alternatively keep [C\*] but cite Sun 2406.06294 §6 (Thm 6.1, Cor. 6.2) as the precedent for a non-Weil unitary multiplier.
3. GAPS §3.3/(3.4): state that the sum in (3.1) is $-i\,\overline{S^{\rm AA}_{s,\alpha_0}(\lvert\lambda\rvert/2,-n,k)}$, so AA's hypothesis "first index $>0$" (Lemma 5.4) is met. Write out the change to a $\rho_V(T)$-eigenbasis.
4. GAPS Lemma 3.1(4): replace "[N] level" by the proof (§2). Lemma 3.6 then has no numerical input.
5. GAPS §3.4: AA's remark that the bottom eigenvalue occurs "iff a holomorphic cusp form exists" ignores residual forms. The author's argument covers them; say so explicitly instead of citing the remark.

**Minor issues:**
6. RESULTS §5 and §8 contain stale "unproved" / "proof sketch" language for Lemma 5 and Theorem 3.
7. RESULTS Lemma 3 should state the sign convention $\widehat G=G-G_R$ next to the formula. GAPS 3.1 has it; it is easy to get wrong.
8. Novelty paragraph: state plainly that Theorem 3's $O(n^{1/4})$ is weaker than what Ciolan plus Prop. 1(iii) gives for odd $c$. Present Theorem 4 as the main new result.
9. Add Sun 2406.06294 (method and Serre–Stark step) and Williams 1708.02569 (vector-valued structure for $M_2$-rank differences) to the literature table.
