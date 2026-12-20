# The overpartition $M_2$-rank modulo $c$: transformation at every cusp, asymptotic expansion, and a conjectural exact formula

**Status (2026-12-18; updated 2026-12-19, see `m2_rank_gaps.md`).**

- **Structure (proved).** For $d=2$ the generating function at a root of unity is a *single* Appell–Lerch sum. The theta quotient cancels exactly (Proposition 1). So $\mathcal O_2(\zeta;q)$ is a pure weight-$\tfrac12$ mock theta function, like Dyson's rank. It is not a mixed object, so the Bringmann–Mahlburg extension is not needed for $d=2$.
- **Transformation law at every cusp (proved, and checked numerically to $10^{-24}$).** The principal parts at every cusp have a closed form (Theorem 2).
  - Only odd denominators $k$ carry principal parts.
  - For $c\le 11$, each odd $k$ carries at most one exponential.
- **Asymptotic expansion.** All exponentially growing terms are explicit, with error $O(n^{1/4})$ (Theorem 3).
  - **Now unconditional (2026-12-19):** Lemma 5 is proved in `m2_rank_gaps.md` §1. The remainder is exactly a period integral of a weight-$\frac32$ unary theta function, bounded by $k^{1/2}$.
  - The improvement to $O(n^\varepsilon)$ is still open (`m2_rank_gaps.md` §2).
- **Exact formula.** Summing over *all* odd $k$ gives the exact coefficients (Conjecture 4).
  - **Proved (2026-12-19) for every $\beta$ with odd denominator, hence for $\overline N_2(a,c;n)$ for every odd $c\ge3$:** `m2_rank_gaps.md` §3, Theorem 4. The completed functions embed in a vector-valued harmonic Maass form for the Weil representation of $L(4c^2)$ (`m2_rank_gaps.md` Lemma 3.2), so Andersen–Anderson Thm 5.1 is cited literally (§3.4). Revised after the referee report `referee_m2_rank.md`.
  - Even denominators ($\beta=\frac14,\frac16,\dots$) remain conjectural.
  - At $K=300$ the partial sums are within $0.12$ of every $\overline N_2(a,c;n)$ for $c=3,5,7$ and $n\le1000$. This includes values near $10^{39}$.
  - At $K=2000$, $[q^n]G_\zeta$ is within $0.016$ in all 10 test cases.
  - A proof needs cancellation in sums of weight-$\tfrac12$ Kloosterman sums (Sun / Andersen–Anderson type). This is supplied in `m2_rank_gaps.md` §3.4–3.5.
- **Leading asymptotics and sign patterns (Corollary 5).**
  - For odd $c\ge5$: $\overline N_2(a,c;n)-\overline p(n)/c\sim \frac{2}{c}\tan\frac{\pi}{c}\cos\frac{2\pi a}{c}\,\frac{\sinh(\pi(1-2/c)\sqrt n)}{\sqrt n}$.
  - For $c=3$ there is a mod-3 dependent constant.
  - Both are confirmed against exact data to 10 digits.

Scripts are in `scripts/circle/overpartition_rank/` (§9). Run them with `.venv/bin/python <script>` from this directory.

---

## 1. Literature check (Step 0)

Searches: web ("M2-rank of overpartitions asymptotic", "exact formula ranks of overpartitions Rademacher Kloosterman", "M2-rank overpartitions inequality modulo 3"), the local survey, and the papers below. The PDFs and text extracts are in `lit/`.

| Work | What it does for these objects |
|---|---|
| Zhang–Zhong, arXiv:2206.02167 (2022) | Thm 1.1: for **odd** $c$, $\overline N_2(a,c,n)\sim\overline p(n)/c\sim e^{\pi\sqrt n}/(8cn)$, by **Ingham's Tauberian theorem**. Leading term only, no secondary terms. Concavity and log-concavity consequences. *Verified from the PDF.* |
| Ciolan, arXiv:1904.07055 (JMAA 2020) | Dyson rank of overpartitions ($d=1$): Bringmann-style circle method, Thm 1, $A(a/c;n)=\sum(\text{sinh terms})+O_c(n^\varepsilon)$ for $c>2$, with sums over **odd** $k$ only. *Verified from the PDF.* |
| Lovejoy–Osburn, arXiv:0908.0882 | $M_2$-rank differences for overpartitions for $\ell=3,5$ (Atkin–Swinnerton-Dyer method). Per Zhang (arXiv:1805.03780, search summary only), they imply $\overline N_2(0,3,n)\ge\overline N_2(1,3,n)$. |
| Bringmann–Lovejoy (IMRN 2007; arXiv:0712.0631) | $z=-1$: class numbers, exact (weight $3/2$). |
| Mao, "M2-rank of overpartitions and harmonic Maass forms" | Harmonic Maass form structure for the $M_2$-rank (the user's collection). Not re-read here, because JS–Swisher covers it. |
| Jennings-Shaffer–Swisher, arXiv:1706.00521 | All $d$: $\widetilde{\mathcal O}_d$ is a weight-$\tfrac12$ harmonic Maass form on a subgroup. No asymptotics. |
| Williams, arXiv:1708.02569 | Only the modulus-2 difference $\alpha_2(n)=\overline N_2(0,2,n)-\overline N_2(1,2,n)$, i.e. $z=-1$ (weight $\frac32$). Prop. 1: $1-\sum\lvert\alpha_2(n)\rvert q^n$ is the $e_0$-component of the vector-valued mock Eisenstein series for the dual Weil representation of the ternary form $2x^2-y^2+2z^2$. Consequences: class-number relations (Props. 2, 4, Cors. 3, 5). No asymptotics or exact formulas, and no roots of unity other than $-1$, which Theorem 3 excludes. *Checked from the arXiv PDF (added 2026-12-19).* |
| Sun, arXiv:2406.06294 | Exact formula for Dyson's rank of partitions at **prime** moduli $p\ge5$. Vector-valued multiplier $\mu_p$ on $\Gamma_0(p)$ (not a Weil representation). His own Goldfeld–Sarnak bound for it (§6, Thm 6.1, Cor. 6.2, error $x^{1/3+\varepsilon}$). Serre–Stark exclusion of theta corrections (Lemmas 4.12–4.13). It is the methodological precedent for `m2_rank_gaps.md` §3; it does not treat overpartitions. *Checked from the PDF (added 2026-12-19).* |

**Conclusions.**
- I found no circle-method expansion with secondary terms, and no exact formula, for the overpartition $M_2$-rank. Absence is [U]: the search cannot be exhaustive.
- I also found no exact formula for the overpartition Dyson rank ($d=1$).
- **Caveat (important for novelty).** Proposition 1(iii) shows that $\mathcal O_2$ at $c$-th roots of unity equals $\mathcal O_1$ at $2c$-th roots of unity plus a weight-$\tfrac12$ theta quotient. So an $O(n^\varepsilon)$ asymptotic expansion for the $M_2$-rank can also be **derived from Ciolan's Theorem 1** together with a routine circle method for that theta quotient. I did not carry out this matching.
  - In particular, for odd $c$ **Theorem 3's error $O(n^{1/4})$ is weaker than what Ciolan plus Prop. 1(iii) gives** ($O(n^\varepsilon)$). Theorem 3's own value lies in the closed-form principal parts and Kloosterman sums.
  - **The main new result is the exact formula, Theorem 4 of `m2_rank_gaps.md`** (Conjecture 4 below, proved for every odd $c\ge3$). No Rademacher-type exact formula is known for the overpartition $M_2$-rank or for the overpartition Dyson rank (literature check updated 2026-12-19, including the referee's search).
  - Also new: the explicit leading constants and sign patterns (Corollary 5).

---

## 2. Notation and objects

- $q=e(\tau)=e^{2\pi i\tau}$. $\overline N_2(m,n)$ is the number of overpartitions of $n$ with $M_2$-rank $m$, where the $M_2$-rank is $\lceil \ell/2\rceil-\#\pi+\#\pi_o-\chi(\pi)$. Here $\pi_o$ consists of the odd non-overlined parts, and $\chi=1$ iff the largest part is odd and non-overlined.
- $\overline N_2(a,c;n)=\sum_{m\equiv a\ (c)}\overline N_2(m,n)$.
- Generating function (Lovejoy; JS–Swisher (1.1) with $d=2$):
$$\mathcal O_2(z;q)=\frac{(-q)_\infty}{(q)_\infty}\Big(1+2\sum_{n\ge1}\frac{(1-z)(1-z^{-1})(-1)^nq^{n^2+2n}}{(1-zq^{2n})(1-z^{-1}q^{2n})}\Big).$$
  - `data.py` checks it against brute force over all overpartitions, for $n\le14$ (all OK).
  - The sign $+\#\pi_o$ is the right one; with the opposite sign the brute force does not match.
- $P(\tau)=(-q)_\infty/(q)_\infty=\eta(2\tau)/\eta(\tau)^2=1/\theta_4(\tau)$, where $\theta_4=\sum(-1)^nq^{n^2}$.
- For $\beta\in\mathbb Q\cap(0,1)$, $\beta\ne\tfrac12$, put $\zeta=e(\beta)$ and
$$G_\zeta(\tau)=P(\tau)\sum_{n\in\mathbb Z}\frac{(-1)^nq^{n^2}}{1-\zeta q^{2n}}=\sum_{n\ge0}g_\beta(n)q^n .$$
- Zwegers' $\mu(u,v;\tau)=\frac{e^{\pi iu}}{\vartheta(v;\tau)}\sum_n\frac{(-1)^ne^{\pi i(n^2+n)\tau+2\pi inv}}{1-e^{2\pi in\tau+2\pi iu}}$, together with $R$, $\tilde\mu=\mu+\frac i2R(u-v)$ and $h$, as in his thesis, Ch. 1.
  - Implementation: `zw.py`, copied from `(a local copy)`.
  - Note the prefactor $e^{\pi iu}$ (not $e^{\pi iv}$).
- $\nu(\gamma)$ is the eta multiplier: $\eta(\gamma T)=\nu(\gamma)(CT+D)^{1/2}\eta(T)$, principal branch. For $C>0$, $\nu(\gamma)=\exp\!\big(\pi i[\frac{A+D}{12C}-s(D,C)-\frac14]\big)$, with $s$ the Dedekind sum. This is checked numerically.

---

## 3. Proposition 1 (structure for $d=2$)

For $\zeta=e(\beta)\neq\pm1$:

**(i)** $\displaystyle \mathcal O_2(\zeta;q)=\frac{1-\zeta}{1+\zeta}\big(2G_\zeta(\tau)-1\big)$.

**(ii)** $\displaystyle G_\zeta(\tau)=i\,e(-\beta/2)\,q^{-1/4}\,\mu(\beta,-\tau;2\tau)$, a single Appell–Lerch sum. The theta quotient cancels.

**(iii)** (link with the Dyson rank of overpartitions, $\mathcal O_1$)
$$\frac{1+z}{1-z}\mathcal O_1(z;q)=\frac{1+z^2}{1-z^2}\mathcal O_2(z^2;q)+\frac{2z}{1-z^2}\,P(\tau)\,\frac{(q^2;q^2)_\infty^2}{(z^2q^2;q^2)_\infty(q^2z^{-2};q^2)_\infty}.$$

**Consequently**, for $n\ge1$ and $c\ge3$, with $\zeta_c=e(1/c)$ and $o(n)=[q^n]\mathcal O_2(-1;q)$:
$$\overline N_2(a,c;n)=\frac{\overline p(n)}c+\frac2c\sum_{\substack{1\le j<c\\ 2j\ne c}}\zeta_c^{-aj}\,\frac{1-\zeta_c^j}{1+\zeta_c^j}\,g_{j/c}(n)\;+\;[2\mid c]\,\frac{(-1)^a}{c}\,o(n).\tag{3.1}$$
The coefficients $o(n)$ are tiny, for example $o(1000)=-48$ (class-number type, Bringmann–Lovejoy).

*Proof.*
- (i) JS–Swisher Prop. 3.1 with $d=2$ gives $\mathcal O_2=\frac{1-z}{1+z}P\sum_n(-1)^nq^{n^2}\frac{1+zq^{2n}}{1-zq^{2n}}$. Write $\frac{1+x}{1-x}=-1+\frac2{1-x}$ and use $P\theta_4=1$.
- (ii) With $T=2\tau$ and $v=-\tau$: $e^{\pi i(n^2+n)T+2\pi inv}=q^{n^2}$. So $\sum_n\frac{(-1)^nq^{n^2}}{1-\zeta q^{2n}}=e^{-\pi i\beta}\vartheta(-\tau;2\tau)\mu(\beta,-\tau;2\tau)$. Then use $\vartheta(-\tau;2\tau)=iq^{-1/4}\theta_4(\tau)$, which follows directly from the series.
- (iii) JS–Swisher Cor. 3.2 with $d=1$ gives $\mathcal O_1=\frac{1-z}{1+z}P\sum_n(-1)^nq^{n^2}\frac{(1+zq^n)^2}{1-z^2q^{2n}}$. Expand $(1+zq^n)^2=(1+z^2q^{2n})+2zq^n$. The second piece is the classical identity $\sum_n\frac{(-1)^np^{n(n+1)/2}}{1-xp^n}=\frac{(p;p)_\infty^2}{(x;p)_\infty(p/x;p)_\infty}$, with $p=q^2$.
- (3.1): $\mathcal O_2(1;q)=\overline p$. Average over $j$, and use (i) for $\zeta_c^j\ne\pm1$. $\square$

Checks:
- (i)–(iii) hold to $10^{-30}$ at four random points (`identities.py`, `identities_output.md`).
- (3.1) holds in exact integers, through the identity $\mathcal O_2=\frac{1-\zeta}{1+\zeta}(2G-1)$ (`coef_check.py`).

**Remark.** For $d\ge3$, JS–Swisher Prop. 3.4 writes $\mathcal O_d$ as $\sum_k(\text{weight-0 theta quotient})\times\tilde\mu_k$ with *non-cancelling* quotients. For $d=4$ there are two of them. That case would be genuinely mixed (Bringmann–Mahlburg), and is not treated here.

---

## 4. Transformation at every cusp

Fix $(h,k)=1$, $k\ge1$, $\operatorname{Re}z>0$, and $\tau=(h+iz)/k$. Put:
- $g=\gcd(2,k)$, $T=2\tau=(h_2+iz_2)/k_2$ with $h_2=2h/g$, $k_2=k/g$, $z_2=2z/g$;
- $h_2'\equiv-h_2^{-1}\pmod{k_2}$, $\gamma=\begin{pmatrix}h_2'&B\\k_2&-h_2\end{pmatrix}$ with $B=-(h_2h_2'+1)/k_2$;
- $T'=\gamma T=(h_2'+i/z_2)/k_2$ and $X^\lambda:=e^{2\pi i\lambda T'}$, so $|X|=e^{-2\pi\operatorname{Re}(1/z_2)/k_2}$.

**Lemma 3 (exact transformation).** Let:
- $u=\beta$ and $v=-T/2$;
- $u'=u/(k_2T-h_2)=\alpha_uT'+\beta_u$ with $(\alpha_u,\beta_u)=(-\beta k_2,\ \beta h_2')$;
- $v'=\alpha_vT'+\beta_v$ with $(\alpha_v,\beta_v)=(h_2/2,\ B/2)$.

Write $\alpha_u=\kappa_u+a$, $\beta_u=l_u+b_u$, $\alpha_v=\kappa_v+a_v$ and $\beta_v=l_v+b_v$, with integer parts $\kappa,l$ and fractional parts in $[0,1)$. Put $u_0=aT'+b_u$, $v_0=a_vT'+b_v$ and $\alpha_0=a-a_v$. Then
$$G_\zeta(\tau)=\mathcal K_{h,k}\,(iz_2)^{-1/2}\,X^{-\alpha_0^2/2}\,\tilde\mu(u_0,v_0;T')\;+\;G_R(\tau),\qquad G_R(\tau)=\tfrac12e(-\tfrac\beta2)e^{-\pi iT/4}R(\beta+\tfrac T2;T),$$
**Sign convention:** the first term is the completed function $\widehat G_\zeta:=G_\zeta-G_R=i\,e(-\frac\beta2)q^{-1/4}\tilde\mu(\beta,-\tau;2\tau)$, so that $G_\zeta=\widehat G_\zeta+G_R$ (not $\widehat G_\zeta-G_R$).
with $\mathcal K_{h,k}=(-1)^{\kappa_u+l_u+\kappa_v+l_v}\,e(\Phi_0+(\kappa_u-\kappa_v)(b_u-b_v))$, where
$$\Phi_0=\tfrac14-\tfrac\beta2-\tfrac{h_2}{8k_2}+\tfrac b2+\tfrac{k_2b^2h_2'}2+3\nu,\qquad b=\beta+\tfrac{h_2}{2k_2},\qquad e(\nu)=\nu(\gamma).$$

*Proof.*
- Start from Prop. 1(ii) and $\mu=\tilde\mu-\frac i2R(u-v)$.
- Invert Zwegers' Thm 1.11(2): $\tilde\mu(u,v;T)=\nu(\gamma)^3(CT+D)^{-1/2}e^{\pi iC(u-v)^2/(CT+D)}\tilde\mu(u',v';T')$. I checked this form numerically for five matrices.
- Use $1/(CT+D)=h_2'-k_2T'$ and $u-v=b+(CT+D)/(2k_2)$:
$$e^{\pi iC(u-v)^2/(CT+D)}=e(\tfrac{k_2b^2h_2'}2+\tfrac b2)\,X^{-k_2^2b^2/2}\,e^{-\pi z_2/(4k_2)} .$$
  The last factor cancels the $z$-dependence of $q^{-1/4}=e^{-\pi iT/4}$, leaving $e(-h_2/(8k_2))$.
- Torsion points transform by $(\alpha,\beta)\mapsto(\alpha D-\beta C,\ \beta A-\alpha B)$.
- Finally apply the elliptic law of Thm 1.11(1). The exponents combine to $X^{-\alpha_0^2/2}$, because $\alpha_u-\alpha_v=-k_2b$. $\square$

`transform_verify.py` (`transform_output.md`) checks Lemma 3 against the $q$-series at 65 cusp/parameter combinations, with $\beta\in\{\frac13,\frac25,\frac14,\frac17,\frac56\}$ and $k\le10$. The maximum relative discrepancy is $1.8\cdot10^{-24}$.

**Theorem 2 (principal parts).** Split $\tilde\mu(u_0,v_0;T')=\mu(u_0,v_0;T')+\frac i2R_{\rm hol}(u_0-v_0;T')+\frac i2R_{\rm nh}(u_0-v_0;T')$. Here $R_{\rm hol}$ is the finite set of terms $\nu\in\frac12+\mathbb Z$ strictly between $-\alpha_0$ and $0$, from $\operatorname{sgn}\nu-\operatorname{sgn}(\nu+\alpha_0)$. The principal part of $G_\zeta$ at $h/k$ is the set of terms $X^\lambda$ with $\lambda<0$ in $\mathcal K\,(iz_2)^{-1/2}X^{-\alpha_0^2/2}[\mu+\frac i2R_{\rm hol}]$. Explicitly:

1. **$k$ even: no principal part.** Here $a_v=\frac12$, and the leading exponent is $a(1-\frac a2)\ge0$.

2. **$k$ odd.** Here $h_2=2h$, $k_2=k$, $a_v=0$, and $B$ is odd, so $b_v=\frac12$. Write $h'=h_2'$ and:
   - $a_k=\{-\beta k\}$, which depends only on $k$;
   - $b_{h,k}=\{\beta h'\}$;
   - $\theta_k=\frac12(a_k-\frac12)^2$;
   - $\Phi_{h,k}=\Phi_0+(\lfloor-\beta k\rfloor-h)(b_{h,k}-\frac12)+\frac12\big(\lfloor-\beta k\rfloor+\lfloor\beta h'\rfloor+h+\frac{B-1}2\big)$.

   The principal exponents are
$$\Lambda_k=\{-\theta_k+E\ :\ E\in\{0\}\cup\{ja_k\}_{j\ge1,\,a_k>0}\cup\{j(1-a_k)\}_{j\ge1}\}\cap(-\infty,0),$$
   where $E=0$ is omitted when $a_k=\frac12$. The coefficients are:

   | $E$ | $c_E(h,k)$ |
   |---|---|
   | $0$, $a_k=0$ (i.e. $c\mid k$) | $-\dfrac{e(b/2)}{2(1-e(b))}=\dfrac{-i}{4\sin\pi b}$, with $b=b_{h,k}$ |
   | $0$, $0<a_k<\frac12$ | $-\frac12e(b/2)$ |
   | $0$, $\frac12<a_k<1$ | $+\frac12e(b/2)$ (this includes the $R_{\rm hol}$ contribution) |
   | $ja_k$ | $-\frac12e(b/2)e(jb)$ |
   | $j(1-a_k)$ | $+\frac12e(b/2)e(-jb)$ |

   Then, on the arc,
$$G_\zeta\big(\tfrac{h+iz}k\big)=\sum_{\lambda\in\Lambda_k}C_\lambda(h,k)\,z^{-1/2}e^{\pi|\lambda|/(kz)}+E_{h,k}(z),\qquad C_\lambda=\frac{c_\lambda(h,k)}{\sqrt2}\,e\big(\Phi_{h,k}-\tfrac18+\tfrac{\lambda h'}{k}\big).$$

**Remarks.**
- The $j\ge1$ terms exist only if $a_k<\frac{3-\sqrt8}2\approx0.0858$ or $a_k>0.9142$. Since $a_k\in\frac1c\mathbb Z$, this needs $c\ge12$. So for $c\le11$ each odd $k$ contributes exactly one exponential (none if $a_k=\frac12$).
- For $c\mid k$ the exponent is $\theta=\frac18$, giving $\sinh(\pi\sqrt n/k)$, exactly as in Ciolan's $c\mid k$ terms for $d=1$.

*Proof of Theorem 2.*
- Expand $\mu(u_0,v_0;T')=X^{a/2}e(b_u/2)\,N/\vartheta(v_0)$ termwise.
  - In the numerator $N=\sum_n(-1)^nX^{(n^2+n)/2+na_v}e(nb_v)/(1-X^{n+a}e(b_u))$, the $n=0$ term gives $X^{ja}$. The $n=-1$ term gives $X^{j(1-a)}$ (for $a_v=0$). All other $n$ have relative exponent $\ge1>\theta_k$.
  - $1/\vartheta(b_v;T')=-\frac12X^{-1/8}(1+O(X))$ when $a_v=0$ and $b_v=\frac12$.
  - $R_{\rm hol}$ contributes only for $a>\frac12$ (the term $\nu=-\frac12$), with exponent $-\theta_k$.
- For $k$ even, every exponent is $\ge a-a^2/2\ge0$.
- The constants follow by collecting Lemma 3's prefactor, $(iz_2)^{-1/2}=\sqrt{g/2}\,e(-\frac18)z^{-1/2}$ and $X^\lambda=e(\lambda h'/k)e^{-2\pi\lambda/(k_2z_2)}$. $\square$

**Checks.**
- `circle.py` computes the principal part by brute-force series algebra (exponents in $\mathbb Q$, all terms up to exponent 0).
- `fast.py` is the closed form above.
- They agree on **24648 cusps** ($k<40$, all $h$; $c\in\{3,4,5,6,7,8,12,13,17\}$, all admissible $\beta$), to $10^{-28}$ (`principal_output.md`).

---

## 5. The circle method: asymptotic expansion and conjectural exact formula

Integrate the principal parts over the full Ford circles. With $m=|\lambda|/2$,
$$\frac ik\oint_{K_k}z^{-1/2}e^{\frac{2\pi m}{kz}+\frac{2\pi nz}k}dz=\frac{2\pi}k\Big(\frac mn\Big)^{1/4}I_{1/2}\Big(\frac{4\pi\sqrt{mn}}k\Big),$$
and $I_{1/2}(x)=\sqrt{2/(\pi x)}\sinh x$. Define the Kloosterman-type sums, for $k$ odd and $\lambda\in\Lambda_k$,
$$A_{k,\lambda}(\beta;n)=\sum_{h\bmod k}^{*}c_\lambda(h,k)\,e\Big(\Phi_{h,k}-\frac18+\frac{\lambda h'}{k}-\frac{nh}k\Big).$$

**Lemma 5 (remainder bound; proved in `m2_rank_gaps.md` §1).** There is $C_\beta$ such that on every Farey arc of order $N$, uniformly in $h,k\le N$:
$$|E_{h,k}(z)|\le C_\beta|z|^{-1/2}.$$

- The non-principal $q'$-terms satisfy this bound trivially, because the torsion data take finitely many values (`m2_rank_gaps.md` Lemma 1.3).
- The non-holomorphic combination $\mathcal K(iz_2)^{-1/2}X^{-\alpha_0^2/2}\frac i2R_{\rm nh}+G_R-\frac12$ is each piece alone of size about $N$, but together it is **exactly** $\frac i2\int_{-h_2/k_2}^{i\infty}g_{1,\frac12-\beta}(w)(-i(w+T))^{-1/2}dw$, which is $\ll k^{1/2}\ll|z|^{-1/2}$. This is proved in `m2_rank_gaps.md` Props. 1.1–1.2.
- In Bringmann's and Ciolan's setting, the analogue is bounded by explicit Mordell integrals.
- Numerics (`error_check.py`, `error_check_output.md`): $\max|E|\,|z|^{1/2}\le1.17$ over all arcs with $k\le N$ ($N=6,12,24,40$), at three points per arc, for $\beta=\frac13,\frac15,\frac25,\frac14$.

**Theorem 3 (asymptotic expansion; unconditional, since Lemma 5 is proved in `m2_rank_gaps.md` §1).** For $\beta\in\mathbb Q\cap(0,1)$, $\beta\ne\frac12$, and $n\ge1$:
$$g_\beta(n)=\frac1{\sqrt n}\sum_{\substack{k\le\sqrt n\\ k\ \rm odd}}\frac1{\sqrt k}\sum_{\lambda\in\Lambda_k}A_{k,\lambda}(\beta;n)\,\sinh\!\Big(\frac{2\pi\sqrt{2|\lambda|n}}{k}\Big)+O_\beta(n^{1/4}).$$
Combined with (3.1), this gives $\overline N_2(a,c;n)$. Use the Zuckerman/Rademacher expansion for $\overline p(n)$; the $o(n)$ term for even $c$ is $O(n^{1/2+\varepsilon})$.

*Proof* (complete, given Lemma 5, which is proved in `m2_rank_gaps.md` §1; the completion step is cited).
- Use the Hardy–Ramanujan dissection with $N=\lfloor\sqrt n\rfloor$, $\tau=h/k+i/N^2+\phi$, $z=k/N^2-ik\phi$, $|\phi|\le1/(kN)$, so that $|e^{-2\pi in\tau}|=e^{2\pi n/N^2}=O(1)$.
- The remainder: $\int|z|^{-1/2}d\phi\le4/(k\sqrt N)$. Summed over $h$ and $k\le N$, this gives $O(\sqrt N)=O(n^{1/4})$.
- Completing the principal-part integrals to full circles costs the same order. This is standard: Bringmann, Trans. AMS 361 (2009) §4; Ciolan §3.
- Proving Bringmann's $O(n^\varepsilon)$ would need a Weil-type bound for the incomplete sums of $A_{k,\lambda}$ and an $h$-cancellation for the period-integral part. This is open (`m2_rank_gaps.md` §2). $\square$

**Conjecture 4 (exact formula; proved for odd denominators in `m2_rank_gaps.md` §3, Theorem 4).** The series of Theorem 3, extended over all odd $k$ (summed in increasing $k$, without the error term), converges to $g_\beta(n)$. Consequently, for odd $c$:
$$\overline N_2(a,c;n)=\frac1c\overline p(n)+\frac2c\sum_{j=1}^{c-1}\zeta_c^{-aj}\frac{1-\zeta_c^j}{1+\zeta_c^j}\cdot\frac1{\sqrt n}\sum_{k\ \rm odd}\frac1{\sqrt k}\sum_{\lambda\in\Lambda_k}A_{k,\lambda}(j/c;n)\sinh\!\Big(\frac{2\pi\sqrt{2|\lambda|n}}k\Big),$$
with Zuckerman's formula for $\overline p(n)$:
$$\overline p(n)=\frac1{2\pi}\sum_{k\ \rm odd}\sqrt k\sum_h^*\frac{\omega_{h,k}^2}{\omega_{2h,k}}e(-\tfrac{nh}k)\frac{d}{dn}\frac{\sinh(\pi\sqrt n/k)}{\sqrt n}.$$
My numerical check of Zuckerman's formula: $\overline p(100)=53287424374$ is reproduced to $10^{-10}$.

- The convergence is conditional (weight $\frac12$): the terms are $\asymp k^{-3/2}\#\{h\}$ before cancellation.
- No theta-series correction appears in the numerics. Such a correction is the Bringmann–Ono "up to theta functions" caveat; the errors at $n=1,100,400$, which are squares, are $<0.03$.

---

## 6. Numerical verification

### 6.1 Partial sums against exact values

Exact data come from `data_mod.py` (`data_mod.json`, $n\le1000$, $c=3,\dots,7$), computed with Laurent polynomials reduced mod $z^c-1$ and cross-checked against `data.py`. `verify.py` runs on 10 processes with mpmath at 60 digits (`verify_results.json`, `verify_output.md`). Entries are $S_K-\overline N_2(a,c;n)$, where the same $K$ truncates Zuckerman's series.

**c = 3**

| n | a | $\overline N_2(a,3;n)$ | K=1 | K=3 | K=10 | K=30 | K=100 | K=300 |
|---|---|---|---|---|---|---|---|---|
| 100 | 0 | 17762476150 | 680 | 0.294 | 0.0202 | -0.00207 | 0.0771 | -0.00933 |
| 100 | 1 | 17762474112 | -340 | -0.44 | -0.0211 | 0.000218 | -0.0383 | 0.00468 |
| 1000 | 0 | 576452737916444586081385235639497279136 | 1.47e12 | -1.67e4 | -2.94 | 0.107 | 0.0596 | 0.0288 |
| 1000 | 1 | 576452737916444586081385231241763669224 | -7.33e11 | -1.67e4 | 2.58 | -0.0523 | -0.0297 | -0.0144 |

**c = 5, n = 1000**

| a | $\overline N_2(a,5;1000)$ | K=10 | K=30 | K=100 | K=300 |
|---|---|---|---|---|---|
| 0 | 345871642749867106063933070782463688600 | -3.23 | -0.0855 | -0.126 | -0.0231 |
| 1 | 345871642749866861169120699481630910750 | 3.51 | 0.119 | 0.161 | 0.0556 |
| 2 | 345871642749866464920990614188649553742 | -0.781 | -0.0752 | -0.098 | -0.044 |

**Maximum over $a$ of $|S_K-\overline N_2(a,c;n)|$**

| c | n | K=10 | K=30 | K=100 | K=300 |
|---|---|---|---|---|---|
| 3 | 1, 10, 50, 100, 200, 400, 700, 1000 | ≤ 2.94 | ≤ 0.159 | ≤ 0.077 | ≤ 0.036 |
| 5 | same | ≤ 3.51 | ≤ 0.317 | ≤ 0.189 | ≤ 0.093 |
| 7 | same | ≤ 5.26 | ≤ 0.872 | ≤ 0.185 | ≤ 0.114 |

The $\sqrt n$-truncation of Theorem 3 ($K=30$ at $n=1000$) is accurate to better than $1$ in every case, consistent with an $O(n^\varepsilon)$ error.

### 6.2 Long partial sums of $g_\beta(n)$ (`longK.py`, `longK_output.md`)

Entries are $|S_K-g_\beta(n)|$.

| $\beta$ | n | $g_\beta(n)$ | K=100 | K=300 | K=1000 | K=2000 |
|---|---|---|---|---|---|---|
| 1/3 | 1 | 0.5774i | 0.0067 | 0.0093 | 0.00048 | 0.0015 |
| 1/3 | 1000 | 1.2695e12 i | 0.026 | 0.0125 | 0.0089 | 0.0023 |
| 1/5 | 1000 | 6.0976e23 i | 0.091 | 0.057 | 0.027 | 0.016 |
| 2/5 | 1000 | −47.676 i | 0.073 | 0.023 | 0.0042 | 0.0058 |
| 1/7 | 1000 | 5.2007e28 i | 0.128 | 0.018 | 0.0027 | 0.0035 |
| 3/7 | 500 | 576.58 i | 0.0023 | 0.0039 | 0.0054 | 0.0018 |
| 1/4 | 300 | 9.4455e9 i | 0.062 | 0.019 | 0.0081 | 0.0036 |
| 1/6 | 300 | 8.2005e13 i | 0.0064 | 0.038 | 0.00033 | 0.0025 |

- The errors decrease slowly and non-monotonically, as expected for weight $\frac12$.
- $\beta=\frac14,\frac16$ ($c$ even) behave the same way. $\beta=\frac16$ includes the boundary case $a_k=\frac12$ (for $3\mid k$), which has no principal part.
- $g_{2/5}(1000)\approx-47.7i$ is tiny. The $k=1$ term ($m=\frac1{400}$) and the $k=5$ term ($m=\frac1{16}$) have the same exponent $\pi\sqrt n/5$ and cancel to leading order.

### 6.3 Transformation law and remainder
- Lemma 3: relative discrepancy $\le1.8\cdot10^{-24}$ (§4).
- Theorem 2: closed form equals brute force on 24648 cusps (§4).
- Lemma 5: $|E|\,|z|^{1/2}\le1.17$ (§5).

---

## 7. Corollary 5: leading asymptotics and sign patterns

These follow from Theorem 3 (unconditional since `m2_rank_gaps.md` §1), and they are confirmed numerically (`asymptotics.py`, `asymptotics_output.md`).

**The $k=1$ term.** It is exactly $\operatorname{sgn}(\frac12-\beta)\,\frac{i}{2\sqrt n}\sinh(\pi|1-2\beta|\sqrt n)$. For $k=1$: $h'=0$, $\gamma=S$ and $\Phi=-\frac58$.

**Odd $c\ge5$ (and even $c\ge6$).** The dominant non-uniform term is $k=1$ with $j=\pm1$:
$$\overline N_2(a,c;n)=\frac{\overline p(n)}c+\frac2c\tan\frac\pi c\cos\frac{2\pi a}c\,\frac{\sinh(\pi(1-\frac2c)\sqrt n)}{\sqrt n}\big(1+o(1)\big).$$
Every other term has exponent $\le\pi\sqrt n\max(1-\frac4c,\frac13)$.

Exact/leading ratios:
- $c=5$ at $n=100$: $1\pm6\cdot10^{-7}$;
- $c=7$ at $n=400$: $1\pm2\cdot10^{-7}$;
- $c=4,6$ at $n=1000$: $1.0$ to 8 digits.

**$c=3$.** Here the $k=1$ and $k=3$ terms have the same exponent:
$$\overline N_2(0,3;n)-\overline N_2(1,3;n)\sim2\sqrt3\,\kappa_n\frac{\sinh(\pi\sqrt n/3)}{\sqrt n},\qquad \kappa_n=\begin{cases}\frac13&n\not\equiv2\pmod 3,\\ \frac56&n\equiv2\pmod3.\end{cases}$$
The ratio exact/leading is $0.99964$ at $n=100$, $0.99999994$ at $n=400$, and $1$ to 10 digits at $n\ge700$. The terms are:
- $k=1$: $\frac i{2\sqrt n}\sinh$;
- $k=3$: $-\frac i3\cos(\frac{2\pi n}3-\frac\pi3)\frac{\sinh}{\sqrt n}$.

**Sign patterns.** For $n\ge n_0$:
- $\overline N_2(0,c;n)>\overline N_2(1,c;n)>\dots>\overline N_2(\lfloor c/2\rfloor,c;n)$ for odd $c\ge5$;
- $\overline N_2(0,3;n)>\overline N_2(1,3;n)$.

In the data ($n\le1000$):
- the $c=3$ inequality holds for all $1\le n\le1000$, consistent with the known non-strict inequality (Lovejoy–Osburn; see §1);
- the $c=5$ chain fails last at $n=2$;
- the $c=7$ chain fails last at $n=4$.

Unlike the Dyson rank of overpartitions (Ciolan: the $c=3$ sign flips with $n\bmod3$), the $M_2$-rank sign pattern mod 3 does not depend on $n$.

---

## 8. Gaps, caveats and scope

1. **Lemma 5 is proved** (`m2_rank_gaps.md` §1, 2026-12-19), so Theorem 3 and Corollary 5 are unconditional. Route (a) below is the one taken; route (b) remains a way to get $O(n^\varepsilon)$.
   - (a) Bound the weight-$\frac12$ period integral at a general cusp, using Zwegers Thm 1.16 shifted to the boundary case $\alpha=\frac12$, together with the transformation of the unary theta $g_{1,\beta+1/2}$.
   - (b) Use Prop. 1(iii) to reduce to Ciolan's complete treatment of $\mathcal O_1$ at $2c$-th roots of unity, plus a routine circle method for the weight-$\frac12$ theta quotient $P(q^2;q^2)^2/[z^2;q^2]$. Route (b) also gives $O(n^\varepsilon)$, but it requires matching Ciolan's sums $B,D$ with our $A_{k,\lambda}$, which I did not do.
2. **Error term (open).** $O(n^{1/4})$ is the trivial-bound output, and it is weaker than what route (b) would give for odd $c$. $O(n^\varepsilon)$ needs Weil-type bounds for incomplete $A_{k,\lambda}$-sums (as in Bringmann 2009).
3. **Exactness (Conjecture 4).** *(Proved for odd denominators 2026-12-19: `m2_rank_gaps.md` §3, Theorem 4, via the embedding of the vector-valued form in the Weil representation of $L(4c^2)$; even denominators remain open.)* A proof needs $\sum_{k\le x}A_{k,\lambda}(\beta;n)k^{-1/2}\ll x^{1/2-\delta}$. That requires Hooley/spectral/Goldfeld–Sarnak input, as in Sun (arXiv:2305.19651, 2406.06294) and Andersen–Anderson (arXiv:2509.02777).
   - Done: the vector of torsion-point $\tilde\mu$'s embeds in the Weil representation of the rank-one lattice $L(4c^2)$ through its shadows (`m2_rank_gaps.md` Lemma 3.2), and Andersen–Anderson's Thm 5.1 applies (`m2_rank_gaps.md` §3.4–3.5).
   - Done: the theta-function ambiguity is ruled out by Serre–Stark (`m2_rank_gaps.md` Lemma 3.6).
4. **Scope.**
   - $d=2$ only. For $d\ge3$ the generating function is genuinely mixed (Remark in §3); the circle method would then need the Bringmann–Mahlburg principal-part integrals.
   - $c$ even: (3.1) carries the extra $z=-1$ term $o(n)$, which is polynomially small and exactly known in class numbers (Bringmann–Lovejoy). It is not expanded here.
   - $\zeta=-1$ is excluded from Theorem 3.
5. **Not written out.** The completion-to-full-circle estimates are cited (Bringmann 2009, pp. 3494–3497), not written out. Rounding of Fraction phases and floating-point exponentials is irrelevant at the precisions used.

---

## 9. Files (all in `scripts/circle/overpartition_rank/`)

| file | content |
|---|---|
| `data.py` | brute-force $M_2$-rank and Dyson rank of overpartitions; check of the generating function for $n\le14$ |
| `data_mod.py`, `data_mod.json` | exact $\overline N_2(a,c;n)$, $c=3..7$, $n\le1000$, and $\overline p(n)$ |
| `zw.py` | Zwegers $\mu,R,\vartheta$, $\eta$ (mpmath), copied from the 1706.00521 scratch |
| `identities.py` / `_output.md` | Proposition 1 (i)–(iii) |
| `circle.py` | Lemma 3 data and brute-force principal parts at any cusp; Bessel terms |
| `transform_verify.py` / `transform_output.md` | Lemma 3 against the $q$-series |
| `fast.py` / `principal_output.md` | closed-form principal parts (Theorem 2), with a check against `circle.py` on 24648 cusps; fast series evaluator |
| `coef_check.py` | quick partial sums of $g_\beta(n)$ against exact values |
| `verify.py` / `verify_output.md`, `verify_results.json` | §6.1 |
| `longK.py` / `longK_output.md` | §6.2 ($K\le2000$) |
| `error_check.py` / `error_check_output.md` | Lemma 5 numerics |
| `asymptotics.py` / `asymptotics_output.md` | Corollary 5 and the sign patterns |
| `lit/` | Zhang–Zhong 2206.02167, Ciolan 1904.07055, Lovejoy–Osburn 0908.0882 (PDF and text) |
| `m2_rank_gaps.md` | 2026-12-19: proof of Lemma 5, the representation $\rho_V$, and Theorem 4 (Conjecture 4 for odd denominators); its scripts are listed in `m2_rank_gaps.md` §5 |
