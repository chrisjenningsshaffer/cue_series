# Closing the gaps in `m2_rank.md` (overpartition $M_2$-rank modulo $c$)

Compiled 2026-12-19. All scripts are in `scripts/circle/overpartition_rank/`; run them from there with `../../../.venv/bin/python <script>`. Each writes a matching output file (§5).

Labels used for every claim:
- **[P]** proved here;
- **[C]** cited (reference, page, display);
- **[C\*]** cited, but applied outside the literal hypotheses of the cited statement (used in the first version of §3; no longer used after the revision);
- **[N]** checked numerically (script and output file named);
- **[O]** open.

## Status

| item | before | now |
|---|---|---|
| Lemma 5 (remainder bound on the Farey arcs) | numerical only | **[P]** (§1). The non-holomorphic remainder is *exactly* a period integral of a weight-$\frac32$ unary theta function from the cusp $-h_2/k_2$ to $i\infty$ (Prop. 1.1, checked to $6\cdot10^{-32}$), and that integral is $\ll k^{1/2}\ll\lvert z\rvert^{-1/2}$ (Prop. 1.2). |
| Theorem 3 (asymptotic expansion, error $O(n^{1/4})$) and Corollary 5 | conditional on Lemma 5 | **unconditional** [P], given the cited inputs listed in §4. |
| error $O(n^\varepsilon)$ | not attempted | **[O]**. It needs a Weil-type bound for incomplete sums of the $A_{k,\lambda}$ *and* for the period-integral part. The first is supported numerically (§2); neither is proved here. |
| vector-valued realization | suggested only | **done** (§3.1). All completed $\widehat G_{j/c}$ are components of one harmonic Maass form of weight $\frac12$ for an explicit monomial (induced) representation $\rho_V$ of $\mathrm{Mp}_2(\mathbb Z)$, of dimension $\frac32\#\{\text{primitive }c\text{-torsion}\}$. **[P]** The shadow map embeds $\rho_V$ in the Weil representation $\rho_{L(4c^2)}$, for **every** odd $c$ (Lemma 3.2). Hence $\rho_V$ is unitarizable and has level $16c^2$ (proved; also proved independently in `unitary_proof.md` Thm 5.6). |
| identification of the Kloosterman sums | — | **done** (§3.4, (3.1)). $A_{k,\lambda}(\beta;n)=-i\sqrt2\,e(\frac\beta2)\,\overline{S^{\rho_{L^-},-1/2}(\lvert\lambda\rvert/2,-n,k)}$, a combination of Andersen–Anderson's Weil-representation sums for $L(4c^2)^-$ with first index positive. [P], and [N] termwise at 10 814 cusps to $6\cdot10^{-28}$ (the referee checked 5 080 more, $c\le15$). |
| cancellation in $\sum_k A_{k,\lambda}/k$ | — | **[C], literal**: Andersen–Anderson, arXiv:2509.02777, Thm 5.1, for the rank-one lattice $L(4c^2)^-$, with $B\le1$ (§3.5). Thm 5.1 bounds real parts of basis-pair sums (AA (4.2) carries a conjugate); the combination (3.1) is reduced to such real parts because its vectors are odd (realness argument, [P], checked numerically). Independent support: Sun, arXiv:2406.06294, Thm 6.1/Cor. 6.2, and `unitary_proof.md` Thm A, both for non-Weil unitary representations. |
| Conjecture 4 (exact formula) | conjecture | **Theorem 4: proved for every $\beta=j/c$ with $c\ge3$ odd and $\gcd(j,c)=1$** (§3.6–3.8). Hence the exact formula for $\overline N_2(a,c;n)$ holds for **every odd $c\ge3$**. The possible theta-series correction vanishes (Lemma 3.6, [P], with no numerical input). The referee found no mathematical error (`referee_m2_rank.md`). |
| even denominators ($\beta=1/4,1/6,\dots$) | conjecture | **[O]**. The odd-$c$ theta-exclusion congruence has solutions for $c=6,10$ (not for $c=4,8,12,14$), and $\rho_V$ was not built for even $c$ (§3.9). |

**Verdict.**
- Lemma 5 is proved, so Theorem 3 and Corollary 5 of RESULTS.md are unconditional.
- Conjecture 4 holds for all odd denominators. Every cited vector-valued result is applied to a genuine Weil representation, $\rho_{L(4c^2)}$, through the shadow embedding of Lemma 3.2. The cited inputs are listed in §4. (Revised 2026-12-19 after `referee_m2_rank.md` and `referee_m2_rank_2.md`; neither found a mathematical error.)
- Even denominators and the $O(n^\varepsilon)$ error term remain open.

Notation is that of RESULTS.md: $G_\zeta=G_\beta$, $g_\beta(n)$, $T=2\tau$, Lemma 3's $\gamma=(h_2',B;k_2,-h_2)$, $T'=\gamma T$, $X=e(T')$, $\mathcal K_{h,k}$, $\alpha_0$, $u_0$, $v_0$, $\Lambda_k$, $c_\lambda(h,k)$, $\Phi_{h,k}$ and $A_{k,\lambda}(\beta;n)$. Zwegers' thesis (Utrecht 2002) is cited as [Zw], with page numbers of the thesis.

---

## 1. Lemma 5: the remainder is a period integral

### 1.1 The decomposition

Fix $\beta\in\mathbb Q\cap(0,1)$, $\beta\ne\frac12$, and $\tau=(h+iz)/k$ with $\operatorname{Re}z>0$. By Lemma 3 and $\mu=\tilde\mu-\frac i2R$ [Zw, (1.8), p. 15]:
$$G_\beta(\tau)=\underbrace{\mathcal K(iz_2)^{-\frac12}X^{-\alpha_0^2/2}\Big[\mu(u_0,v_0;T')+\tfrac i2R_{\rm hol}(u_0-v_0;T')\Big]}_{=\ \text{principal part}\ +\ E_{\rm hol}}\;+\;\tfrac12\;+\;E_{\rm nh}(\tau).\tag{1.1}$$
Here:
- $R_{\rm hol}$ is the finite sum of the terms of $R$ with $\operatorname{sgn}\nu\neq\operatorname{sgn}(\nu+\alpha_0)$, with the convention $\operatorname{sgn}0=0$. So a boundary term $\nu=-\alpha_0$ is included, as in `circle.py`.
- The constant $\frac12$ is the boundary term $\nu=-\frac12$ of $G_R=\frac12e(-\frac\beta2)e^{-\pi iT/4}R(\beta+\frac T2;T)$. Here $a=\frac12$, and $\operatorname{sgn}(-\frac12)-E(0)=-1$.
- $E_{\rm nh}:=\mathcal K(iz_2)^{-1/2}X^{-\alpha_0^2/2}\frac i2R_{\rm nh}(u_0-v_0;T')+(G_R-\frac12)$, where $R_{\rm nh}:=R-R_{\rm hol}$.

The principal part is the set of terms $X^\lambda$ with $\lambda<0$ (Theorem 2). $E_{\rm hol}$ is the rest of the first bracket. In RESULTS' notation, $E_{h,k}=E_{\rm hol}+\frac12+E_{\rm nh}$.

**Lemma 5 (now [P]).** There is $C_\beta$ such that for every $N\ge1$, every $h/k$ with $k\le N$, and every $z=k/N^2-ik\phi$ with $\lvert\phi\rvert\le1/(kN)$:
$$\lvert E_{h,k}(z)\rvert\le C_\beta\,\lvert z\rvert^{-1/2}.$$
The proof is the three results below.

### 1.2 The non-holomorphic part is a period integral

Let $g:=g_{1,\frac12-\beta}$, i.e. $g(w)=\sum_{\nu\in\mathbb Z}\nu(-1)^\nu e(-\nu\beta)e^{\pi i\nu^2w}$, in the notation of [Zw, Def. 1.14, p. 17].

**Proposition 1.1 [P].** With $\rho:=-h_2/k_2$ and the principal branch of the square root,
$$E_{\rm nh}(\tau)=\frac i2\,J(T),\qquad J(T):=\int_\rho^{i\infty}\frac{g(w)}{\sqrt{-i(w+T)}}\,dw .$$
In particular $E_{\rm nh}$ is holomorphic in $\tau$.

*Proof.*
1. **Integral representations.** [Zw, Thm 1.16(1), p. 18] gives, for $\lvert a\rvert<\frac12$,
$$R(a\tau-b;\tau)=-e^{\pi ia^2\tau-2\pi ia(b+\frac12)}\int_{-\bar\tau}^{i\infty}\frac{g_{a+\frac12,b+\frac12}(w)}{\sqrt{-i(w+\tau)}}\,dw .$$
   The proof there (termwise integration of $e^{\pi i(\nu+a)^2w}$) shows the following for arbitrary real $a$. The right side reproduces the terms of $R$ with $\operatorname{sgn}\nu=\operatorname{sgn}(\nu+a)$. A term with $\nu+a=0$ contributes $0$, since its coefficient in $g$ is $\nu+a=0$. The remaining terms are exactly $R_{\rm hol}$. Hence $R_{\rm nh}$ equals the right side for every $a$, including the boundary values $a=\pm\frac12$.
2. **The two pieces.** With $a=\frac12$ and $b=-\beta$, the second piece is
$$G_R-\tfrac12=\tfrac i2\int_{-\bar T}^{i\infty}g(w)(-i(w+T))^{-1/2}dw ;$$
   the factors $e^{\mp\pi iT/4}$ cancel. The first piece is a constant times $X^{-\alpha_0^2/2}(iz_2)^{-1/2}\int_{-\bar T'}^{i\infty}g_{\alpha_0+\frac12,*}(w')(-i(w'+T'))^{-1/2}dw'$.
3. **Change of variables.** Substitute $w'=\gamma^*w$ with $\gamma^*=(A,-B;-C,D)\in\mathrm{SL}_2(\mathbb Z)$. Then $-\bar T'=\gamma^*(-\bar T)$ and $\gamma^*(\rho)=\infty$. Moreover
$$\gamma^*w+\gamma T=\frac{w+T}{(-Cw+D)(CT+D)}\qquad\text{and}\qquad CT+D=iz_2 .$$
   By [Zw, Prop. 1.15, pp. 17–18], $g_{a',b'}|_{3/2}\gamma^*$ is a unimodular multiple of a single $g_{a'',b''}$. So the first piece becomes $f_1(T)\int_{-\bar T}^{\rho}g''(w)(-i(w+T))^{-1/2}dw$, where $f_1$ is holomorphic. All branch choices are locally constant, hence constant.
4. **Identity theorem.** Write $E_{\rm nh}=\int_{-\bar T}^{\rho}\big[f_1(T)g''(w)-\frac i2g(w)\big](-i(w+T))^{-1/2}dw+\frac i2J(T)$.
   - $E_{\rm nh}$ is holomorphic in $\tau$: by (1.1) it equals $G$ minus holomorphic functions. $J$ is holomorphic too.
   - Applying $\partial_{\bar T}$ therefore gives $F(T,-\bar T)=0$ for all $T\in\mathbb H$, where $F(T,W)=f_1(T)g''(W)-\frac i2g(W)$ is holomorphic on $\mathbb H^2$.
   - The set $\{(T,-\bar T)\}$ is a maximal totally real submanifold, so $F\equiv0$. The first integral therefore vanishes. $\square$

**[N]** `lemma5_period.py`, Part A (`lemma5_period_output.md`). The function $H:=G-[\dots]-\frac12$ is computed with $G$ from its $q$-series, independently of Lemma 3, and $J$ by quadrature (direct theta series, or its Poisson-transformed form near the cusp).
- Coverage: 156 cases, namely $\beta\in\{\frac13,\frac25,\frac14,\frac17,\frac56,\frac38\}$, 13 cusps with $k\le13$ (both parities), and two values of $z$.
- Result: $\max\lvert H-\frac i2J\rvert=6.3\cdot10^{-32}$ at 34 digits.

### 1.3 The bound

**Proposition 1.2 [P].** $\lvert J(T)\rvert\le C_\beta\,k_2^{1/2}$, uniformly in $h$ and $z$ with $\operatorname{Re}z>0$.

*Proof.*
1. **Setup.** Put $w=\rho+it$. Then $-i(w+T)=t+z_2/k_2$ has real part $\ge t$, so $\lvert(-i(w+T))^{-1/2}\rvert\le t^{-1/2}$.
2. **$g$ is a cusp form.** By [Zw, Prop. 1.15] the finitely many $g_{a,b}$ with $a,b\in\frac1{2c}\mathbb Z$ are permuted (up to unimodular factors) by $\mathrm{SL}_2(\mathbb Z)$. Each has zero constant term at $i\infty$, because the coefficient of the $\nu=0$ term is $\nu=0$. So $g$ is a weight-$\frac32$ cusp form for a congruence subgroup, and $M_g:=\sup_{\mathbb H}y^{3/4}\lvert g(x+iy)\rvert<\infty$.
3. **Three ranges of $t$.**
   - $t\ge1$: $\lvert g\rvert\le\sum_{\nu\ne0}\lvert\nu\rvert e^{-\pi\nu^2t}\le4e^{-\pi t}$.
   - $k_2^{-2}\le t\le1$: $\lvert g\rvert\le M_gt^{-3/4}$.
   - $t\le k_2^{-2}$: take $\sigma\in\mathrm{SL}_2(\mathbb Z)$ with bottom row $(k_2,h_2)$. Then $\sigma w=A/k_2+i/(k_2^2t)$ and $g(w)=\epsilon(ik_2t)^{-3/2}g_{a',b'}(\sigma w)$ with $\lvert\epsilon\rvert=1$. Since $\operatorname{Im}\sigma w\ge1$, $\lvert g(w)\rvert\le C(k_2t)^{-3/2}e^{-\pi\delta^2/(k_2^2t)}$, where $\delta\ge\frac1{2c}$ is the least nonzero $\lvert\nu\rvert$.
4. **Integration.**
$$\lvert J\rvert\le C k_2^{1/2}\!\int_0^1\!u^{-2}e^{-\pi\delta^2/u}du+M_g\!\int_{k_2^{-2}}^1\!t^{-5/4}dt+4\!\int_1^\infty\!e^{-\pi t}t^{-1/2}dt\ll k_2^{1/2}.$$
   The first integral comes from the substitution $t=u/k_2^2$. $\square$

**[N]** `lemma5_period.py`, Part B (Farey arcs of order $N=80$, three points per arc, $\beta=\frac13,\frac15,\frac25,\frac14$):
- $\max\lvert J\rvert/k_2^{1/2}\le3.32$;
- $\max\lvert J\rvert\lvert z\rvert^{1/2}\le1.46$;
- the sampled $\sup t^{3/4}\lvert g\rvert$ is between $0.33$ and $0.51$.

**Lemma 1.3 (holomorphic remainder) [P].** On the arcs, $\lvert E_{\rm hol}\rvert\le C_\beta\lvert z\rvert^{-1/2}$.

*Proof.*
- **The input.** On the arcs, $\operatorname{Re}(1/z)\ge k/2$. This is Bringmann–Mahlburg, Amer. J. Math. 133 (2011), (3.3) on p. 1160; their $z$ is our $z$. Hence $\operatorname{Im}T'=\operatorname{Re}(1/z_2)/k_2=\frac{g^2}{2k}\operatorname{Re}(1/z)\ge\frac14$, and $\lvert X\rvert\le e^{-\pi/2}$.
- **Finitely many functions.** The torsion data $(a,b_u,a_v,b_v)$ take finitely many values. Also $b_u\ne0$ when $a=0$, so no Appell denominator vanishes. Hence $E_{\rm hol}=\mathcal K(iz_2)^{-1/2}\Psi(T')$ with $\Psi$ one of finitely many series $\sum_{\lambda\ge0}c_\lambda X^\lambda$. Each converges absolutely for $\lvert X\rvert<1$, so it is bounded on $\lvert X\rvert\le e^{-\pi/2}$.
- **Boundary terms.** For $k$ even and $a=0$, the boundary term of $R_{\rm hol}$ has exponent $\lambda=0$; it is a constant. For odd $c$, the case $a_k=\frac12$ never occurs.
- **Conclusion.** $\lvert(iz_2)^{-1/2}\rvert\le\lvert z\rvert^{-1/2}$. $\square$

*Proof of Lemma 5.*
- On the arcs, $\lvert z\rvert^2=k^2N^{-4}+k^2\phi^2\le2N^{-2}$. So $\lvert z\rvert^{-1/2}\ge(N/\sqrt2)^{1/2}\ge2^{-1/4}k^{1/2}$.
- Propositions 1.1 and 1.2 give $\lvert E_{\rm nh}\rvert\le Ck^{1/2}\le C'\lvert z\rvert^{-1/2}$.
- The constant $\frac12$ and $E_{\rm hol}$ (Lemma 1.3) are also $\ll\lvert z\rvert^{-1/2}$. $\square$

**Comparison with the templates.**
- **Bringmann 2009** (Trans. AMS 361, 3483–3500). The analogous object is the Mordell-integral term of Thm 2.1 (p. 3488, the sums over $\nu\bmod k$ of $I_{a,c,k,\nu}$). It is bounded in Lemma 3.1 (p. 3491): $z^{1/2}I_{a,c,k,\nu}(z)\ll k\,n^{1/4}g_{a,c,k,\nu}$, with $g$ a reciprocal distance to the poles of $H_{a,c}$.
- **Bringmann–Mahlburg** (p. 1160, Lemma 3.1(1), with the bound (3.6) on p. 1161). This is the corresponding statement for $b\le0$, i.e. no principal part.
- **The common inputs.** All three use $\operatorname{Re}(1/z)\ge k/2$ ((3.3) there) and a lower bound for a hyperbolic denominator ((3.4)–(3.5) there).
- **What changes here.** We do not Poisson-sum. The same quantity appears as the period integral $J$, and the role of "the integrand has no pole on the real line" is played by the cuspidality of $g$ at $\rho$.
- **Hypotheses.** Those used are: $\operatorname{Re}z>0$ (true on the arcs), $\beta\in\mathbb Q$ (so that $g$ is a congruence cusp form), and $\beta\ne\frac12$ (so that $g\ne0$).

### 1.4 Consequences

**Theorem 3 [P].** Theorem 3 of RESULTS.md holds as stated, with error $O_\beta(n^{1/4})$, and so do Corollary 5 and the sign patterns for $n\ge n_0$.
- The remainder estimate is RESULTS §5: with Lemma 5, $\sum_{k\le N}\sum_h\int\lvert E\rvert\,d\phi\le4\sqrt N$.
- The completion of the principal-part integrals to full circles is the standard Rademacher step, done in the same setting by Bringmann 2009, proof of Thm 1.1, pp. 3494–3497. There, the integrals over the small arcs of the circle $\Gamma$ are $O(n^{-3/4})$, and the Hankel integral formula is applied; the treatment of $\sum_2$ is on p. 3497.

---

## 2. Toward $O(n^\varepsilon)$: open

What Bringmann's Lemma 3.2 (p. 3492) provides is a bound of the form
$$\sum_{h\bmod k,\ \sigma_1\le Dh'\le\sigma_2}\omega_{h,k}\,e\Big(\frac{nh+mh'}{k}\Big)\ll\gcd(24n+1,k)^{1/2}k^{1/2+\varepsilon}$$
for incomplete eta-multiplier Kloosterman sums. Inserted into the arc decomposition (her (4.2)–(4.3)), it turns the trivial $\sum_k\varphi(k)k^{-1}N^{-1/2}\asymp N^{1/2}$ into $N^\varepsilon$.

For $\mathcal O_2$ two things would be needed.
1. **[O] A Weil bound for the incomplete $\rho_V$-Kloosterman sums**, uniformly in the twist $m$ (this covers $E_{\rm hol}$). By §3.4 the complete sums are combinations of Weil-representation Kloosterman sums of $L(4c^2)$. Andersen–Anderson–Woodall's Weil bound (AA ref. [7], Thm 1.1) applies to Weil representations of odd-rank lattices under their hypothesis $m=m_0v^2$. But what is needed here is a bound for the *incomplete* sums, uniformly in the twist, and checking AAW's hypothesis for all the twisted indices was not done.
   **[N]** `weil_check.py` (`weil_check_output.md`), for ten pairs $(\beta,n)$ with $c\le13$, $n\le1000$ and all odd $k\le1500$:
   - $\lvert A_{k,\lambda}(\beta;n)\rvert\le2.34\sqrt{k\gcd(n,k)}$;
   - $\lvert A_{k,\lambda}(\beta;n)\rvert\le0.67\,d(k)\sqrt k$, with the ratio equal to $0.500$ in 8 of the 10 cases.

   This is a Lehmer-type bound, consistent with $B=\frac12$ (individual Weil bound). It is not proved.
2. **[O] Cancellation in $h$ for the period-integral part.** Split $J$ by residues: $J=\sum_{r\bmod M}e(-r^2h_2/2k_2)\varphi(r)\mathcal I_r(z)$, with $M=\operatorname{lcm}(2k_2,2c)$ and $\mathcal I_r$ independent of $h$. Each $\mathcal I_r$ is $O(1)$, but there are $\asymp k$ of them. A Weil bound for each $r$ separately therefore gives only $k^{3/2+\varepsilon}$ per $k$, which is no better than the trivial bound.
   What is needed is to evaluate the $r$-sum as a Gauss sum first, $\approx\sqrt k\,(\frac hk)$ times a smooth factor, and then to apply a Salié-type bound to the $h$-sum. This is the analogue of Bringmann's estimate of $\sum_3$ (p. 3497). It was not carried out.

So the error term in Theorem 3 remains $O(n^{1/4})$ as proved. The numerics of RESULTS §6.1 (errors $<1$ at $K=\sqrt n$) suggest $O(n^\varepsilon)$.

---

## 3. Conjecture 4: the exact formula

Throughout §3, $c\ge3$ is **odd** and $\beta=j/c$ with $\gcd(j,c)=1$. *Revised 2026-12-19 after the referee report `referee_m2_rank.md`.* The cancellation step is now a literal citation of Andersen–Anderson Thm 5.1 for the Weil representation of $L(4c^2)$ (Lemma 3.2), and Lemma 3.6 no longer rests on any numerical input.

### 3.1 The representation $\rho_V$

Let $(x,y)$ run over the primitive $c$-torsion pairs mod $c$, taken modulo $(x,y)\sim(-x,-y)$. Put $a=x/c$ and $b=y/c$, and define three families of real-analytic functions ("slots"):
$$\begin{aligned}
E_{(x,y)}(\tau)&=X^{-(a-\frac12)^2/2}\,\tilde\mu\big(aT+b,\tfrac T2;T\big), &&T=2\tau,\\
O_{(x,y)}(\tau)&=\tfrac1{\sqrt2}\,X^{-a^2/2}\,\tilde\mu\big(aT+b,\tfrac12;T\big), &&T=\tau/2,\\
O'_{(x,y)}(\tau)&=O_{(x,y)}(\tau+1),
\end{aligned}$$
with $X=e(T)$ in each case. By [Zw, Thm 1.11(3)], $(x,y)$ and $(-x,-y)$ give proportional functions. Let $V$ be their span. The slot functions are linearly independent (Lemma 3.2(c)), so they form a basis of $V$. Let $\rho_V$ be the slash action in this basis, normalized as in Andersen–Anderson (2.3): $F(g\tau)=\phi(\tau)\rho_V(g)F(\tau)$ for $F=\sum_sf_se_s$ and $g=(\gamma,\phi)\in\mathrm{Mp}_2(\mathbb Z)$.

**Lemma 3.1.**
1. **[P]** The completed function is $\widehat G_\beta:=G_\beta-G_R=i\,e(-\frac\beta2)q^{-1/4}\tilde\mu(\beta,-\tau;2\tau)=-i\,e(\frac\beta2)\,E_{(0,j)}$. This uses Prop. 1(ii) and [Zw, Thm 1.11(1)] with $v\mapsto v+T$. Note $G_\beta=\widehat G_\beta+G_R$. Also $\widehat G_{1-\beta}=-\widehat G_\beta$, because $G_R(\beta)+G_R(1-\beta)=1$ ([Zw, Prop. 1.9(2),(3)]).
2. **[P]** $V$ is $\mathrm{Mp}_2(\mathbb Z)$-stable, and $\rho_V(S)$ and $\rho_V(T)$ are monomial matrices. This follows from [Zw, Thm 1.11(1),(2)]:
   - torsion points move by $(a,b)\mapsto(ad-bc,\,b\alpha-a\beta)$ for $\gamma=(\alpha,\beta;c,d)$;
   - $\tau\mapsto-1/\tau$ exchanges the functions of $2\tau$ with those of $\tau/2$;
   - $O'$ is mapped to itself by $\tau\mapsto(\tau-1)/(2\tau-1)$ in the variable $(\tau+1)/2$.
   So $\rho_V$ is induced from a character of the stabilizer of one slot. Its dimension is $\frac32\#\{\text{primitive pairs}\}$: 12, 36, 72, 108 and 180 for $c=3,5,7,9,11$. The referee finds 252 and 288 for $c=13,15$.
3. **Unitarity.**
   - **[P]** $\rho_V$ is unitarizable: it is isomorphic to a subrepresentation of the unitary $\rho_{L(4c^2)}$ (Lemma 3.2(d)).
   - **[N]** In fact it is unitary in the slot basis: with the factor $1/\sqrt2$ on $O$ and $O'$, every entry of $\rho_V(S)$ and $\rho_V(T)$ has modulus 1 (`rho_V.py`). Nothing below uses this.
   - **[N]** $\rho_V(S)^2=(\rho_V(S)\rho_V(T))^3=\rho_V(Z)=-i\cdot I$. **[P]** $\rho_V(Z)=-i$ also follows from $F(Z\tau)=F(\tau)=i\rho_V(Z)F(\tau)$ and the independence of the slots.
4. **[P] Level.** For every $\gamma\in\Gamma(16c^2)$, $\rho_V(s_\theta(\gamma))=I$, where $s_\theta(\gamma)=(\gamma,j_\theta(\gamma,\tau))$ and $j_\theta(\gamma,\tau)=\theta(\gamma\tau)/\theta(\tau)=(\frac cd)\sqrt{c\tau+d}$ (for $d\equiv1\bmod4$). Equivalently, every $f\in V$ satisfies $f(\gamma\tau)=j_\theta(\gamma,\tau)f(\tau)$ on $\Gamma(16c^2)$.
   - *Proof:* Lemma 3.2(e).
   - *Independent proof:* `unitary_proof.md`, Theorem 5.6. It writes each slot as $h_x\circ M$ with $M\in\{\mathrm{diag}(2,1),\mathrm{diag}(1,2),(\begin{smallmatrix}1&1\\0&2\end{smallmatrix})\}$ and $h_x$ a torsion value of $\tilde\mu$. It proves $h_x(\gamma\tau)=j_\theta h_x$ on $\Gamma(8c^2)$ (its Prop. 5.5, from Zwegers Thm 1.11 and the eta–theta comparison $v_\eta^{-3}\sqrt{c\tau+d}=j_\theta$ on $\Gamma(8)$, its Lemma 5.2(b)), and then conjugates by $M$, which costs a factor 2.
   - *The two arguments agree.* Both give $\rho_V\circ s_\theta=1$ on $\Gamma(16c^2)$. Both identify the $E$-slots as the reason $\Gamma(8c^2)$ does not suffice: PROOF.md §5.3 "Sharpness", and the referee's numerics (only 3–8 of 12 elements of $\Gamma(8c^2)$ act trivially). They use disjoint inputs: Shimura's theta transformation and the shadow map here, versus the torsion lemma and $\eta^3$ there.
   - **[N]** The order of $\rho_V(T)$ is exactly $16c^2$ (`rho_V.py`, $c\le11$; referee $c\le15$), so the level is exactly $16c^2$. Random elements of $\Gamma(16c^2)$ give $\rho_V(\tilde\gamma)=(\frac cd)I$ to $5\cdot10^{-27}$.

### 3.2 The shadow embedding $\rho_V\hookrightarrow\rho_{L(4c^2)}$

Let $L=L(4c^2)=(\mathbb Z,\langle x,y\rangle=-8c^2xy)$. This is AA's lattice $L(N)$ with $N=4c^2$: $L'/L=\mathbb Z/8c^2$ and $q(h)=-h^2/16c^2$. Let $L^-=(\mathbb Z,+8c^2xy)$, so that $\rho_{L^-}=\overline{\rho_L}$. Put
$$\theta_h(\tau)=\sum_{r\equiv h\,(8c^2)}r\,q^{r^2/16c^2},\qquad \Theta=\sum_h\theta_he_h .$$
These are AA's $\theta_{N,h}$, the shadows of the components of forms in $H_{1/2}(\rho_L)$ (AA §2.2). One has $\Theta\in M_{3/2}(\rho_{L^-})$ (Borcherds, Invent. Math. 132 (1998), Thm 4.1, for the lattice $L^-$ with the harmonic polynomial $x$).

Also $\theta_{-h}=-\theta_h$ and $\theta_0=\theta_{4c^2}=0$. The $\theta_h$ with $1\le h<4c^2$ are linearly independent: their leading exponents $h^2/16c^2$ are distinct.

**Lemma 3.2.**

**(a) Shadow formulas [P].** Up to a nonzero constant for each slot, $\xi_{1/2}f_s=\sum_r\epsilon_s(r)\,r\,q^{r^2/16c^2}$ with:

| slot | support | $\epsilon_s(r)$ |
|---|---|---|
| $E_{(x,y)}$ | $r\equiv4x\pmod{4c}$ | $e\big(r(2y-c)/8c^2\big)$ |
| $O_{(x,y)}$ | $r\equiv2x+c\pmod{2c}$ | $e\big(ry/2c^2\big)$ |
| $O'_{(x,y)}$ | as $O_{(x,y)}$ | $e\big(ry/2c^2\big)\,e\big(r^2/16c^2\big)$ |

$\epsilon_s(r)$ depends only on $r\bmod 8c^2$, so $\xi f_s$ is a combination of the $\theta_h$.

*Proof.*
1. A slot is a constant times $X^{-A^2/2}\tilde\mu(u,v;T)$ with $u-v=AT-B$:
   - $E$: $A=a-\frac12$, $B=-b$;
   - $O$: $A=a$, $B=\frac12-b$.
2. By §1.2, step 1 (that is, [Zw, Thm 1.16(1)] for arbitrary real $A$), its non-holomorphic part is a constant times $\int_{-\bar T}^{i\infty}g_{A+\frac12,B+\frac12}(w)(-i(w+T))^{-1/2}dw$. The factor $X^{-A^2/2}$ cancels $e^{\pi iA^2T}$.
3. Applying $\xi$ gives a constant times $\sum_{\nu\in A+\frac12+\mathbb Z}\nu\,e(-\nu(B+\tfrac12))e^{\pi i\nu^2T}$.
4. Substitute:
   - $E$: $T=2\tau$ and $r=4c\nu=4(x+cm)$, so $e^{2\pi i\nu^2\tau}=q^{r^2/16c^2}$ and the phase is $e(-\frac r{4c}(\frac12-\frac yc))=e(\frac r{4c}\cdot\frac{2y-c}{2c})$.
   - $O$: $T=\tau/2$ and $r=2c\nu=2x+c+2cm$, with phase $e(-\nu)e(ry/2c^2)$, where $e(-\nu)$ is constant on the support.
   - $O'$: $\xi$ commutes with $\tau\mapsto\tau+1$, which multiplies $q^{r^2/16c^2}$ by $e(r^2/16c^2)$. $\square$

**[N]** `shadow_embedding.py` (A): $\xi f_s/(\text{this combination})$ is constant to $1.5\cdot10^{-16}$ (finite differences) for 12 slots, $c=3,5$. The referee's independent check agrees to $10^{-14}$, with the same formulas up to slot constants.

**(b) Injectivity [P, every odd $c$].** The matrix $C$ of coefficients of $\xi f_s$ in the basis $\{\theta_h\}_{1\le h<4c^2}$ has full row rank $\dim V$.

*Proof.* Using $\theta_{-h}=-\theta_h$, the coefficient of $\theta_h$ in the row of $s$ is $\epsilon_s(h)-\epsilon_s(-h)$, with $\epsilon_s$ extended by $0$ off the support.

1. **The supports split the slots into blocks.**
   - $E$-supports have $4\mid r$; $O$- and $O'$-supports have $r$ odd.
   - Since $c$ is odd, $r\equiv4x\pmod{4c}$ determines $x\bmod c$, and $r\equiv2x+c\pmod{2c}$ determines $x\bmod c$.
   - For $x\not\equiv0$ the class of $x$ and the class of $-x$ are different and are negatives of each other. Each slot class $\{\pm(x,y)\}$ contributes rows supported on one of the two. Rewriting $(-x,-y)$ as $(x,y)$ (a nonzero constant), all rows with first coordinate $\pm x$ live on the support of $x$, and no folding $h\leftrightarrow-h$ occurs inside it.
   - So the matrix is block diagonal, with one block per family type ($E$, or $O\cup O'$) and per $\{\pm x\}$. It suffices to treat each block.
2. **$E$-block, $x\ne0$.** Parametrize the support by $m\bmod 2c$, $r=4(x+cm)$. The row of $(x,y)$ is a constant times $m\mapsto e(m(2y-c)/2c)$. These are distinct characters of $\mathbb Z/2c$ for distinct $y\bmod c$, because $2y-c$ is distinct mod $2c$. So they are independent.
3. **$O\cup O'$-block, $x\ne0$.**
   - Parametrize by $m\bmod 4c$, $r=r_0+2cm$ with $r_0=2x+c$. The $O$-row of $(x,y)$ is a constant times $\chi_y(m)=e(my/c)$, which is $c$-periodic. The $O'$-row is a constant times $\varphi(m)\chi_y(m)$, with $\varphi(m)=e(r^2/16c^2)$.
   - Since $(r+2c^2)^2-r^2=4c^2r+4c^4$, we get $\varphi(m+c)=\varphi(m)\,e(\frac r4+\frac{c^2}4)=\kappa(-1)^m\varphi(m)$, with $\kappa=e(\frac{2x+c+c^2}4)=\pm1$. Here $2x+c+c^2$ is even, and $e(\frac{cm}2)=(-1)^m$ because $c$ is odd.
   - Suppose $\sum_ya_y\chi_y+\varphi\sum_yb_y\chi_y=0$ on $\mathbb Z/4c$, and write $A=\sum a_y\chi_y$, $B=\sum b_y\chi_y$. Both are $c$-periodic. Comparing $m$ with $m+c$ gives $\varphi(m)(\kappa(-1)^m-1)B(m)=0$.
   - So $B(m)=0$ for every $m$ of the parity with $\kappa(-1)^m=-1$. Since $c$ is odd, every residue class mod $c$ contains integers of both parities. Hence $B\equiv0$, so $b=0$, then $A\equiv0$ and $a=0$.
4. **$x=0$.** Here $\gcd(y,c)=1$, and $y$ is taken up to sign. The supports $r\equiv0\pmod{4c}$ ($E$) and $r\equiv c\pmod{2c}$ ($O,O'$) are self-negative, and folding gives:
   - $E_{(0,y)}$: a constant times $\sin(\pi mk/c)$, with $r=4cm$, $m\bmod2c$ and $k=c-2y$. Distinct $y$ up to sign give distinct $\pm k$ with $0<k<c$, $k$ odd.
   - $O_{(0,y)}$: a constant times $\sin(\pi(2m+1)y/c)$, with $r=c(2m+1)$, $m\bmod 4c$. Replacing $y$ by $-y$ only changes the sign. Distinct $y$ up to sign, $1\le y\le\frac{c-1}2$, give distinct frequencies.
   - $O'_{(0,y)}$: $\varphi(m)$ times the $O$-row, since $\varphi(-r)=\varphi(r)$.

   The sines with distinct frequencies $\pm k$ (resp. $\pm y$) are combinations of distinct characters, hence independent. For the $O\cup O'$ block, the parity argument of step 3 applies verbatim. The sines are $c$-periodic in $m$, and $\varphi(m+c)/\varphi(m)=e(c(2m+1+c)/4)=\kappa'(-1)^m$ with $\kappa'=\pm1$. $\square$

**[N]** `shadow_embedding.py` (B): exact rank mod $p\equiv1\ (16c^2)$ equals $\dim V$ for every odd $c\le25$ (dimensions up to 900). The referee did the same for $c\le15$.

**(c) The slots are independent, and $\xi|_V$ is injective [P].** $\xi$ is conjugate-linear. If $\sum a_sf_s=0$ or $\xi(\sum a_sf_s)=0$, then $\sum\bar a_s\,C_{s,\cdot}=0$, so $a=0$ by (b).

**(d) The embedding [P].** Let $F=\sum_sf_se_s$.
1. For any $g=(\gamma,\phi)\in\mathrm{Mp}_2(\mathbb Z)$ and real-analytic $f$, $\xi_k(f|_kg)=(\xi_kf)|_{2-k}g$ with the **same** $\phi$. Indeed, $\partial_{\bar\tau}$ of $\phi^{-2k}f\circ\gamma$ is $\phi^{-2k}(\partial_{\bar\tau}f)\circ\gamma\cdot\overline{(c\tau+d)}^{-2}$, and $y^k=\operatorname{Im}(\gamma\tau)^k\lvert c\tau+d\rvert^{2k}=\operatorname{Im}(\gamma\tau)^k\phi^{2k}\bar\phi^{2k}$.
2. Hence $\xi F(g\tau)=\phi^3\,\overline{\rho_V(g)}\,\xi F(\tau)$. Since $\xi F=C\Theta$ (with $C$ extended to the odd vectors), also $C\Theta(g\tau)=\phi^3C\rho_{L^-}(g)\Theta$. By the independence of the $\theta_h$ (on the odd part, which $\rho_{L^-}$ preserves), $C\rho_{L^-}(g)=\overline{\rho_V(g)}C$, i.e.
$$\bar C\,\rho_L(g)=\rho_V(g)\,\bar C\qquad\text{on }\mathbb C[L'/L]^{\rm odd}.$$
3. $\bar C$ is surjective onto $\mathbb C^{\dim V}$ by (b). Let $U:=(\ker\bar C)^\perp\cap\mathbb C[L'/L]^{\rm odd}$. It is $\rho_L$-stable, since $\rho_L$ is unitary and $\ker\bar C$ is stable. Then $\iota:=(\bar C|_U)^{-1}:\mathbb C^{\dim V}\to U$ is an isomorphism with $\iota\,\rho_V(g)=\rho_L(g)\,\iota$.

   So **$\rho_V\cong\rho_L|_U$**, and $\iota F\in H_{1/2}(\rho_{L(4c^2)})$ is a vector-valued harmonic Maass form for a genuine Weil representation, with values in $U$.

**(e) Level [P].**
- Write $\gamma=(a_\gamma,b_\gamma;c_\gamma,d_\gamma)\in\Gamma(16c^2)$, to avoid a clash with the modulus $c$. Shimura, Ann. of Math. 97 (1973), **Prop. 2.1** (p. 456), applies with $n=1$, $P(m)=m$ and $N=A=8c^2$, so that $\frac{A}{2N^2}m^2=\frac{m^2}{16c^2}$ and $Ah\equiv0\ (N)$. Its hypotheses $b_\gamma\equiv0\ (2)$ and $c_\gamma\equiv0\ (2N)$ hold, and $a_\gamma\equiv1\ (N)$ gives $\theta(\,\cdot\,;a_\gamma h)=\theta_h$. It gives
$$\theta_h(\gamma\tau)=e\big(\tfrac{a_\gamma b_\gamma h^2}{16c^2}\big)\big(\tfrac{8c^2}{d_\gamma}\big)\big(\tfrac{2c_\gamma}{d_\gamma}\big)\varepsilon_{d_\gamma}^{-1}(c_\gamma\tau+d_\gamma)^{3/2}\theta_h(\tau)=\big(\tfrac{c_\gamma}{d_\gamma}\big)(c_\gamma\tau+d_\gamma)^{3/2}\theta_h(\tau)=j_\theta(\gamma,\tau)^3\,\theta_h(\tau).$$
  The simplification uses three facts:
  - $16c^2\mid b_\gamma$, so the exponential is 1;
  - $(\frac{8c^2}{d_\gamma})(\frac{2c_\gamma}{d_\gamma})=(\frac2{d_\gamma})^2(\frac{c^2}{d_\gamma})(\frac{c_\gamma}{d_\gamma})=(\frac{c_\gamma}{d_\gamma})$, since $\gcd(c,d_\gamma)=1$;
  - $\varepsilon_{d_\gamma}=1$, since $d_\gamma\equiv1\ (4)$.
  Shimura states this for $d<0$ and obtains $d>0$ via $-\gamma$.
- So $\theta_h|_{3/2}s_\theta(\gamma)=\theta_h$. For $f\in V$, by (d)1 the function $f|_{1/2}s_\theta(\gamma)-f\in V$ has shadow $(\xi f)|_{3/2}s_\theta(\gamma)-\xi f=0$, hence vanishes by (c). This is Lemma 3.1(4). $\square$

### 3.3 The harmonic Maass form

$F=\sum_sf_se_s\in H_{1/2}(\rho_V)$, and $\iota F\in H_{1/2}(\rho_L)$.
- **[P]** Each $f_s$ is harmonic: it is a slash-image of some $\widehat G_{\beta'}$, which is holomorphic plus the non-holomorphic Eichler integral of a weight-$\frac32$ theta function (Prop. 1.1).
- **[P]** The shadows are cusp forms (Lemma 3.2(a); §1.3).
- **[P]** The principal parts are given by Theorem 2. Write $F^+(\tau)=\sum_{\lambda<0}e(\lambda\tau/2)P_\lambda+O(1)$ with $P_\lambda\in\mathbb C^{\dim V}$.
  - $P_\lambda$ is supported on $O,O'$-slots; $E$-slots carry no principal part (even $k$).
  - For $O,O'$-slots with first coordinate $a$, the exponents are $\frac12\Lambda$ with $\Lambda=\{-\theta+E\}\cap(-\infty,0)$ and $\theta=\frac12(a-\frac12)^2$.
  - $F(\tau+1)=\rho_V(T)F(\tau)$ forces $\rho_V(T)P_\lambda=e(\lambda/2)P_\lambda$.
- The $\widehat G_\beta$-slot $\alpha_0$ has constant term $\frac1{1-\zeta}-\frac12$ and no principal part. Also $\rho_V(T)e_{\alpha_0}=e_{\alpha_0}$, and row $\alpha_0$ of $\rho_V(T)$ is $e_{\alpha_0}^T$, since $\widehat G_\beta$ has integer exponents.

### 3.4 The Kloosterman sums of Conjecture 4 are Weil-representation Kloosterman sums of $L(4c^2)$

**Normalization.** As in AA (4.1), or `unitary_proof.md` (0.1), for $\rho(T)$-eigenvectors $v,w$ with eigenvalues $e(\tilde m)$ and $e(\tilde n)$:
$$S^{\rho,k}_{v,w}(\tilde m,\tilde n,c)=e\Big(-\frac{{\rm sgn}(c)k}4\Big)\sum_{d\bmod c}^{*}\big\langle\rho(\tilde\gamma)^{-1}v,w\big\rangle\,e\Big(\frac{\tilde ma+\tilde nd}c\Big),$$
where $\gamma=(a,b;c,d)$ and $\tilde\gamma$ is its lift with the principal branch. For basis vectors this is AA's $S_{\alpha,\beta}$, since $\langle\rho(\tilde\gamma)^{-1}e_\alpha,e_\beta\rangle=\overline{\rho_{\alpha\beta}(\tilde\gamma)}$.

**The identity.** Fix odd $k$ and $h\bmod k$ with $(h,k)=1$. Put $\gamma_h=(2h_2',B;k,-h)$, so that $a_h=2h_2'$, $d_h=-h$ and $\gamma_h\tau=(2h_2'+i/z)/k$.

From $F(\tau)=(iz)^{-1/2}\rho_V(\tilde\gamma_h)^{-1}F(\gamma_h\tau)$ and Lemma 3.1(1), the principal part of $\widehat G_\beta$ at $h/k$ is
$$-i\,e(\tfrac\beta2)\,e(-\tfrac18)\,z^{-1/2}\sum_\lambda e\big(\tfrac{\lambda h'}k\big)e^{\pi\lvert\lambda\rvert/kz}\,\big(\rho_V(\tilde\gamma_h)^{-1}P_\lambda\big)_{\alpha_0}.$$
Comparing with Theorem 2, $C_\lambda=\frac{c_\lambda}{\sqrt2}e(\Phi-\frac18+\frac{\lambda h'}k)$, gives $c_\lambda(h,k)e(\Phi_{h,k})=-i\sqrt2\,e(\frac\beta2)\big(\rho_V(\tilde\gamma_h)^{-1}P_\lambda\big)_{\alpha_0}$.

**Moving to $\rho_L$.** The coordinate functional $x\mapsto x_{\alpha_0}$ on $\mathbb C^{\dim V}$, transported to $U$ by $\iota$ and extended by $0$ on $U^\perp$, is $u\mapsto\langle u,w_0\rangle$ for a unique $w_0\in U$ (Riesz, standard inner product of $\mathbb C[L'/L]$). Since row $\alpha_0$ of $\rho_V(T)$ is $e_{\alpha_0}^T$, we have $\rho_L(T)w_0=w_0$. Hence, with no unitarity of $\rho_V$ in the slot basis needed,
$$\boxed{A_{k,\lambda}(\beta;n)=-i\sqrt2\,e(\tfrac\beta2)\,S^{\rho_L,\frac12}_{\iota P_\lambda,\;w_0}\big(\tfrac\lambda2,\,n,\,k\big)=-i\sqrt2\,e(\tfrac\beta2)\;\overline{S^{\rho_{L^-},-\frac12}_{\overline{\iota P_\lambda},\;\overline{w_0}}\big(\tfrac{\lvert\lambda\rvert}2,\,-n,\,k\big)}.}\tag{3.1}$$
The second form uses $\overline{S^{\rho,k}_{v,w}(\tilde m,\tilde n,c)}=S^{\bar\rho,-k}_{\bar v,\bar w}(-\tilde m,-\tilde n,c)$, which is immediate from the definition. **Its first index $\lvert\lambda\rvert/2$ is positive and its second index $-n$ is negative.** This is the setting of AA's Lemmas 5.4–5.5, where $P_{\alpha,m}\in L^2$ requires $\tilde m>0$. The first form is already literally AA's sum (AA (4.1) carries the conjugate $\overline{\rho_{\alpha\beta}}$), with indices $(\lambda/2,n)$. The second form is the one to which AA's proof applies.

**The change to a $\rho(T)$-eigenbasis, written out.**
1. **In $V$.** $\rho_V(T)$ permutes each $T$-orbit of slots cyclically:
   $$s_0=O_{(a,b)}\to O'_{(a,b)}\to O_{(a,a+b)}\to\cdots\to O'_{(a,b+(c-1)a)}\to s_0,$$
   with $\rho_V(T)e_{s_i}=\omega_ie_{s_{i+1}}$ (indices mod $2c$) and $\prod_i\omega_i=e(\varepsilon)$, the scalar of $\rho_V(T^{2c})$ on $s_0$. For $t=0,\dots,2c-1$ put $\xi_t=e(\frac{\varepsilon+t}{2c})$ and
   $$v_t=\frac1{\sqrt{2c}}\sum_{i=0}^{2c-1}\xi_t^{-i}\,\omega_0\cdots\omega_{i-1}\,e_{s_i}.$$
   A one-line reindexing gives $\rho_V(T)v_t=\xi_tv_t$, using $\xi_t^{2c}=e(\varepsilon)$.
   - The $v_t$ are orthonormal in the slot inner product, because the $\omega_i$ are unimodular [N]. Orthonormality is not needed for (3.1).
   - $E$-orbits are treated the same way.
   - $P_\lambda\in\operatorname{span}\{v_t:\xi_t=e(\lambda/2)\}$.
2. **In $\mathbb C[L'/L]$.** $\rho_L(T)$ is already diagonal, $\rho_L(T)e_h=e(-h^2/16c^2)e_h$. Write $\iota P_\lambda=\sum_hx_he_h$, supported on the $h$ with $-h^2/16c^2\equiv\lambda/2\pmod1$, and $w_0=\sum_{h'}y_{h'}e_{h'}$, supported on $h'\equiv0\pmod{4c}$. Then
   $$S^{\rho_L}_{\iota P_\lambda,w_0}=\sum_{h,h'}x_h\bar y_{h'}\,S^{L}_{h,h'}(\tfrac\lambda2,n,k).$$
   Every term is one of AA's sums for $L(4c^2)$, with compatible indices ($\frac\lambda2\in q(h)+\mathbb Z$, $n\in q(h')+\mathbb Z$).
3. Only odd $k$ occur. For even $k$, row $\alpha_0$ of $\rho_V(\tilde\gamma)^{-1}$ points to an $E$-slot, so $(\rho_V(\tilde\gamma)^{-1}P_\lambda)_{\alpha_0}=0$.

**[N]** `rho_V.py` item (3) checks the termwise identity behind (3.1): the factor $\mathcal K_{h,k}$ of Lemma 3 against the $\rho_V$-entry computed from words in $S,T$.

| $c$ | cusps checked | max difference |
|---|---|---|
| 3 | 336 | $2\cdot10^{-28}$ |
| 5 | 1612 | $6\cdot10^{-28}$ |
| 7 | 2418 | $6\cdot10^{-28}$ |
| 9 | 2418 | $6\cdot10^{-28}$ |
| 11 | 4030 | $6\cdot10^{-28}$ |

These are all cusps with $k\le40$ ($k\le25$ for $c=3$). The referee confirms this independently at 5080 cusps for $c\le15$, to $1.4\cdot10^{-21}$.

### 3.5 Cancellation: Andersen–Anderson Theorem 5.1, cited literally

**The cited theorem.** Andersen–Anderson, arXiv:2509.02777, **Theorem 5.1** (p. 24), applied to the even lattice $L^-=(\mathbb Z,8c^2xy)$, its Weil representation $\rho_{L^-}=\overline{\rho_{L(4c^2)}}$, and weight $k=-\frac12$:
$$\sum_{0<\lvert c\rvert\le x}\frac{S_{h,h'}(\tilde m,\tilde n,c)}{\lvert c\rvert}=\sum_ja_jx^{e_j}+O(x^{B/3+\varepsilon}).$$

| hypothesis | here |
|---|---|
| $L$ an even lattice, $\rho_L$ its Weil representation | $L^-$, rank 1. **[C]** literal. |
| weight consistency (2.4): $k+\frac12(b^--b^+)\in\mathbb Z$ | $-\frac12+\frac12(0-1)=-1$. |
| index compatibility $\tilde m\in q(h)+\mathbb Z$, $\tilde n\in q(h')+\mathbb Z$ | $\tilde m=\lvert\lambda\rvert/2\equiv h^2/16c^2$ and $\tilde n=-n\equiv0$, on the supports of $\overline{\iota P_\lambda}$ and $\overline{w_0}$ (§3.4). |
| first index positive (AA Lemmas 5.4–5.5) | $\tilde m=\lvert\lambda\rvert/2>0$, $\tilde n=-n<0$. |
| $B=\limsup\log\lvert S\rvert/\log c$ | $B\le1$ trivially, since $\lvert\rho_{\alpha\beta}\rvert\le1$ by unitarity. So the error is $O(x^{1/3+\varepsilon})$. No Weil bound is needed, so Cor. 5.2's fundamental-discriminant hypothesis plays no role. |
| the term $e_1=\frac12$ ($\lambda_1=\frac3{16}$) | $a_1\propto\sum_\ell c_{h\ell}(\tilde m)c_{h'\ell}(\tilde n)$ (AA (5.9)) over an orthonormal basis of the $\frac3{16}$-eigenspace of $\Delta_{-1/2}$ on $L^2_{-1/2}(\rho_{L^-})$. **That eigenspace contains all $y^{1/4}\overline F$ with $F\in M_{1/2}(\rho_L)$ holomorphic, cusp forms or not.** Non-cuspidal holomorphic forms of weight $\frac12$ are in $L^2$, since $\int^\infty y^{1/2-2}dy<\infty$. AA's remark that this eigenvalue occurs "iff a holomorphic cusp form exists" passes over these residual forms. They do not matter: every such $u_\ell=y^{1/4}\bar F$ has modes only at indices $\le0$, so $c_{h\ell}(\tilde m)=0$ for $\tilde m>0$, and $a_1=0$ whether or not $F$ is cuspidal. **[P]** Same argument as `unitary_proof.md` §3.4 and the precedent `circle_method/overpartition_spt_gaps.md` §1.3. |
| exceptional eigenvalues in $(\frac3{16},\frac14)$ | finitely many, each $e_j<\frac12$. **[C]** |
| sum over $\pm c$ | AA (4.2), read on the rendered page (the text extraction drops the overlines), is $S_{\alpha,\beta}(\tilde m,\tilde n,c)=\overline{S_{\alpha,\beta}(\tilde m,\tilde n,-c)}$ for basis vectors, **not** $S(-c)=S(c)$. So for a basis pair Thm 5.1 bounds $\sum_{0<\lvert c\rvert\le x}S_{h,h'}(c)/\lvert c\rvert=2\operatorname{Re}\sum_{0<c\le x}S_{h,h'}(c)/c$, i.e. only the **real part**. This is why AA's Cor. 5.2 is stated for $\operatorname{Re}S$. **[C]** The realness argument below closes the gap. **[P]** |

**Realness of odd-vector sums [P].** For $L^-$, (2.2) gives $\rho_{L^-}(Z)e_h=\rho_{L^-}(S)^2e_h=-i\,e_{-h}$.
- For $c>0$ the principal lift of $-\gamma$ is $Z^{-1}\tilde\gamma$. Combining this with (4.2) gives
$$S_{-h,h'}(\tilde m,\tilde n,c)=-\overline{S_{h,h'}(\tilde m,\tilde n,c)}.$$
  Note that $q(-h)=q(h)$, so the indices are compatible.
- Hence for the odd vector $e_h-e_{-h}$, $S_{e_h-e_{-h},\,e_{h'}}(c)=S_{h,h'}(c)-S_{-h,h'}(c)=2\operatorname{Re}S_{h,h'}(c)$ is **real**.
- $\overline{\iota P_\lambda}$ lies in the odd part $\mathbb C[L'/L]^{\rm odd}$, because $U\subset\mathbb C[L'/L]^{\rm odd}$ by construction (Lemma 3.2(d)). Write $\overline{\iota P_\lambda}=\sum_{h\in H}x_h(e_h-e_{-h})$ over a half-system $H$, and $\overline{w_0}=\sum_{h'}y_{h'}e_{h'}$. Then
$$S^{L^-}_{\overline{\iota P_\lambda},\,\overline{w_0}}\big(\tfrac{\lvert\lambda\rvert}2,-n,k\big)=\sum_{h\in H}\sum_{h'}x_h\,\bar y_{h'}\cdot2\operatorname{Re}S^{L^-}_{h,h'}\big(\tfrac{\lvert\lambda\rvert}2,-n,k\big),$$
  a fixed complex combination of real sums. Each satisfies $\sum_{k\le x}2\operatorname{Re}S_{h,h'}(k)/k=\sum_{0<\lvert k\rvert\le x}S_{h,h'}(k)/\lvert k\rvert$, the left side of Thm 5.1.
- Equivalently, for the actual combination in (3.1) one has $S(-k)=S(k)$. This is `unitary_proof.md`, Lemma 1.1(2) and Remark 1.2: $\rho(Z)$ is the scalar $e(-k/2)=e(\frac14)$ on the odd part, and that is exactly the condition there.

**[N]** `realness_check.py` (`realness_check_output.md`) uses AA's literal (4.1) and Shintani's formula, for $L^-$ with $c=3,5$ and $\lvert C\rvert\le12$:
- $\max\lvert S(-C)-\overline{S(C)}\rvert\le1.2\cdot10^{-17}$, while $\max\lvert S(-C)-S(C)\rvert$ reaches $1.5$ for basis pairs;
- $\max\lvert S_{-h,h'}+\overline{S_{h,h'}}\rvert\le6\cdot10^{-18}$;
- for odd vectors, $\lvert\operatorname{Im}S\rvert\le5\cdot10^{-18}$ and $\lvert S(-C)-S(C)\rvert\le1.5\cdot10^{-17}$;
- for the actual vectors of (3.1) ($c=3$: $T$-eigencomponents of $\overline{\iota e_s}$ for the 8 $O,O'$-slots, and $\overline{w_0}$; 112 cases), $\lvert S(-C)-S(C)\rvert\le3\cdot10^{-19}$, and $\iota e_s$ is exactly odd.

**Conclusion [C+P].** There is $\delta=\delta(c)>0$ with $\sum_{k\le x}\operatorname{Re}S^{L^-}_{h,h'}(\lvert\lambda\rvert/2,-n,k)/k\ll_{\lambda,n}x^{1/2-\delta}$ for all $h,h'$ (Thm 5.1). By the realness argument and (3.1), $\sum_{k\le x,\ k\ \rm odd}A_{k,\lambda}(\beta;n)/k\ll x^{1/2-\delta}$.

**Independent support for the non-Weil route** (no longer needed, but it gives the same conclusion).
- Sun, arXiv:2406.06294, §6 (**Thm 6.1**, **Cor. 6.2**), proves this Goldfeld–Sarnak statement for his non-Weil vector-valued multiplier $\mu_p$ on $\Gamma_0(p)$. That includes the error $x^{1/3+\varepsilon}$ from the trivial bound, and the removal of the $x^{1/2}$ term by the sign of the index.
- `unitary_proof.md`, Theorem A (§3, especially §3.1 reduction to $\tilde m>0>\tilde n$, §3.4 the bottom eigenvalue, §3.5 Perron), proves it for an arbitrary finite-dimensional unitary representation of $\mathrm{Mp}_2(\mathbb Z)$ with $\rho(Z)=e(-k/2)$. It is self-contained where AA §5 is a sketch, and it is currently being refereed.
- Both apply directly to $\rho_V$. The embedding of §3.2 makes either route optional.

### 3.6 Poincaré series and the difference $D$

All objects are now $U$-valued forms for the Weil representation $\rho_L$.

Let $P:=\sum_\lambda P^{\rho_L}_{\iota P_\lambda}(\tau,\frac34)$ be the harmonic Maass–Poincaré series of weight $\frac12$ for $\rho_L$ whose principal part is that of $\iota F$. Here $P_v(\tau,s)=\sum_{g\in\langle T,Z\rangle\backslash\mathrm{Mp}_2(\mathbb Z)}(\ldots)\rho_L(g)^{-1}v$ for a $\rho_L(T)$-eigenvector $v$ with negative index. It is $U$-valued, because $U$ is $\rho_L$-stable.
- **[C]** It exists, as the analytic continuation to $s=\frac34$, with no pole there. The residue would be proportional to coefficients of the $\frac3{16}$-eigenfunctions at a negative index, which vanish as in §3.5. References:
  - AA Prop. 5.3 (Hejhal, LNM 1001, Ch. 9) and Fay, J. reine angew. Math. 293/294 (1977), literally for $\rho_L$;
  - the same argument in Bringmann–Ono, Invent. 2006, §3 and Sun, Prop. 5.3;
  - a self-contained proof in `unitary_proof.md`, Theorem B (§3.6).
- **[C]** Its holomorphic coefficient at $e(n\tau)$, paired with $w_0$, is
$$2\pi\sum_\lambda\sum_{k>0}\frac{S^{\rho_L}_{\iota P_\lambda,w_0}(\lambda/2,n,k)}k\Big(\frac{\lvert\lambda\rvert/2}n\Big)^{1/4}I_{1/2}\Big(\frac{4\pi\sqrt{\lvert\lambda\rvert n/2}}k\Big),$$
  with $k$ in increasing order.
  - The formula for $\operatorname{Re}s>1$ is Bruinier, LNM 1780, Thm 1.9 (Weil representation, literal).
  - The limit $s\to\frac34^+$ is taken term by term, as in Ahlgren–Andersen, arXiv:1504.02500, §5, eq. (5.3) and Lemma 6, using partial summation and the bound for the complex combination (3.1) from §3.5. That bound comes from Thm 5.1 for the real parts $\operatorname{Re}S_{h,h'}$, together with the realness of odd-vector sums; Thm 5.1 for basis vectors alone controls only real parts.
  - By (3.1) and $I_{1/2}(x)=\sqrt{2/\pi x}\sinh x$, after multiplying by $-i\sqrt2\,e(\beta/2)$ this is term for term the series of Conjecture 4.
- **[C]** $\iota F-P$ is harmonic, $U$-valued, has no principal part, and has cuspidal shadow. By the Bruinier–Funke pairing (Duke 125 (2004), Prop. 3.5, vector-valued for Weil representations; used in weight $\frac12$ in Bringmann–Ono, *Coefficients of harmonic Maass forms* (2012), Lemma 2.2, and Sun, Lemmas 3.4–3.5), $\xi(\iota F-P)=0$. So $\iota F-P=\iota D$ with $D\in M_{1/2}(\rho_V)$ holomorphic. An independent proof for arbitrary unitary $\rho$ is `unitary_proof.md`, Theorem C.

### 3.7 No theta correction

**Lemma 3.6 [P].** Let $c$ be odd and $\gcd(j,c)=1$. Every $D\in M_{1/2}(\rho_V)$ has vanishing $\widehat G_{j/c}$-component. The proof uses no numerical input.

*Proof.*
1. **The $S$-image slot.** By Lemma 3 at $(h,k)=(0,1)$, row $\alpha_0$ of $\rho_V(S)$ has its single nonzero entry at $s_*=O_{(c-j,0)}$. So $D_{\alpha_0}(-1/\tau)=\sqrt\tau\,\rho_{\alpha_0s_*}D_{s_*}(\tau)$, and it suffices to show $D_{s_*}=0$.
2. **The exponents of $D_{s_*}$.**
   - $\rho_V(T)$ moves $O_{(a,b)}\to O'_{(a,b)}\to O_{(a,a+b)}$, up to unimodular factors (Lemma 3.1(2)). So $T^{2c}$ is the first power fixing $s_*$, and it acts there by a scalar $e(\varepsilon)$. Hence the exponents of $D_{s_*}$ lie in $(\varepsilon+\mathbb Z)/2c$.
   - $\varepsilon$ can be read off from the explicit function $O_{(1-\beta,0)}$, whose exponents are $-\theta_1+\mathbb Z+(1-\beta)\mathbb Z$ in $T=\tau/2$, i.e. $-\theta_1/2+\frac1{2c}\mathbb Z$ in $\tau$, with $\theta_1=\frac12(\frac12-\beta)^2$.
   - So every exponent of $D_{s_*}$ is $\equiv-\frac{(c-2j)^2}{16c^2}\pmod{\frac1{2c}}$. ([N] confirmation: `rho_V.py` item (4).)
3. **Serre–Stark.** By Lemma 3.1(4), proved in Lemma 3.2(e), $D_{s_*}(\gamma\tau)=j_\theta(\gamma,\tau)D_{s_*}(\tau)$ on $\Gamma(L)$, $L=16c^2$. Then $D_{s_*}(L\tau)\in M_{1/2}(\Gamma_1(L^2),\nu_\theta)$, because $(\frac Ld)=(\frac{c^2}d)=1$. By Serre–Stark (LNM 627 (1977), Theorem A), it is a combination of $\theta_{\psi,t}=\sum\psi(n)q^{tn^2}$ with $4r_\psi^2t\mid L^2$. So every exponent of $D_{s_*}$ is $tn^2/L$ with $t\mid64c^4$.
4. **Arithmetic.** Steps 2 and 3 together require $tn^2\equiv-(c-2j)^2\pmod{8c}$.
   - Mod 8 this forces $t\equiv7\pmod8$, with $t$ and $n$ odd.
   - Then $t\mid c^4$.
   - A prime $p\mid\gcd(t,c)$ would give $p\mid4j^2$, which is impossible. So $t=1$.
   - But $n^2\equiv7\pmod8$ is impossible. $\square$

**[N]** `theta_exclusion.py`: 0 solutions for all odd $c\le61$, $a=4..8$. The referee also finds 0 solutions in 3 940 triples.

### 3.8 Theorem 4 (Conjecture 4 for odd denominators)

**Theorem 4.** Let $c\ge3$ be odd, $\gcd(j,c)=1$, $\beta=j/c$ and $n\ge1$. Then
$$g_\beta(n)=\frac1{\sqrt n}\sum_{k\ \rm odd}\frac1{\sqrt k}\sum_{\lambda\in\Lambda_k}A_{k,\lambda}(\beta;n)\,\sinh\Big(\frac{2\pi\sqrt{2\lvert\lambda\rvert n}}k\Big),$$
with the sum over $k$ taken in increasing order. The series converges conditionally; its tail beyond $k$ is $O_{\beta,n}(k^{-\delta})$.

*Proof.* By §3.6 and Lemma 3.6, $\langle\iota D,w_0\rangle=D_{\alpha_0}=0$. So the coefficients $g_\beta(n)$, $n\ge1$, of $\widehat G_\beta^+=G_\beta-\frac12=-i\,e(\frac\beta2)\langle\iota F^+,w_0\rangle$ equal $-i\,e(\frac\beta2)$ times those of $\langle P,w_0\rangle$. By §3.6 these are the series above. $\square$

**Corollary.** For every odd $c\ge3$ and $n\ge1$, the exact formula for $\overline N_2(a,c;n)$ displayed under Conjecture 4 in RESULTS.md holds. Every $j/c$ reduces to $j'/c'$ with $c'\mid c$ odd, $c'\ge3$, and Zuckerman's formula covers $\overline p(n)$.

**[N]** `exact_more_c.py`: $\lvert S_{300}-g_\beta(n)\rvert\le0.079$ for $\beta$ with denominators 9, 11, 13, 15 ($n=150$ or $200$, with $g_\beta(n)$ up to $10^{14}$). The referee's independent implementation, for $c\le15$, all $a$ and $n\le300$, gives errors decreasing in $K$, down to $0.06$–$0.51$ at $K=400$. For $n$ up to 2000 the errors are $\le0.24$.

### 3.9 What remains open in §3

1. **Even denominators [O].**
   - The odd-$c$ theta-exclusion congruence has solutions for $c=6$ and $c=10$ (checked with $a=4,6$). It has none for $c=4,8,12$ and, per the referee, none for $c=14$. So no claim is made about $c\equiv2\pmod4$ in general.
   - The exponent class itself may differ for even $c$, and $\rho_V$ and the shadow embedding were not built for even $c$. There, self-paired torsion points and the boundary case $a_k=\frac12$ occur.

   Conjecture 4 for even denominators remains a conjecture (RESULTS §6.2, $\beta=\frac14,\frac16$).
2. **Uniformity in $n$ [O].** $\delta$ and the implied constant in §3.5 are not uniform in $n$, so Theorem 4 does not yield $O(n^\varepsilon)$ for the truncated series (§2).
3. **Not checked against the PDFs** (cited as used by AA, Sun and the referee): Serre–Stark LNM 627, Fay 1977, Hejhal LNM 1001, Bruinier LNM 1780. Each also has a self-contained substitute in `unitary_proof.md`, which is under refereeing.

---

## 4. Final status: what is proved and what is cited

**Proved here:**
- Lemma 5, hence Theorem 3 ($O(n^{1/4})$) and Corollary 5.
- The vector-valued realization (Lemma 3.1).
- The shadow embedding $\rho_V\hookrightarrow\rho_{L(4c^2)}$ for every odd $c$ (Lemma 3.2), and with it the level $16c^2$.
- The Kloosterman identification (3.1) with Weil-representation sums.
- The vanishing of the theta correction (Lemma 3.6).
- Theorem 4 for odd denominators.

**Cited inputs:**
1. **Zwegers' thesis:** Thm 1.11 (p. 15), Prop. 1.9 (p. 13), Def. 1.14 and Prop. 1.15 (p. 17), Thm 1.16(1) (p. 18).
2. **Bringmann–Mahlburg**, Amer. J. Math. 133 (2011), (3.3) on p. 1160. Also Lemma 3.1 (p. 1160) and Bringmann 2009, Lemma 3.1 (p. 3491), as templates.
3. **Bringmann 2009**, §4 (pp. 3494–3497): completion of the principal-part integrals.
4. **Shimura**, Ann. of Math. 97 (1973), Prop. 2.1 (p. 456). **Borcherds**, Invent. Math. 132 (1998), Thm 4.1.
5. **Andersen–Anderson**, arXiv:2509.02777, Theorem 5.1 (p. 24), for the Weil representation of $L(4c^2)^-$: literal, with $B\le1$. Independently: Sun, arXiv:2406.06294, Thm 6.1 / Cor. 6.2; `unitary_proof.md`, Theorem A.
6. **Fay 1977, Hejhal LNM 1001** (via AA Prop. 5.3): continuation. **Bruinier**, LNM 1780, Thm 1.9: Fourier expansion. **Ahlgren–Andersen**, §5: the limit $s\to\frac34$.
7. **Bruinier–Funke 2004**, Prop. 3.5: the pairing.
8. **Serre–Stark 1977**, Theorem A.
9. Unchanged from RESULTS: Proposition 1, Lemma 3, Theorem 2 (all [P] there), and Zuckerman's formula.

There is no longer any [C\*] step: every vector-valued citation is applied to a Weil representation, via Lemma 3.2.

---

## 5. Files (new in this round)

| file | content | run time |
|---|---|---|
| `lemma5_period.py` → `lemma5_period_output.md` | Prop. 1.1 (Part A, 156 cases, 34 digits) and Prop. 1.2 (Part B, arcs of order 80) | 274 s (Part A 123 s) |
| `rho_V.py c K` → `rho_V_output_c{c}.md` | construction of $\rho_V$; unitarity and relations; level; Lemma 3 = $\rho_V$-entries at all cusps $k\le K$; the slot $s_*$ and its exponent class | $c=3$: 6 s ($K=25$); 5: 30 s; 7: 56 s; 9: 72 s; 11: 147 s ($K=40$) |
| `theta_exclusion.py` → `theta_exclusion_output.md` | exhaustive check of the Lemma 3.6 congruence, odd $c\le61$ | 15 s |
| `exact_more_c.py` → `exact_more_c_output.md` | Theorem 4 partial sums at $c=9,11,13,15$ | 7 s |
| `shadow_embedding.py` → `shadow_embedding_output.md` | Lemma 3.2: (A) shadow formulas, numerically; (B) exact rank of the shadow matrix mod $p$, odd $c\le25$ | 4 s |
| `realness_check.py` → `realness_check_output.md` | §3.5: AA (4.2) with the conjugate; $S_{-h,h'}=-\overline{S_{h,h'}}$; realness of odd-vector sums; $S(-C)=S(C)$ for the actual vectors of (3.1) | 2 s |
| `weil_check.py` → `weil_check_output.md` | $\lvert A_{k,\lambda}\rvert/\sqrt{k\gcd(n,k)}$ and $\lvert A_{k,\lambda}\rvert/(d(k)\sqrt k)$ for odd $k\le1500$ | 103 s (10 processes) |

The scripts import only `zw.py`, `circle.py`, `fast.py` (and `rho_V.py`, for `shadow_embedding.py`) from this folder. The referee's independent scripts are in `referee/`; they were not modified.
