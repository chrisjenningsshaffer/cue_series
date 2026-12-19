# Closing the gaps in the proof of Theorem B (responses to referee rounds 1 and 2)

Notation as in `bcc.md` §3. $\bar a$ denotes an inverse modulo $k$, and $h'=-\bar h$. $k_0$ is the $\{2,3\}$-part of $k$, and $k=k_0k_1$. Checks are in `gaps_check.py` (→ `gaps_check_output.txt`) and `crt_check.py` (→ `crt_check_output.txt`).

## Status at a glance

| ingredient | status |
|---|---|
| G1. Explicit odd-$k$ constant $C^{\rm odd}_{h,k}$ | **Proved** from Andrews' Thm 2.1 as printed (§1). Checked at 8 cusps. The referee checked it against Andrews' printed constant for all 18,233 pairs with odd $k<300$. |
| G2. Twisted Weil bounds, complete and incomplete, for every remainder multiplier at odd $k$ with $\gcd(k,6)=1$ | **Proved** (§2), given Weil's bound and Estermann's lemma. The closed forms are checked on 24,178 pairs. |
| G3. The same bounds when $2\mid k$ or $3\mid k$, including Lemma 5(ii) and the $\xi\cdot$Mordell remainder at $4\mid k$ | **Proved** (§3, CRT factorisation lemma), at the cost of a factor $2k_0^{1/2}$. The factorisation, with the predicted twist $\beta_M$, is checked for all 449 (k, multiplier) pairs with $6\le k\le240$, $k_0,k_1>1$, and the bound for 34,653 twisted sums (`crt_check_output.txt`). |
| G4. Arc-splitting bookkeeping | **Written out** (§4), keeping the factor $\gcd(24n-1,k)^{1/2}$. The Mordell-integral bounds on complex arcs are cited precisely (Bringmann–Mahlburg, Lemma 3.1). |

**Consequence.** With G1–G4, every step of the proof of Theorem B is either proved here or cited from a published source:
- Andrews' Thms 2.1/2.2, together with the Bringmann–Mahlburg correction of 2.2;
- Rademacher's formula for $\omega_{h,k}$;
- Weil's bound;
- Estermann's device;
- Bringmann–Mahlburg Lemma 3.1, and the argument of the proofs of their Props. 3.2, 3.3;
- Rademacher's arc estimates and Bessel integral (Rademacher; Zuckerman; Rausch Prop. 2.11).

The write-up is at the level of detail of Rausch §4 and Mauth §4. Status: refereed (three rounds; `referee_bcc.md`).

## 1. The odd-$k$ constant (G1, proved)

Andrews (1966), Thm 2.1, as printed (p. 457; transcription checked by the referee against the rendered page) has the following ingredients:
- $f(e^{\pi i(h_A+iz_A)/k})$ with $h_A$ even;
- $h_Ah'_A+kk'=-1$;
- the transformed variable $\omega(e^{2\pi i(h'_A+i/z_A)/k})$;
- the constant $2\eta^{(f)}$, where
$$\eta^{(f)}=\exp\{\tfrac12\pi i(2h'_A+k'-3-3h'_Ak'+3h'_A/k)\}\,\omega_{h_A/2,k}.$$

Put $h_A=2h$, $z_A=2z$ and $H:=h'_A$. Then $q=e^{2\pi i(h+iz)/k}$, and the transformed variable is $q_1^{1/2}=e^{\pi i(2H+i/z)/k}$, i.e. $h'=2H$, which is even. The phase $\delta_1(\nu;h;2H;k)$ is exactly Lemma 2's $(-1)^\nu e(h'(\nu-3\nu^2)/2k)$.

**Claim.** $2\eta^{(f)}=2(-1)^{\frac{k-1}2}\omega_{h,k}\,e(-3\,\overline{8h}/k)$.

*Proof.* Andrews allows any $H$ with $2hH\equiv-1\pmod k$, so choose $H\equiv0\pmod4$ (CRT, $k$ odd). Then:
- $e^{\frac{\pi i}2\cdot 3H/k}=e(3(H/4)/k)$, and $H/4\equiv-\overline{8h}\pmod k$.
- $e^{\frac{\pi i}2\cdot 2H}=1$ and $e^{-\frac{\pi i}2\cdot3Hk'}=1$, since $4\mid H$.
- What remains is $e^{\frac{\pi i}2(k'-3)}$. From $kk'=-(1+2hH)$ with $1+2hH\equiv1\pmod 8$ we get $k'\equiv-k^{-1}\equiv-k\pmod 8$. So $e^{\frac{\pi i}2(k'-3)}=e^{-\frac{\pi i}{2}(k+3)}=(-1)^{(k-1)/2}$.

The variable $q_1^{1/2}$ depends only on $2H\bmod 2k$, which is the even representative of $-\bar h$ mod $2k$, so the choice $4\mid H$ is harmless. ∎

**Equivalent form.** With $\tilde h\equiv0\pmod 8$ and $h\tilde h\equiv-1\pmod k$, $C^{\rm odd}=2(-1)^{(k-1)/2}e^{3\pi i\tilde h/4k}\omega_{h,k}$. This is Mauth's constant; it holds on the class $\tilde h\equiv0\pmod8$.

**Check (G1).** The fitted constant agrees between two values of $z$ to $\le4\cdot10^{-24}$ and equals the closed form, to double precision, at $h/k=0/1$, $1/3$, $2/5$, $3/7$, $4/9$, $2/11$, $5/13$, $7/15$.

## 2. Twisted Kloosterman bounds for $\gcd(k,6)=1$ (G2, proved)

**Lemma A.** Let $\gcd(k,6)=1$, $\gcd(ch,k)=1$, and $\varepsilon_k=e^{-\pi i(k-1)/4}$. Then
$$\omega_{ch,k}=\Big(\frac{-ch}{k}\Big)\,\varepsilon_k\,e\Big(\frac{\overline{24}\,(ch-\bar c\,h')}{k}\Big).$$
*Proof.* This is Rademacher's formula for $k$ odd (Rausch (2.3)) with $(ch)'=\bar ch'$. It is valid for every $h'$ with $hh'\equiv-1\pmod k$, because changing $h'$ by $k$ changes the exponent by $(k^2-1)(h^2-1)/12\in2\mathbb Z$. Then use $h^2h'\equiv-h$ and $(k^2-1)/24\equiv-\overline{24}\pmod k$ (bcc.md §4.2). ∎

**Lemma B (closed forms of all odd-$k$ remainder multipliers).** For $\gcd(k,6)=1$:
- $M_1:=C_\xi\,\omega_{h,k}=(-1)^{\frac{k-1}2}\,e\big((\overline{24}h-7\cdot\overline{96}\,h')/k\big)$. This is the Mordell part, principal and remainder.
- $M_2:=C_{g_2}=2\,e\big((\overline{24}h+5\cdot\overline{96}\,h')/k\big)$. This is the $g_2$ remainder.
- $M_3:=C_\xi C^{\rm odd}=2\,e\big((\overline{24}h+29\cdot\overline{96}\,h')/k\big)$. This is the $\xi\cdot\omega(q_1^{1/2})$ remainder.

*Proof.*
- $M_1$: Lemma A for $\omega_{2h}^2\omega_h\omega_{4h}^{-1}$ (bcc.md Lemma 5(i)).
- $M_2$: Lemma 1 gives $C_{g_2}=2\,\omega_{2h,k}^4/(\omega_{h,k}^3\omega_{4h,k})$. The phases $e^{\pi iH/12K}$ cancel against $e^{\pi ih/12k}$, and the factors $(\delta/g)^{-1/2}$ give $1\cdot4^{-1/2}\cdot2^2=2$. The symbols give $(\frac{-h}k)^{4-3-1}(\frac4k)^{-1}=1$ and $\varepsilon_k^{0}=1$. The exponent is $\overline{24}[4(2h-\bar2h')-3(h-h')-(4h-\bar4h')]=\overline{24}h+5\cdot\overline{96}h'$.
- $M_3$: by §1, $M_3=2(-1)^{\frac{k-1}2}M_1\,e(-3\overline{8h}/k)$, and $-\overline{8h}=\bar8h'$. This gives $-7\cdot\overline{96}+36\cdot\overline{96}=29\cdot\overline{96}$. ∎

*Check (G2):* all three closed forms hold for all 24,178 pairs $(h,k)$ with $\gcd(k,6)=1$, $k<400$ (errors $\le1.2\cdot10^{-13}$).

**The twists.** On the arc at $h/k$, every remainder term is one of these multipliers times $e(-nh/k)$, times a phase $e(Bh'/k)$ with $B\in\mathbb Z$, times an analytic factor that does not depend on $h$.
- For $q_1$-expansions in the variables $e^{2\pi i(\bar c h'+i/cz)/k}$ ($c=1,2,4$) and $q_1^{1/2}=e^{\pi i(2\cdot\bar 2h'+i/z)/k}$, the $m$-th term gives $B=m\bar c$ or $m\bar2$.
- The Mordell phase gives $B=(\nu-3\nu^2)/2\in\mathbb Z$.
- The $q^{1/24}$-type leading powers of the transformed eta factors are already absorbed into the constants; this is why no $H'$ appears in Lemma 1.

**Corollary T (twisted bounds, $\gcd(k,6)=1$).** For every multiplier $M_j$, every $B\in\mathbb Z$, and every interval $\mathcal J$ of residues $h'$ (the Farey restriction $N<k+k_1\le\ell$ is such a condition, by Rausch (2.17)):
$$\Big|\sum_{h\bmod k,\ h'\in\mathcal J}^{*}M_j(h,k)\,e\Big(\frac{Bh'-nh}{k}\Big)\Big|\le 2\log(4k)\,\tau(k)\,\gcd(24n-1,k)^{1/2}k^{1/2}.$$
*Proof.* By Lemma B the summand is $c\,e((Ah+B'h')/k)$ with $|c|\le2$, $A=\overline{24}-n=-\overline{24}(24n-1)$, and $B'=B+\beta_j$. For the complete sum, Weil's bound $|S(A,B';k)|\le\tau(k)\gcd(A,B',k)^{1/2}k^{1/2}$ applies, and $\gcd(A,B',k)\le\gcd(24n-1,k)$. For the incomplete sum, Estermann's device (Rausch Cor. 2.6, Mauth Lemma 3.1) writes the indicator of $\mathcal J$ as $\sum_rb_re(-rh'/k)$ with $\sum|b_r|<\log(4k)$. ∎

So, for odd $k$ coprime to 6, every sum the error analysis needs is bounded uniformly in the twist: the Mordell remainders, the $g_2$ remainder, the $\xi\omega(q_1^{1/2})$ remainder, and the $\xi$-tail × Mordell terms. The bound is stronger than Mauth's $k^{2/3+\varepsilon}$.

## 3. $\gcd(k,6)>1$: the CRT factorisation lemma (G3, proved)

Write $k=k_0k_1$, where $k_0$ is the $\{2,3\}$-part, so $\gcd(k_1,6k_0)=1$. Inverses $\bar a$ in this section are mod $k_1$, unless they are written as $(a)^{-1}_{k_0}$.

**The multipliers.** All twists are integers $B$; see the remarks in §2, which hold verbatim for even $k$:
- at $k\equiv2\pmod4$ the $\eta(4\tau)$ variable is $-q_1$;
- at $4\mid k$ the $\eta(4\tau)$ and $\eta(2\tau)$ variables are $q_1^4$ and $q_1^2$;
- $(\nu-3\nu^2)/2\in\mathbb Z$;
- $C_f$ depends on $h'$ only mod $k$.

The multipliers are:
- $k$ odd: $M_1=C_\xi\omega_{h,k}$, $M_2=C_{g_2}$, $M_3=C_\xi C^{\rm odd}$;
- $k$ even: $C_\xi\omega_{h,k}$ (Mordell, principal and remainder), $C_\xi C_f$, and $C_{g_2}$;
- $4\mid k$, additionally: $D_{h,k}=C_\xi C_f+C_{g_2}$.

Each is a constant times a product of the following factors:
- **(a)** the factor $\big[e\big(\tfrac{H_\delta}{24K_\delta}\big)\omega_{H_\delta,K_\delta}^{-1}\big]^{r_\delta}$ for each $\eta(\delta\tau)^{r_\delta}$, with $g_\delta=\gcd(\delta,k)$, $K_\delta=k/g_\delta$, $H_\delta=\rho_\delta h$ and $\rho_\delta=\delta/g_\delta$ (Lemma 1);
- **(b)** $\omega_{h,k}$, from the Mordell part of $f$ or from $C_f$;
- **(c)** $e(h/24k)$, from $g_2=q^{1/24}\eta\text{-quotient}$;
- **(d)** $e^{\pi ih'(1/2-3k/4)}$, from $C_f$ ($k$ even);
- **(e)** $e(-3\,(8h)^{-1}/k)$, from $C^{\rm odd}$ ($k$ odd).

**Lemma CRT.** Let $k_1>1$ and let $M$ be one of the multipliers above. Put
$$\beta_M:=\overline{24k_0}\Big(\sum_{\eta(\delta\tau)^{r_\delta}\text{ in }M}r_\delta\,g_\delta^2\,\bar\delta-\epsilon_M\Big)+\big[3\,\overline{8k_0}\ \text{if (e) occurs}\big],$$
with $\epsilon_M=1$ if factor (b) occurs and $\epsilon_M=0$ otherwise. Then there is a function $U_M$ on $(\mathbb Z/k_0)^*$ with $|U_M|=|M|\le2$ such that, for all $h$ coprime to $k$,
$$M(h,k)=U_M(h\bmod k_0)\cdot e\Big(\frac{\overline{24k_0}\,h+\beta_M\,h'}{k_1}\Big),\qquad h'\equiv-\bar h\pmod{k_1}.$$

Explicitly:
- $k$ odd: $\beta=-7,\ 5,\ 29$ times $\overline{96k_0}$ for $M_1,M_2,M_3$. For $k_0=1$ this is Lemma B.
- $k\equiv2\pmod4$: $\beta=-\overline{6k_0}$ for all three multipliers.
- $4\mid k$: $\beta=-\overline{24k_0}$ for all four.

The equality of the $\beta$'s at even $k$ is what lets $C_\xi C_f$ and $C_{g_2}$ combine, in Lemma 4 and in $D$.

*Proof.*
1. **Lifts.** Since $\gcd(k_1,24k_0)=1$, CRT gives integer lifts $\hat h$ of $h$ and $\hat h'$ with $\hat h\hat h'\equiv-1\pmod{24k}$, chosen as follows:
   - $\hat h\equiv h$ and $\hat h'\equiv-\bar h\pmod{k_1}$;
   - $\hat h\bmod 24k_0$ and $\hat h'\bmod24k_0$ are fixed functions of $h\bmod k_0$. Take any unit $r$ mod $24k_0$ reducing to $h$ mod $k_0$, and $r'=-r^{-1}$ mod $24k_0$.

   Take $\hat h>0$. For each eta factor put $H=\rho\hat h$. Choose $H'$ with $HH'\equiv-1\pmod K$ (where $K=K_\delta=K_0k_1$ and $K_0=k_0/g_\delta$) such that $H'\equiv\bar\rho\,\hat h'\pmod{k_1}$ and $H'\bmod 24K_0$ depends only on $h\bmod k_0$. This is possible because $\rho\in\{1,2,4\}$ is even only when $K$ is odd, and then the condition mod $K_0$ (a power of 3) can be met by a function of $h\bmod k_0$.
2. **Rademacher's formula.** For $K$ odd,
   $$\omega_{H,K}=\Big(\frac{-H}{K}\Big)\exp\!\Big(-\pi i\Big[\frac{K-1}4+\frac{(K^2-1)X}{12K}\Big]\Big).$$
   For $H$ odd,
   $$\omega_{H,K}=\Big(\frac{-K}{H}\Big)\exp\!\Big(-\pi i\Big[\frac{2-HK-H}4+\frac{(K^2-1)X}{12K}\Big]\Big).$$
   Here $X=2H-H'+H^2H'$. Both hold for every integer lift $H>0$ (odd if $K$ is even) and every $H'$ with $HH'\equiv-1\pmod K$:
   - changing $H'$ by $K$ changes the exponent by $(K^2-1)(H^2-1)/12\in2\mathbb Z$;
   - changing $H$ by $K$ (keeping $H'$ and $H>0$; for $K$ even $H$ stays odd) leaves the formula invariant, by the periodicity argument below. Every two admissible lifts are joined by such steps.

   *Proof of invariance under $H\to H+K$.* Write $HH'=-1+tK$. Then
   $$\Delta X=2K+H'\big((H+K)^2-H^2\big)=K(2+2HH'+KH')=K^2(2t+H'),$$
   so the term $\frac{(K^2-1)X}{12K}$ changes by $\frac{K(K^2-1)(2t+H')}{12}$.
   - *$K$ odd.* $K(K^2-1)=(K-1)K(K+1)$ is divisible by $24$, so the change is in $2\mathbb Z$. The Jacobi symbol $(\frac{-H}{K})$ has period $K$ in $H$.
   - *$K\equiv0\pmod4$.* Put $P=K(K^2-1)/3$, which is an integer with $4\mid P$. The total change of the bracket is
     $$E=\frac{-K(K+1)+P(2t+H')}{4}=-\tfrac K4(K+1)+\tfrac P4(2t+H')\in\mathbb Z .$$
     Since $K+1$ and $2t+H'$ are odd ($H'$ is odd because $HH'\equiv-1$ with $K$ even), $E\equiv\frac K4+\frac P4\pmod2$. Since $\frac P4=\frac K4\cdot\frac{K^2-1}3$ with $\frac{K^2-1}3$ odd, $E\equiv0\pmod 2$. The Kronecker symbol $(\frac{-K}{\cdot})$ has period $K$ on odd positive arguments, because $-K\equiv0\pmod4$ is a discriminant. So the formula is unchanged.
   - *$K=2m$, $m$ odd.* Here $P/2=m(K^2-1)/3$ is odd and $\equiv m\pmod4$, since $3(P/2)=m(4m^2-1)\equiv-m\pmod4$. Also $-m(2m+1)\equiv m\pmod 4$. So
     $$E=\frac{-m(2m+1)+\frac P2(2t+H')}{2},\qquad E\equiv\frac{m(1+2t+H')}{2}\equiv\frac{1+H'}2+t\pmod2 .$$
     The symbol changes by
     $$\sigma=\frac{(\frac{-2m}{H+2m})}{(\frac{-2m}{H})}=\underbrace{(-1)}_{(\frac{-1}{\cdot})}\cdot\underbrace{(-1)^{m(H+m)/2}}_{(\frac2\cdot)}\cdot\underbrace{(-1)^{\frac{m-1}2}}_{(\frac m\cdot),\ \text{reciprocity}}=(-1)^{\frac{H-1}2}.$$
     Invariance means $(-1)^E=\sigma$, i.e. $\frac{1+H'}2+t\equiv\frac{H-1}2\pmod 2$. This follows from $HH'\equiv-1+2t\pmod 4$: if $H\equiv1\pmod 4$ then $H'\equiv2t-1$ and both sides are even; if $H\equiv3\pmod4$ then $H'\equiv2t+1$ and both sides are odd. ∎

   Together with the $H'$-invariance this shows that Rademacher's formulas hold for all lifts. The starting point is the textbook form for one lift; Rausch (2.3) states them for the given $h,h'$. As background only: this is consistent with Petersson's formula for the multiplier of $\eta$, which is stated for arbitrary matrices in $SL_2(\mathbb Z)$ (see Knopp, *Modular Functions in Analytic Number Theory*, 1970, Ch. 4; Rademacher–Grosswald, *Dedekind Sums*, 1972, Ch. 4). The invariance is also checked numerically in (R) (4408 random lifts, error $\le2\cdot10^{-15}$), and by the referee exactly in 274,355 cases.
3. **Splitting each factor.**
   - *The term $e(-(K^2-1)X/24K)$.* Split it by CRT over $24K=24K_0\cdot k_1$. The $24K_0$-component depends on $X\bmod24K_0$, hence only on $h\bmod k_0$. For the $k_1$-component, $K\equiv0$ and $HH'\equiv-1\pmod{k_1}$ give $(K^2-1)X\equiv-(H-H')$. Hence it equals $e\big(\overline{24K_0}(H-H')/k_1\big)=e\big(g_\delta\overline{24k_0}(\rho h-\bar\rho\hat h')/k_1\big)$.
   - *The other parts of Rademacher's formula.* $(K-1)/4$ is a constant. $(2-HK-H)/4$ depends on $H\bmod 8$. The symbols factor as $(\frac{-H}{K})=(\frac{-H}{K_0})(\frac{-\rho}{k_1})(\frac{h}{k_1})$. For $H$ odd and positive, $(\frac{-K}{H})=(\frac{-K_0}{H})(\frac{k_1}{H})$, where $(\frac{-K_0}{H})$ is periodic in $H$ mod $4K_0\mid24K_0$, and reciprocity gives $(\frac{k_1}{H})=(\frac{H}{k_1})(-1)^{\frac{k_1-1}2\frac{H-1}2}=(\frac{\rho}{k_1})(\frac{h}{k_1})\cdot(\text{a function of }H\bmod4)$.
   - So each $\omega_{H,K}^{\pm1}$ equals $(\text{function of }h\bmod k_0)\cdot(\frac{h}{k_1})^{\pm1}\cdot e\big(\pm g_\delta\overline{24k_0}(\rho h-\bar\rho h')/k_1\big)$.
   - Factors (c), (d) and (e) and $e(H/24K)$ split the same way. For (c) the $k_1$-part is $e(\overline{24k_0}h/k_1)$, and for $e(H/24K)$ it is $e(g_\delta\overline{24k_0}\rho h/k_1)$. Factor (d) depends only on $\hat h'\bmod8$, which is legitimate because $C_f$ is lift-invariant (Lemma 2). For (e) the $k_1$-part is $e(3\overline{8k_0}h'/k_1)$, since $-(8h)^{-1}_k\equiv\bar8h'$.
4. **Collecting.**
   - *Quadratic symbols.* $(\frac h{k_1})$ enters with total exponent $-\sum_\delta r_\delta+\epsilon_M$ (each eta factor carries $\omega^{-r_\delta}$), namely: $2$ for $C_\xi\omega$, $C_\xi C_f$ and $C_\xi C^{\rm odd}$ ($\xi$ contributes $-1+2$, and $\omega_{h,k}$ contributes $1$), and $0$ for $C_{g_2}$ ($-3-1+4$). These are even, so the symbols are constants.
   - *The $h$-coefficient.* In each $[e(H/24K)\omega^{-1}_{H,K}]$ the $h$-terms cancel, $g\rho h-g\rho h=0$; this is the leading $q$-power of $\eta$. So only (b) or (c) contributes, and either gives exactly $\overline{24k_0}h$.
   - *The $h'$-coefficient.* $[e(H/24K)\omega^{-1}]^{r}$ contributes $r\,g_\delta\bar\rho_\delta\overline{24k_0}=r\,g_\delta^2\bar\delta\,\overline{24k_0}$, (b) contributes $-\overline{24k_0}$, and (e) contributes $3\overline{8k_0}$. This is $\beta_M$.
   - Everything else is a function of $h\bmod k_0$. Its modulus is $|M|$, because the $k_1$-part has modulus 1.
   - For $D$, both summands have the same $\beta$, so $U_D=U_{C_\xi C_f}+U_{C_{g_2}}$. ∎

**Corollary (G3).** For every $M$ above, every $B\in\mathbb Z$ and every interval condition $\mathcal J$ on $h'\bmod k$,
$$\Big|\sum_{h\bmod k,\ h'\in\mathcal J}^{*}M(h,k)\,e\Big(\frac{Bh'-nh}{k}\Big)\Big|\le 2\log(4k)\,k_0^{1/2}\,\tau(k)\,\gcd(24n-1,k)^{1/2}k^{1/2}.$$
For complete sums, drop the factor $\log(4k)$.

*Proof.*
1. If $k_1=1$, the trivial bound $2\varphi(k)\le2k_0^{1/2}k^{1/2}$ suffices.
2. Otherwise, write $h\leftrightarrow(h\bmod k_0,h\bmod k_1)$ and $e(x/k)=e(x\overline{k_1}^{(k_0)}/k_0)\,e(x\overline{k_0}/k_1)$. The complete sum factors as
   $$\Big[\sum_{h_0\bmod k_0}^*U_M(h_0)\,e(\cdots/k_0)\Big]\cdot S\big(\overline{24k_0}-n\overline{k_0},\ \beta_M+B\overline{k_0};\ k_1\big).$$
3. The first factor has modulus at most $2\varphi(k_0)\le2k_0$. The first argument of $S$ is $-\overline{24k_0}(24n-1)$. By Weil, $|S|\le\tau(k_1)\gcd(24n-1,k_1)^{1/2}k_1^{1/2}$.
4. Hence $|\cdot|\le2k_0\,\tau(k_1)\gcd^{1/2}k_1^{1/2}=2k_0^{1/2}\tau(k_1)\gcd^{1/2}k^{1/2}$.
5. For incomplete sums, apply Estermann's device on the full modulus $k$ (Rausch Cor. 2.6): write $\mathbf 1_{\mathcal J}(h')=\sum_rb_re(-rh'/k)$ with $\sum|b_r|<\log 4k$, and apply the complete bound with $B-r$ in place of $B$. ∎

This also proves bcc.md Lemma 5(ii): the Mordell twist $(\nu-3\nu^2)/2$ is a special $B$, and $K^C_k$ is the case $M=D$, $B=0$.

**Checks** (`crt_check_output.txt`):
- (R) Rademacher's formula with random integer lifts.
- (F) The factorisation with the predicted $\beta_M$: for all 449 (k, multiplier) pairs with $6\le k\le240$, $k_0>1$, $k_1>1$, the quotient $M\cdot\overline{e(\cdots)}$ is constant on classes mod $k_0$ to $1.4\cdot10^{-11}$. For $k_0=1$, $\beta_M$ reproduces Lemma B.
- (B) The bound: 34,653 twisted sums with $k\le100$ and $k_0>1$, over all twists. The maximal ratio to the bound is 0.31.
- In addition, `gaps_check_output.txt` (G3) shows numerically that the bound holds even without the factor $k_0^{1/2}$ for $k\le150$.

## 4. The arc-splitting argument (G4)

Fix $n\ge1$ and let $N\to\infty$; the exact formula is the limit, as in Rademacher. Write $g(n)=(-1)^nc(n)$.

**4.1 Setup.** By Cauchy,
$$g(n)=\sum_{0\le h<k\le N}^{*}e\Big(-\frac{nh}k\Big)\int_{-\vartheta'_{h,k}}^{\vartheta''_{h,k}}G\big(e^{2\pi i(h+iz)/k}\big)e^{2\pi nz/k}\,d\Phi,\qquad z=k(N^{-2}-i\Phi).$$
Here $\vartheta'_{h,k}=\frac1{k(k+k_1)}$ and $\vartheta''_{h,k}=\frac1{k(k+k_2)}$, where $k_1,k_2$ are the neighbouring Farey denominators (do not confuse these with the $k_1$ of §3). We have $\frac1{2kN}\le\vartheta',\vartheta''\le\frac1{kN}$. On the arc, $\operatorname{Re}z=k/N^2$, $|z|\le\sqrt2/N$, $\operatorname{Re}(1/z)\ge k/2$, and $|e^{2\pi nz/k}|=e^{2\pi n/N^2}\le e^{2\pi n}$.

**4.2 Decomposition on an arc.** By Lemmas 1–4 and Lemma 3, $G$ on the arc at $h/k$ is a finite or absolutely convergent sum of terms of the form
$$M(h,k)\,e\Big(\frac{Bh'}{k}\Big)\,\Psi(z),$$
where $M$ is one of the multipliers of §3, $B\in\mathbb Z$, and $\Psi$ is analytic in $\operatorname{Re}z>0$ and *independent of $h$*. The types are:
- **(P) Principal.** For $4\nmid k$: $\frac1k(-1)^\nu\Psi^P_\nu$ with $\Psi^P_\nu=e^{-\pi z/12k}J^*_{b,k,\nu}(z)$ and $b=b_k$. For $4\mid k$: $\frac12e^{\pi/(12kz)-\pi z/(12k)}$.
- **(E1) Mordell remainders.** $\frac1k(-1)^\nu e^{-\pi z/12k}\big(J_{b,k,\nu}-J^*_{b,k,\nu}\big)$ for $b=b_k>0$. In addition, $\frac1k(-1)^\nu e^{-\pi z/12k}J_{b_j,k,\nu}$ with $b_j\le0$: these come from the $\xi$-tail terms (with $b_j=\frac1{16}-\frac j2$ or $\frac14-2j$, $j\ge1$) and, at $4\mid k$, from $\xi\cdot$Mordell ($b=0$). Here $J_{b,k,\nu}(z):=z\,e^{\pi b/kz}I_{k,\nu}(z)$, and $J^*$ is the truncation to $|x|\le1$ (Bringmann–Mahlburg's notation).
- **(E2) Modular remainders.** The $q_1$-tails of $\xi f(q_1)$ and $g_2$ at even $k$, beyond the principal term, and $\xi\,\omega(q_1^{1/2})$ and $g_2$ at odd $k$. Each is $a_m\,e^{-2\pi\gamma_m/(kz)}\times(\text{bounded factor})$, with $\gamma_m>0$ and $\gamma_m\ge c\,m$, and $\sum_m|a_m|e^{-\pi c m/2}<\infty$.

The negativity of the first non-principal exponent is Lemma 1 together with the step sizes, and Lemma 4 at $k\equiv2\pmod 4$.

**4.3 Mordell-integral bounds on complex arcs (precise citation).** The naive bound $|\mathrm{sech}(\frac{\pi i(\nu-1/6)}k-\frac{\pi zx}k)|\le1/|\cos\frac{\pi(\nu-1/6)}k|$ is false for complex $zx$. The correct input is **Bringmann–Mahlburg, Amer. J. Math. 133 (2011), Lemma 3.1 (p. 1160)**, with proof on pp. 1160–1162. Their $I_{k,\nu}$ and $J_{b,k,\nu}$ are exactly ours, and their hypothesis $0<\nu\le k$ is met by our choice of representatives (the summand is $k$-periodic in $\nu$; bcc.md §3).
- They substitute $x\mapsto x/(az)$ and rotate the line $\arg x=\arg z$ back to $\mathbb R$ (display (3.2)). This is allowed because $\mathrm{sech}$ has poles only on $i\mathbb R$, and the integrand decays in the sector. After the rotation the $\cosh$ argument has real part $\frac{\pi x}{ak}\in\mathbb R$, so (3.4) gives $|\cosh(\alpha+i\beta)|\ge|\cos\beta|$ legitimately.
- Lemma 3.1(1), display (3.6): for $b\le0$, $|J_{b,k,\nu}(z)|\ll\big(\frac\pi2-\frac{\pi(\nu-1/6)}k\big)^{-1}$.
- Lemma 3.1(2), display (3.9): for $b>0$, $J_{b,k,\nu}=J^*_{b,k,\nu}+\mathcal E_{b,k,\nu}$ with $|\mathcal E_{b,k,\nu}(z)|\ll\big(\frac\pi2-\frac{\pi(\nu-1/6)}k\big)^{-1}$.
- The implied constants depend on $b$ only, and the bounds hold uniformly for $z$ on the Farey arcs. Mauth restates both as **Lemma 3.5** (arXiv:2307.10441v2, p. 11–12).
- For the $\xi$-tail terms, $b_j\le0$ and $|b_j|$ grows linearly in $j$. Case (1) applies with constants uniform in $j$: for $b<0$ the integrand only gains the factor $|e^{\pi b/kz}|\le1$. The geometric decay $e^{-\pi j\operatorname{Re}(1/z)/(2k)}\le e^{-\pi j/4}$ of the tail coefficients is then summable.

Summing over $\nu=1,\dots,k$: $\sum_\nu|\frac\pi2-\frac{\pi(\nu-1/6)}k|^{-1}\le\frac{k}{\pi}\sum_\nu\frac{1}{|k/2-\nu+1/6|}\ll k\log k$. The distance is $\ge\frac13$ for $k$ odd and $\ge\frac16$ for $k$ even. Hence, uniformly on the arc,
$$\frac1k\sum_{\nu=1}^k|\Psi_\nu^{E1}(z)|\ll\log k,\qquad \sum_{\rm (E2)}|\Psi(z)|\ll1 .$$

**4.4 Splitting along the Farey sub-intervals.** Following Rademacher (and Rausch (4.3)–(4.7), Mauth (4.4)–(4.5)), write
$$\int_{-\vartheta'}^{\vartheta''}=\int_{-\frac1{k(k+N)}}^{\frac1{k(k+N)}}+\sum_{\ell=k+k_1}^{k+N-1}\int_{-\frac1{k\ell}}^{-\frac1{k(\ell+1)}}+\sum_{\ell=k+k_2}^{k+N-1}\int_{\frac1{k(\ell+1)}}^{\frac1{k\ell}} .$$
The first interval does not depend on $h$. Interchanging $\sum_h$ and $\sum_\ell$ in the other two gives, for a term $M e(Bh'/k)\Psi$,
$$\mathcal K_k\int_{|\Phi|\le\frac1{k(k+N)}}e^{\frac{2\pi nz}k}\Psi\,d\Phi+\sum_{\ell=N+1}^{N+k-1}\Big(\mathcal K^{(1)}_{k,\ell}\int_{-\frac1{k\ell}}^{-\frac1{k(\ell+1)}}+\mathcal K^{(2)}_{k,\ell}\int_{\frac1{k(\ell+1)}}^{\frac1{k\ell}}\Big)e^{\frac{2\pi nz}k}\Psi\,d\Phi .$$
- $\mathcal K_k=\sum^*_hMe((Bh'-nh)/k)$ is complete.
- $\mathcal K^{(j)}_{k,\ell}$ is the same sum restricted to $N<k+k_j\le\ell$. Since $k_1\equiv\pm h'$ and $k_2\equiv\mp h'\pmod k$, with $N-k<k_j\le N$, this is an interval condition on $h'\bmod k$ (Rausch (2.17); verified by the referee for 558 fractions).
- By §2–§3 (Corollary T of §2 and the Corollary of §3), all of these sums are $\le 2\log(4k)k_0^{1/2}\tau(k)\gcd(24n-1,k)^{1/2}k^{1/2}=:\Lambda_k(n)$, uniformly in $B$ and $\ell$.

**4.5 Remainders (E1), (E2) tend to 0.** All sub-intervals lie inside the arc, so the bounds of 4.3 hold there. The total length of the sub-intervals at fixed $k$ is $\le\frac2{kN}$, and $\sum_\ell\frac1{k\ell(\ell+1)}\le\frac1{kN}$. Hence the total remainder is
$$\ll e^{2\pi n/N^2}\sum_{k\le N}\Lambda_k(n)\cdot\frac{1}{kN}\cdot\big(\log k+1\big)\ll\frac{\tau(24n-1)}{N}\sum_{k\le N}k_0^{1/2}\gcd(24n-1,k)^{1/2}\frac{\tau(k)\log^2(4k)}{k^{1/2}} .$$
To bound the sum:
- Write $\gcd(m,k)^{1/2}\le\sum_{d\mid(m,k)}d^{1/2}$ and $k=k_0k'$. Then $\sum_{k\le N}k_0^{1/2}\gcd(m,k)^{1/2}k^{-1/2}\tau(k)\log^2k\ll_\varepsilon \tau(m)N^{1/2+\varepsilon}$, using $\sum_{k_0\ 6\text{-smooth}}k_0^{-1/2+\varepsilon}<\infty$.
- The referee's numerics confirm the order $N^{-1/2}\log N$ without the gcd.

So the remainders are $\ll_{n,\varepsilon}N^{-1/2+\varepsilon}\to0$.

**4.6 Principal parts give the main terms.**
- **The central interval** $|\Phi|\le\frac1{k(k+N)}$ carries the complete sum $\mathcal K_k$, i.e. $K_k(\nu,n)$ or $K^C_k(n)$, times
  - $\int e^{2\pi nz/k}e^{-\pi z/12k}J^*_{b,k,\nu}(z)\,d\Phi=\sqrt{b/3}\int_{-1}^1\frac{dx}{\cosh(\cdots)}\int e^{\frac{2\pi}k(n'z+\frac{b(1-x^2)}{2z})}d\Phi$, by Fubini over the finite $x$-range;
  - or $\int e^{\frac{2\pi}k(n'z+\frac1{24z})}d\Phi$ at $4\mid k$.
- **Completion.** Put $w:=z/k=N^{-2}-i\Phi$, so that $e^{2\pi nz/k}=e^{2\pi nw}$ and $e^{2\pi r/(kz)}=e^{2\pi r/(k^2w)}$. Extend the $\Phi$-integral, i.e. the $w$-integral, to the boundary of Rademacher's rectangle. The added pieces satisfy $\operatorname{Re}(w)\le N^{-2}$ and $\operatorname{Re}(1/w)\le4k^2$ on the horizontal edges, and $\operatorname{Re}w<0$, $\operatorname{Re}(1/w)<0$ on the vertical edge. So their integrands are $\ll e^{\frac{\pi b}3(1-x^2)+2\pi n/N^2}$ and $\ll1$ respectively, over lengths $\ll\frac1{kN}$. This is the argument of the proofs of Bringmann–Mahlburg Props. 3.2 and 3.3: the integrand bounds on p. 1163, and the circle $\Gamma$ with the Bessel integral (3.11)–(3.12). See also Mauth pp. 16–17 and Rausch Prop. 2.8. Their *statements* are per arc, with errors that do not tend to 0 when summed trivially over $h$, so they are not cited as statements. Here the errors are multiplied by complete Kloosterman sums.
  - These errors are multiplied by $|\mathcal K_k|\le\Lambda_k(n)$, and, for the Mordell type, by $\frac1k\sum_\nu|\mathrm{sech}(\frac{\pi i(\nu-1/6)}k-\frac\pi k\sqrt{b/3}x)|\ll\log k$. Here $x$ is real, so the naive bound is valid.
  - So the completion errors obey the same $N^{-1/2+\varepsilon}$ bound as in 4.5.
  - The completed integral is the residue computation $\frac{2\pi}k\sqrt{r/n'}I_1(\frac{4\pi}k\sqrt{rn'})$ (Mauth p. 17). For the $4\mid k$ family, $r=\frac1{24}$, this is the classical Rademacher–Zuckerman Bessel term (Rademacher, Amer. J. Math. 60 (1938); Zuckerman, Trans. AMS 45 (1939); in the present normalisation, Rausch Prop. 2.11).
- **Outer sub-intervals.** On these, $|\Phi|\ge\frac1{k(k+N)}$, so $|z|\ge\frac1{k+N}$ and $\operatorname{Re}(1/z)\le k(k+N)^2/N^2\le4k$. Hence $|e^{\pi b(1-x^2)/kz}|\le e^{4\pi b}$ and $|e^{\pi/(12kz)}|\le e^{\pi/3}$. The principal integrands are then bounded, and these pieces, with the incomplete sums $\mathcal K^{(j)}_{k,\ell}$, are bounded exactly as in 4.5.
- **Conclusion.** Letting $N\to\infty$, the principal parts give $\sum_{k\ge1}T_k(n)$, which is absolutely convergent by the Corollary of §3, and every error term tends to 0. This proves Theorem B. ∎

*Status of §4:* complete at the level of detail of Rausch §4 and Mauth §4. The only inputs not proved here are the cited published lemmas.
