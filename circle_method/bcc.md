# Circle method for $c(n)$, where $F(q)=\bar P(q^2)\,\phi(q)=\sum c(n)q^n$ (Bringmann–Cossaboom–Craig, Thm 1.2(1))

$\bar P(q)=(-q;q)_\infty/(q;q)_\infty$, and $\phi(q)=\sum_{n\ge0}q^{n^2}/(-q^2;q^2)_n$ is Ramanujan's third-order mock theta function $\phi$. The first coefficients are $1,1,2,1,5,3,9,5,16,10,28,16,\dots$. Scripts are in `scripts/circle/bcc/`; run them from there. Each `X.py` writes `X_output.txt`. Run them with `../../../.venv/bin/python`.

## 1. Status summary

- **Literature (§2).** I found no asymptotic and no exact formula for $c(n)$, under this or any other name. OEIS has no entry for the sequence. **BCC ask for exactly this:** the published version (Can. Math. Bull. 69 (2026) 1043–1053, §5 "Future work", Question (1), absent from arXiv v1) asks: "What are the asymptotics growth rates of the various functions counting overpartitions with parts separated by parity?" Theorem A answers this for the family $\underline{F}^{od}_{eu}$, and Theorem B gives more. Two caveats, stated up front:
  - **A "trivial" exact formula already exists, but it is a double sum.** We have $c(n)=\sum_{m\le n/2}\bar p(m)\,a_\phi(n-2m)$. Both factors have known convergent exact formulas: $\bar p$ by Zuckerman, and $a_\phi$, the coefficients of $\phi$, by Bringmann–Ono and Andersen–Anderson (arXiv:2509.02777). So $c(n)$ is a finite combination, with $\approx n/2$ terms, of known coefficients. That formula is a double sum, and the exact formula for $a_\phi$ (like Bringmann–Ono's for $f$) is only *conditionally* convergent, since $\phi$ has weight $\tfrac12$. Theorem B below is a single, *absolutely* convergent Rademacher-type series that also yields the asymptotics. That is its real, modest advantage.
  - **The method is not new.** It is the Bringmann–Mahlburg / Bridges–Bringmann / Mauth / Rausch extension of the circle method. Bringmann–Manschot (arXiv:1006.0915) gave the first exact formula for a mixed mock form (negative weight), and Bridges–Bringmann (arXiv:2304.01377) the first in weight 0. BCN (arXiv:2409.17818) remark that for such parity functions "the technology for deriving exact formulas is already developed". The closest precedent is Mauth's lower 1-run overpartitions (arXiv:2307.10441), whose function is $\frac{(q^4;q^4)}{(q;q)(q^2;q^2)}\phi(q)=F(q)\cdot(-q;q)_\infty$. That is the same mock factor with a different weight $-\tfrac12$ eta quotient. The application to $c(n)$ is new as far as I can tell. Relative to Mauth, the new features are small: the $4\mid k$ family of pure Bessel terms ($|D_{h,k}|=2$), the Lemma 4 cancellation, and different $b$-values.
- **Theorem A (leading asymptotic):**
  $$c(n)=\frac{3+(-1)^n}{12\,n}\,e^{\pi\sqrt{n/2}}\Big(1+O(n^{-1/2})\Big).$$
  Only the cusps $q=\pm1$ contribute to the leading term. Their constants are $\phi(1^-)=2$ and $\phi(-1^+)=\tfrac23$, so the two parity classes are in the ratio $2:1$. More precisely, $c(n)=(-1)^n\big(T_1(n)+T_2(n)\big)+O\big(n^{C}e^{\pi\sqrt{n/18}}\big)$, and Corollary C gives the full asymptotic expansion.
  - *Status:* proved, with the routine estimates given in outline (§4.3). It uses only trivial bounds for the Kloosterman sums.
  - *Numerics:* checked against exact $c(n)$ up to $n=6000$ (§5.1).
- **Theorem B (exact formula): proved, with all inputs either proved here or cited from published sources; the arc-splitting is written out in `bcc_gaps.md` §4 at the level of Rausch §4 and Mauth §4 (refereed: three rounds; `referee_bcc.md`).** A Rademacher-type series with three families: odd $k$, $k\equiv2\pmod 4$, and $4\mid k$.
  - *Proved:* the main terms, the cancellation of the spurious $e^{\pi/(3kz)}$ principal parts at $k\equiv2\pmod4$ (Lemma 4), and the Kloosterman structure for $\gcd(k,6)=1$ (Lemma 5(i)).
  - *Also proved (bcc_gaps.md):* the explicit odd-$k$ constant $C^{\rm odd}_{h,k}$ (from Andrews' Thm 2.1 as printed), and, for $\gcd(k,6)=1$, Weil-type bounds uniform in the twist for **every** multiplier that occurs in the remainders (complete and incomplete sums).
  - *Also proved (bcc_gaps.md §3, CRT lemma):* the same twisted bounds when $2$ or $3$ divides $k$, with an extra factor $2k_0^{1/2}$. Each multiplier factors as $U(h\bmod k_0)\cdot e\big((\overline{24k_0}h+\beta h')/k_1\big)$. This covers Lemma 5(ii) and every remainder multiplier, including the $\xi\cdot$Mordell remainder at $4\mid k$. The factorisation is checked for all 449 (k, multiplier) pairs with $k\le240$ (`crt_check_output.txt`).
  - *Written out (bcc_gaps.md §4):* the arc-splitting, with the Mordell-integral bounds on complex arcs cited precisely (Bringmann–Mahlburg Lemma 3.1).
  - *Numerics:* with $K=50$, the partial sums round to the exact $c(n)$ for every $1\le n\le500$ (max error 0.087). At $n=2000$ and $2001$, where $c(n)\approx10^{39}$, the error at $K=320$ is $\le1.6\cdot10^{-3}$ (§5.2).
- **The cusps $\pm i$.** $\phi$ really is singular at $q=\pm i$, and more generally at every cusp with $4\mid k$. There it grows like $e^{\pi/(12kz)}$. These cusps give the third family of Theorem B, pure $I_1$-Bessel terms of size $e^{\pi\sqrt{n/24}}$ at $k=4$. That is much smaller than the $e^{\pi\sqrt{n/18}}$ from $k=3,6$.
- **Andrews' Thm 2.1.** Andrews' Theorem 2.1 for $f$ *as printed* is exact. Translated to $q=e^{2\pi i(h+iz)/k}$ it reads: $h_A=2h$, $h'=2h'_A$ even, and constant $2\eta^{(f)}$. Lemma 3 is this translation (`transform_check2_output.txt`).
- **BCC Thm 1.2(2)–(4)** (§6): numerical identification only, and of the *printed* series. The referee's brute force shows that the printed (2)–(4) disagree with BCC's own definitions; (2) should read $\tfrac12\bar P(q^2)+\tfrac12\mathrm{RHS}$.
  - (2) and (3) contain explicit false theta functions times weight-0 eta quotients. These are mixed false pieces of overall weight $\tfrac12$.
  - (2) also contains a sum $S_2$ with very small coefficients, plausibly of indefinite-theta (σ-type) nature.
  - I could not identify the inner sum of (4).
  - So none of them is visibly a weight-0 mixed mock target like (1). This is not a proof.

## 2. Literature (Step 0)

What I checked, all in December 2026:
- **Semantic Scholar** citations of arXiv:2507.16769. The paper record call was rate-limited (429), but the citations call succeeded and returned 2 citing papers:
  - Alanazi–Kalita–Mahanta–Saikia, arXiv:2611.38934. Inequalities and parity biases for Andrews' *ordinary* parity functions. It mentions "precise asymptotic behaviour" only as an open interest.
  - Keith–Sagan, arXiv:2607.03293. A bijective proof of BCC Thm 1.1(3). No asymptotics.
- **arXiv API** queries: "separated by parity" (27 hits), au:Cossaboom, overpartition + parity + asymptotic, overpartition + "mock theta", "exact formula" + "mock theta", "mixed mock" + "exact formula", Rademacher + mock, "circle method" + overpartition.
  - Relevant but different functions:
    - Banerjee–Bringmann–Dixit 2601.03998 ($\phi(-q)/(q)_\infty$-type, main term only).
    - Jang 1703.01837 ($(-q;q)_\infty f(q)$, main term only).
    - Punia–Kumar 2610.18319 (ordinary parity classes).
    - Bringmann–Craig–Nazaroglu 2403.00635 and 2409.17818.
  - Exact formulas for $\phi$ alone: Andersen–Anderson 2509.02777 (all 17 of Ramanujan's mock theta functions).
  - Template papers: Mauth 2307.10441, Rausch 2604.18241, Bridges–Bringmann.
- **Web search** for the same phrases. Google Scholar itself could not be queried (the request was blocked), so the Scholar check rests on general web search.
- **OEIS:** the sequence, its even-index and odd-index subsequences, and the signed version. No hits.
- **BCC 2507.16769 itself.** arXiv v1 gives identities only. the published version (Can. Math. Bull. 69 (2026) 1043–1053) adds a §5 "Future work" whose Question (1) reads: "What are the asymptotics growth rates of the various functions counting overpartitions with parts separated by parity?" Theorem A answers it for $\underline F^{od}_{eu}$; my earlier statement that BCC pose no such question was wrong.

**Verdict.** No published or preprint asymptotic or exact formula for $c(n)$ was found. The literature search was delegated to a sub-agent; I read its report but did not repeat every query.

## 3. Statements

**Notation.**
- $e(x)=e^{2\pi ix}$, and $\omega_{h,k}=e^{\pi i s(h,k)}$, where $s(h,k)$ is the Dedekind sum.
- $\tau=(h+iz)/k$, with $q=e^{2\pi i\tau}$ and $q_1=e^{2\pi i(h'+i/z)/k}$, where $hh'\equiv-1\pmod k$.
- $\sum^*_h$ runs over $h\bmod k$ coprime to $k$.
- $n'=n-\tfrac1{24}$.

**Twist.** Put $G(q):=F(-q)=\sum g(n)q^n$, so $g(n)=(-1)^nc(n)$, because $\bar P(q^2)$ is even. Watson's relation $2\phi(-q)-f(q)=\frac{(q;q)_\infty^2}{(-q;q)_\infty(q^2;q^2)_\infty}$ gives
$$G=\tfrac12\,\xi f+\tfrac12\,g_2,\qquad \xi=\frac{(q^4;q^4)_\infty}{(q^2;q^2)_\infty^2}=\frac{\eta(4\tau)}{\eta(2\tau)^2},\qquad g_2=\frac{(q;q)^3_\infty(q^4;q^4)_\infty}{(q^2;q^2)^4_\infty}=q^{1/24}\frac{\eta(\tau)^3\eta(4\tau)}{\eta(2\tau)^4}.$$
Here $f=\sum q^{n^2}/(-q;q)_n^2$. Untwisted, this reads $2F=\bar P(q^2)f(-q)+\theta_3(q)/(q;q)_\infty$.
- *Status:* Watson's identity is classical. The displayed form was checked to $q^{1500}$ (`data.py`).

**Lemma 1 (eta quotients at the cusps).** As $z\to0$ on Farey arcs,
- $\xi(\tau)=C_\xi(h,k)\,z^{1/2}e^{\pi b_k/(kz)}(1+\dots)$, with $b_k=\tfrac1{16}$, $\tfrac14$, $0$ for $k$ odd, $k\equiv2\pmod4$, $4\mid k$;
- $g_2(\tau)=C_{g_2}(h,k)\,e^{\pi b'_k/(kz)}e^{-\pi z/12k}(1+\dots)$, with $b'_k=-\tfrac5{48}$, $\tfrac13$, $\tfrac1{12}$ in the same three cases.

In every case the next term is smaller by a factor of modulus $\le e^{-\pi\operatorname{Re}(1/z)/(2k)}$, so it is non-principal. The constants follow from $\eta(\frac{H+iZ}{K})\sim e^{\pi iH/12K}\omega_{H,K}^{-1}Z^{-1/2}e^{-\pi/(12KZ)}$:
- $k$ odd: $C_\xi=\omega_{2h,k}^2/\omega_{4h,k}$.
- $k=2m$, $m$ odd: $C_\xi=\omega_{h,m}^2/(\sqrt2\,\omega_{2h,m})$ and $C_{g_2}=\omega_{h,m}^4/(\sqrt2\,\omega_{h,2m}^3\omega_{2h,m})$.
- $4\mid k$: $C_\xi=\omega_{h,k/2}^2/\omega_{h,k/4}$ and $C_{g_2}=\omega_{h,k/2}^4/(\omega_{h,k}^3\omega_{h,k/4})$.

*Status:* proved; this is the classical eta transformation. Checked numerically: the eta law to $10^{-30}$, and the ratios to the true values at nine cusps (`transform_check*.py`).

**Lemma 2 (Andrews 1966, Thm 2.2; $k$ even).** For every $h'$ with $hh'\equiv-1\pmod k$,
$$f(q)=C_f(h,k)\,z^{-1/2}e^{\frac{\pi}{12k}(\frac1z-z)}f(q_1)+\frac2k\,\omega_{h,k}z^{1/2}e^{-\frac{\pi z}{12k}}\sum_{\nu\bmod k}(-1)^\nu e\Big(\frac{h'(\nu-3\nu^2)}{2k}\Big)I_{k,\nu}(z),$$
where $C_f=(-1)^{k/2+1}e^{\pi i(h'/2-3h'k/4)}\omega_{h,k}$ and
$$I_{k,\nu}(z)=\int_{\mathbb R}\frac{e^{-3\pi zx^2/k}\,dx}{\cosh\big(\frac{\pi i(\nu-1/6)}k-\frac{\pi zx}k\big)}.$$
*Status:* published (Andrews; corrected by Bringmann–Mahlburg; quoted by Mauth). Checked to $10^{-20}$ at 15 even-$k$ cusps and for 8 choices of $h'$ each (`transform_check_output.txt`).

**Lemma 3 (Andrews 1966, Thm 2.1 as printed; $k$ odd).** Let $h'$ be the even representative mod $2k$ of $-\bar h\bmod k$. Then
$$f(q)=C^{\rm odd}_{h,k}\,z^{-1/2}e^{-\frac{2\pi}{3kz}-\frac{\pi z}{12k}}\omega(q_1^{1/2})+\big(\text{the same Mordell sum as in Lemma 2}\big),$$
with $q_1^{1/2}=e^{\pi i(h'+i/z)/k}$ and
$$C^{\rm odd}_{h,k}=2(-1)^{\frac{k-1}2}\,\omega_{h,k}\,e\Big(-\frac{3\,\overline{8h}}{k}\Big)\qquad(\overline{8h}=\text{inverse mod }k).$$
Equivalently, $C^{\rm odd}=2(-1)^{(k-1)/2}e^{3\pi i\tilde h/4k}\omega_{h,k}$ for any $\tilde h\equiv0\pmod 8$ with $h\tilde h\equiv-1\pmod k$ (Mauth's constant).
- *Status:* this is Andrews' theorem as printed, translated ($h_A=2h$, $z_A=2z$, $h'=2h'_A$); the closed form for $C^{\rm odd}$ is derived in `bcc_gaps.md` §1. The referee checked that Andrews' printed constant matches to $10^{-39}$.
- Checked: the fitted constant agrees between two values of $z$ (to $10^{-24}$) and equals the closed form, at 8 cusps with $k\le15$ (`gaps_check_output.txt`, (G1); the $10^{-15}$ residual is the double-precision closed form).

**Lemma 4 (cancellation at $k\equiv2\pmod4$).** $C_\xi C_f+C_{g_2}=0$. Equivalently, for $m$ odd, $h$ odd and $hh'\equiv-1\pmod{2m}$,
$$\omega_{h,2m}^4=(-1)^{1+h'(1-3m)/2}\,\omega_{h,m}^2 .$$
So the $e^{\pi/(3kz)}$ principal parts of $\tfrac12\xi f$ and $\tfrac12 g_2$ cancel exactly.
- *Status:* proved (§4.1).
- Checked for all $k<400$ and all $h$ (8151 pairs; errors $\le 3\cdot10^{-11}$).
- At $4\mid k$ the analogous constant is $D_{h,k}:=C_\xi C_f+C_{g_2}$. It has $|D_{h,k}|=2$ for every $h,k<400$, so those principal parts do *not* cancel.

**Lemma 5 (Kloosterman sums).** Define
$$K_k(\nu,n)=(-1)^\nu\sum_h{}^{\!*}\,C_\xi(h,k)\,\omega_{h,k}\,e\Big(\frac{h'(\nu-3\nu^2)}{2k}-\frac{nh}{k}\Big)\quad(4\nmid k),\qquad K^C_k(n)=\sum_h{}^{\!*}D_{h,k}\,e\Big(-\frac{nh}k\Big)\quad(4\mid k).$$
1. If $\gcd(k,6)=1$, then $C_\xi\omega_{h,k}=(-1)^{(k-1)/2}e\big((\overline{24}h-7\cdot\overline{96}h')/k\big)$. Hence
$$K_k(\nu,n)=(-1)^{\nu+\frac{k-1}2}\,S\Big(-\overline{24}(24n-1),\ \overline{96}\big(4(6\nu-1)^2+3\big);k\Big),$$
a classical Kloosterman sum (bars are inverses mod $k$), and $|K_k(\nu,n)|\le\tau(k)\gcd(24n-1,k)^{1/2}k^{1/2}$ by Weil.
   - *Status:* proved (§4.2).
   - Checked on 25,272 sums with $k<160$ (`kloosterman_check_output.txt`).
2. In general, write $k=k_0k_1$, with $k_0$ the $\{2,3\}$-part. Then $|K|=R\cdot|S(A_1,B_1;k_1)|$ with $R\le k_0$, where $A_1=-\overline{24k_0}(24n-1)$ and $B_1=\overline{k_0}\beta$, with $\beta=\frac{4(6\nu-1)^2+3}{96}$, $\frac{(6\nu-1)^2+3}{24}$, $\frac1{24}$ for $k$ odd, $k\equiv2\pmod 4$, $4\mid k$. Hence $|K|\le 2k_0^{1/2}\tau(k)\gcd(24n-1,k)^{1/2}k^{1/2}$ (proved). Numerically the bound holds even without the factor $2k_0^{1/2}$.
   - *Status:* proved, with constant $2k_0^{1/2}$, by the CRT lemma of `bcc_gaps.md` §3. Checked numerically: 15,150 sums with $k\le120$; max $R/k_0=0.92$; max $|K|/\text{bound}=0.31$ over $k\ge2$, and the ratio is 1 at $k=1$. Numerically the bound holds even without the factor $k_0^{1/2}$ (referee: 433,800 sums with $k\le120$, ratio $\le1$), but that sharper form is not proved.

### Theorem B (exact formula)

For $n\ge1$,
$$\boxed{\;(-1)^nc(n)=\sum_{k\ \rm odd}T^A_k(n)+\sum_{k\equiv2\ (4)}T^B_k(n)+\sum_{4\mid k}T^C_k(n)\;}$$
where
$$T^{A,B}_k(n)=\frac{2\pi b}{k^2\sqrt{6n'}}\sum_{\nu\bmod k}K_k(\nu,n)\,\mathcal I_{b,k,\nu}(n'),\qquad b=\tfrac1{16}\ (A),\ \ b=\tfrac14\ (B),$$
$$\mathcal I_{b,k,\nu}(x)=\int_{-1}^{1}\frac{\sqrt{1-w^2}\;I_1\!\big(\frac{2\pi}{k}\sqrt{2bx(1-w^2)}\big)}{\cosh\big(\frac{\pi i(\nu-1/6)}{k}-\frac{\pi}{k}\sqrt{\frac b3}\,w\big)}\,dw,\qquad T^C_k(n)=\frac{\pi\,K^C_k(n)}{k\sqrt{24n-1}}\,I_1\Big(\frac{\pi\sqrt{24n-1}}{6k}\Big).$$

Remarks:
- The kernels have no real poles: $\cosh(x+iy)=0$ forces $x=0$ and $y\in\frac\pi2+\pi\mathbb Z$, which is impossible here. So no principal values and no "subtract 1" device are needed. The nearest complex pole is at $|w|\ge0.577$.
- The $k$-th term is $\ll_n k_0^{1/2}k^{-3/2+\varepsilon}$, so the series converges absolutely, given Lemma 5.
- In Mauth's notation the integrals are $I_{1/16,k,\nu}$ and $I_{1/4,k,\nu}$. Mauth has $b=\tfrac1{24},\tfrac5{12}$ and no $4\mid k$ family.

*Status: proved, with all inputs either proved here or cited from published sources; the arc-splitting is written out in `bcc_gaps.md` §4 at the level of Rausch §4 and Mauth §4 (refereed: three rounds; `referee_bcc.md`).*
- Main terms: proved (§4.4).
- Absolute convergence: proved. The $k$-th term is $\ll_n k_0^{1/2}k^{-3/2+\varepsilon}$, by Lemma 5 (i) and (ii).
- That the error terms vanish: proved in `bcc_gaps.md` §4. It uses the twisted Kloosterman bounds of `bcc_gaps.md` §2–3 for all $k$, and Bringmann–Mahlburg Lemma 3.1 for the Mordell integrals.
- Numerics: §5.2.

### Corollary C (asymptotic expansion)

Put $A=\pi\sqrt{n'/2}$ and $\beta=\pi/(4\sqrt3)$. Define $\lambda_{1,j}=[w^{2j}]\,\mathrm{sech}(\frac{\pi i}6+\beta w)$ and $\lambda_{2,j}=[w^{2j}]\big(\mathrm{sech}(-\frac{\pi i}{12}-\beta w)+\mathrm{sech}(\frac{5\pi i}{12}-\beta w)\big)$. Then for every $J$,
$$c(n)=\frac{\pi}{8\sqrt{6n'}}\sum_{j\le J}2^{j+\frac12}\Gamma(j+\tfrac12)\,A^{-j-\frac12}I_{j+\frac32}(A)\Big((-1)^n\lambda_{1,j}+\frac{\lambda_{2,j}}{\sqrt2}\Big)+O\big(e^{A}A^{-J-3}\big).$$
Here $\lambda_{1,0}=2/\sqrt3$, $\lambda_{2,0}/\sqrt2=2\sqrt3$ and $\lambda_{1,1}=-5\pi^2/(144\sqrt3)$. In elementary form,
$$c(n)=\frac{e^{\pi\sqrt{n/2}}}{12n}\Big[(3+(-1)^n)+\frac{e_1^\pm}{\sqrt n}+\frac{e_2^\pm}{n}+\frac{e_3^{\pm}}{n^{3/2}}+O(n^{-2})\Big],$$
with:
- $e_1^+=-5.256208$ and $e_1^-=-4.109065$;
- $e_2^+=17.64337$ and $e_2^-=17.26434$;
- $e_3^+=-124.1725$ and $e_3^-=-123.8821$.

The sign $+$ is for even $n$ and $-$ for odd $n$; the constants are computed numerically with sympy and mpmath. The leading coefficient is $4$ for even $n$ and $2$ for odd $n$.
- *Status:* proved from the strong form $g(n)=T_1(n)+T_2(n)+O(n^Ce^{\pi\sqrt{n/18}})$ of §4.3 step 6 (not from Theorem A as stated), by Laplace's method and Sonine's integral $\int_{-1}^1(1-w^2)^{1/2}w^{2j}I_1(A\sqrt{1-w^2})\,dw=2^{j+1/2}\Gamma(j+\frac12)A^{-j-1/2}I_{j+3/2}(A)$. The Sonine integral was checked numerically.
- The series in $j$ is only asymptotic: $\lambda_{2,j}$ grows like $3^j$, because the kernel has a pole at $|w|=1/\sqrt3$.

## 4. Proofs

### 4.1 Lemma 4
Use Rademacher's formula for $h$ odd, $\omega_{h,k}=\big(\frac{-k}{h}\big)\exp\!\big(-\pi i[\frac{2-hk-h}4+\frac1{12}(k-\frac1k)(2h-h'+h^2h')]\big)$, for both $k=2m$ and $k=m$, with the same $h'$ (where $hh'\equiv-1\pmod{2m}$).
1. The Kronecker symbols enter to even powers. A short computation gives $\omega_{h,2m}^4/\omega_{h,m}^2=\exp\!\big(\pi i[-1+\frac{(m+1)h}2-\frac{mh'(h^2-1)}2]\big)$.
2. Write $hh'=-1+2mt$. The claim then reduces to $1+\frac{h-h'}2\equiv t\pmod 2$.
3. This follows from $hh'\equiv-1+2t\pmod4$, by considering the cases $h'\equiv\pm h\pmod 4$.
4. Lemma 1 gives $C_\xi C_f/C_{g_2}=(-1)^{h'(1-3m)/2}\omega_{h,2m}^4/\omega_{h,m}^2$, which is therefore $-1$. ∎

### 4.2 Lemma 5(i)
For $\gcd(k,6)=1$ and any $h'$, set $m=(k^2-1)/24\in\mathbb Z$. Rademacher's formula for $k$ odd becomes $\omega_{h,k}=\big(\frac{-h}{k}\big)e^{-\pi i(k-1)/4}e\big(\overline{24}(h-h')/k\big)$, using $h^2h'\equiv-h$ and $m\equiv-\overline{24}\pmod k$.
1. Insert this for $h$, $2h$ and $4h$, with $(2h)'=\bar2h'$ and $(4h)'=\bar4h'$. The symbols cancel.
2. The result is $C_\xi\omega_{h,k}=\omega_{2h,k}^2\omega_{h,k}/\omega_{4h,k}=(-1)^{(k-1)/2}e\big((\overline{24}h-7\cdot\overline{96}h')/k\big)$.
3. With $h'=-\bar h$ and $\frac{\nu-3\nu^2}2=-\frac{(6\nu-1)^2-1}{24}$, the sum becomes $S(\cdot,\cdot;k)$ as stated. ∎

### 4.3 Theorem A (outline of the routine estimates)
1. **Setup.** Use Cauchy's formula for $g(n)$ on $|q|=e^{-2\pi/N^2}$ with $N=\lfloor\sqrt n\rfloor$, and the Farey dissection of order $N$. On the arc at $h/k$ we have $z=k(N^{-2}-i\Phi)$ with $|\Phi|\le1/(kN)$. Then $\operatorname{Re}z=k/N^2$, $|z|\le\sqrt2/N$ and $\operatorname{Re}(1/z)\ge k/2$, so $|q_1|\le e^{-\pi}$.
2. **Decomposition.** By Lemmas 1–4, $G$ on the arc equals its principal parts plus a remainder:
   - $k$ odd: $\frac{C_\xi\omega_{h,k}}{k}e^{-\pi z/12k}\sum_\nu(\pm)\,z\,e^{\pi b/(kz)}I_{k,\nu}(z)$ with $b=\frac1{16}$;
   - $k\equiv2\pmod4$: the same with $b=\frac14$;
   - $4\mid k$: $\frac12D_{h,k}e^{\pi/(12kz)-\pi z/(12k)}$.
3. **The remainder is polynomially bounded on the arc.** It consists of four kinds of term:
   - (a) The $q_1$-tails of the eta quotients and of $f(q_1)$ and $\omega(q_1^{1/2})$. Their first non-principal exponent is negative (Lemma 1; the step sizes are listed in the derivation notes). At $k\equiv2\pmod 4$ the leading $e^{\pi/(3kz)}$ is gone by Lemma 4.
   - (b) $\xi\cdot$(Mordell part) at $4\mid k$, which has no growth.
   - (c) The $|w|>1$ part of $z e^{\pi b/(kz)}I_{k,\nu}(z)=\sqrt{b/3}\int_{\mathbb R}e^{\pi b(1-w^2)/(kz)}\big/\cosh(\cdots)\,dw$. The contour can be rotated to $\mathbb R$ because the poles are on $i\mathbb R$. There $|e^{\cdots}|\le1$.
   - (d) The $\omega(q_1^{1/2})$ term at odd $k$: $e^{\pi/(16kz)}e^{-2\pi/(3kz)}$ decays.

   For (c) and the Mordell parts, use $|\cosh(\frac{\pi i(\nu-1/6)}k-x)|\ge|\cos\frac{\pi(\nu-1/6)}k|\gg\|\frac{\nu-1/6}{k}-\frac12\|$ (as in Mauth §3 and Andrews Thm 2.1). This gives a bound of $O(k\log k)$ after summing over $\nu$.
4. **Total error.** Summed over at most $N^2$ arcs of length $\le2/(kN)$, with $|e^{2\pi nz/k}|=e^{2\pi n/N^2}=O(1)$, the remainders contribute $O(n^{C})$.
5. **Principal parts.** Complete the arcs to Rademacher's circles; the completion error is also $O(n^C)$, with trivial bounds on the sums over $h$. The principal parts then give exactly the terms $T_k(n)$ of Theorem B for $k\le N$ (Proposition 2.11 of Rausch).
6. **Conclusion.** Bounding the sums trivially, $|T_k(n)|\ll n^{C}e^{\frac{2\pi}k\sqrt{2b_kn}}$, and for $k\ge3$ this is at most $n^Ce^{\pi\sqrt{n/18}}$ (attained at $k=3$ and $k=6$). Hence $g(n)=T_1(n)+T_2(n)+O(n^Ce^{\pi\sqrt{n/18}})$. Laplace's method at $w=0$ with Sonine's integral gives Corollary C, and $j=0$ gives Theorem A.

**Explicitly:**
- $K_1(0,n)=1$ with kernel $\mathrm{sech}(\pi i/6)=2/\sqrt3$.
- $K_2(0,n)=K_2(1,n)=(-1)^n/\sqrt2$ with kernels $\sec\frac\pi{12}+\sec\frac{5\pi}{12}=2\sqrt6$.
- So $T_1\sim\frac{e^A}{12n}$ and $(-1)^nT_2\sim\frac{3e^A}{12n}$.

These constants are $\phi(1^-)\cdot\frac14=\frac{2}{4}\cdot\frac{e^A}{2n}$ and the analogue at $-1$, matching $\phi(1)=\sum2^{-n}=2$ and $\phi(-1)=\sum(-2)^{-n}=\frac23$ times $\bar p(m)\sim e^{\pi\sqrt m}/(8m)$.

*Status:* proved, modulo the routine estimates above, which are written in outline. Every estimate is trivial: no Kloosterman cancellation is needed for Theorem A.

### 4.4 Theorem B
**Main terms.**
1. In the principal parts of §4.3, write $z\,e^{\pi b/(kz)}I_{k,\nu}(z)=\sqrt{b/3}\int_{|w|\le1}+\int_{|w|>1}$.
2. Apply $\int e^{\frac{2\pi}{k}(n'z+\frac{r}{z})}d\Phi\to\frac{2\pi}k\sqrt{r/n'}\,I_1(\frac{4\pi}k\sqrt{rn'})$ on the full circle, with $r=b(1-w^2)/2$ (and $r=\frac1{24}$ at $4\mid k$).
3. Collect the multipliers into $K_k(\nu,n)$ and $K^C_k(n)$. This gives exactly $T^{A,B,C}_k$.

The prefactor is $\frac{C_\xi\omega}{k}\cdot\sqrt{\frac b3}\cdot\frac{2\pi}k\sqrt{\frac{b}{2n'}}=\frac{2\pi b}{k^2\sqrt{6n'}}C_\xi\omega$. ✓.

**Error terms.** These are written out in full in `bcc_gaps.md` §4:
- the splitting along Farey sub-intervals;
- the complete and incomplete twisted Kloosterman sums, bounded by $2\log(4k)k_0^{1/2}\tau(k)\gcd(24n-1,k)^{1/2}k^{1/2}$ uniformly in the twist (`bcc_gaps.md` §2 and the CRT lemma of §3);
- the Mordell-integral bounds on complex arcs (Bringmann–Mahlburg Lemma 3.1);
- the completion of the principal integrals.

The total error is $\ll_{n,\varepsilon}N^{-1/2+\varepsilon}$. The architecture is that of Mauth §4.

*Status:* proved; see `bcc_gaps.md` for the status of each ingredient.

## 5. Numerics

### 5.1 Leading term and expansion (`data_output.txt`, `asymptotics_output.txt`)

| n | c(n)/leading | (c−M)/c, M=(−1)^n(T₁+T₂) | rel. error after Bessel terms j≤5 | rel. error, elementary, 3 corrections |
|---|---|---|---|---|
| 400 | 0.94267 | 8.1e−14 | 1.9e−4 | 1.3e−3 |
| 401 | 0.91365 | 4.8e−14 | 3.9e−4 | 2.7e−3 |
| 1000 | 0.96210 | 2.2e−21 | 1.7e−5 | 2.3e−4 |
| 3000 | — | 3.1e−36 | 8.6e−7 | 2.9e−5 |
| 6000 | 0.98371 | 7.7e−51 | 1.2e−7 | 7.6e−6 |

Notes on the table:
- $(c-M)/c$ matches the predicted size $e^{-\frac23\pi\sqrt{n/2}}$ of the $k=3,6$ terms ($e^{-\frac23\pi\sqrt{3000}}=1.5\cdot10^{-50}$ at $n=6000$). This is a sharp check of Theorem A's error term.
- The elementary relative errors decay like $n^{-(I+1)/2}$, as they should.
- Also: $\log c(n)/\sqrt n=2.0947$ at $n=6000$, approaching $\pi/\sqrt2=2.2214$.

### 5.2 Exact formula (`exact_formula_output.txt`; run with `NALL=500 KA=50`)

**Precision.** Terms with $k\le6$ are computed in mpmath at 60 digits, including the Kloosterman constants; the rest are in double precision. An earlier run that used double-precision Kloosterman constants for $k\le6$ lost accuracy at $n\gtrsim400$, which was a precision artefact.

- **All $1\le n\le500$, $K=50$.** $\max|S_K(n)-c(n)|=0.087$ (at $n=254$), with mean $0.014$. $|\operatorname{Im}S_K|\le6\cdot10^{-15}$. **Every value rounds to the exact integer.**
- **Convergence in $K$.** The entries are $(-1)^n\sum_{k\le K}T_k(n)-c(n)$. In the code's notation $S_K:=(-1)^n\sum_{k\le K}T_k$; the referee tabulates $\sum_{k\le K}T_k-(-1)^nc(n)$, which has the opposite sign at odd $n$.

| n | c(n) | K=2 | K=4 | K=6 | K=10 | K=20 | K=40 | K=80 | K=160 | K=320 |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 3 | −1.7e−1 | 1.1e−1 | 1.1e−2 | −5.8e−3 | −3.8e−2 | 3.0e−3 | 1.1e−4 | −2.4e−3 | 1.3e−3 |
| 50 | 38162 | 1.3 | 5.1e−1 | −1.5e−2 | 1.6e−2 | −1.1e−3 | 6.6e−3 | −4.4e−3 | −9.0e−4 | −1.4e−3 |
| 201 | 3.49e10 | −2.4e1 | −3.6 | −1.5 | 4.0e−2 | 2.5e−2 | −6.5e−3 | 5.6e−3 | 4.6e−4 | −3.7e−4 |
| 500 | 2.36e18 | 6.8e3 | 6.3e3 | −6.3 | 6.6e−1 | −5.8e−2 | 1.1e−2 | 1.1e−2 | −1.7e−4 | −6.0e−4 |
| 1001 | 5.24e26 | 9.6e5 | 3.2e6 | −5.9e2 | 6.9 | 7.8e−2 | −1.6e−2 | −9.9e−3 | −5.9e−3 | −2.2e−4 |
| 2000 | 2.27e39 | 3.5e10 | 2.7e10 | −1.9e4 | 8.7e1 | −2.5 | −2.5e−2 | −7.9e−3 | 2.1e−3 | −8.8e−4 |
| 2001 | 1.14e39 | 1.6e10 | −5.6e8 | −1.0e5 | 1.3e2 | 1.5 | 6.7e−2 | −7.0e−3 | 1.4e−3 | 1.6e−3 |

  At $n=2000$ the partial sum with $K=320$ reproduces a 40-digit integer to within $10^{-3}$. Beyond $K\approx40$ the tail fluctuates at the level $10^{-3}$–$10^{-2}$ and slowly decreases. This is consistent with absolute convergence at the rate $k^{-3/2+\varepsilon}$ predicted by Lemma 5.

### 5.3 Transformation checks
- `transform_check_output.txt`: the eta law at 7 cusps; Andrews' even-$k$ law at 15 cusps $\times$ 8 choices of $h'$; and the failure of the odd-$k$ form as transcribed.
- `transform_check2_output.txt`: the corrected odd-$k$ law, the leading constants of $\xi$ and $g_2$, and Lemma 4.
- `kloosterman_check_output.txt`: Lemma 5.

## 6. BCC Theorem 1.2(2)–(4) (`classify_output.txt`; numerical identification only)

**Caveat (from the referee's brute force).** BCC's *printed* 1.2(2)–(4) disagree with brute-force counts under BCC's own definitions, while 1.2(1) agrees. (2) even contradicts BCC's example $p^{eu}_{od}(3)=3$; the corrected (2) is $\tfrac12\bar P(q^2)+\tfrac12\,\mathrm{RHS}(2)$, which has the same three types of piece. Everything below is about the printed series. (3) and (4) should be re-derived before anything is claimed about the counting functions.


Inner sums:
- $S_1=\sum q^n/(-q^2;q^2)_{n+1}$. It satisfies
  $$S_1=q^{-25/24}\sum_{r\ge5}\Big(\frac{-6}{r}\Big)q^{r^2/24},$$
  where $\big(\frac{-6}r\big)=+1$ for $r\equiv1,5,7,11$ and $-1$ for $r\equiv13,17,19,23\pmod{24}$. This is an odd character, so $S_1$ is a weight-$\frac12$ false theta function, up to the single term $r=1$. Checked to $q^{600}$.
- $S_3=\sum(-1)^n(-q;q^2)_{n+1}q^{n^2+n}/(-q^2,q;q^2)_{n+1}$. It satisfies
  $$S_3=-1+2\sum_{m>0\ \rm odd}\Big(\frac{-2}m\Big)q^{(m^2-1)/8},$$
  again an odd character and a weight-$\frac12$ false theta function. Checked to $q^{600}$.
- $S_2=\sum(-1)^nq^{n^2+2n}/((1+q^{2n+2})(q;q^2)_{n+1})$. Its coefficients are tiny ($\le4$ in size up to $q^{600}$), suggesting a σ-type or indefinite-theta object.
- $S_4$, the inner sum of (4), grows like $e^{1.56\sqrt n}$ at $n=600$. I found no linear relation with $\phi,\psi,\nu,f$ (at $\pm q$), $\theta/(q;q^2)$ and similar.

Classification of the functions:
- **(2)** $=\bar P(q^2)$ [weight $-\frac12$] $-\,2q(-q;q^2)_\infty S_1$ [weight 0 × false weight $\frac12$, so mixed false of weight $\frac12$] $+\,4q\bar P(q^2)S_2$ [type unclear].
- **(3)** $=-2q(-q^2;q^2)_\infty S_1+\frac{(-q;q^2)_\infty}{(q;q^2)_\infty}S_3$. Both pieces are weight 0 × false weight $\frac12$, so overall weight $\frac12$, mixed false.
- **(4)** $=(-q^2;q^2)_\infty(1+2qS_4)$: unidentified.

Growth of $\log c(n)/\sqrt n$ at $n=600$: 1.906, 1.964 and 1.985 for (2), (3) and (4), all still rising.

**Verdict.** None of (2)–(4) is visibly a weight-0 mixed mock target in the sense of (1). (2) and (3) contain mixed false pieces of weight $\frac12$, where exact formulas are not expected (BCN's remark). This is heuristic and not proved; the piece $\bar P(q^2)S_2$ deserves a closer look.

## 7. Gaps and caveats
1. **Theorem B: proved, with all inputs either proved here or cited from published sources; the arc-splitting is written out in `bcc_gaps.md` §4 at the level of Rausch §4 and Mauth §4 (refereed: three rounds; `referee_bcc.md`).** The cited inputs are: Andrews' Thms 2.1/2.2; Rademacher's formula for $\omega_{h,k}$; Weil's bound; Estermann's device; Bringmann–Mahlburg Lemma 3.1, and the argument of the proofs of their Props. 3.2–3.3; the Rademacher–Zuckerman Bessel integral. The CRT lemma is new here. Its proof uses the lift-invariance of Rademacher's formula, which is proved in `bcc_gaps.md` §3 step 2 by a periodicity argument; Petersson's formula is background.
2. **Lemma 5(ii)** is now proved by the CRT lemma (`bcc_gaps.md` §3), with the constant $2k_0^{1/2}$. The sharper numerical bound without $k_0^{1/2}$ is not proved, and it is not needed.
3. **Andrews' Theorems 2.1/2.2** are used as published, and both are exact as printed (checked to $10^{-20}$ here and to $10^{-39}$ by the referee). I did not re-derive them.
4. **Mordell-integral bounds** are cited precisely: Bringmann–Mahlburg, Amer. J. Math. 133 (2011), Lemma 3.1, p. 1160, displays (3.6) and (3.9); restated as Mauth Lemma 3.5, pp. 11–12. They are not re-proved. They rely on rotating the contour to $\mathbb R$ before bounding $|\cosh|$.
5. **Classification of BCC 1.2(2)–(4)** is numerical pattern matching only.
6. **Novelty.** No prior asymptotic or exact formula was found, but the result is a routine application of a known method. The finite convolution with Andersen–Anderson's formula for $a_\phi$ (conditionally convergent) and Zuckerman's for $\bar p$ already gives *an* exact formula.

## 8. Files
| file | content | run time |
|---|---|---|
| `common.py` | shared helpers: exact series, Dedekind sums, eta leading constants $C_\xi$, $C_{g_2}$, $C_f$ | — |
| `data.py` | exact $c(n)$ for $n\le6000$, the identities of §3, leading-term ratios (→ `data_output.txt`, `c_values.txt`) | 2 s |
| `transform_check.py` | the eta law, Andrews' even-$k$ law for $f$ at many $(h,k,h')$ (→ `transform_check_output.txt`) | 109 s |
| `transform_check2.py` | the odd-$k$ law (Lemma 3), eta leading constants, Lemma 4 (→ `transform_check2_output.txt`) | 7 s |
| `kloosterman_check.py` | Lemma 5 (→ `kloosterman_check_output.txt`) | 2 s |
| `exact_formula.py` | Theorem B: implementation, error table, convergence in $K$ (→ `exact_formula_output.txt`) | 1445 s (`NALL=500 KA=50`) |
| `asymptotics.py` | Corollary C: Sonine check, Bessel and elementary expansions (→ `asymptotics_output.txt`) | 28 s |
| `classify.py` | BCC 1.2(2)–(4) inner sums and growth (→ `classify_output.txt`) | <1 s |
| `bcc_gaps.md` | the rest of the proof of Theorem B: explicit $C^{\rm odd}$, twisted Kloosterman bounds (Weil for $\gcd(k,6)=1$, CRT lemma otherwise), arc-splitting | — |
| `gaps_check.py` | checks for bcc_gaps.md: $C^{\rm odd}$ vs fit, closed forms of the remainder multipliers, twisted bounds for all multipliers and all twists, $k\le150$ (→ `gaps_check_output.txt`) | 14 s |
| `crt_check.py` | CRT lemma: Rademacher's formula with random lifts, the factorisation with predicted $\beta_M$ (449 pairs, $k\le240$), the bound for all twists (→ `crt_check_output.txt`) | 2 s |
