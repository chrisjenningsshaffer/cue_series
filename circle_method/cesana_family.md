# Cesana's exact formula on the whole excluded family $N=6M^2$

**Status.**
- **Proof.** The method of `rank_exact_N6.md` (Poisson summation, sine kernel, "subtract 1", Rademacher's weight-0 argument, CRT + Weil) proves the exact formula for Cesana's $a_{j,N}(n)$ at **every** $N=6M^2$. The same proof, word for word, covers every $N\ge2$; the hypothesis $\sqrt{N/6}\notin\mathbb Z$ is never used. Nothing breaks. Two things change compared with $M=1$; see §2.
- **Numerics.**
  - Coefficients: 363 values $a_{j,N}(n)$ with $n\ge1$, for $N=24$ (every $j$), $N=54$ (every $j$), $N=96$ and $N=150$, with $n\le400$. The partial sums at $K=300$ are within $0.0085$ of the exact integers. The 24 values with $n=0$, $j>M$ are also within $0.0065$ of $a=1$.
  - Transformation law: matches the $q$-series to $10^{-25}$ at 63 (cusp, $N$, $j$) cases.
  - Kloosterman structure: the predicted classical-Kloosterman structure holds in all 60 prime cases.
  - Cross-check: the formula reproduces Cesana's own Table 1 ($N=3,8,10$) to every printed digit at $J=1,3$.
- **Application (minor; see the caveat below).** Garvan's higher rank $N_T(m,n)$ with $T=27$ (Garvan's $k=14$) lives at $N=2T=54$. I give an exact formula for $N_{27}(m,n)$ at fixed $m$ and checked it numerically. In Garvan's family $N=2T$, the excluded members are $T=3M^2$ with $M$ odd: $T=3$ (the rank), $27$, $75,\dots$.
- **Literature.** Nothing since Cesana treats $N=6j^2$, or removes the hypothesis (§7).
- **Caveat, stated up front (from the referee).** $a_{j,N}(n)=\sum_{\nu\ge1}\psi_j(\nu)\,p\big(n+\frac{j^2-\nu^2}{4N}\big)$ is a *finite* sum of partition numbers. Inserting Rademacher's series therefore gives a single exact series in $k$ trivially, and that series converges faster in practice. The same applies to Cesana's paper and to $N_{27}(m,n)$. The value of Theorem F is structural (a circle-method formula for a mixed false modular form), not computational. For generic $N$, Theorem F is the same series as Cesana's Theorem 1.1, in a cleaner presentation; see §5.

---

## 1. Setting

These are Cesana's objects (arXiv:2303.14025, (1.2)):
$$F_{j,N}(\tau)=\sum_{n\equiv j\,(2N)}\operatorname{sgn}(n)\,q^{n^2/4N},\qquad \mathcal A_{j,N}=\frac{F_{j,N}}{\eta}=q^{\frac{j^2}{4N}-\frac1{24}}\sum_{n\ge0}a_{j,N}(n)q^n .$$

In the notation of `rank_exact_N6.md`, $F_{j,N}=\Psi[\psi_j]:=\sum_{\nu\ge1}\psi_j(\nu)q^{\nu^2/4N}$, with $\psi_j=\mathbf 1_{j\bmod 2N}-\mathbf 1_{-j\bmod 2N}$, which is odd and $2N$-periodic. More generally, let $\psi$ be any $2N$-periodic function with $\nu^2\bmod 4N$ constant on its support. Write $X/\eta=\sum\alpha(\hat n)q^{\hat n}$ and put
$$m_\nu:=\hat n+\tfrac1{24}-\tfrac{\nu^2}{4N}\in\mathbb Z\quad(\nu\in\operatorname{supp}\psi).$$
For Cesana's coefficients, $\hat n=n+\frac{j^2}{4N}-\frac1{24}$ and $m_\nu=n+\frac{j^2-\nu^2}{4N}$.

Further notation:
- $A_k(m)=\sum^*_{h\bmod k}\omega_{h,k}e(-mh/k)$ is Rademacher's Kloosterman sum.
- $Y:=\sqrt{N/6}$, so $Y=M$ in the excluded family.
- $c(y)=\frac{1}{24}\big(1-\frac{y^2}{Y^2}\big)$ and $B_k(y)=\sqrt{c(y)/\hat n}\;I_1\big(4\pi\sqrt{c(y)\hat n}/k\big)$.

## 2. Statements, and what changes compared with $M=1$

**Theorem F (false theta, every $N\ge2$, in particular $N=6M^2$).** Let $\psi$ be odd and $\hat n>0$. Then
$$\boxed{\ \alpha(\hat n)=\sum_{k\ge1}\frac{2\pi}{k\sqrt{2Nk}}\sum_{0<\nu<Nk}\psi(\nu)\,A_k(m_\nu)\ \mathrm{PV}\!\!\int_{-Y}^{Y}\frac{\sin\!\big(\pi y(1-\frac{\nu}{Nk})\big)}{\sin\pi y}\,B_k(y)\,dy\ }$$
The series converges absolutely. Its $k$-th term is $O_{N,\hat n,\varepsilon}(k_0k^{-3/2+\varepsilon})$, where $k_0$ is the part of $k$ supported on the primes dividing $6N$ (that is, on $2$, $3$ and the primes of $M$).

- For $N=6$ this is Theorem 1 of `rank_exact_N6.md`.
- For Cesana's $a_{j,N}(n)$, take $\psi=\psi_j$. The theorem covers every $n\ge1$, and also $n=0$ when $j>M$ (then $\hat n>0$ and $a_{j,N}(0)=1$). Her Theorem 1.1 does not state the case $n=0$.
- The case $\hat n=0$ ($n=0$, $j=M$, which occurs only in the excluded family) is *not* covered: the Weil gcd $(24\hat nN,k_1)$ becomes $k_1$. This is the analogue of the constant term of $J$.

**Theorem T (full theta, every $N\ge2$).** For any admissible $\psi$ and $\hat n>0$, with $\Theta[\psi]=\sum_{\nu\in\mathbb Z}\psi(\nu)q^{\nu^2/4N}$:
$$\alpha(\hat n)=\sum_{k\ge1}\frac{2\pi}{k\sqrt{2Nk}}\sum_{|\mu|<Y}B_k(\mu)\sum_{\nu\bmod 2Nk}\psi(\nu)\,e\Big(\frac{\mu\nu}{2Nk}\Big)A_k(m_\nu).$$
This is the discrete twin of Theorem F: the sine kernel is replaced by $\sum_\mu e(\mu\nu/2Nk)$. Theorem T is needed for the higher ranks (§6). Formulas of this type for weight-0 eta and theta quotients are classical, so the theorem itself is not claimed as new.

**Where $\sqrt{N/6}\in\mathbb Z$ enters Cesana's argument.** It is introduced at one point, §2.3, the splitting of the Mordell integral at $d=1/24$ (her eq. (2.16)–(2.17) and §4, p. 28). The PV over $|x|\le\sqrt{d/N}$ is ill-defined when a pole $x\in\frac1{2N}\mathbb Z$ hits the endpoint, that is, when $2N\sqrt{1/24N}=\sqrt{N/6}\in\mathbb Z$. The referee notes that it is then *used* in three places: the well-definedness of her $I^*$ and $\tilde I$ (§2.3), the principal part in §4.1, and the error terms (`referee_cesana_family.md`, item 1). She raises this as open question (1) in her §6, and her dissertation has the same question in §IV.6.

In our variable $y$ the poles are at the integers and the principal interval is $|y|<Y$. Hence, for $N=6M^2$:

| | $M=1$ ($N=6$) | $M\ge2$ ($N=24,54,96,\dots$) |
|---|---|---|
| boundary poles $y=\pm M$ | cancelled: $(e^{\cdots}-1)$ and $B_k$ vanish there | **same mechanism, unchanged** |
| interior poles in $(-M,M)$ | none ($y=0$ is removable) | **$y=\pm1,\dots,\pm(M-1)$, simple, and $B_k\ne0$ there** |
| main-term integral | proper | **genuine PV** (as in Cesana's generic case) |
| $k_0$ in Lemma 4 | $\{2,3\}$-part | **$(6M)$-smooth part** |
| polar term $q^{\hat n}$, $\hat n<0$ | none | present for $j<M$ (harmless: it is just the principal part) |

The interior poles are not a new difficulty. For $M=1$ the non-principal piece $E^{(0)}$ already carried a PV at every nonzero integer, and it was handled by folding; the principal piece is handled the same way now. The "subtract 1" device is what removes the boundary problem. It works because $\phi_P=(e^{\pi V(1-y^2/Y^2)/12}-1)\mathbf 1_{|y|\le Y}$ and $\phi_E=\mathbf 1_{|y|<Y}+e^{\cdots}\mathbf 1_{|y|\ge Y}$ are both *continuous* at $|y|=Y$, whether $Y$ is an integer or not. The constant $1$ integrates to zero over the full Rademacher circle, so the main term is unchanged.

## 3. Proof of Theorem F

Each step is that of `rank_exact_N6.md` §§4–7, with $12k\to2Nk$, $6k\to Nk$ and $e^{-\pi y^2/12}\to e^{-\pi y^2/2N}$. The steps where something genuinely changes are marked **(new)**.

1. **Lemma 2′ (transformation law).** For $(h,k)=1$ and $\operatorname{Re}z>0$:
   $$\frac{\Psi[\psi]}{\eta}\Big(\frac{h+iz}{k}\Big)=\frac{\omega_{h,k}e(-\frac h{24k})}{\sqrt{2Nk}}F_p(q_1)\sum_{0<\nu<Nk}\psi(\nu)e\Big(\frac{h\nu^2}{4Nk}\Big)\mathrm{PV}\!\!\int_{\mathbb R}e^{\frac{\pi(1-6y^2/N)}{12kz}}\frac{\sin(\pi y(1-\frac\nu{Nk}))}{\sin\pi y}dy .$$
   *Proof.* Poisson summation of $\operatorname{sgn}(x)e^{-\pi tx^2}$ on the classes mod $L=2Nk$, with $t=z/2Nk$. The phase $e(h n^2/4Nk)$ is $L$-periodic, because $L^2/4Nk=Nk\in\mathbb Z$. Then:
   - Lemma 3 (unchanged, any $L$) gives the sine kernel;
   - pair $\nu\leftrightarrow L-\nu$, using $\psi(L-\nu)=-\psi(\nu)$, which forces $\psi(Nk)=0$;
   - multiply by Apostol's $\eta^{-1}$ transformation.

   The exponent is $-\pi y^2/(2Nkz)+\pi/(12kz)=\pi(1-6y^2/N)/(12kz)$.

   `transform_check.py` confirms this against the $q$-series. The cases are $N=6,24,54$, $j\in\{1,5,10\}$ and $\{1,7,27\}$, and the cusps $h/k\in\{0/1,1/2,1/3,3/4,2/5,5/6,3/8,4/9,7/12\}$, where $k$ shares factors 2 and 3 with $M$. The largest relative error is $1.1\times10^{-25}$; it is $\le10^{-27}$ except where $|F|\approx10^{-4}$.
2. **Principal part (new: interior poles).** On $K_k$, put $V=1/(kz)$, so $\operatorname{Re}V=1$. Split $e^{\pi V(1-y^2/Y^2)/12}=\phi_P+\phi_E$, and write the $\ell\ge1$ terms of $F_p(q_1)$ as $\phi_\ell$. All three are continuous and piecewise $C^1$, with $|\phi|\le Ae^{-\pi y^2/2N}$ and $|\phi'|\le A\max(1,|V|)(1+|y|)e^{-\pi y^2/2N}$.
   - Each PV is written in folded form, $\sum_m\int_0^{1/2}(\phi\kappa)(m+u)+(\phi\kappa)(m-u)\,du$.
   - Since $|\phi_P'|\ll|V|$ on $|y|\le Y$, the folded integrand near an interior pole is $\ll\min(|V|,1/u)$. Its integral is $\ll\log(2+|V|)$, which is integrable on $K_k$. This is exactly the bound used for $E^{(0)}$ at $M=1$, so Fubini applies to $\phi_P$ too.
   - At $y=\pm Y$, $\phi_P$ vanishes linearly. If $Y\in\mathbb Z$ this cancels the boundary pole; otherwise no pole is there.
3. **Main term.**
   - For each fixed $y$: $\frac ik\oint_{K_k}(e^{2\pi c(y)/kz}-1)e^{2\pi\hat nz/k}dz=\frac{2\pi}{k}\sqrt{c/\hat n}\,I_1(4\pi\sqrt{c\hat n}/k)$ when $c>0$, and $0$ when $c\le0$. This is the computation of `rank_exact_N6.md` §7.2, which the referee checked independently.
   - The $h$-sum is $\sum_h\omega_{h,k}e(-\frac h{24k})e(\frac{h\nu^2}{4Nk})e(-\frac{\hat nh}k)=A_k(m_\nu)$.
   - **(new)** For $M\ge2$ the PV at the interior poles survives into the final formula. The boundary poles $\pm M$ are removable, because $\sqrt w\,I_1(a\sqrt w)$ is entire in $w$ and vanishes at $w=0$; the integrand is therefore $O(1)$ at $y=\pm M$.
4. **Non-principal parts.** $\phi_E$ and $\phi_\ell$ have $c\le0$ pointwise, so their full-circle integrals vanish. This gives "long arc $=$ full circle $-$ short arc", Rademacher's weight-0 device (unchanged).
5. **Lemma 4′ (Kloosterman bound, new constants).** For $\lambda,\ell\in\mathbb Z$ define $K_k(\lambda,\ell)=\sum^*_h\omega_{h,k}e\big((\ell h'-(\hat n+\frac1{24})h)/k\big)G_{h,k}(\lambda)$, with $G_{h,k}(\lambda)=\sum_{\nu\bmod 2Nk}\psi(\nu)e\big((h\nu^2+2\lambda\nu)/4Nk\big)$. Write $k=k_0k_1$, with $k_0\mid(6N)^\infty$ and $(k_1,6N)=1$. Then
   $$|K_k(\lambda,\ell)|\le C_\psi\,k_0\,k\,\tau(k_1)\,(24\hat nN,\,k_1)^{1/2},$$
   where $C_\psi=\#\{\text{classes in supp}\,\psi\}\cdot\max|\psi|$, which is $2$ for Cesana's $\psi_j$.

   *Proof.* On a class $\nu=j_i+2Ns$ with $s\bmod k$,
   $$e\big(-(\hat n+\tfrac1{24})h/k\big)G=\sum_i\psi(j_i)\,e\Big(\frac{\lambda j_i}{2Nk}\Big)\sum_{s\bmod k}e\Big(\frac{h(Ns^2+j_is-n+t_i)+\lambda s}{k}\Big),\qquad t_i=\frac{j_i^2-j^2}{4N}\in\mathbb Z .$$
   - Split $s$ by CRT. The $k_1$-part is a quadratic Gauss sum with leading coefficient $Nh$, invertible mod $k_1$. It equals $\big(\frac{h}{k_1}\big)\big(\frac{\cdot N}{k_1}\big)\varepsilon\sqrt{k_1}\,e\big(-\overline{4N}(hj_i^2+2j_i\lambda+\lambda^2\bar h)\cdot/k_1\big)$.
   - The class dependence $j_i^2\overline{4N}=j^2\overline{4N}+t_i$ cancels against $t_i$. So every class gives the same $h_1$-dependence, up to a factor independent of $h_1$.
   - The multiplier $\omega_{h,k}$ factors exactly as in the $N=6$ proof; that factorisation does not involve $N$. It contributes $(\frac{h_1}{k_1})e(-\overline{24k_0}(k^2-1)(h_1+\bar h_1)/k_1)$, and the two Jacobi symbols cancel.
   - What remains is a classical Kloosterman sum $S(A,B;k_1)$ with
   $$A\equiv-\overline{24k_0}\,(k^2+24\hat n),\qquad 24\hat n\equiv 24n-1+6j^2\bar N\pmod{k_1},$$
   so $(A,k_1)=(24\hat nN,k_1)$. Weil's bound finishes the proof; the $k_0$-part is bounded trivially by $k_0^2$. Incomplete sums cost a factor $1+\log k$, as before.

   `kloosterman_check.py` tests the two claims numerically:
   - *Structure.* At primes $p\nmid 6N$ ($p\le23$; $N=24,54,150$; several $j,n,\lambda,\ell$) the summand is *exactly* $R\cdot e((Ah+B\bar h)/p)$. The brute-force fit agrees with the predicted $A$ in **60/60** cases, with no failures. So these are Kloosterman sums, not Salié sums, for $M\ge2$ as well.
   - *Bound.* For 120 moduli $k\le121$, including $k_0$ divisible by 2, 3 and 5 (for $N=150$), $\max|K|/\text{bound}=0.85$ and $\max|K|/k=7.5$. The ratio $0.85$ occurs at prime $k=7$, where $|K|$ is essentially $|C|\sqrt p\cdot 2\sqrt p$, so Weil is nearly sharp there.
6. **Convergence.**
   - Lemma 5 holds with $e^{-\pi y^2/2N}$ in place of $e^{-\pi y^2/12}$ and constants depending on $N$; its proof is unchanged.
   - The assembly of `rank_exact_N6.md` §7.4 gives $R_N\ll\frac{\log N}{N}\sum_{k\le N}k_0\tau(k)\log k\,k^{-1/2}$. Here $k_0$ is $S$-smooth for the finite set $S=\{p\mid6N\}$. There are only $(\log X)^{|S|}$ such $k_0\le X$, so the sum is still $\ll N^{1/2+\varepsilon}$, and $R_N\to0$.
   - Absolute convergence: $\mathfrak A_k\ll k_0\tau(k)\log k\,k^{-3/2}e^{X/k}$, as in §7.5. $\square$

The proof of Theorem T is the same, but simpler. Poisson summation of a Gaussian replaces the sign function, so there is no PV. The terms with $|\mu|=Y$ (when $Y\in\mathbb Z$) have exponent exactly $0$: they behave like $\phi_E$ and give nothing on the full circle. The error terms involve the same $K_k(\mu,\ell)$. Lemma 4′ never used that $\psi$ is odd.

**Routine steps not written out.** These are the same as in `rank_exact_N6.md` §10: Poisson summation with a jump off the lattice and continuation to complex $z$; regrouping into residue classes; Fubini with folded PVs; the absolute constant in Lemma 5. The referee judged these routine for $N=6$, and nothing about them depends on $N$.

## 4. Numerical verification (`verify.py`, `verify_output.md`, 52 s on 10 cores)

Implementation (`family.py`):
- Terms with $k\le12$ are computed in mpmath at 60 digits, with 96 Gauss–Legendre nodes per unit panel. Terms with $k>12$ use double precision with 24 nodes per panel.
- Interior poles are removed by subtracting $(-1)^mh(m)/(\pi(y-m))$ and adding back the closed-form PV $\log\frac{Y-m}{m}$.
- Quadrature error at $k=1$: changing 96 to 192 nodes moves the term by $\le10^{-40}$, even at $n=400$.

| N | #coefficients ($n\ge1$) | max $\lvert S_{300}-a\rvert$ | median | max $\lvert S_{100}-a\rvert$ |
|---|---|---|---|---|
| 24 | 115 (all $j=1..23$; $n\in\{1,30,100,250,400\}$) | 0.0084 | 0.0019 | 0.021 |
| 54 | 212 (all $j=1..53$; $n\in\{1,60,200,400\}$) | 0.0056 | 0.0008 | 0.013 |
| 96 | 18 ($j\in\{1,3,4,7,13,47\}$; $n\in\{1,100,300\}$) | 0.0027 | 0.0003 | 0.0066 |
| 150 | 18 ($j\in\{1,5,7,11,25,149\}$; $n\in\{1,100,300\}$) | 0.0061 | 0.0003 | 0.014 |
| 24, 54 | 24 cases with $n=0$, $j>M$ ($a=1$) | 0.0065 | | |

Selected rows ($S_K-a_{j,N}(n)$):

| N | j | n | $a_{j,N}(n)$ | K=1 | K=3 | K=10 | K=50 | K=300 |
|---|---|---|---|---|---|---|---|---|
| 24 | 1 | 400 | 6533160361842406986 | -3.46e7 | -76.5 | 0.0234 | 4.2e-4 | 2.2e-4 |
| 24 | 12 | 400 | 4167375443737691606 | -1.86e7 | -79 | -0.133 | 0.0233 | 0.0035 |
| 24 | 23 | 100 | 21465122 | -636 | -1.46 | 0.0101 | -0.0113 | -0.0026 |
| 24 | 5 | 0 | 1 | -0.382 | -0.188 | -0.0642 | -0.0132 | -0.0025 |
| 54 | 1 | 400 | 6698699969601723885 | -3.42e7 | -181 | -0.111 | 2.8e-4 | 9.5e-5 |
| 54 | 27 | 200 | 3612325812143 | -4.70e4 | -5.35 | 0.0738 | 0.0154 | 0.0022 |
| 54 | 53 | 400 | 403557308807743795 | -6.45e7 | -210 | -0.0392 | -0.0035 | -0.0041 |
| 96 | 4 | 300 | 9249215279526853 | -1.43e6 | -33.6 | -0.0444 | -0.0136 | -0.0021 |

The tail behaves like $C/K$ with $C=O(1)$, as it did for $N=6$.

**Control on the non-excluded side.** At $N=3,8,10$ the same code reproduces Cesana's Table 1 (her $J$ is our $K$):
- $a_{1,3}(10)$: $S_1=29.8989$, $S_3=30.2442$;
- $a_{5,8}(10)$: $S_1=26.2697$, $S_3=26.9853$;
- $a_{3,10}(10)$: $S_1=38.5337$, $S_3=38.9965$.

All agree to every printed digit. So Theorem F's $k$-th term appears to *equal* Cesana's term in her generic case; I checked this numerically and did not prove it.

## 5. What is new compared with Cesana, and why the formula is simpler

*Correction after refereeing.* For generic $N$, Theorem F is *the same series* as Cesana's Theorem 1.1: the referee found the Kloosterman sums identical in 7505 cases, and all 45 entries of her Table 1 match. One finite identity between two forms of the same Weil-representation coefficient is needed for a proof of termwise equality; it is checked numerically, not proved. So "simpler" below refers to the presentation, not to a different formula.

- **Coverage.** Theorem F holds for every $N$, which closes her open question (1). For $n=0$ it adds the case $\hat n>0$.
- **Kloosterman sums.** The main-term sums are Rademacher's $A_k(m_\nu)$ at integer shifts $m_\nu=n+\frac{j^2-\nu^2}{4N}$. Hers are $K_{k,j,N}(n,r,\kappa)$ with a theta multiplier, and she bounds them by Malishev's Salié-type bound. Here Lemma 4′ uses classical Kloosterman sums and Weil.
- **The integral.** One PV integral with a sine kernel and $\approx k$ values of $\nu$. Hers is a double sum over $r<N$ and $\kappa<k$ with a cot kernel.

## 6. Partition statistics in the family

**Garvan's higher ranks.** For $T$ odd (Garvan 1994; notation of Waldherr, *Asymptotics for moments of higher ranks*):
$$\sum_n N_T(m,n)q^n=\frac1{(q)_\infty}\sum_{k\ge1}(-1)^{k-1}q^{k(Tk-1)/2+|m|k}(1-q^k).$$
- $T=1$ is the crank and $T=3$ the rank.
- Completing the square gives $q^{\nu^2/8T}$ with $\nu\equiv 2m\mp1\pmod{2T}$, and the sign fixes $\nu\bmod4T$. So $N_T$ lives at **$N=2T$**.
- $N=6M^2$ requires $T=3M^2$ with $M$ odd. Hence **$T=27$ (Garvan's $k=14$) is the first statistic in the excluded family after the rank**, followed by $T=75,147,\dots$.
- $N=24,96,\dots$ ($M$ even) never occur, since $2T\equiv2\pmod 4$.

**Decomposition** (`higher_rank.py`; exact identity, 0 mismatches for $T=3$ and $T=27$, $0\le m\le12$, $1\le n\le300$). Take $m\ge0$, $c\in\{2m-1,2m+1\}$ with $s_c=\pm1$, and $\chi_c(\nu)=(-1)^{(\nu-c)/2T-1}$ on $\nu\equiv c\pmod{2T}$. Then
$$N_T(m,n)=\sum_cs_c\Big[\alpha_{\rm false}\big(\tfrac{\chi_c(\nu)-\chi_c(-\nu)}2;\hat n_c\big)+\alpha_{\rm full}\big(\tfrac{\chi_c}2;\hat n_c\big)-\!\!\sum_{-c/2T<i\le0}\!\!(-1)^{i-1}p\big(n-\tfrac{i(Ti+c)}2\big)\Big],\qquad \hat n_c=n+\tfrac{c^2}{8T}-\tfrac1{24}.$$
The pieces are as follows.
- **False-theta piece.** It is a combination of Cesana's $\mathcal A_{c,54}$ and $\mathcal A_{c+54,54}$, so it needs Theorem F at the excluded $N=54$.
- **Theta piece.** For $T=3$ it is constant (Euler's pentagonal theorem). For $T=27$ it is $\propto 1/\prod_{n\not\equiv0,\pm(T-c)/2\ (T)}(1-q^n)$ by Jacobi's triple product. That is the generating function of partitions into parts avoiding three residue classes mod 27, a weight-0 modular function; Theorem T handles it.
  - It vanishes when $c\equiv T\pmod{2T}$, that is, $m\equiv14\pmod{27}$ or $m\equiv13\pmod{27}$ for one of the two $c$. This is visible in the output as errors of about $10^{-18}$.

**Exact formula for $N_{27}(m,n)$ at fixed $m$.** Theorem F + Theorem T + finitely many $p$-terms, summed over the same $k$. The $p$-terms can be given by Rademacher's series as in `rank_exact_N6.md` Theorem 2; in the check they are exact integers.
- `higher_rank_output.md` covers $m\in\{0,1,2,5,13,14,20\}$ and $n\in\{1,10,50,150,300\}$, giving $\max|S_{200}-N_{27}(m,n)|=0.0077$.
  - Example: $N_{27}(0,300)=228654174561234$, with $S_{10}-N=0.135$ and $S_{200}-N=0.0013$.
- Theorem T alone at $N=54$ (5 cases, $n\le300$) is within $0.0013$ at $K=200$. At $N=6$ it returns $0$ to $10^{-18}$, as it must, since $\Theta/\eta$ is constant there.

**Other natural objects.**
- *Singlet characters.* $\mathcal A_{j,N}$ is a character of an atypical module of the $(1,p)$-singlet vertex algebra with $p=N$ (Cesana §1). So Theorem F gives exact formulas for singlet characters at $p=6,24,54,96,\dots$, which Cesana's theorem misses.
- *$j\equiv0\pmod M$.* $F_{Mi,6M^2}=\Psi[\mathbf 1_{i\bmod12M}-\mathbf 1_{-i\bmod 12M}]$ in the $N=6$ normalisation, a rank-type false theta with a $12M$-periodic character. For example, $F_{2i,24}$ is an $N=6$ object with period 24. Cesana's family at $N=24$ thus contains "rank with a finer sign pattern".
- I found no named partition statistic at $N=24$ or $N=96$ (cf. §7 item (d)).
- The M2-rank and the overpartition rank have different prefactors ($(-q;q^2)_\infty/(q^2;q^2)_\infty$ and $(-q)_\infty/(q)_\infty$), so they are outside the $1/\eta$ setting.

## 7. Literature (web search, Dec 2026; done by a sub-agent, and I spot-read nothing beyond its report)

- Semantic Scholar lists three papers citing arXiv:2303.14025:
  - Bridges–Bringmann, arXiv:2307.05120;
  - Banerjee–Bringmann–Kane, arXiv:2505.15236;
  - Bringmann–Nazaroglu–van Ittersum, arXiv:2509.21202.

  None treats $N=6j^2$ or removes the hypothesis. All are asymptotics, or concern objects of negative weight.
- Cesana's dissertation (Köln 2023, kups.ub.uni-koeln.de/70405) has the same hypothesis, and §IV.6 asks the same open question.
- Related exact-formula papers do not cover the case:
  - Q. Sun, arXiv:2406.06294 and 2406.07469: rank mod $p$;
  - Bringmann–Craig–Nazaroglu, arXiv:2409.17818: false-indefinite.
- I found no exact formula for fixed-rank $N(m,n)$, fixed-crank $M(m,n)$ or Garvan's $N_T(m,n)$ at fixed $m$.
- Not accessible: Google Scholar's citation list.

## 8. Honest summary

**Proved** (to the standard of `rank_exact_N6.md`, with the same routine steps left implicit):
- Theorem F for all $N\ge2$, $\hat n>0$. In particular it gives Cesana's $a_{j,N}(n)$ at every $N=6M^2$, for $n\ge1$, and for $n=0$ with $j>M$.
- Lemma 4′ (general $N$, CRT + Weil).
- Theorem T.
- The higher-rank decomposition. This is an elementary identity, checked exactly for $m\le12$, $n\le300$; its proof is the same completion-of-square argument as `rank_exact_N6.md` §3.

**Checked numerically, not proved:**
- that Theorem F's $k$-th term coincides with Cesana's term in her generic case (matched at $J=1,3$ for three of her table entries);
- that the observed tail is $O(1/K)$; the proven rate is $K^{-1/2+\varepsilon}$.

**Remains:**
- $\hat n=0$ ($n=0$, $j=M$): not covered, and the Weil gcd degenerates there.
- A written-out proof of the $\omega_{h,k}$ factorisation for $k_0>1$. It is identical to $N=6$ and was confirmed there by the referee, but it was not re-derived here. The prime-$k$ structure test and the bound test above support it.
- Novelty of Theorem T for composite moduli such as 27: not checked against the classical literature (Livingood, Iseki, Hagis).
- The trivial formula (see the caveat at the top). *Corrected after refereeing:* the earlier version of this bullet said a trivial formula for $N_{27}(m,n)$ would need the restricted-partition piece. That is wrong. Garvan's generating function gives $N_T(m,n)=\sum_{k\ge1}(-1)^{k-1}[p(n-e_k)-p(n-e_k-k)]$ directly, a finite sum of about $2\sqrt{2n/T}$ partition numbers. The new content is the single circle-method series, and the fact that the excluded false-theta piece is now covered.
- An independent referee pass on this file.

## 9. Files (all in `scripts/circle/rank_exact/family/`)

| file | content |
|---|---|
| `family.py` | exact coefficients, $A_k$ (Selberg), Theorems F and T (terms, PV quadrature) |
| `verify.py` → `verify_output.md`, `verify_results.json` | §4 run: 387 coefficients at $N=24,54,96,150$ |
| `transform_check.py` → `transform_output.md` | Lemma 2′ against the $q$-series at 63 cases |
| `kloosterman_check.py` → `kloosterman_output.md` | Lemma 4′: prime-$k$ structure and composite-$k$ bound |
| `higher_rank.py` → `higher_rank_output.md` | Garvan $N_{27}(m,n)$: decomposition and exact formula; Theorem T alone |

Run from the repo root with `.venv/bin/python scripts/circle/rank_exact/family/<script>`. Only mpmath is needed.
