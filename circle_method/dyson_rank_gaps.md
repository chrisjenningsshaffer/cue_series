# Closing the gaps G1–G3 of Theorem C (`dyson_rank.md` §5.2)

Compiled 2026-12-19; revised the same day after the referee report (`referee_dyson_rank.md`): status lines corrected, the false remark on Bringmann 2018 removed, Whalen citation removed, §1.6 added (Lemma PP and an algebraic proof of $T_k^{\rm vec}=T_k$), G3 steps 3–4 completed. Second revision: G2 and the $s=\frac34$ step are now cited from the refereed self-contained proof `unitary_proof.md` (§2), and the representation is the $(-i)$-eigenspace restriction $\rho_u^+$. All scripts are in `scripts/circle/rank_composite/`, are self-contained (they import only `rc.py`, `verify.py` and the new `vvmf.py` from this folder), and write a matching `*_output.*` file. Run them from this folder with `.venv/bin/python`. Labels: **[P]** proved here; **[C]** cited (reference given); **[N]** checked numerically; **[O]** open.

## Status

| item | before (`dyson_rank.md`) | now |
|---|---|---|
| G1: vector-valued harmonic Maass form | open for even u; odd u by Bringmann–Ono | **closed for every u ≥ 2** (§1). The completed functions at all torsion points of order u form one $F_u\in H_{1/2}(\rho_u^+)$. Here $\rho_u$ is an explicit monomial representation of $\mathrm{Mp}_2(\mathbb Z)$, induced from a character of $\Gamma_1(u)$, and $\rho_u^+$ is its restriction to the $(-i)$-eigenspace of $\rho_u(Z)$, which contains all values of $F_u$ (PROOF Theorem D(a)). All l at once. [P] from Zwegers, Res. Math. Sci. 6 (2019), Thm 4 [C]; every identity [N] to $10^{-27}$–$10^{-41}$. |
| principal parts at every cusp (Theorem A, fixed-cusp part) | proved in RESULTS §3 with two routine steps unwritten | **proved from G1** (§1.6): Lemma PP gives the principal part of every component in closed form, and Proposition 1.6 converts it into Theorem A's coefficients by an explicit root-of-unity computation. [P]; [N] on 210 726 cusps, $u\le120$, including 8033 cusps with 2–5 polar terms. The *uniform* remainder bound of Theorem A (needed only for Theorem B) is still unwritten. |
| $T_k^{\rm vec}=T_k$ | — | **proved** (Proposition 1.6, §1.6) [P]; [N] to $10^{-27}$ for $u=8,9,10,12$, $k\le60$, and to $10^{-39}$ for $u=46,90$, $k\le30$. |
| G2: cancellation | "my reading" of Andersen–Anderson §5 | **closed** by citation of `unitary_proof.md` Theorem A (cancellation for any unitary $\rho$ with $\rho(Z)=e(-k/2)$, mixed signs, error $x^{1/3+\varepsilon}$, no $s=\frac34$ term), applied to $\rho_u^+$ (§2.1–§2.2). The earlier sketch via Andersen–Anderson's §5 and the Whalen citation are withdrawn. |
| Poincaré series at $s=\frac34$ | — | **closed** by citation of PROOF Theorem B (continuation to $s=\frac34$ with no pole, coefficient formula, constant zero mode, cuspidal shadow; constant $2\pi$ from Bruinier LNM 1780 Thm 1.9) and Theorem C (vanishing) (§2.3, §2.5). |
| G3: no theta correction | proved except u with a sub-product ≡ 23 (mod 24) | **closed for every u** (§3), by a new argument: the S-transform of a would-be theta correction lands in the wrong exponent class modulo p. In fact $M_{1/2}(\rho_u^+)=0$ (Corollary 3.2), which also rules out the $s=\frac34$ term. The level input is PROOF Prop. 5.4(4). [P] modulo Serre–Stark and Shimura's theta inversion [C]. Numerically, no offset at the formerly exceptional u = 46, 69, 92, 95, 119 [N]. |
| **Theorem C** | theorem for u ∈ {2,3,4,6} ∪ primes | **proved for every u ≥ 2, modulo the cited results listed in §6**: Zwegers' $\widehat A_\ell$ law, Shimura's theta inversion and multiplier, Serre–Stark, Bruinier's Thm 1.9 for the constant $2\pi$, and routine standard facts. The analytic input is PROOF Theorems A–C for $\rho_u^+$, whose hypotheses H₀, H₁ are PROOF Theorem D(a) (§4). |
| Weil-type bounds | not written | **Lemma W proved** (§5): every complete or incomplete Theorem-C sum is a bounded combination of Andrews–Lehner sums, so it is $\ll_u\gcd(24n-1,k)^{1/2}k^{1/2+\varepsilon}$ [P]+[C]. |
| Theorem B | sketch, error $O(n^{1/4}\log n)$ | still a **sketch**: the "routine Mordell-integral bounds" and arc completions of RESULTS §4 are not written. For even u the $O(n^\varepsilon)$ version also needs a principal-value version of Bringmann's Lemma 3.1 [O]. |

**Verdict.** The exact formula $A(l/u;n)=\sum_{k\ge1}T_k(n)$, with $T_k$ the explicit closed form of RESULTS §2.1, holds for every modulus $u\ge2$, every $l$ prime to $u$ and every $n\ge1$, the series converging in order of increasing $k$. This includes the formerly open moduli $8,9,10,12,14,15,\dots$ and the formerly exceptional ones $46,69,92,94,95,115,119,\dots$. Where the parts come from:
- G1, G3, Lemma PP, Proposition 1.6 and Lemma W are proved here.
- The analytic input (cancellation, harmonic Poincaré series at $s=\frac34$, Bruinier–Funke vanishing, and the level of $\rho_u^+$) is PROOF Theorems A–D, refereed in `referee_unitary.md`.
- What remains cited is listed in §6.

Notation follows RESULTS §2.1. In addition: $e(x)=e^{2\pi ix}$, $q=e(\tau)$, $\tau=x+iy$; $\psi$ is the multiplier of $\eta$, i.e. $\eta(\gamma\tau)=\psi(\gamma)(c\tau+d)^{1/2}\eta(\tau)$ with the principal branch; row vectors $x=(a,b)\in\mathbb Q^2$ are acted on by $x\gamma$.

---

## 1. G1: the vector-valued harmonic Maass form

### 1.1 The cited input

Following Zwegers, put
- $\vartheta(z;\tau)=\sum_{\nu\in\frac12+\mathbb Z}e^{\pi i\nu^2\tau+2\pi i\nu(z+\frac12)}$;
- $S(z;\tau)=\sum_{\nu\in\frac12+\mathbb Z}\big[\mathrm{sgn}(\nu)-E\big((\nu+\tfrac{\mathrm{Im}\,z}{y})\sqrt{2y}\big)\big](-1)^{\nu-\frac12}e^{-\pi i\nu^2\tau-2\pi i\nu z}$, with $E(t)=2\int_0^te^{-\pi s^2}ds$ (Zwegers' $R$);
- $A_\ell(z_1,z_2;\tau)=e^{\pi i\ell z_1}\sum_{n\in\mathbb Z}\frac{(-1)^{\ell n}e^{2\pi inz_2}q^{\ell n(n+1)/2}}{1-e^{2\pi iz_1}q^n}$;
- $\widehat A_\ell=A_\ell+\frac i2\sum_{\nu=0}^{\ell-1}e^{2\pi i\nu z_1}\,\vartheta\big(z_2+\nu\tau+\tfrac{\ell-1}2;\ell\tau\big)\,S\big(\ell z_1-z_2-\nu\tau-\tfrac{\ell-1}2;\ell\tau\big)$.

**Theorem Z** [C]. **S. Zwegers, *Multivariable Appell functions and nonholomorphic Jacobi forms*, Res. Math. Sci. 6 (2019), Paper 16, Theorem 4** (with Definitions 3–4 for $A_\ell$, $\widehat A_\ell$; checked against the paper, copy in `referee/dl/zwegers_multivariable.pdf`). It is also quoted as Theorem 2.4 of K. Bringmann, *Taylor coefficients of non-holomorphic Jacobi forms and applications*, Res. Math. Sci. 5 (2018), Paper 15 (arXiv:1707.02703). Zwegers' Theorem 4 also gives $\widehat A_\ell(-u,-v)=-\widehat A_\ell(u,v)$, hence $\widehat f_{-x}=-\widehat f_x$. For $n_1,n_2,m_1,m_2\in\mathbb Z$ and $\gamma=(\begin{smallmatrix}a&b\\c&d\end{smallmatrix})\in\mathrm{SL}_2(\mathbb Z)$:
$$\widehat A_\ell(z_1+n_1\tau+m_1,z_2+n_2\tau+m_2)=(-1)^{\ell(n_1+m_1)}e^{2\pi iz_1(\ell n_1-n_2)}e^{-2\pi in_1z_2}q^{\ell n_1^2/2-n_1n_2}\widehat A_\ell(z_1,z_2),$$
$$\widehat A_\ell\Big(\frac{z_1}{c\tau+d},\frac{z_2}{c\tau+d};\gamma\tau\Big)=(c\tau+d)\,e^{\pi ic(-\ell z_1^2+2z_1z_2)/(c\tau+d)}\,\widehat A_\ell(z_1,z_2;\tau).$$
Bringmann's §4.1 already uses the case $\ell=3$ for the rank. [N] Both laws hold to $3\cdot10^{-37}$ at random $(z_1,z_2,\tau)$ for five elliptic shifts and four matrices (`g1_check.py` (1)).

### 1.2 The completed rank function as a Jacobi form

**Definition.** $\Phi(z;\tau):=-\widehat A_3(z,0;\tau)/\eta(\tau)$.

**Lemma 1.1** [P]. $\Phi$ transforms like a Jacobi form of weight $\frac12$, index $-\frac32$, multiplier $\psi^{-1}$ and elliptic character $(-1)^{\lambda+\mu}$:
$$\Phi\Big(\frac z{c\tau+d};\gamma\tau\Big)=\psi(\gamma)^{-1}(c\tau+d)^{1/2}e\Big(\!-\frac{3cz^2}{2(c\tau+d)}\Big)\Phi(z;\tau),\qquad \Phi(z+\lambda\tau+\mu)=(-1)^{\lambda+\mu}q^{3\lambda^2/2}e(3\lambda z)\,\Phi(z).$$
*Proof.* Put $z_2=0$, $\ell=3$ in Theorem Z and divide by $\eta$. $\square$

**Lemma 1.2** (holomorphic part) [P]. For real $\alpha\notin\mathbb Z$ and $\zeta=e(\alpha)$,
$$\Phi(\alpha;\tau)=\frac{q^{-1/24}R(\zeta;q)}{\zeta^{1/2}-\zeta^{-1/2}}+\Phi^-(\alpha;\tau),$$
where $\Phi^-$ is a finite sum of terms $\mathrm{sgn}(\nu+c)\,\mathrm{erfc}(\cdots)$ and is non-holomorphic.

*Proof.*
1. By Theorem Z with $n_2=-1$, $\Phi(z)=-\zeta^{-1}\widehat A_3(z,-\tau)/\eta$.
2. $R(\zeta;q)=(1-\zeta)\zeta^{-3/2}A_3(z,-\tau)/(q)_\infty$ (from RESULTS §3, Step 1; also Bringmann §4.1).
3. In the form $\widehat A_3(z,-\tau)$ the completion terms are $\nu=0$, $S(3z+\tau-1;3\tau)$ with $\mathrm{Im}/\mathrm{Im}=+\frac13$, and $\nu=2$, $S(3z-\tau-1;3\tau)$ with ratio $-\frac13$; the $\nu=1$ term has $\vartheta(1;3\tau)=0$.
4. With ratio $c=\pm\frac13$ there is no $\nu\in\frac12+\mathbb Z$ with $\mathrm{sgn}(\nu)\ne\mathrm{sgn}(\nu+c)$, so $\mathrm{sgn}(\nu)-E(\cdot)=\mathrm{sgn}(\nu)\,\mathrm{erfc}(\cdot)$ in every term. $\square$

[N] `g1_check.py` (2): $|\Phi-(-\zeta^{-1}\widehat A_3(\cdot,-\tau)/\eta)|$ and $|\Phi-q^{-1/24}R/(\zeta^{1/2}-\zeta^{-1/2})-\Phi^-|$ are $\le10^{-40}$ for $l/u\in\{1/8,3/8,2/9,3/10,5/12,1/6\}$. This agrees with Bringmann 2018, §4.1, where $R(\zeta;q)$ includes the constant term 1.

### 1.3 Torsion points and the representation $\rho_u$

**Definition.** For $x=(a,b)\in\mathbb Q^2$ put
$$\widehat f_x(\tau):=e\big(-\tfrac32a^2\tau-\tfrac32ab\big)\,\Phi(a\tau+b;\tau).$$
Let $X_u$ be the set of points of exact order $u$ in $(u^{-1}\mathbb Z/\mathbb Z)^2$, represented in $[0,1)^2$; $|X_u|=J_2(u)$ (48 for $u=8$; 72 for $u=9,10$; 96 for $u=12$). For $x\in\mathbb Q^2$ let $r(x)\in[0,1)^2$ be its reduction mod $\mathbb Z^2$.

**Proposition 1.3** [P]. Let $x=(a,b)$, $(\lambda,\mu)\in\mathbb Z^2$, $\gamma\in\mathrm{SL}_2(\mathbb Z)$.
1. (elliptic reduction) $\widehat f_{x+(\lambda,\mu)}=(-1)^{\lambda+\mu}\,e\big(-\tfrac32(a\mu-b\lambda+\lambda\mu)\big)\,\widehat f_x$.
2. (modular law) $\widehat f_x(\gamma\tau)=\psi(\gamma)^{-1}(c\tau+d)^{1/2}\,\widehat f_{x\gamma}(\tau)$.
3. (the $x_0$ component) For $x_0=(0,l/u)$, $\widehat f_{x_0}(\tau)=\dfrac{q^{-1/24}R(\zeta_u^l;q)}{2i\sin(\pi l/u)}+\widehat f^{\,-}_{x_0}(\tau)$.

*Proof.*
1. Insert the elliptic law of Lemma 1.1 with $z=a\tau+b$ and collect exponents.
2. Let $(a',b')=x\gamma=(aA+bC,\,aB+bD)$. Then $a'\tau+b'=(C\tau+D)(a\gamma\tau+b)$, so Lemma 1.1 gives $\Phi(a\gamma\tau+b;\gamma\tau)=\psi^{-1}(C\tau+D)^{1/2}e\big(-\frac{3C(a'\tau+b')^2}{2(C\tau+D)}\big)\Phi(a'\tau+b';\tau)$. The exponents satisfy $a^2\gamma\tau+ab+\frac{C(a'\tau+b')^2}{C\tau+D}=a'^2\tau+a'b'$; one checks this for $S$ and $T$, and both sides are cocycles.
3. Lemma 1.2 with $\alpha=l/u$, $a=0$. $\square$

Combining 1 and 2: with $F_u:=(\widehat f_x)_{x\in X_u}$ (a column vector),
$$F_u(\gamma\tau)=(c\tau+d)^{1/2}\rho_u(\gamma)F_u(\tau),\qquad \rho_u(\gamma)_{x,y}=\psi(\gamma)^{-1}\,(-1)^{\lambda+\mu}e\big(-\tfrac32(a_0\mu-b_0\lambda+\lambda\mu)\big)\,\delta_{y,r(x\gamma)},$$
where $x\gamma=(a_0,b_0)+(\lambda,\mu)$ and $(a_0,b_0)=r(x\gamma)$ (`vvmf.rho_entry`).

**Properties of $\rho_u$** [P].
- *Representation.* $\rho_u$ is monomial, with entries that are roots of unity of order dividing $\mathrm{lcm}(24,2u)$. The monomial part $M_u(\gamma)=\psi(\gamma)\rho_u(\gamma)$ is a homomorphism of $\mathrm{SL}_2(\mathbb Z)$, so $\rho_u$ is a unitary representation of $\mathrm{Mp}_2(\mathbb Z)$ with finite image (PROOF Prop. 5.4(1)–(2)). [N] `rho_check.py`: $M(g_1g_2)=M(g_1)M(g_2)$ and the metaplectic cocycle identity hold exactly, with no failures, for 60 random pairs and every point of $X_u$, $u\in\{8,9,10,12,46\}$.
- *Induced.* $\mathrm{SL}_2(\mathbb Z)$ acts transitively on $X_u$, the primitive vectors of order $u$. The stabilizer of $x_0=(0,1/u)$ modulo $\mathbb Z^2$ is $\Gamma_1(u)$. Hence
$$\rho_u\cong\mathrm{Ind}_{\widetilde\Gamma_1(u)}^{\mathrm{Mp}_2(\mathbb Z)}\big(\psi^{-1}\mu_{1}\big),\qquad \mu_l(\gamma)=e\Big(\frac{3cdl^2}{2u^2}\Big)(-1)^{cl/u+\lfloor dl/u\rfloor}\quad(\gamma\in\Gamma_1(u)).$$
  This is the multiplier of $\widehat f_{(0,l/u)}$ on $\Gamma_1(u)$. For $u=p$ prime it is Garvan's $\mu(c,d,l,p)$ (Garvan, Trans. AMS 371 (2019), Thm 4.1; Sun (4.12)). [N] `rho_check.py` (iii): it agrees exactly for $u\in\{5,7,8,9,10,12,46\}$, all l, 40 random $\gamma\in\Gamma_1(u)$ each. Every $l$ prime to $u$ occurs in the single orbit, so **one** form $F_u$ carries all the $R(\zeta_u^l;q)$.
- *Level.* $\mu_l\equiv1$ on $\Gamma_1(2u^2)$. The phase in Proposition 1.3 is $\frac{\lambda+\mu}2+\frac32\frac l u\lambda-\frac32\lambda\mu$ with $\lambda=lC/u$, $\mu=l(D-1)/u$, and on $\Gamma_1(2u^2)$ both $\lambda,\mu\in2u\mathbb Z$. So $\widehat f_{x_0}\in H_{1/2}(\Gamma_1(2u^2),\psi^{-1})$. [N] There is no failure in 1520 random elements (`rho_check.py` (iii)).
- *Exponents.* If $a=j/d$ in lowest terms, applying $T^d$ and the elliptic reduction shows that every $q$-exponent of $\widehat f_{(a,b)}$ lies in $-\frac{(1-6a)^2}{24}+\frac1d\mathbb Z$. An exponent class contains $0$ only for $a\in\{\frac16,\frac56\}$, and so only when $6\mid u$. (If $6\nmid d$ then $24\nmid(d-6j)^2$. If $d=6d'$ with $d'>1$, a prime of $d'$ would divide $j$.)

- *The genuine representation $\rho_u^+$.* $\rho_u$ itself is **not** compatible with weight $\frac12$ in the sense $\rho(Z)=e(-\frac14)$: for $u\ge3$, $\rho_u(Z)=iM_u(-I)$ permutes $e_x\mapsto e_{r(-x)}$ up to phases and is not scalar. The law $F_u(Z\tau)=F_u(\tau)$ gives $\rho_u(Z)F_u=-iF_u$, so all values of $F_u$ lie in $V_{-i}=\ker(\rho_u(Z)+i)$. Let $\rho_u^+:=\rho_u|_{V_{-i}}$. By PROOF Theorem D(a) / Prop. 5.4, $\rho_u^+$ satisfies H₀ ($k=\frac12$) and H₁ with $N=\mathrm{lcm}(2u^2,24)$ (§2.1). The induced description above is that of $\rho_u$; $\rho_u^+$ is its $(-i)$-eigenspace.

**Theorem G1** [P]. For every $u\ge2$, $F_u\in H_{1/2}(\rho_u^+)$: a vector-valued harmonic Maass form of weight $\frac12$ and type $\rho_u^+$ (values in $V_{-i}\subset\mathbb C^{X_u}$). Its $x_0=(0,l/u)$ component has holomorphic part $q^{-1/24}R(\zeta_u^l;q)/(2i\sin\frac{\pi l}u)$.
- *Transformation law:* Proposition 1.3.
- *Harmonicity:* every non-holomorphic term is a holomorphic function of $\tau$ times $S(c\tau'+d';\tau')$ with $c,d'$ real. By Zwegers' thesis (Utrecht 2002, Thm 1.16 and Prop. 1.15, the $\partial_{\bar\tau}$ formula for $R$) [C], $\xi_{1/2}\widehat f_x$ is a holomorphic unary theta series of weight $\frac32$. [N] $\Delta_{1/2}\widehat f_x=0$ to $10^{-16}$ (the finite-difference floor) at 10 points (`g1_check.py` (4)).
- *Growth:* the holomorphic parts have the finite principal parts of §1.4. The non-holomorphic parts decay like $e^{-\varepsilon y}$, because the shadows have no exponent-0 term. The decay can be slow: for $x=(1/8,3/8)$ the leading shadow exponent is $1/384$. [N]
- *Cusp-form shadow:* $\xi_{1/2}F_u\in S_{3/2}(\bar\rho_u^+)$, since unary theta series $\sum\nu e(\cdot)q^{3\nu^2/2}$ have no constant term.

**Remark (Weil representation).** I do not identify $\rho_u$ with a Weil representation. Nothing below needs one: PROOF Theorems A–C use only H₀, and G3 (§3) uses only the level (H₁, PROOF Prop. 5.4) and the monomial form of $\rho_u(S)$. The shadows lie in Weil representations of rank-one lattices $L(N)$, which is the picture of Andersen–Williams for $\gcd(u,6)=1$ and of Andersen–Anderson's $H^{(3,2)}$, $H^{(3,3)}$ for $u=4,6$. The full form $F_u$ need not.

### 1.4 Holomorphic parts and principal parts of every component

The holomorphic part of $\widehat f_{(a,b)}$ ($0\le a<1$) is an explicit $q$-series (`vvmf.hol_terms`). It is $-\eta^{-1}$ times
- the $q$-expansion of $A_3(a\tau+b,0)$, plus
- the terms $\frac i2e(\nu z)\vartheta(\nu\tau+1;3\tau)\cdot w\,(-1)^{\nu'-1/2}e^{-3\pi i\nu'^2\tau-2\pi i\nu'Z}$, for $\nu=1,2$ and those $\nu'\in\frac12+\mathbb Z$ with $\mathrm{sgn}(\nu')\ne\mathrm{sgn}(\nu'+a-\nu/3)$, with weight $w=\mathrm{sgn}\,\nu'-\mathrm{sgn}(\nu'+a-\nu/3)$ ($\mathrm{sgn}\,0=0$).

These are the pieces of $S$ that do not decay. [N] `g1_check.py` (3b): $\widehat f_x-\mathrm{hol}_x-\mathrm{nonhol}_x=0$ to $10^{-40}$ for 28 points, with $\mathrm{nonhol}_x$ computed from the erfc pieces alone. The resulting principal parts are given in closed form by Lemma PP (§1.6).

### 1.5 Theorem A from G1

For the cusp $h/k$ take $\gamma=(\begin{smallmatrix}h&\beta\\k&\delta\end{smallmatrix})\in\mathrm{SL}_2(\mathbb Z)$ and $y=r(x_0\gamma)$. With $\tau=(h+iz)/k$ one has $k\tau'+\delta=i/z$, so Proposition 1.3 gives
$$R(\zeta;q)\sim2is\,e\big(\tfrac h{24k}\big)\rho_u(\gamma)_{x_0,y}\,e^{\pi i/4}e^{-\pi z/12k}z^{-1/2}\sum_{m\le0}c_y(m)e\big(\!-\tfrac{m\delta}k\big)e^{-2\pi m/(kz)},$$
summed over the principal part $\sum_{m\le0}c_y(m)q^m$ of $\widehat f_y$. [N] `g1_identify.py` (a) compares this with Theorem A (`rc.principal_parts_data`) and with Theorem A's constant term $c_0$, at every cusp $h/k$ with $k\le60$, for $u\in\{8,9,10,12\}$ and all $l$:

| u | cusps | principal-part terms | of which constant terms | max deviation |
|---|---|---|---|---|
| 8 | 2204 | 913 | 0 | $3.0\cdot10^{-30}$ |
| 9 | 3306 | 1070 | 0 | $4.7\cdot10^{-30}$ |
| 10 | 2204 | 753 | 0 | $3.9\cdot10^{-30}$ |
| 12 | 2204 | 933 | 274 | $3.4\cdot10^{-27}$ |

The supports agree exactly, and replacing $\delta$ by $\delta+k$ changes nothing. This is an independent check of Theorem A, including its boundary constant terms and the sign factors of Proposition B1: there the Poisson summation, here Zwegers' transformation law. §1.6 turns the check into a proof.

### 1.6 Closed-form principal parts, and $T_k^{\rm vec}=T_k$ [P]

This section derives Theorem A's principal parts and constant terms (RESULTS §2.2, the fixed-cusp statement) from G1 by algebra. As a consequence, the explicit closed form $T_k$ of RESULTS §2.1 equals the vector-valued $T_k^{\rm vec}$ for every $k$. Neither the principal-value Poisson summation nor the Abel summation of RESULTS §3 is used. Write $\delta(t,r)=\frac{36t^2-12(2r+1)t+1}{24}$.

**Lemma PP** (principal part of every component) [P]. Let $0\le a<1$, $b\in\mathbb R$, and $b\notin\mathbb Z$ if $a=0$. The principal part of $\widehat f_{(a,b)}$, i.e. the terms $c\,q^{m}$ with $m\le0$ of its holomorphic part, is:

| $a$ | principal part of $\widehat f_{(a,b)}$ |
|---|---|
| $0$ | $q^{-1/24}/(2i\sin\pi b)$ |
| $0<a<\frac16$ | $\sum_{r\ge0,\ \delta(a,r)>0}\ -e\big(\frac{(2r+1)b}2-\frac{3ab}2\big)\,q^{-\delta(a,r)}$ |
| $\frac16$ | constant $-\frac12e\big(\frac b2-\frac{3ab}2\big)$ |
| $\frac16<a<\frac56$ | none |
| $\frac56$ | constant $-\frac12e\big(\frac{5b}2-\frac{3ab}2\big)$ |
| $\frac56<a<1$ | $\sum_{r\ge0,\ \delta(1-a,r)>0}\ -e\big(\frac{(5-2r)b}2-\frac{3ab}2\big)\,q^{-\delta(1-a,r)}$ |

*Proof.* For $a=0$ this is Lemma 1.2: the holomorphic part is $q^{-1/24}R(e(b);q)/(e(b/2)-e(-b/2))$ and $R=1+O(q)$. Let $0<a<1$ and $z=a\tau+b$. By Theorem Z ($n_2=-1$), $\widehat f_{(a,b)}=-e(-\tfrac32a^2\tau-\tfrac32ab)\,e(-z)\,\widehat A_3(z,-\tau)/\eta$. Its holomorphic part has three sources.
1. *The Appell sum.* $-e(-z)A_3(z,-\tau)=-e(z/2)\sum_n(-1)^nq^{n(3n+1)/2}/(1-e(b)q^{n+a})$. Expand geometrically: $\sum_{m\ge0}$ if $n+a>0$, and $-\sum_{m\ge1}e(-mb)q^{-m(n+a)}$ if $n+a<0$. With the prefactor and $1/\eta=q^{-1/24}(1+O(q))$, the term $(n,m)$ has exponent
   - $-\delta(a,m)+\frac{n(3n+1)}2+mn$ for $n\ge0$, coefficient $-(-1)^ne(\frac{(2m+1)b}2-\frac{3ab}2)$;
   - $-\delta(1-a,m+2)$ for $n=-1$, $m\ge1$, coefficient $-e(\frac{(5-2(m+2))b}2-\frac{3ab}2)$;
   - positive exponents for $n\le-2$.

   Since $\delta\le\frac1{24}<1$, only $n=0$ (all $m$) and $n=-1$ can be polar, and multiplying by the $O(q)$ part of $1/\eta$ never produces a polar term. $\delta(a,m)>0$ for $m\ge1$ forces $a<0.03$ ($m=1$: $a<\frac{3-\sqrt8}6$ or $a>\frac{3+\sqrt8}6$); note $\delta(a,1)=\delta(1-a,1)$.
2. *Completion term $\nu=0$:* $\frac i2\vartheta(1-\tau;3\tau)S(3z+\tau-1;3\tau)$, with $c=\mathrm{Im}/\mathrm{Im}=a+\frac13$. Its non-decaying ("sgn-mismatch") part is present iff $c\ge\frac12$, i.e. $a\ge\frac16$. It consists of the single index $\nu'=-\frac12$, with weight $w=-2$ ($a>\frac16$) or $w=-1$ ($a=\frac16$). Together with $\vartheta(1-\tau;3\tau)=\sum_{\mu\in\frac12+\mathbb Z}q^{3\mu^2/2-\mu}e(\frac{3\mu}2)$ it contributes exponents $-\delta(a,0)+P$, $P\in\{0,1,2,5,7,\dots\}$ (from $\mu=\frac12,-\frac12,\frac32,\dots$), with coefficient $\frac i2w\,e(\frac{3\mu}2-\frac12)e(\frac b2-\frac{3ab}2)$.
   - $\mu=\frac12$ gives $-\frac w2e(\frac b2-\frac{3ab}2)q^{-\delta(a,0)}$. For $a>\frac16$ this cancels the $(n,m)=(0,0)$ Appell term to all orders in $1/\eta$. For $a=\frac16$ it leaves half of it: the constant in the table.
   - $\mu=-\frac12$ gives $-e(\frac b2-\frac{3ab}2)q^{-\delta(a,0)+1}$, and $-\delta(a,0)+1=-\delta(1-a,2)$, which is polar only for $a>0.98$.
3. *Completion term $\nu=2$:* $\frac i2e(2z)\vartheta(\tau+1;3\tau)S(3z-\tau-1;3\tau)$, with $c=a-\frac13$. Its non-decaying part is present iff $a\ge\frac56$: again $\nu'=-\frac12$, with $w=-2$ or $-1$. The $\mu=-\frac12$ term of $\vartheta(\tau+1;3\tau)=\sum q^{3\mu^2/2+\mu}e(\frac{3\mu}2)$ gives $\frac w2e(\frac{5b}2-\frac{3ab}2)q^{-\delta(1-a,0)}$; the other $\mu$ give exponents $-\delta(1-a,0)+\{1,2,\dots\}>0$.
4. The $\nu=1$ term vanishes ($\vartheta(1;3\tau)=0$), and with $|c|<\frac12$ a completion term has no non-decaying part.

Collecting: for $0<a<\frac16$ the polar terms are the $(0,m)$ Appell terms, $r=m$. For $\frac56<a<1$, with $t=1-a$, they are:
- $r=0$ from source 3;
- $r=1$ from the Appell term $(0,1)$;
- $r=2$ from source 2 with $\mu=-\frac12$;
- $r\ge3$ from the Appell terms $(-1,r-2)$.

All four have the coefficient $-e(\frac{(5-2r)b}2-\frac{3ab}2)$. Between $\frac16$ and $\frac56$ nothing survives. $\square$

[N] `g1_closedform.py` (a): Lemma PP agrees with the exact $q$-expansion `hol_terms` (supports identical, coefficients to $10^{-39}$) on 2542 points of $X_u$, $u\in\{7,12,35,46,60,90,120\}$, with up to 5 polar terms.

**Lemma 1.5** (Dedekind sums cancel) [P]. For $\gamma=(\begin{smallmatrix}h&B\\k&d\end{smallmatrix})\in\mathrm{SL}_2(\mathbb Z)$ with $k\ge1$,
$$\psi(\gamma)^{-1}e\big(\tfrac h{24k}\big)\omega_{h,k}^{-1}=e\big(\tfrac18-\tfrac d{24k}\big).$$
*Proof.* Use Rademacher's formula $\psi(\gamma)=e\big(\frac{h+d}{24k}-\frac{s(d,k)}2-\frac18\big)$ (e.g. Apostol, *Modular functions and Dirichlet series*, Thm 3.4, with $s(-d,k)=-s(d,k)$) [C], and $s(d,k)=s(h,k)$ since $hd\equiv1\pmod k$ (Rademacher–Grosswald, *Dedekind sums*, Ch. 3) [C]. $\square$ [N] 0 violations on all 210 726 cusps of (b).

With $\gamma=\gamma_{h,k}$ as above, Proposition 1.3 and Lemma 1.5 give the coefficient attached by G1 to a principal-part term $c_y(m)q^m$ of $\widehat f_y$, $y=r(x_0\gamma)$:
$$c^{\rm vec}=2is\,e\big(\tfrac h{24k}\big)\rho_u(\gamma)_{x_0,y}\,e^{\pi i/4}\,c_y(m)\,e\big(\!-\tfrac{md}k\big)\,\omega_{h,k}^{-1}=-2s\,e\big(\!-\tfrac d{24k}\big)\,\varepsilon\,c_y(m)\,e\big(\!-\tfrac{md}k\big),$$
where $\varepsilon=(-1)^{\lambda+\mu}e(-\frac32(\beta\mu-b_0\lambda+\lambda\mu))$ is the elliptic phase. Here $X:=k\alpha$, $Y:=d\alpha$, $\lambda=\lfloor X\rfloor$, $\mu=\lfloor Y\rfloor$, $\beta=X-\lambda=\beta_k$, $b_0=Y-\mu$, and $y=(\beta,b_0)$. Note $dX/k=Y$ and $kY=d\lambda+d\beta$.

**Proposition 1.6** [P]. For every $u\ge2$, $l$ prime to $u$, and every cusp $h/k$, the multiset of pairs $(\delta=-m,\,c^{\rm vec})$ coincides with Theorem A's principal part $\{(\delta_j,c_j)\}$ and constant term $c_0$ (RESULTS §2.2). Consequently $T_k^{\rm vec}(n)=T_k(n)$ for all $k,n$, and the fixed-cusp statement of Theorem A holds.

*Proof.* Write $\equiv$ for congruence of exponents modulo 1. Two facts are used throughout.
- Theorem A's coefficients do not depend on the representative of $\nu$ mod $k$. Under $\nu\mapsto\nu+k$, $j\mapsto j+h$, the D-coefficient changes by $(-1)^{k+h+hk+1}=1$. The B-coefficient changes by $(-1)^{k+h+hk}=-1$, which is compensated by $\sin(\pi(\nu+k)/k)=-\sin(\pi\nu/k)$.
- $(d+1)(B+1)$ is even, because $hd-Bk=1$ forbids $d,B$ both even.

The cases follow Lemma PP.
- **B-case** ($\beta=0$, $u\mid k$). Here $c_y=1/(2i\sin\pi b_0)$ and $m=-\frac1{24}$, so $c^{\rm vec}=is\,\varepsilon/\sin\pi b_0$ with $\varepsilon\equiv\frac{\lambda+\mu}2+\frac32\lambda b_0-\frac32\lambda\mu$. In Theorem A take $M=\lambda$, $\nu=\lambda d$, $j=\lambda B$. Then $\sin(\pi\nu/k)=\sin\pi Y=(-1)^\mu\sin\pi b_0$, and $\frac{3h\nu^2}{2k}=\frac32\lambda Y\,hd=\frac32\lambda Y+\frac32B d\lambda^2$. The two exponents differ by $\frac{\lambda(d+B-1)+3Bd\lambda^2}2+3\lambda\mu\equiv0$: for odd $\lambda$ the numerator is $\equiv(d+1)(B+1)$.
- **D-case, $0<\beta<\frac16$** ($\sigma=-1$, $t=\beta$, $M=-\lambda$). Lemma PP gives $c_y=-e(\frac{(2r+1)b_0}2-\frac{3\beta b_0}2)$ at $m=-\delta(\beta,r)=-\delta_{k,r}$. Expanding $\beta=X-\lambda$, $b_0=Y-\mu$ and using $dX/k=Y$, all terms in $XY$, $X\mu$ and $Y\lambda$ cancel, leaving
  $$c^{\rm vec}=-2s\,e\Big(\frac\lambda2+\frac{3d\lambda^2+(2r+1)d\lambda}{2k}\Big).$$
  Theorem A with $\nu=-\lambda d$, $j=-\lambda B$ gives $-2s\,e\big(\frac{\lambda(d+B)}2+\frac{3hd^2\lambda^2+(2r+1)d\lambda}{2k}\big)$. The difference is $\frac{\lambda(d+B-1)}2+\frac{3d\lambda^2B}2\equiv0$.
- **D-case, $\frac56<\beta<1$** ($\sigma=+1$, $t=1-\beta$, $M=\Lambda:=\lambda+1$). With $c_y=-e(\frac{(5-2r)b_0}2-\frac{3\beta b_0}2)$, the same cancellation gives $c^{\rm vec}=-2s\,e\big(\frac\Lambda2+\frac{3d\Lambda^2-(2r+1)d\Lambda}{2k}\big)$. Theorem A with $\nu=\Lambda d$, $j=\Lambda B$ gives $-2s\,e\big(\frac{\Lambda(d+B)}2+\frac{3hd^2\Lambda^2-(2r+1)d\Lambda}{2k}\big)$; the difference is again $\frac{\Lambda(d+B-1)+3d\Lambda^2B}2\equiv0$.
- **Constant terms** ($\beta=\frac16,\frac56$). Lemma PP's constants are half of the $r=0$ coefficients of the two D-cases, and so is Theorem A's $c_0$. The same computation applies.
- **$\frac16<\beta<\frac56$.** Both sides are empty.

The exponents agree because $\delta(t,r)=\delta_{k,r}$ with the same $t$ and the same range $\delta>0$. Hence the circle-method transforms agree term by term: $T_k^{\rm vec}=T_k$.

For the fixed-cusp asymptotic of Theorem A: Proposition 1.3 writes $R(\zeta;q)$ near $h/k$ as the principal part above, plus the non-polar holomorphic terms of $\widehat f_y$, which give $O(e^{-\varepsilon/|z|})$ in a sector, plus $\widehat f_y^{\,-}(\tau')$ with $\mathrm{Im}\,\tau'=\mathrm{Re}(1/z)/k\to\infty$, which tends to $0$. $\square$

*Scope.* This proves Theorem A's principal parts and constant terms, and its remainder $E_{h,k}(z)\to0$ for fixed $h/k$. It does **not** prove the uniform bound $E_{h,k}(z)\ll_u\log(2+1/|z|)$ on Farey arcs, which is used only in Theorem B.

[N] `g1_closedform.py`:
- (b) $c^{\rm vec}$ built from Lemma PP (no $q$-series) and Proposition 1.3 agrees with Theorem A (`rc.principal_parts_data` and $c_0$). This covers every cusp with $k\le120$ for $u\in\{8,9,10,12,15,18,35,46\}$, and $k\le60$ for $u\in\{60,90,120\}$: 210 726 cusps and 82 329 terms, including 8033 cusps with 2–5 polar terms and all constant-term cusps for $6\mid u$. Supports are identical and the maximum deviation is $1.3\cdot10^{-36}$.
- (c) $T_k^{\rm vec}=T_k$ to $10^{-39}$ for $u=46,90$, $k\le30$ (cases with $r\ge1$).

---

## 2. G2 and the Poincaré series: citations of `unitary_proof.md`

G2 and the continuation to $s=\frac34$ are proved, self-contained and for an arbitrary unitary representation, in `unitary_proof.md` (refereed: `referee_unitary.md`, verdict "accept with minor revision"; the factor-2 error found there is corrected in PROOF's Proposition 5.4′). This section only records the statements used and how $\rho_u^+$ meets their hypotheses. All proofs are in PROOF.md. The earlier sketch, which applied the proof of Andersen–Anderson's Thm 5.1 to $\rho_u$, is withdrawn, together with its citations of Whalen and of Hejhal's $L^2$ theory.

**Hypotheses** (PROOF §0).
- **H₀:** $\rho$ is a finite-dimensional unitary representation of $\widetilde\Gamma=\mathrm{Mp}_2(\mathbb Z)$ with $\rho(Z)=e(-k/2)$, $k=\pm\frac12$, $Z=(-I,i)$.
- **H₁:** H₀ holds, and $\rho(s_\theta(\gamma))=\mathrm{id}$ on $\Gamma(N)$ for some $N\equiv0\pmod4$, where $s_\theta$ is the theta-multiplier lift.

The Kloosterman sum $S_{v,w}(\tilde m,\tilde n,c)$ for $\rho(T)$-eigenvectors $v,w$ is PROOF (0.1).

### 2.1 The representation is $\rho_u^+$

The formal $\rho_u$ on $\mathbb C^{X_u}$ (§1.3) is a unitary representation, but it does **not** satisfy H₀. $\rho_u(Z)=i\,M_u(-I)$ maps $e_x$ to a unimodular multiple of $e_{r(-x)}$, which for $u\ge3$ is not scalar. The transformation law gives $\rho_u(Z)F_u=-iF_u$, so every value of $F_u$ lies in $V_{-i}=\ker(\rho_u(Z)+i)$, a subrepresentation.

**Theorem D(a) of PROOF** (= Proposition 5.4) [P there]. $\rho_u^+:=\rho_u|_{V_{-i}}$ satisfies H₀ with $k=\frac12$, and H₁ with $N=\mathrm{lcm}(2u^2,24)$. Precisely:
- the monomial part $M_u$ is a homomorphism and is trivial on $\Gamma(2u^2)$ (Prop. 5.4(1), (4));
- $\mu_1(\gamma)=M_u(\gamma)_{x_0,x_0}=1$ on $\Gamma_1(2u^2)$ (Prop. 5.4(4));
- $\eta(\gamma\tau)=j_\theta(\gamma,\tau)\eta(\tau)$ on $\Gamma(24)$ (Lemma 5.2(a)).

Hence $\rho_u^+(s_\theta(\gamma))=\mathrm{id}$ on $\Gamma(\mathrm{lcm}(2u^2,24))$ (Prop. 5.4(5)). In particular $\rho_u^+$ has finite image, although Theorems A–C below do not use that.

Throughout, $F_u\in H_{1/2}(\rho_u^+)$ (Theorem G1, read with values in $V_{-i}$).

### 2.2 Cancellation: PROOF Theorem A [P there]

Under H₀ and $\tilde m\tilde n<0$:
$$\sum_{0<|c|\le x}\frac{S(\tilde m,\tilde n,c)}{|c|}=2\sum_{0<c\le x}\frac{S(\tilde m,\tilde n,c)}{c}=\sum_{s_j\in E_\rho}a_jx^{2s_j-1}+O(x^{1/3+\varepsilon}).$$
Here $E_\rho\subset(\frac12,\frac34)$ is the finite set of exceptional spectral parameters. The eigenvalue $\frac3{16}$ ($s=\frac34$) contributes nothing, so $\sum_{0<c\le x}S/c\ll x^{1/2-\delta_\rho+\varepsilon}$.
- The same holds for $S_{v,w}$ with $\rho(T)$-eigenvectors $v,w$.
- The factor 2 here is only $S(-c)=S(c)$ under H₀ (PROOF Lemma 1.1(2)). It is **not** a factor between GAPS's sums and $\rho_u^+$-sums; there is none (§2.4).
- No Weil bound is used; the trivial bound $|S|\le|c|$ gives the $x^{1/3+\varepsilon}$.
- For $\rho_u^+$ the $\frac3{16}$ eigenspace is in any case empty, since it is $y^{1/4}M_{1/2}(\rho_u^+)$ (or the conjugate) and $M_{1/2}(\rho_u^+)=0$ by Corollary 3.2.

### 2.3 The Poincaré series at $s=\frac34$: PROOF Theorem B [P there, constant cited]

Under H₀ with $k=\frac12$ and $\tilde m<0$, $\tilde m\in\mu_\alpha+\mathbb Z$, there is $P_{\alpha,\tilde m}\in H_{1/2}(\rho)$, unique up to $M_{1/2}(\rho)$, with principal part $q^{\tilde m}e_\alpha$. It has the following properties.
- (i) $P_{\alpha,\tilde m}$ is harmonic and modular of type $\rho$.
- (ii) Its $q^{\tilde n}e_\beta$ coefficient, $\tilde n>0$, is
$$b_\beta(\tilde n)=2\pi\Big(\frac{|\tilde m|}{\tilde n}\Big)^{1/4}\sum_{c\ge1}\frac{S_{\alpha\beta}(\tilde m,\tilde n,c)}cI_{1/2}\Big(\frac{4\pi\sqrt{|\tilde m|\tilde n}}c\Big),$$
  convergent in order of increasing $c$. The constant $2\pi$ is Bruinier's normalization (LNM 1780, Thm 1.9) [C], checked by PROOF's referee against the PDF.
- (iii) The zero mode in components with $\mu_\beta=0$ is a constant, with no $y^{1/2}$ term.
- (iv) $\xi_{1/2}P_{\alpha,\tilde m}$ is a cusp form.

For $\rho_u^+$, $M_{1/2}(\rho_u^+)=0$ (Corollary 3.2), so $P$ is unique. PROOF's construction is by cut-off and resolvent; it is not the $L^2$ argument of the first draft, which does not apply for $\tilde m<0$.

### 2.4 Theorem C's sums are $\rho_u^+$-Kloosterman sums, with no factor 2

**PROOF Proposition 5.4′** [P there]. Fix $x_0=(0,l/u)$, $u\ge3$, and a principal exponent $\tilde m<0$. Let $Q_{\tilde m}\in\mathbb C^{X_u}$ have entries $(Q_{\tilde m})_y=c_y(\tilde m)$, the $q^{\tilde m}$-coefficients of the holomorphic parts $\widehat f_y^{\,+}$. Let $P=\frac12(1+i\rho_u(Z))$ be the orthogonal projection onto $V_{-i}$. Then:
- $Q_{\tilde m}\in V_{-i}$, and $\rho_u(T)Q_{\tilde m}=e(\tilde m)Q_{\tilde m}$;
- $Pe_{x_0}$ is a $\rho_u(T)$-eigenvector with eigenvalue $e(-\frac1{24})$;
- the $k$-sum of the circle method,
$$G_k(\tilde m,n):=e(\tfrac18)\sum_{h\bmod k}^*\rho_u(\tilde\gamma_{h,k})_{x_0,y}\,c_y(\tilde m)\,e\Big(\frac{-\tilde m\delta-\tilde nh}k\Big),\quad \gamma_{h,k}=\begin{pmatrix}h&\beta\\k&\delta\end{pmatrix},\ y=r(x_0\gamma_{h,k}),\ \tilde n=n-\tfrac1{24},$$
  equals $S^{\rho_u^+}_{Q_{\tilde m},Pe_{x_0}}(\tilde m,\tilde n,k)$ exactly, summand by summand in $h$, **with no factor 2**.

Hence
$$T_k^{\rm vec}(n)=2i\sin\big(\tfrac{\pi l}u\big)\frac{2\pi}k\sum_{\tilde m<0}S^{\rho_u^+}_{Q_{\tilde m},Pe_{x_0}}(\tilde m,\tilde n,k)\Big(\frac{|\tilde m|}{\tilde n}\Big)^{1/4}I_{1/2}\Big(\frac{4\pi\sqrt{|\tilde m|\tilde n}}k\Big),$$
and $\sum_kT_k^{\rm vec}(n)$ is $2i\sin(\pi l/u)$ times the $x_0$-coefficient at $q^{\tilde n}$ of the Poincaré series of §2.3 with principal part $\sum_{\tilde m}q^{\tilde m}Q_{\tilde m}$ (PROOF §5.2, Consequences). Here $e(\frac18)=e^{\pi i/4}$ is the factor that already appears in §1.5–§1.6.

**The case $u=2$.** Prop. 5.4′ is stated for $u\ge3$. For $u=2$ every point of $X_2=\{(0,\frac12),(\frac12,0),(\frac12,\frac12)\}$ satisfies $r(-x)=x$, and $\rho_2(Z)=-i\cdot I$ (checked exactly with `vvmf.rho_entry`). So $\rho_2^+=\rho_2$, the projection $P$ is the identity, and Prop. 5.4′ holds trivially. In any case $u=2$ is covered by Bringmann–Ono (Invent. Math. 2006).

[N] in GAPS:
- `g1_identify.py` (b): $T_k^{\rm vec}(n)=T_k(n)$ for $u\in\{8,9,10,12\}$, all l, $n\in\{1,7,50,300\}$, $k\le60$, to $6\cdot10^{-28}$ (2160 terms), with $T_k^{\rm vec}$ computed from $G_k$.

[N] in PROOF (`scripts/circle/unitary_aa/rho_u_plus_sums.py`):
- $|G_k-S^{\rho_u^+}_{Q,Pe_{x_0}}(\pm k)|\le3\cdot10^{-29}$;
- a factor-2 version is off by 100% whenever $G_k\ne0$.

[N] in PROOF (`rho_u_plus_partial.py`): partial sums $\sum_{k\le x}S^{\rho_u^+}/k$ stay $\le1.04$ for $k\le2000$, $u=8,9,12$.

### 2.5 Vanishing: PROOF Theorem C [P there]

Under H₀, let $H\in H_k(\rho)$ be such that $H^+$ has no terms $q^\nu$ with $\nu<0$ and $\xi_kH$ is a cusp form. Then $\xi_kH=0$, so $H$ is holomorphic. The proof is the Bruinier–Funke Stokes argument, written out for unitary $\rho$ (PROOF §4). Constant terms are allowed.

---

## 3. G3: no theta-function correction, for every u

Let $P:=\sum_{\tilde m<0}P_{\tilde m}$ be the Poincaré series of §2.3 for $\rho_u^+$ with principal part $\sum_{\tilde m}q^{\tilde m}Q_{\tilde m}$, i.e. the principal part of $F_u$ (PROOF Theorem B). Put $H:=F_u-P\in H_{1/2}(\rho_u^+)$.
- $H^+$ has no terms $q^\nu$ with $\nu<0$; constant terms are allowed when $6\mid u$ (PROOF Theorem B(iii)).
- $\xi_{1/2}H$ is a cusp form: §1.3 for $F_u$, and PROOF Theorem B(iv) for $P$.
- By PROOF Theorem C (§2.5), $H$ is holomorphic: $H\in M_{1/2}(\rho_u^+)$.

Theorem C is equivalent to $H_{x_0}=0$. Lemma 3.1 and Proposition G3 below hold for an **arbitrary** $H\in M_{1/2}(\rho_u^+)$, viewed as a $\mathbb C^{X_u}$-valued form transforming by $\rho_u$. They use only that $H$ is holomorphic of this type: the $x_0$-component then has exponents in $-\frac1{24}+\mathbb Z$, since $x_0T=x_0$.

**Lemma 3.1** (level and Serre–Stark) [P modulo C]. Let $H\in M_{1/2}(\rho_u^+)$ and put $N=\mathrm{lcm}(48u^2,576)$. Then $g(\tau):=H_{x_0}(24\tau)$ transforms under $\Gamma_1(N)$ exactly like $\eta(24\tau)$. Hence
$$g=\sum_jc_j\,\theta_{\psi_j,t_j},\qquad \theta_{\psi,t}(\tau)=\sum_m\psi(m)q^{tm^2},\quad \psi_j\ \text{even primitive of conductor }r_j,\ 4t_jr_j^2\mid N,$$
and only $t_j$ whose squarefree part $t_0$ is $\equiv23\pmod{24}$ and composed of primes $p\ge5$ dividing $u$ occur.

*Proof.*
- *Level input:* $\mu_1\equiv1$ on $\Gamma_1(2u^2)$ (PROOF Prop. 5.4(4), Theorem D(a); also §1.3 here). So $H_{x_0}$ has multiplier $\psi^{-1}$ there, and $H_{x_0}\eta$ has weight 1 and trivial multiplier on $\Gamma_1(2u^2)$. It is holomorphic at all cusps. (Equivalently, by PROOF Lemma 5.2(a) and Prop. 5.4(5), $\rho_u^+$ has the theta multiplier on $\Gamma(\mathrm{lcm}(2u^2,24))$, which is H₁.) Scaling by 24 and dividing by $\eta(24\tau)^2\in M_1(\Gamma_0(576),(\frac{-4}\cdot))$ shows that $g$ has the multiplier of $\eta(24\tau)=\theta_{\chi_{12},1}$ on $\Gamma_1(N)$.
- Serre–Stark (Modular functions of one variable VI, LNM 627, Thm A) [C] gives the basis.
- Write $g=\sum_{t_0}g^{(t_0)}$ by square class of the exponent. The pieces have disjoint supports, and $g$ is supported on exponents $24n-1$. So each surviving class has $t_0\cdot(\text{square})\equiv23\pmod{24}$, which forces $\gcd(t_0,6)=1$ and $t_0\equiv23$.
- The primes of $t_0$ divide $N$, hence divide $6u$. $\square$

**Proposition G3** [P modulo C]. For every $u\ge2$ and every $H\in M_{1/2}(\rho_u^+)$, $H_{x_0}=0$.

*Proof.*
1. **Two exponent classes.** Since $\rho_u(S)$ is monomial and $x_0S=(l/u,0)\in[0,1)^2$, $H_{x_0}|_{1/2}S=\varepsilon H_y$ with $y=(l/u,0)$ and $|\varepsilon|=1$. By §1.3 (Exponents), every exponent of $H_y$ has the form $E/(24u^2)$ with
$$E\equiv-(u-6l)^2\pmod{24u},\qquad\text{so}\qquad E\equiv-36l^2\not\equiv0\pmod p$$
   for every prime $p\ge5$ dividing $u$.
2. **The S-transform of a candidate.** By Shimura (Ann. of Math. 97 (1973), Prop. 2.2; $\theta_{\psi,1}|W_{4r^2}\propto\theta_{\bar\psi,1}$) [C], $\theta_{\psi,t}(-1/w)=C\sqrt w\,\theta_{\bar\psi,1}(w/4r^2t)$. So $\theta_j(\tau/24)|S$ has exponents $6m^2/(r_j^2t_j)$, that is, $E=144u^2m^2/(r_j^2t_j)$, with
$$v_p(E)=2v_p(u)+2v_p(m)-2v_p(r_j)-v_p(t_j).$$
   Lemma 3.1 gives $v_p(t_j)+2v_p(r_j)\le v_p(N)=2v_p(u)$, so $v_p(E)\ge0$. If $p\mid t_0$ then $v_p(E)$ is odd, hence $\ge1$, so **$p\mid E$**.
3. **Projection.** Fix $p\ge5$ dividing some $t_0$.
   - *Integrality.* All exponents involved are $E/(24u^2)$ with $E\in\mathbb Z$. For $H_y$ this is step 1. For $\theta_j(\cdot/24)|S$, $E=144u^2m^2/(r_j^2t_j)\in\mathbb Z$, because $r_j^2t_j\mid N/4=\mathrm{lcm}(12u^2,144)\mid144u^2$.
   - *The projector.* Therefore $\Pi_0:=\frac1p\sum_{k\bmod p}(\,\cdot\,)\big|T^{24u^2k/p}$ is the projector onto the exponents with $p\mid E$. By step 1, $\Pi_0(H_{x_0}|S)=0$.
   - *Splitting.* Group the Serre–Stark expansion by square class: $H_{x_0}(\tau)=\sum_{t_0}G^{(t_0)}(\tau)$, where $G^{(t_0)}:=\sum_{j:\,\mathrm{sqf}(t_j)=t_0}c_j\theta_j(\tau/24)$. This is a finite sum; a $\theta_j$ with trivial $\psi_j$ may contribute a constant term. Let $\mathcal P=\{t_0:p\mid t_0\}$.
   - By step 2, $\Pi_0$ fixes $G^{(t_0)}|S$ for $t_0\in\mathcal P$. Slashing back with $S^{-1}$:
$$\sum_{t_0\in\mathcal P}G^{(t_0)}=-\sum_{t_0\notin\mathcal P}\big[\Pi_0(G^{(t_0)}|S)\big]\big|S^{-1}.$$
4. **Disjoint supports.** Each term on the right is $\theta_j(\cdot/24)|S\,T^xS^{-1}$ with $x\in\mathbb Q$ and $ST^xS^{-1}\in\mathrm{SL}_2(\mathbb Q)$. Composed with $\tau\mapsto\tau/24$ this is the slash of $\theta_j$ by $M=\big(\begin{smallmatrix}1&0\\0&24\end{smallmatrix}\big)ST^xS^{-1}$, a matrix of **determinant 24**, the same as for the left side. Write $M=\gamma\cdot\big(\begin{smallmatrix}\alpha&\beta'\\0&\delta'\end{smallmatrix}\big)$ with $\gamma\in\mathrm{SL}_2(\mathbb Z)$ and $\alpha\delta'=24$.
   - $\theta_{\psi,t}|\gamma$ is a combination of coset theta series $\sum_{x\in h+L}e(tx^2\tau)$ of the same quadratic form $tx^2$ (Weil representation of a rank-one lattice).
   - The triangular factor multiplies exponents by $\alpha/\delta'=24/\delta'^2$.
   - So every *non-constant* exponent on the right lies in $\frac{t_0(t_j)}{24}\mathbb Q^{\times2}$ with $p\nmid t_0$, and every non-constant exponent on the left lies in such a class with $p\mid t_0$. (Upper-triangular factors of non-square determinant ratio would change the class, which is why the determinant matters.)
   - The supports of the non-constant parts are disjoint, so the left side is a constant. A constant modular form of weight $\frac12$ is $0$, so $\sum_{t_0\in\mathcal P}G^{(t_0)}=0$.
   - The non-constant parts of the $G^{(t_0)}$ ($t_0\in\mathcal P$) have pairwise disjoint supports, so each of them vanishes.
5. **Conclusion.**
   - By Lemma 3.1, the non-constant part of $G^{(t_0)}$ vanishes for every $t_0\not\equiv23\pmod{24}$ (support of $g$ on $24n-1$).
   - Every remaining $t_0$ is divisible by some prime $p\ge5$ dividing $u$, so by step 4 its non-constant part vanishes too.
   - Hence $H_{x_0}$ is a constant. Its exponents lie in $-\frac1{24}+\mathbb Z$, so that constant is $0$. $\square$

**Corollary 3.2** [P]. $M_{1/2}(\rho_u^+)=0$ for every $u\ge2$. Consequently:
- $H=0$ in the decomposition above, i.e. $F_u=P$ exactly (including the constant terms when $6\mid u$);
- the Poincaré series of PROOF Theorem B is unique;
- the eigenvalue $\frac3{16}$ of $-\Delta_{\pm1/2}$ does not occur for $\rho_u^+$ or $\bar\rho_u^+$: its eigenspace is $y^{1/4}M_{1/2}(\rho_u^+)$ or $y^{1/4}\overline{M_{1/2}(\rho_u^+)}$ (PROOF Lemma 2.2). So the $s=\frac34$ term in PROOF Theorem A is absent here for this structural reason too.

*Proof.* Let $H\in M_{1/2}(\rho_u^+)$ and $x\in X_u$. Since $\mathrm{SL}_2(\mathbb Z)$ acts transitively on $X_u$ and $\rho_u$ is monomial, $x=x_0\gamma$ for some $\gamma$ (with $x_0=(0,1/u)$), and $H_{x_0}(\gamma\tau)=\varepsilon(c\tau+d)^{1/2}H_x(\tau)$ with $|\varepsilon|=1$. By Proposition G3, $H_x=0$. $\square$

This removes the exceptional set of RESULTS §5.2. For $p=23,47,71,\dots$ prime, it gives a second proof of Sun's Lemma 4.13. Sun's proof uses the explicit multiplier of $\eta(p\tau)$ on $\Gamma_0(p)$; the present one uses the exponent class at the cusp $0$.

[N] `g3_classes.py`:
- (a) the class $E\equiv-(u-6l)^2\pmod{24u}$ holds for every exponent of the exact holomorphic parts of $\widehat f_{(l/u,0)}$, $u\in\{8,9,10,12,35,46,95\}$, all l (6616 exponents, no violations);
- (b) Shimura's inversion with ratio constant to $10^{-30}$ for $(t,r)=(23,12),(23,24),(23,60),(47,12)$;
- (c) for every formerly exceptional $u\le150$, the candidates allowed by Lemma 3.1 all have $v_p(E)-2v_p(m)=1$.

[N] `g3_exceptional_output.md`: $K=1000$, max over $l$ of $|S_K(n)-A(l/u;n)|$.

| u | $t_0$ | special n | error at special n | error at neighbouring control n |
|---|---|---|---|---|
| 46 | 23 | 1, 24, 47, 116 | 0.11, 0.12, 0.18, 0.11 | 0.05–0.19 |
| 69 | 23 | 1, 24, 47, 116 | 0.13, 0.14, 0.14, 0.09 | 0.07–0.22 |
| 92 | 23 | 1, 24, 47, 116 | 0.10, 0.13, 0.17, 0.14 | 0.11–0.30 |
| 95 | 95 | 4, 99 | 0.16, 0.19 | 0.12–0.25 |
| 119 | 119 | 5, 124 | 0.18, 0.19 | 0.16–0.28 |

The special $n$ are indistinguishable from the controls: there is no fixed offset, only the $K^{-1/2}$ tail.

---

## 4. Theorem C for every u

**Theorem C** [P, modulo the cited results listed in §6]. For every $u\ge2$, $1\le l<u$ with $\gcd(l,u)=1$, and $n\ge1$,
$$A(l/u;n)=\sum_{k\ge1}T_k(n),$$
with $T_k$ as in RESULTS §2.1. The series converges in the order of increasing $k$.

*Proof.*
1. $F_u\in H_{1/2}(\rho_u^+)$ (Theorem G1; $\rho_u^+$ satisfies H₀ and H₁ by PROOF Theorem D(a)).
2. $F_u=P+H$ with $P$ from PROOF Theorem B and $H$ holomorphic by PROOF Theorem C (§3). $H=0$ by Corollary 3.2.
3. Compare the $q^{\tilde n}$-coefficients of the $x_0$-component, $\tilde n=n-\frac1{24}$. By PROOF Theorem B(ii) and Proposition 5.4′ (§2.4), $A(l/u;n)=\sum_kT_k^{\rm vec}(n)$, the series in $k$ converging in increasing order. Its convergence rests on PROOF Theorem A for the sums $S^{\rho_u^+}_{Q_{\tilde m},Pe_{x_0}}$.
4. $T_k^{\rm vec}(n)=T_k(n)$ for every $k$ (Proposition 1.6, an algebraic identity proved from Lemma PP and Proposition 1.3). $\square$

**Remark (no dependence on RESULTS §3).** The explicit closed form uses only Proposition 1.6, so the two unwritten steps of RESULTS §3 (principal-value Poisson summation, Abel summation at $t=0$) are no longer needed for Theorem C. Theorem A's fixed-cusp statement itself follows from G1 (§1.6). Only Theorem A's *uniform* remainder bound, which is used in Theorem B, remains unwritten.

---

## 5. Weil-type bounds and the error term of Theorem B

These do **not** follow from G1–G2, which control averages over $c$, not individual sums. They follow from a direct reduction to classical sums.

**Lemma W** [P]. Let $h'$ satisfy $hh'\equiv-1\pmod k$.
1. **(D)** With $M=t_k+\sigma_kk\alpha$ and $m_0:=M(2r+1-3M)/2\in\mathbb Z$,
$$D_{k,r}(n)=(-1)^M\sum_{h\bmod k}^*\omega_{h,k}\,e\Big(\frac{-nh+m_0h'}k\Big).$$
   This is pointwise in $h$, so it holds for every sub-range of $h$. The same holds for the constant-term sums at $\beta_k\in\{\frac16,\frac56\}$ ($t=\frac16$, $r=0$).
2. **(B)** The weight $W(h)=(-1)^{\nu+j}e(3h\nu^2/2k)/\sin(\pi\nu/k)$ of $B_k$ is periodic in $h$ modulo $d=\gcd(k,2u)$. Hence
$$B_k(n)=\sum_{r\bmod d}\widehat w(r)\sum_h^*\omega_{h,k}\,e\Big(\frac{-nh+(rk/d)h'}k\Big),\qquad \sum_r|\widehat w(r)|\le\frac{2u}{\sin(\pi/u)},$$
   again pointwise in $h$.

*Proof.*
1. **(D)**
   - The summand does not depend on the representative of $\nu$ mod $k$. Under $\nu\mapsto\nu+k$, $j\mapsto j+h$ and the summand changes by $(-1)^{k+h+hk+1}=1$, because $(h+1)(k+1)$ is even.
   - Take $\nu=-Mh'$. Then $j=-M\eta$, where $hh'=-1+\eta k$, and $3h\nu^2/2k=-3M^2h'/2k+3M^2h'\eta/2$. The summand becomes $\omega\,e(-nh/k)\,(-1)^{M(h'+\eta)+M^2h'\eta}\,e(m_0h'/k)$.
   - For $k$ odd, $\eta\equiv hh'+1\pmod2$, and the sign reduces to $(-1)^M$ because $h'(1+h')$ is even.
   - For $k$ even, choose $hh'\equiv-1\pmod{2k}$. Then $\eta$ is even and $h'$ is odd, and the sign is again $(-1)^M$.
   - $m_0\in\mathbb Z$ because $M(1-3M)$ is even.
2. **(B)**
   - Under $h\mapsto h+2u$, $\nu'$ is unchanged, $j\mapsto j+2\nu'$ and $e(3h\nu^2/2k)$ changes by $e(3(k/u)\nu'^2)=1$.
   - Under $h\mapsto h+k$ the summand is unchanged (RESULTS §2.1), and so is $\omega e(-nh/k)$.
   - So $W$ is $\gcd(k,2u)$-periodic. It is therefore a function of $h'\bmod d$, since $d\mid k$. Expand it in the characters $e(rh'/d)=e((rk/d)h'/k)$, which are integral shifts of $m$. $\square$

[N] `g2_weil.py`:
- (D) holds to $6\cdot10^{-11}$ (double precision) on 17 468 sums: $u\le30$, all l, $k\le120$, two values of n, all admissible r;
- (B) holds, periodicity and decomposition, on 4066 pairs $(l/u,k)$;
- on $k\le360$, $n\le60$: $\max|B_k|\sin(\pi/u)/(\sqrt k\,\tau(k))\le0.38$ and $\max|D_{k,0}|/(\sqrt k\,\tau(k))\le1$.

**Proposition B1, reframed.** Bringmann's Theorem 1.1 (Trans. AMS 361 (2009)) is stated for odd modulus only, and her closed form is correct there. Proposition B1 extends it to all $u$. For even $u$ the naive extension needs two constant sign factors:
- the D-sign $(-1)^{\lfloor a\ell/u\rfloor}$ is proved here by Lemma W (D);
- the B-sign is checked numerically only (RESULTS §2.3; referee: 0 mismatches).

The closed form $T_k$ of RESULTS §2.1 that enters Theorem C is now justified by Proposition 1.6 independently of B1.

**Corollary W** [P + C]. Every complete or incomplete sum over $h$ in an interval (of $h$ or of $h'$) appearing in $T_k(n)$ is $\ll_u\gcd(24n-1,k)^{1/2}k^{1/2+\varepsilon}$. This is Bringmann's Lemma 3.2 (1) (Trans. AMS 361 (2009), (3.3); Andrews, Amer. J. Math. 88 (1966), Lemma 4.1; Lehner) [C], applied to each Andrews–Lehner sum in Lemma W. Its bound depends on $n$ only through $\gcd(24n-1,k)$, not on the shift $m$. For even $u$ this replaces the step in Bringmann's proof that expands in characters modulo $\tilde c=2c$, which need not divide $k$ when $u$ is even. Lemma W (B) only needs $\gcd(k,2u)\mid k$.

**What this gives for Theorem B.** Theorem B (RESULTS §4) remains a **sketch**: its arc completions and Mordell-integral bounds, and Theorem A's uniform remainder bound, are stated, not written.
- With Corollary W in place of Bringmann's Lemma 3.2, her §4 goes through for every $u$ for the principal-part terms, the arc-completion errors and the constant terms $c_0$.
- For odd $u$, the error $O(n^\varepsilon)$ is Bringmann's theorem [C].
- For even $u$ one more input is needed. The non-principal Mordell-integral sums at the boundary cusps $\beta_k\in\{\frac16,\frac12,\frac56\}$ are principal-value integrals, and Bringmann's Lemma 3.1 (a bound uniform in $\nu$ for the Mordell integrals) has to be redone for them. **[O]**, routine but not written. Until then Theorem B for even $u$ stands with $O(n^{1/4}\log n)$ (RESULTS §4.3), and with $O(n^\varepsilon)$ for the polar part.

---

## 6. Final status: what is proved, cited, checked, open

**Proved here [P]:**
- Lemmas 1.1, 1.2, Proposition 1.3: Zwegers' law specialized to torsion points.
- Theorem G1 for every $u$: $F_u\in H_{1/2}(\rho_u^+)$, the induced representation $\rho_u$, and its multiplier $\mu_l$ on $\Gamma_1(u)$ for composite $u$. The level is also proved in PROOF Prop. 5.4.
- Lemma PP, Lemma 1.5, Proposition 1.6: closed-form principal parts, Theorem A's fixed-cusp statement from G1, and $T_k^{\rm vec}=T_k$.
- Lemma 3.1, Proposition G3 and Corollary 3.2: no theta correction for any $u$; $M_{1/2}(\rho_u^+)=0$.
- Lemma W.

**Cited from `unitary_proof.md` (self-contained, refereed) [P there]:**
- Theorem A: cancellation $\sum_{c\le x}S/c\ll x^{1/2-\delta}$ for any $\rho$ satisfying H₀ with $\tilde m\tilde n<0$.
- Theorem B: the harmonic Poincaré series at $s=\frac34$ for $\tilde m<0$, with no pole and with its coefficients.
- Theorem C: the Bruinier–Funke vanishing.
- Theorem D(a) and Prop. 5.4: $\rho_u^+$ satisfies H₀ and H₁ ($V_{-i}$ restriction; $M_u=I$ on $\Gamma(2u^2)$; $\mu_1\equiv1$ on $\Gamma_1(2u^2)$; $\eta$ with theta multiplier on $\Gamma(24)$, Lemma 5.2(a)).
- Prop. 5.4′: $G_k=S^{\rho_u^+}_{Q_{\tilde m},Pe_{x_0}}(\tilde m,\tilde n,k)$, with no factor 2.

**Theorem C** is therefore **proved for every $u\ge2$, modulo the cited results below**.

**Cited [C]:**
1. Zwegers, Res. Math. Sci. 6 (2019), Paper 16, Thm 4 (checked against the paper). Zwegers' thesis Thm 1.16 / Prop. 1.15 for $\xi$ of $R$, and Prop. 1.3 for $\vartheta$ (used in PROOF Lemma 5.2(b)).
2. Shimura, Ann. of Math. 97 (1973): theta inversion, Prop. 2.2 (G3 step 2), and the theta multiplier (PROOF Lemma 5.1).
3. Serre–Stark, LNM 627, Thm A (Lemma 3.1).
4. Bruinier, LNM 1780, Thm 1.9 / Prop. 1.10: the constant $2\pi(|\tilde m|/\tilde n)^{1/4}$ in PROOF Theorem B(ii).
5. Rademacher's formula for the $\eta$-multiplier and $s(\bar h,k)=s(h,k)$ (Apostol Thm 3.4; Rademacher–Grosswald), for Lemma 1.5.
6. Maass operators and their adjointness (PROOF Lemma 2.1): Roelcke, Math. Ann. 167 (1966), §4; Duke–Friedlander–Iwaniec, IMRN 2012, §4.
7. Routine standard facts used in PROOF (its §6 item 6): Rellich compactness, Neumann bracketing, elliptic regularity, Davenport's truncated Perron formula, and the AA Lemma 5.5 integral (re-checked numerically there).
8. Bringmann, Trans. AMS 361 (2009), Lemma 3.2 (1), and Andrews 1966, Lemma 4.1. These are used only for the Weil-type bounds of §5, not for Theorem C.

**Checked numerically [N]:**
- Theorem Z ($3\cdot10^{-37}$).
- Lemma 1.2 and the holomorphic decomposition ($10^{-40}$).
- The vector-valued law for $u=6,8,9,10,12$ at 7 matrices ($2\cdot10^{-39}$).
- $\rho_u$ is a representation, exactly.
- $\mu_l$ for composite $u$, exactly.
- Harmonicity ($10^{-16}$).
- Lemma PP on 2542 points, $u\le120$.
- Proposition 1.6 on 210 726 cusps ($1.3\cdot10^{-36}$).
- $T_k=T_k^{\rm vec}$ for $u=8,9,10,12$, $k\le60$ ($6\cdot10^{-28}$), and for $u=46,90$, $k\le30$ ($10^{-39}$).
- Lemma W.
- The G3 inputs, and the absence of theta offsets at $u=46,69,92,95,119$.

**Open [O]:**
- Theorem B is a sketch. Its $O(n^\varepsilon)$ version for even $u$ needs a principal-value Mordell-integral lemma (§5), and its proof needs Theorem A's uniform remainder bound (not written).
- The B-sign of Proposition B1 (numerical only). It is not needed for Theorem C.

---

## 7. Files and run times

| file | content | run time |
|---|---|---|
| `vvmf.py` | $\vartheta$, $S$, $A_\ell$, $\widehat A_\ell$, $\Phi$, $\widehat f_x$; $X_u$, the reduction, $\rho_u$ entries (`rho_entry`), $\psi$ via Dedekind sums; exact holomorphic parts (`hol_terms`) and principal parts | library |
| `g1_check.py`, `g1_check_output.txt` | Theorem Z; Lemma 1.2; vector-valued law for $u=6,8,9,10,12$; decomposition hol + nonhol; harmonicity | 8 s |
| `g1_closedform.py`, `g1_closedform_output.txt` | Lemma PP against `hol_terms`; Proposition 1.6 (closed form against Theorem A) on 210 726 cusps; Lemma 1.5; $T_k^{\rm vec}=T_k$ for $u=46,90$ | 59 s (`g1_closedform.py 120`) |
| `g1_identify.py`, `g1_identify_output.txt` | Theorem A from G1 at all cusps $k\le60$; $T_k^{\rm vec}=T_k$ for $u=8,9,10,12$ | 6 s (`g1_identify.py 60`) |
| `rho_check.py`, `rho_check_output.txt` | $\rho_u$ is a representation of $\mathrm{Mp}_2(\mathbb Z)$; $\mu_l$ on $\Gamma_1(u)$; triviality on $\Gamma_1(2u^2)$ | 14 s |
| `g2_weil.py`, `g2_weil_output.txt` | Lemma W (D), (B); Weil-scale sizes | 35 s |
| `g3_classes.py`, `g3_classes_output.txt` | exponent classes; Shimura inversion; candidate valuations | 2 s |
| `g3_exceptional.py`, `g3_exceptional_output.md` | $S_{1000}-A$ at the special $n$ for $u=46,69,92,95,119$ (uses `verify.run`) | 102 s (10 processes) |

All at mpmath 30–40 digits, except `g2_weil.py` and `g3_exceptional.py`, which use double precision for $k>8$.
