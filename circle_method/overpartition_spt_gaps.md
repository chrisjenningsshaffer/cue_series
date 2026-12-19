# Closing the gaps G1 and G2 in Theorems 2–3 of `overpartition_spt.md`

Compiled 2026-12-19. All scripts in this folder are my own: they import neither the author's code nor the referee's. Run them from the repo root with `.venv/bin/python`.

## Status

| item | before | now |
|---|---|---|
| G1 for Theorem 2 (cusp pair $0,\infty$ of $\Gamma_0(2)$) | cited "in spirit" | **closed**, by a cited theorem whose hypotheses I check: Andersen–Anderson, arXiv:2509.02777, Cor. 5.2. The bridge is a new exact identity (Lemma 1) between $S_n(k)$ and Weil-representation Kloosterman sums of the lattice $L(4)$. |
| G1 for Theorem 3 (Zagier sums, $16\mid c$) | cited "in spirit" | **closed** in two ways: the same Cor. 5.2 (Lemma 2), and the single-cusp route via Ahlgren–Andersen Prop. 7 after the duality step (§1.4). |
| residual-spectrum main term | argued | **vanishes**, for a structural reason (§1.3). |
| existence of $P(\tau,\tfrac34)$ as a harmonic form | **implicit**, not flagged by RESULTS or the referee | made explicit. It is cited (Fay; Hejhal), and the spectral reason why there is no pole at $s=\frac34$ is checked here (§1.5). |
| G2: $\widehat{\overline f}$ is modular on all of $\Gamma_0(2)$ with $\overline P$'s multiplier | missing | **proved** (§2). The proof is a finite computation from the transformation law of Zagier's class-number series under the Fricke involution $W_4$. That law is cited (Lemma 3; numerically checked to $10^{-41}$). |
| identification step, Theorem 2 | "constant terms at four cusps of $\Gamma_0(16)$" | **done** (§3.1). On $\Gamma_0(2)$ only one constant term matters, and it vanishes. |
| identification step, Theorem 3 | same | **done** (§3.2). This needs one further identity, $\widehat{\overline f}\,|W_{16}=16\sqrt2\,\widehat{M2}_H$. I prove it (Lemma 4) and check it to $10^{-39}$. The six cusps of $\Gamma_0(16)$ fall into two classes, so only one constant term is needed. |
| the absolute constants in $(*)$ and $(**)$ | fixed numerically | **derived** (§3.1, §3.2). |

**Verdict.** Theorems 2 and 3 are now proved, modulo published theorems that are cited rather than re-proved (list in §4). Nothing in their proofs is conjectural any more, and no "routine but not carried out" step remains.

Notation follows overpartition_spt.md:
- $S_n(k)=\sum_{y\bmod k,\ 4y^2+n\equiv0\,(k)}e(y/k)$ for odd $k$, and $\overline K_k(n)=\sqrt k\,S_n(k)$ (Lemma 4 of overpartition_spt.md);
- $D=8n-1$, and Zagier's sum is $S_D(c)=\sum_{x\bmod c,\ x^2\equiv-D\,(c)}e(2x/c)$;
- $\nu$ is the multiplier of $\overline P=\eta(2\tau)/\eta(\tau)^2$ on $\Gamma_0(2)$;
- $\overline h=E\overline P$ with $E=2E_2(2\tau)-E_2(\tau)$, and $\overline g(\tau)=E(8\tau)\eta(8\tau)/\eta(16\tau)^2=q^{-1}+O(q^7)$;
- $\widehat{\overline f}=\overline f-4N_H$;
- $\mathcal H(\tau)=\sum_{n\ge0}H(n)q^n$ with $H(0)=-\frac1{12}$, and $\Theta=\theta=\sum_nq^{n^2}$.

---

## 1. G1: power-saving cancellation

### 1.1 What is needed

For fixed $n\ge1$ and $D=8n-1$ we need some $\delta>0$ with
$$A_n(x):=\sum_{\substack{k\le x\\ k\ \rm odd}}\frac{\overline K_k(n)}{k}=\sum_{\substack{k\le x\\ k\ \rm odd}}\frac{S_n(k)}{\sqrt k}\ \ll_n\ x^{\frac12-\delta},\qquad B_n(x):=\sum_{c\le x}\frac{S_D(16c)}{\sqrt{c}}\ \ll_n\ x^{\frac12-\delta}.\tag{1.1}$$
Given (1.1), the argument of Ahlgren–Andersen §5 (arXiv:1504.02500, eq. (5.3) and Lemma 6) applies verbatim, with $\nu=2s-1\in[\frac12,1]$. Partial summation gives
$$\sum_{k>N}\frac{\overline K_k(n)}kI_{2s-1}\Big(\frac{\pi\sqrt n}k\Big)\ll A_n(N)N^{-\nu}+\int_N^\infty t^{\frac12-\delta}\,t^{-\nu-1}\,dt\ll N^{-\delta}$$
uniformly for $s\in[\frac34,1]$, and likewise for the Zagier series. So the series of Theorems 2–3 converge uniformly on $s\in[\frac34,1]$, and $\lim_{s\to3/4^+}$ may be taken term by term. Any power saving suffices.

### 1.2 Theorem 2: Weil-representation form of $S_n(k)$ (new)

Andersen–Anderson's §5 works with vector-valued forms for the Weil representation $\rho_L$ of $\mathrm{Mp}_2(\mathbb Z)$. Such forms "see every cusp at once", so cusp-pair sums of scalar forms become entries of one matrix of Kloosterman sums.

**Setting** (Andersen–Anderson §2.1 and §4.1, conventions copied exactly):
- $L=L(4)=(\mathbb Z,\langle x,y\rangle=-8xy)$, $\Delta=-8$, $L'/L=\mathbb Z/8$, $h\leftrightarrow h/8$, $q(h/8)=-h^2/16$, signature $(b^+,b^-)=(0,1)$;
- the Kloosterman sum is
$$S_{\alpha,\beta}(m,n,c)=e^{-\pi i\,{\rm sgn}(c)k/2}\sum_{d\,(c)^\times}\overline{\rho_{\alpha\beta}(\tilde\gamma)}\;e\Big(\frac{ma+nd}{2\Delta c}\Big),$$
  where $\rho_{\alpha\beta}$ is given by Shintani's formula and $k$ is any weight with $k+\frac12\in\mathbb Z$ (their (2.4)). I take $k=-\frac12\equiv\frac32\pmod 2$; $k=+\frac12$ only multiplies every sum by $-i$.

**Lemma 1.** For $n,c\ge1$,
$$X_n(c):=\sum_{\alpha\in\{\frac18,\frac78\}}\Big[S_{\alpha,0}(1,-16n,c)-S_{\alpha,\frac12}(1,-16n,c)\Big]=\begin{cases}\sqrt2\,\sqrt c\,S_n(c),& c\ \text{odd},\\ 0,& c\ \text{even}.\end{cases}$$
More precisely:
- $S_{\frac18,\beta}=S_{\frac78,-\beta}$;
- for odd $c$, $S_{\frac18,0}=-S_{\frac18,\frac12}=\frac{\sqrt2}4\sqrt c\,S_n(c)$, and these sums are real;
- for even $c$, $S_{\frac18,0}=S_{\frac18,\frac12}$.

*Proof.*
1. Theorem 2.1 of Andersen–Anderson–Woodall (their ref. [7]; quoted on p. 21 of 2509.02777) gives the Salié form. With $N=4$, $m=1$ and $\varepsilon\equiv1$ on the Hall divisors $\{1,4\}$ of $4$ (so $\psi(1)=1$, $\psi(4)=7$, giving the components $\alpha=\frac18,\frac78$):
$$-\!\!\sum_{\alpha\in\{\frac18,\frac78\}}\!\!S_{\alpha,-\frac r8}(1,D',c)=i\sqrt{\tfrac c8}\sum_{u\in\{1,4\}}\ \sum_{\substack{b\bmod 8c,\ b\equiv r\psi(u)\,(8)\\ b^2\equiv D'\,(16c)}}\!\!e\Big(\frac b{8c}\Big)\qquad(k=\tfrac12).$$
   For $r\in\{0,4\}$ the two $u$-terms coincide, since $7r\equiv r\pmod 8$, so the right side is $2i\sqrt{c/8}\sum_{b\equiv r\,(8)}$.
2. Take $D'=-16n$. Then $b^2\equiv-16n\pmod{16c}$ forces $b=4w$ with $w^2\equiv-n\pmod c$ and $w\bmod 2c$, and $r\in\{0,4\}$ selects $w$ even or odd. The summand is $e(b/8c)=e(w/2c)$.
3. If $c$ is even, $w$ and $w+c$ are both solutions with the same parity, and $e((w+c)/2c)=-e(w/2c)$. Each partial sum vanishes.
4. If $c$ is odd, there are two cases:
   - $w$ even: put $w=2z$ with $z\bmod c$ and $4z^2\equiv-n$. The sum is $\sum e(z/c)=S_n(c)$.
   - $w$ odd: $w$ is determined mod $2c$ by $w\bmod c$, and $e(w/2c)=-e(\bar2w/c)$. Putting $y=\bar2w$ gives the sum $-S_n(c)$.

   So the difference is $2S_n(c)$, and $X_n(c)=-i\sqrt2\sqrt c\,S_n(c)$ at $k=\frac12$, which is $\sqrt2\sqrt c\,S_n(c)$ at $k=-\frac12$. $\square$

*Numerical check* (`g1_weil.py`): Shintani's formula is evaluated directly. Error $5\cdot10^{-12}$ for $n\in\{1,\dots,7,11,12,23,30\}$ and all $c\le40$, odd and even. The same script checks the conventions: $\rho(S)$ against (2.2), $\rho(T^ug\,T^v)=\rho(T)^u\rho(g)\rho(T)^v$, and $(ST)^3=S^2$.

**Remark (why not $\Gamma_0(4)$, i.e. the plus space $L(1)$, as the referee suggested).**
- For $n\equiv3,0\pmod4$ one has $S_n(4k)=\mp2S_n(k)$ for odd $k$, where $S_n(4k)$ is Zagier's sum, so plus-space sums do appear. But for $n\equiv1,2\pmod4$, $-n$ is not a discriminant, and the plus-space sums with even modulus do not vanish.
- $L(4)$ is the right lattice. The three-dimensional subspace $V=\langle e_0-e_4,\ e_1+e_7,\ e_3+e_5\rangle\subset\mathbb C[L'/L]$ is $\rho$-invariant, with $\rho(T)|_V={\rm diag}(1,e(-\frac1{16}),e(\frac7{16}))$ (checked in `g1_weil.py` (B)). These are exactly the cusp data of $\nu$: $\infty$ with exponents in $\mathbb Z$, and cusp $0$ with exponents $-\frac1{16}+\frac12\mathbb Z$. So $V$ realizes the representation of $\mathrm{SL}_2(\mathbb Z)$ induced from $(\Gamma_0(2),\nu)$.
- In this picture, Theorem 2 (row $e_0-e_4$) and Theorem 3 (rows $e_{\pm1},e_{\pm3}$) are two rows of **one** vector-valued identity, with pole $e(-\tau/16)(e_1+e_7)$.

### 1.3 The cited theorem, its hypotheses, and the residual spectrum

**Andersen–Anderson, Cor. 5.2** (arXiv:2509.02777, p. 24). Suppose that $g={\rm rank}(L)$ is odd, that $m=m_0v^2$ with $(v,\Delta)=1$ and $(-1)^{(g-1)/2}m_0$ a fundamental discriminant, and that $mn<0$. Then there is a $\delta>0$, depending only on $L$, such that $\sum_{c\le x}{\rm Re}\,S_{\alpha,\beta}(m,n,c)/c\ll x^{1/2-\delta}$. The implied constant depends on $\alpha,\beta,m,n$.

The hypotheses are implicit in Theorem 5.1 and are checked in the table below.

| hypothesis | here |
|---|---|
| $g$ odd | $g=1$ |
| weight compatible with $\rho_L$, i.e. (2.4) | $k=-\frac12$ (or $\frac12$): $k+\frac12(b^--b^+)\in\mathbb Z$ |
| index compatibility $\frac m{2\Delta}\in\mathbb Z+q(\alpha)$, $\frac n{2\Delta}\in\mathbb Z+q(\beta)$ | Thm 2: $\frac1{-16}\equiv q(\frac18)\equiv q(\frac78)$; $\frac{-16n}{-16}=n\in\mathbb Z=\mathbb Z+q(0)=\mathbb Z+q(\frac12)$. Thm 3: $\frac{8n-1}{16}\equiv q(\frac r8)$ with $r=1$ ($n$ even) or $3$ ($n$ odd) |
| $m=m_0v^2$, $m_0$ a fundamental discriminant, $(v,\Delta)=1$ | $m=1=1\cdot1^2$ (the index of the pole $q^{-1/16}$), the same choice Andersen–Anderson make for every mock theta function in their Theorems 1.1–1.3 |
| $mn<0$ | $n=-16n'<0$ (Thm 2), $n=-D<0$ (Thm 3) |
| Weil bound $B\le\frac12$ | supplied by their [7, Thm 1.1] under the hypothesis on $m$; for our combinations it is also visible directly, since $\#\{y:4y^2\equiv-n\,(c)\}\ll_nc^\varepsilon$ |
| real coefficients | $X_n(c)$ is a $\pm1$ combination of the $S_{\alpha,\beta}$ and is real, so ${\rm Re}\,X_n=\sum\pm{\rm Re}\,S_{\alpha,\beta}$ and the corollary applies term by term |

Applying it to the four sums in Lemma 1 gives $\sum_{c\le x,\ c\ \rm odd}\sqrt2\,S_n(c)/\sqrt c\ll x^{1/2-\delta}$, which is (1.1) for $A_n$.

**Spectral content, and why no main term survives.** This is what "residual spectrum" and "exceptional eigenvalue" mean in this weight.
- In Theorem 5.1 the main terms are $a_jx^{2s_j-1}$, where $\lambda_j=s_j(1-s_j)<\frac14$ runs over the discrete spectrum of $\Delta_k$ on $L^2_k(\rho_L)$. For $k=\pm\frac12$ one has $\lambda\ge\frac3{16}$ (their (5.4)), so $s_j\le\frac34$ and $2s_j-1\le\frac12$.
- The bottom eigenvalue $\frac3{16}$ ($s=\frac34$) **is present here**. The unary theta functions $\theta_{4,h}=\sum_{n\equiv h\,(8)}q^{n^2/16}$ form a holomorphic weight-$\frac12$ form for the dual representation, and $y^{1/4}\theta$ is in $L^2$, since $|\theta|^2y^{1/2-2}$ is integrable. It is not cuspidal: this is the *residual* spectrum. Andersen–Anderson's text says "holomorphic cusp form", but their argument only uses the following fact.
- Any $L^2$ eigenfunction with $\lambda=\frac{|k|}2(1-\frac{|k|}2)$ is $y^{k/2}F$ ($k>0$) or $y^{-k/2}\overline F$ ($k<0$), with $F$ holomorphic, because $\|L_ku\|^2=(\lambda-\frac3{16})\|u\|^2=0$. So its Fourier modes all have one sign.
- By (5.9), $a_j\propto\sum_\ell c_{\alpha\ell}(\tilde m)\,c_{\beta\ell}(\tilde n)$, and $\tilde m\tilde n<0$, so **$a_j=0$ for $s_j=\frac34$**. This is exactly the residual-spectrum main term. It vanishes, as the referee said, and for a structural reason that does not depend on which theta functions occur. It is the analogue of Ahlgren–Andersen Thm 8, where the $x^{1/2}$ term needs $m$ and $n$ of the *same* sign (both $m-1$ and $n-1$ pentagonal). For spt with $n\ge1$ that term is absent, and it appears only for $-n$ pentagonal, i.e. $n\le0$.
- Exceptional eigenvalues $\lambda\in(\frac3{16},\frac14)$: there are finitely many, and each gives $x^{2s_j-1}$ with $s_j<\frac34$, i.e. $\ll x^{1/2-\delta}$.
- **No Selberg-type hypothesis is needed**: any exceptional eigenvalue strictly above $\frac3{16}$ costs only the size of $\delta$. The error term is $O(x^{B/3+\varepsilon})=O(x^{1/6+\varepsilon})$.

### 1.4 Theorem 3: the same corollary, and the single-cusp duality step

**(a) Via Cor. 5.2.**

**Lemma 2.** With $r=1$ ($n$ even) or $r=3$ ($n$ odd),
$$Y_n(c):=\sum_{\alpha\in\{\frac18,\frac78\}}\ \sum_{\beta\in\{\frac r8,-\frac r8\}}S_{\alpha,\beta}(1,-D,c)=\frac{1}{2\sqrt2}\,\sqrt c\;S_D(16c)\qquad(k=-\tfrac12).$$

*Proof.*
- Since $1-8n\equiv1$ or $9\pmod{16}$, the congruence $b^2\equiv-D\pmod{16c}$ forces $b\equiv\pm r\pmod8$.
- $S_D(16c)=2\sum_{b\bmod 8c,\ b^2\equiv-D\,(16c)}e(b/8c)$, because $x$ and $x+8c$ contribute equally.
- Insert this into the same AAW formula. $\square$

Numerically the error is $3\cdot10^{-12}$ for $n\in\{1,\dots,6,10,12\}$, $c\le30$. Every other index-compatible component vanishes identically. The individual $S_{\alpha,\beta}$ are complex here, but $Y_n$ is real and the coefficients are $+1$, so Cor. 5.2 applies term by term and gives (1.1) for $B_n$.

**(b) Via Ahlgren–Andersen Prop. 7, written out.**

1. *The multiplier.* On $\Gamma_0(16)$, $\overline g(\gamma\tau)=\chi(\gamma)(c\tau+d)^{3/2}\overline g(\tau)$ with $\chi(\gamma)=(\frac cd)\varepsilon_d^{-3}$, the theta-cube multiplier. Checked numerically to $6\cdot10^{-29}$ (`g1_gamma16.py`).

2. *The duality step.* The weight-$\frac32$ Poincaré series with principal part $q^{-1}$ at $\infty$ has, at the exponent $D$, the Kloosterman sum
$$K(-1,D;c)=\sum_{d\,(c)^*}\overline{\chi(\gamma)}\,e\Big(\frac{-a+Dd}c\Big)=\overline{\sum_{d\,(c)^*}\chi(\gamma)\,e\Big(\frac{a-Dd}c\Big)}=\overline{S(1,-D,c,\chi)},$$
   where $S(m,n,c,\chi)$ is Ahlgren–Andersen's sum (§6 of 1504.02500). Here $q=1$ and $\chi(T)=1$, so $\alpha=0$ and $\tilde m=m=1>0$.
   - $\chi$ is a multiplier system for weight $\frac32$, hence also for weight $k=-\frac12$, because $(c\tau+d)^2$ is a cocycle. Prop. 7 requires $m>0$, which holds.
   - This is the passage from weight $\frac32$ (pole, $m<0$) to weight $-\frac12$ (equivalently $\frac12$ with $\overline\chi$), with $m>0$: conjugate, and send $(\tilde m,\tilde n)\mapsto(-\tilde m,-\tilde n)$.

3. *Salié form.* $S(1,-D,c,\chi)=\frac{1+i}2\sqrt c\,S_D(c)$ for $16\mid c$. Checked numerically: error $2\cdot10^{-12}$ for $16\mid c\le384$ and ten values of $n$ (`g1_gamma16.py`). Classically this is Kohnen's evaluation (Math. Ann. 271 (1985), Prop. 5); for $16\mid c$ the plus-space factor $1+(\frac4{c/4})$ equals $1$. Hence $\beta=\limsup\log|S|/\log c\le\frac12$.

4. *Spectrum.* Take $\Gamma=\Gamma_0(16)\ni-I$ and $k=-\frac12$.
   - $\lambda\ge\frac3{16}$, so $s_j\le\frac34$.
   - The eigenfunctions at $s_j=\frac34$ are $y^{1/4}\overline G$ with $G\in M_{1/2}(\Gamma_0(16),\overline\chi)$; for example $G=\eta(16\tau)^2/\eta(8\tau)=\sum q^{(2n+1)^2}$, the shadow of $\widehat{M2}_H$. They have only modes $e(\tilde mx)$ with $\tilde m<0$.
   - So in (6.3), $\rho_j(1)=0$ and $\tau_j(1,-D)=0$.
   - The remaining $s_j<\frac34$ give $x^{1/2-\delta}$, and the error is $O(x^{1/6+\varepsilon})$.

   Prop. 7 therefore gives $\sum_{c\le x,\,16\mid c}S_D(c)/\sqrt c\ll x^{1/2-\delta}$, which is (1.1) for $B_n$.

Route (b) cannot be used for Theorem 2 as it stands: there the sums are $(0,\infty)$ sums, and Prop. 7 is single-cusp. Lemma 1 is what replaces a cusp-pair version of Goldfeld–Sarnak.

### 1.5 The analytic input at $s=\frac34$ (made explicit here)

RESULTS §4 uses $P(\tau,\frac34)$ as a harmonic Maass form. The Maass–Poincaré series itself converges absolutely only for ${\rm Re}\,s>1$, and its Fourier expansion only for ${\rm Re}\,s>\frac34$. So $s=\frac34$ lies on the boundary of both regions. G1 controls each coefficient, but it does not by itself show that the limit *function* is modular.

The standard input:
- **Fay**, J. reine angew. Math. 293/294 (1977), 143–203; see also Hejhal, LNM 1001, Ch. 9; Niebur 1973 for weight 0. For real weight and an arbitrary multiplier system and cusp, the (Niebur-type) Poincaré series $P(\tau,s)$ continues meromorphically to ${\rm Re}\,s>\frac12$.
- Its only possible poles are at real $s_j\in(\frac12,1)$ with $s_j(1-s_j)$ an $L^2$ eigenvalue of $\Delta_{3/2}$.

The spectral check that this input requires:
- In weight $\frac32$, $\langle-\Delta u,u\rangle=\|L_{3/2}u\|^2+\frac3{16}\|u\|^2$, so $\lambda\ge\frac3{16}$ and $s_j\le\frac34$.
- Equality forces $u=y^{3/4}F$ with $F\in S_{3/2}(\Gamma_0(2),\nu)$, and that space is $0$ (Lemma 5 below).
- A holomorphic non-cusp form of weight $\frac32$ is not in $L^2$, since $\int y^{3/2-2}\,dy$ diverges. So the residual spectrum contributes nothing at $\frac3{16}$ in this weight.
- Hence $P(\tau,s)$ is **holomorphic at $s=\frac34$**. $P(\tau,\frac34)$ is modular, by continuation, and harmonic.
- Its Fourier coefficients at $s=\frac34$ are the limits from the right of the absolutely convergent Kloosterman–Bessel coefficients. By §1.1 these limits equal the conditionally convergent series of Theorems 2–3.

Bringmann–Ono (Invent. 2006) and Duke–Imamoglu–Tóth (Annals 2011) use the same input at $s=\frac34$.

---

## 2. G2: $\widehat{\overline f}$ is modular on $\Gamma_0(2)$ with multiplier $\nu$

**Proposition.** $\widehat{\overline f}(\gamma\tau)=\nu(\gamma)(c\tau+d)^{3/2}\widehat{\overline f}(\tau)$ for all $\gamma\in\Gamma_0(2)$. Equivalently, $\widehat{\overline f}/\overline P$ is weight-2 invariant under $\Gamma_0(2)$.

**Inputs.**
- **(Z1)** Hirzebruch–Zagier, Invent. 36 (1976), Ch. 2, Thm 2, and Zagier, CRAS 281 (1975). The function
$$\widehat{\mathcal H}(\tau)=\mathcal H(\tau)+y^{-1/2}\sum_{f\in\mathbb Z}\beta(4\pi f^2y)q^{-f^2},\qquad \beta(x)=\tfrac1{16\pi}\int_1^\infty u^{-3/2}e^{-xu}du,$$
  transforms like $\theta^3$ under $\Gamma_0(4)$. It is a combination of weight-$\frac32$ Eisenstein series, so it has moderate growth at every cusp. Its expansion is supported on exponents $\equiv0,3\pmod 4$ (the plus space).
- **(Z2)** The vector-valued form of (Z1). Write $\widehat{\mathcal H}(\tau/4)=\hat h_0(\tau)+\hat h_1(\tau)$, splitting by exponent mod 1. Then
$$\begin{pmatrix}\hat h_0\\\hat h_1\end{pmatrix}\!\Big(-\frac1\tau\Big)=e^{\pi i/4}\tau^{3/2}\,\frac1{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix}\begin{pmatrix}\hat h_0\\\hat h_1\end{pmatrix}\!(\tau),\qquad \hat h_1(\tau+1)=-i\,\hat h_1(\tau).$$
  This says that $\widehat{\mathcal H}$ is the weight-$\frac32$ vector-valued (Eisenstein) form for the Weil representation of $L(1)$. Equivalently, $\sum_\mu\hat h_\mu(\tau)\theta_{1,\mu}(\tau,z)$ is Zagier's non-holomorphic Jacobi–Eisenstein series $E^*_{2,1}$. References: Eichler–Zagier, *The Theory of Jacobi Forms*, §2 (the remark on $E^*_{2,1}$) with the theta decomposition of §5; Bruinier–Funke, Duke 125 (2004), where $\widehat{\mathcal H}$ is the lift of $1$ for the lattice of trace-zero matrices; Funke, Compositio 133 (2002). **This is the one transformation law that is cited and not re-derived.** Numerically it holds to $5\cdot10^{-42}$, nonholomorphic parts included (`g2_check.py`, item 3).
- **(Z3)** Gauss–Kronecker: $r_3(n)=12\big(H(4n)-2H(n)\big)$ for $n\ge0$. I verified it exactly for $n\le5000$ (item 1).

**Lemma 3** ($W_4$ law). Let $f|W_4(\tau):=(-2i\tau)^{-3/2}f(-1/(4\tau))$, an involution. Then
$$\widehat{\mathcal H}\,|\,W_4=-\widehat{\mathcal H}-\tfrac1{24}\theta^3,\qquad\text{equivalently}\qquad \Phi\,|\,W_4=-\Phi\quad\text{for}\quad \Phi:=-16\widehat{\mathcal H}-\tfrac13\theta^3 .$$

*Proof.*
1. By (Z2), $\widehat{\mathcal H}(-\frac1{4\tau})=\hat h_0(-\frac1\tau)+\hat h_1(-\frac1\tau)=\sqrt2\,e^{\pi i/4}\tau^{3/2}\hat h_0(\tau)$.
2. Since $(-2i\tau)^{3/2}=2^{3/2}e^{-3\pi i/4}\tau^{3/2}$, this reads $\widehat{\mathcal H}|W_4=-\frac12\hat h_0$.
3. By (Z3), $\hat h_0=\sum_m H(4m)q^m+(\dots)=2\widehat{\mathcal H}+\frac1{12}\theta^3$. The nonholomorphic parts also match: the $f=2g$ terms of $\widehat{\mathcal H}(\tau/4)$ are exactly twice those of $\widehat{\mathcal H}(\tau)$. So $\widehat{\mathcal H}|W_4=-\widehat{\mathcal H}-\frac1{24}\theta^3$.
4. Finally, $\theta|_{1/2}W_4=\theta$ (Poisson), so $\Phi|W_4=16\widehat{\mathcal H}+\frac23\theta^3-\frac13\theta^3=-\Phi$. $\square$

Numerically: $10^{-41}$ at five points near $|\tau|=\frac12$ (items 4 and 5). At the fixed point $\tau=i/2$, $\widehat{\mathcal H}(i/2)+\theta(i/2)^3/48=10^{-42}$, as the law requires. A consequence: $\widehat{\mathcal H}|U_4|W_4=-2\widehat{\mathcal H}$, the plus-space eigenvalue relation of Kohnen type.

*Why a citation is unavoidable.* $\Gamma_0(4)$-modularity (Z1) alone does not determine $\widehat{\mathcal H}|W_4$. Shadows and $\dim M_{3/2}(\Gamma_0(4))=1$ do give $\widehat{\mathcal H}|W_4=-\widehat{\mathcal H}+b\,\theta^3$, but $b$ is the constant term of $\widehat{\mathcal H}$ at the cusp $0$. That is information which (Z2), or Hirzebruch–Zagier's explicit Eisenstein series at the cusp $0$, supplies.

*Proof of the Proposition.*
1. **Reduction to $\Phi$.** Bringmann–Lovejoy (PNAS 2009, Thm 1.1(i)) give $\overline f(-q)=-16\mathcal H(q)-\frac13\Theta(q)^3$. I re-verified this exactly to $q^{2000}$ (item 2). For the completions: substituting $w\mapsto w-\frac12$ in the Eichler integral of $\widehat{\mathcal H}$ turns $\Theta(w)$ into $\eta(w)^2/\eta(2w)$, so $-16\times(\text{nonholomorphic part of }\widehat{\mathcal H})(\tau+\frac12)=-4N_H(\tau)$. Hence
$$\widehat{\overline f}(\tau)=\Phi(\tau+\tfrac12)\qquad\text{(item 6: }7\cdot10^{-41}).$$
2. **Generators.** $\Gamma_0(2)=\langle T,\,U=(\begin{smallmatrix}1&0\\2&1\end{smallmatrix}),\,-I\rangle$. $\widehat{\overline f}$ is 1-periodic and $\nu(T)=1$.
3. **Conjugation.** With $A=(\begin{smallmatrix}1&1/2\\0&1\end{smallmatrix})$, $AUA^{-1}$ is $w\mapsto1-\frac1{4w}$. So, with $w=\tau+\frac12$, periodicity and Lemma 3 give
$$\widehat{\overline f}(U\tau)=\Phi\Big(-\frac1{4w}\Big)=-(-2iw)^{3/2}\Phi(w)=-(-i)^{3/2}(2\tau+1)^{3/2}\widehat{\overline f}(\tau)=e^{\pi i/4}(2\tau+1)^{3/2}\widehat{\overline f}(\tau).$$
   The branch is legitimate: $\arg(-i(2\tau+1))\in(-\frac\pi2,\frac\pi2)$.
4. **The multiplier of $\overline P$.** The same computation applied to $\overline P=1/\theta(\tau+\frac12)$, with $\theta|W_4=\theta$, gives $\overline P(U\tau)=e^{\pi i/4}(2\tau+1)^{-1/2}\overline P(\tau)$. So $\nu(U)=e^{\pi i/4}$, and the two laws match.
5. **Conclusion.** $G:=\widehat{\overline f}/\overline P$ is real-analytic on $\mathbb H$, since $\overline P$ has no zeros, and satisfies $G|_2T=G|_2U=G$. Weight-2 slash is an action of $\mathrm{SL}_2(\mathbb R)$ in which $-I$ acts trivially, so $G|_2\gamma=G$ for all $\gamma\in\Gamma_0(2)$. $\square$

Items 6 of `g2_check.py` check $\widehat{\overline f}(U\tau)$ to $4\cdot10^{-41}$, with $\overline f$ computed from its Appell-type $q$-series and not from $\mathcal H$.

---

## 3. The identification step

**Lemma 5.** $M_{3/2}(\Gamma_0(2),\nu)=0$, holomorphic forms included, not just cusp forms. Hence also $S_{3/2}(\Gamma_0(2),\nu)=0$.

*Proof.*
- Let $F\in M_{3/2}(\Gamma_0(2),\nu)$. At the irregular cusp $0$ the exponents lie in $-\frac1{16}+\frac12\mathbb Z$, so holomorphy there means they are all $\ge\frac7{16}$.
- $1/\overline P=\eta(\tau)^2/\eta(2\tau)=\theta(\tau+\frac12)$ is holomorphic and zero-free on $\mathbb H$, and $\sim q^{1/16}$ at $0$.
- So $F/\overline P\in M_2(\Gamma_0(2))=\mathbb C E$ and vanishes at the cusp $0$. But $E|_2S=-\frac12E(\tau/2)\ne0$ there. Hence $F=0$. $\square$

### 3.1 Theorem 2

Let $F:=\overline h-\widehat{\overline f}-P(\cdot,\frac34)$. By the Proposition (§2) and §1.5, all three terms are harmonic of weight $\frac32$ for $(\Gamma_0(2),\nu)$.

**Cusps.** $\Gamma_0(2)$ has two cusps.
- $\infty$: regular, width 1.
- $0$: width 2, **irregular** for $\nu$. The exponents there lie in $-\frac1{16}+\frac12\mathbb Z$ (checked: $\rho(T)|_V$ in §1.2). So no constant term can occur.

**Principal parts and constant terms.**
- $P$ is built to cancel the pole of $\overline h$ at $0$, and $\widehat{\overline f}$ has no principal part (it is Eisenstein-type).
- At $\infty$ the holomorphic constant terms are $1-1-0=0$. The $n=0$ term of the Poincaré series is a multiple of $y^{1-k}=y^{-1/2}$.

**Conclusion.**
- $\xi_{3/2}F$ is a holomorphic weight-$\frac12$ form, and its Petersson norm converges. The Bruinier–Funke pairing gives $\|\xi F\|^2=\sum_{\rm cusps}a^+_F(0)\overline{b_{\xi F}(0)}=0$. At height $Y$ the boundary terms coming from $F^-$ are $O(Y^{-1/2})$ or exponentially small.
- So $F\in M_{3/2}(\Gamma_0(2),\nu)=0$ by Lemma 5, which is $(*)$. Only the single constant term at $\infty$ was needed; the cusps $\frac12,\frac14,\frac34,\frac18$ of $\Gamma_0(16)$ never enter.

**The constant in $(*)$, derived.**
- $\overline P$ and $\overline h=E\overline P$ have the same multiplier and the same cusp-pair Kloosterman sums.
- For the Maass–Poincaré series at its harmonic point, the $n$-th coefficient is
$$2\pi i^{-k}a\sum_c\frac{K(c)}c\Big(\frac n{|\tilde m|}\Big)^{\frac{k-1}2}I_{|k-1|}\Big(\frac{4\pi\sqrt{|\tilde m|n}}c\Big),$$
  for both $k<1$ and $k>1$.
- With the scaling matrix $\sigma_0=(\begin{smallmatrix}0&-1/\sqrt2\\\sqrt2&0\end{smallmatrix})$ one has $|\tilde m|=\frac18$, and $E|_2\sigma_0=-E$, so $a_{\overline h}=-a_{\overline P}$. Also $i^{-3/2}/i^{1/2}=-1$.
- The weight-$\frac32$ coefficient is therefore $|\tilde m|^{-1}=8$ times Zuckerman's series for $n\overline p(n)$ with $I_{3/2}\to I_{1/2}$. That series equals $\frac14\sum S_n(k)\sinh(\pi\sqrt n/k)$ (RESULTS Lemma 4). This gives the $2$ in $(*)$.

### 3.2 Theorem 3

Apply $f|W_{16}:=(-4i\tau)^{-3/2}f(-1/(16\tau))$ to $F=0$.
- **ABL (4.7)**: $\overline h|W_{16}=\sqrt8\,\overline g$. Re-checked to $10^{-40}$ (item 7).
- **$P|W_{16}$** is the $\Gamma_0(16)$ Poincaré series at $\infty$ with principal part $\sqrt8q^{-1}$. Bottom rows $(c',d)$ of $\Gamma_0(2)$ with $2\mid c'$ correspond bijectively to bottom rows $(8c',d)$ of $\Gamma_0(16)$; choose $8\mid b$ in the coset representative. Its Kloosterman sums are $\overline{S(1,-D,c,\chi)}=\frac{1-i}2\sqrt c\,S_D(c)$ (§1.4).
- **The constant in $(**)$, derived.** The formula above with $k=\frac32$, $a=1$, $\tilde m=-1$ gives
$$2\pi\,e^{-3\pi i/4}\cdot\tfrac{e^{-\pi i/4}}{\sqrt2}\sum_c\frac{S_D(c)}{\sqrt c}D^{1/4}I_{1/2}\Big(\frac{4\pi\sqrt D}c\Big)=-\sum_{16\mid c}S_D(c)\sinh\frac{4\pi\sqrt D}c,$$
  exactly the Poincaré term of $(**)$. It has the same shape and sign as Zagier's $\mathrm{Tr}(d)$ formula.

**Lemma 4** (new). Let $\widehat{M2}_H:=\sum_{n\ge1}H(8n-1)q^{8n-1}+N_{H2}$, which is in $H_{3/2}(\Gamma_0(16))$ by ABL (5.2)–(5.4). Then
$$\widehat{\overline f}\,|\,W_{16}=16\sqrt2\;\widehat{M2}_H .$$

*Proof.*
1. **The group $G'$.** Let $G':=W_{16}^{-1}\Gamma_0(2)W_{16}=\langle\Gamma_0(16),\ (\begin{smallmatrix}1&1/8\\0&1\end{smallmatrix})\rangle$. Note $W_2TW_2^{-1}=U^{-1}$ and $W_2UW_2^{-1}=T^{-1}$.
2. **Both sides are $G'$-modular.** By the Proposition, $\widehat{\overline f}|W_{16}$ is $G'$-modular, with the multiplier that $\overline g$ has on $\Gamma_0(16)$ (compare ABL (4.7)). $\widehat{M2}_H$ is $\Gamma_0(16)$-modular by ABL. It is also invariant under $\tau\mapsto\tau+\frac18$ up to the factor $e(-\frac18)$, because its holomorphic and nonholomorphic parts live on exponents $\equiv-1\pmod 8$. So both sides are $G'$-modular.
3. **Shadows.** Both shadows are multiples of $\eta(16\tau)^2/\eta(8\tau)$: one has $\xi\widehat{\overline f}=\frac1\pi\theta(\tau+\frac12)$ and $\theta(\tau+\frac12)|_{1/2}W_{16}=2\sqrt2\,\eta(16\tau)^2/\eta(8\tau)$. So for the right $\lambda$, $\big(\widehat{\overline f}|W_{16}-\lambda\widehat{M2}_H\big)|W_{16}^{-1}$ is holomorphic and lies in $M_{3/2}(\Gamma_0(2),\nu)$. Neither function has a principal part anywhere: $\widehat{M2}_H$ is built from $\widehat{\mathcal H}$, its shift by $\frac12$, and the holomorphic $\eta^6(16\tau)/\eta^3(8\tau)$.
4. **Conclusion.** By Lemma 5 this difference is $0$. The shadow constants give $|\lambda|=\frac{2\sqrt2/\pi}{1/(8\pi)}=16\sqrt2$, since $\xi N_{H2}=-\frac1{8\pi}\eta(16\tau)^2/\eta(8\tau)$. The numerics fix the sign: $\lambda=16\sqrt2$ to $2\cdot10^{-39}$ (item 7). $\square$

So $\sqrt8\,\overline g=16\sqrt2\,\widehat{M2}_H+P|W_{16}$, i.e. $[\overline g]_{8n-1}=8H(8n-1)-\sum_{16\mid c}S_D(c)\sinh(4\pi\sqrt D/c)$. That is $(**)$, and Theorem 3 follows as in RESULTS.

**The cusps of $\Gamma_0(16)$** (the list the task asked about). Under $G'\supset\Gamma_0(16)$, which has index 8, the six cusps fall into **two** classes:
- $\{\infty\}$, with $G'$-width $\frac18$. It corresponds to the irregular cusp $0$ of $\Gamma_0(2)$, carries the pole $q^{-1}$, and has exponents $\equiv-1\pmod 8$, so no constant term.
- $\{0,\frac12,\frac14,\frac34,\frac18\}$. It corresponds to the cusp $\infty$ of $\Gamma_0(2)$. The width ratios are $1,1,1,1,4$, which sum to $8$.

A direct $\Gamma_0(16)$ argument for $F':=\overline g-8\widehat{M2}_H-P|W_{16}/\sqrt8$ therefore needs only **one** constant term, at the cusp $0$ of $\Gamma_0(16)$, not four. That term is the constant term of $F$ at $\infty$ of $\Gamma_0(2)$, namely $0$. Its value for $\widehat{M2}_H$ alone ($=\frac1{16\sqrt2}$ in the $W_{16}$ normalization) is exactly what Lemma 4, i.e. the $W_4$ law, supplies.

---

## 4. Final status: what is proved and what is cited

**Theorems 2 and 3 are unconditional**, given the following published results, which are cited and not re-proved here:

1. **Andersen–Anderson, Cor. 5.2** (arXiv:2509.02777). It rests on their Thm 5.1 (Goldfeld–Sarnak's method, Hejhal's spectral theory) and on the Weil bound of Andersen–Anderson–Woodall [their ref. 7, Thm 1.1]. **AAW Thm 2.1** (the Salié form) is used in Lemmas 1–2. For Theorem 3, alternatively, **Ahlgren–Andersen Prop. 7** (Goldfeld–Sarnak/Pribitkin) together with **Kohnen's Salié evaluation**. Lemmas 1, 2 and the Salié identity are also checked numerically.
2. **Fay 1977** (also Hejhal LNM 1001): meromorphic continuation of the weight-$\frac32$ Niebur–Poincaré series to ${\rm Re}\,s>\frac12$, with poles only at $L^2$ eigenvalues. The spectral facts that this then requires (no pole at $\frac34$) are checked in §1.5.
3. **The vector-valued transformation law (Z2) of Zagier's $\widehat{\mathcal H}$** (Eichler–Zagier §2/§5; Bruinier–Funke 2004; Funke 2002). Equivalently, $\widehat{\mathcal H}$ at the cusp $0$ of $\Gamma_0(4)$. Also its $\Gamma_0(4)$-modularity and moderate growth (Hirzebruch–Zagier Ch. 2 Thm 2), and **Gauss–Kronecker** $r_3(n)=12(H(4n)-2H(n))$. Numerically (Z2) holds to $10^{-41}$, and the $r_3$ identity is exact for $n\le5000$.
4. Unchanged from RESULTS: Bringmann–Lovejoy Thm 1.1(i) (re-verified to $q^{2000}$); ABL (4.7), (5.2)–(5.4); the Bruinier–Funke pairing; Zuckerman's formula. Also **RESULTS Lemma 4**, which identifies Zuckerman's $\overline K_k(n)$ with $\sqrt kS_n(k)$; it uses a Gauss sum and Salié's evaluation, cited and checked numerically.

   Lemma 1 offers an alternative that bypasses RESULTS Lemma 4. If $(*)$ is set up with the vector-valued Poincaré series for $\rho_{L(4)}|_V$, its Kloosterman sums are the $S_{\alpha,\beta}$. Lemma 1 then expresses them through $S_n(k)$, with AAW Thm 2.1 supplying the Salié evaluation.

Lemma 5 of RESULTS (the Rademacher formula for $p_{\rm do}$) is no longer needed for the proof of Theorem 3. It survives only in the Bessel-form rewriting of the $D\,p_{\rm do}(n)$ term.

## 5. Files

| file | content |
|---|---|
| `g1_weil.py`, `g1_weil_output.txt` | Weil representation of $L(4)$ via Shintani's formula, with convention checks; invariant subspace $V$; Lemmas 1–2 |
| `g1_gamma16.py`, `g1_gamma16_output.txt` | multiplier of $\overline g$ on $\Gamma_0(16)$; $S(1,-D,c,\chi)=\frac{1+i}2\sqrt c\,S_D(c)$ |
| `g2_check.py`, `g2_check_output.txt` | (Z3), the Bringmann–Lovejoy identity, (Z2), Lemma 3, the $\Gamma_0(2)$ law for $\overline P$ and $\widehat{\overline f}$, $\widehat{\overline f}=\Phi(\cdot+\frac12)$, ABL (4.7), Lemma 4 (40-digit arithmetic) |
