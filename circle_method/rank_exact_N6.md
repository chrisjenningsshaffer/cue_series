# An exact formula for $N(m,n)$, the number of partitions of $n$ with rank $m$

**Status.** I derived and proved a convergent Rademacher-type formula for $N(m,n)$ at fixed $m$ (Theorems 1 and 2 below), and checked it numerically.

- **Proof.** The proof is complete, apart from routine verifications listed in §10.
- **Numerics.** For $m=0,1,2,5$ and $1\le n\le 600$, the partial sums with $k\le 300$ are within $0.01$ of the exact integers. This includes $N(0,600)\approx 6\cdot 10^{21}$.
- **Asymptotics.** The $k=1$ term reproduces the Dousse–Mertens asymptotic $N(m,n)\sim\frac{\beta}{4}p(n)$, with $\beta=\pi/\sqrt{6n}$.
- **Literature.** I found no earlier exact formula for $N(m,n)$ at fixed $m$ (§1).

The key structural facts:

1. $N(m,n)$ is a finite combination of the coefficients of two weight-0 mixed false modular forms, $\Psi_1/\eta$ and $\Psi_3/\eta$, plus about $2m/3$ shifted values $p(n+s)$, with $s\ge0$. Exactly: $1,0,0,1,2,2,3$ terms for $m=0,\dots,6$, and $18$ for $m=30$. None are needed for $m=1,2$.
2. $\Psi_1/\eta=\mathcal A_{1,6}+\mathcal A_{5,6}$ and $\Psi_3/\eta=\mathcal A_{3,6}$ are Cesana's functions with $N=6$. **This is precisely the case her Theorem 1.1 (arXiv:2303.14025) excludes** through its hypothesis $\sqrt{N/6}\notin\mathbb Z$. In that case the poles of the Mordell integral sit exactly on the endpoints of the principal-part interval.
3. Poisson summation gives the transformation law at every cusp in a very explicit form: a sine kernel times a Gaussian. As a result, the Kloosterman sums in the main term are **Rademacher's own $A_k(m)$ at shifted arguments**. The main terms are proper integrals: the Bessel factor vanishes at the endpoints and cancels the boundary poles.
4. The weight-0 convergence needs a Weil-type bound. I prove one by a CRT factorisation into a classical Kloosterman sum (Lemma 4).

---

## 1. Literature check (Step 0)

I found no exact formula for $N(m,n)$ at fixed $m$ in the literature.

**Searches.**
- Web searches: "exact formula" rank $N(m,n)$; "Rademacher-type" rank/crank "weight zero" false theta; Dousse–Mertens follow-ups; Cesana's thesis.
- The arXiv API was rate-limited, so I could not run it as a search.
- Local survey: `survey.md`, item 3 of the ranked targets, says "I found no exact formula".

**What exists for the rank.**
- *Rank modulo $c$, not fixed $m$:*
  - Bringmann (Trans. AMS 2009): asymptotics.
  - Bringmann–Ono, "Coefficients of harmonic Maass forms": conditional.
  - Q. Sun: exact formulas for $c=3$ (arXiv:2305.19651) and for primes $p\ge5$ (arXiv:2406.06294). His March 2026 seminar slides, "Rademacher-type exact formulas for ranks of partitions", cover ranks mod 2, 3 and $p\ge5$ only. I downloaded and grepped them: $N(m,n)$ appears only as the summand of $R(\zeta;q)$.
- *Fixed $m$:* only asymptotics.
  - Dousse–Mertens, Acta Arith. 168 (2015), arXiv:1406.6848: Wright's circle method, uniform in $m$.
  - Bringmann–Dousse (crank), Trans. AMS 368 (2016).
- *Closest exact results:*
  - Cesana (arXiv:2303.14025) proves exact formulas for $\mathcal A_{j,N}=F_{j,N}/\eta$, but only when $\sqrt{N/6}\notin\mathbb Z$ (her Theorem 1.1, p. 3; I checked the PDF). Fixed rank needs $N=6$.
  - Bringmann–Nazaroglu (arXiv:1904.05377) treat $u(n)$, which has weight $-1/2$.

**A caveat, stated up front.** $N(m,n)=\sum_{k\ge1}(-1)^{k-1}\big[p(n-\tfrac{k(3k-1)}2-mk)-p(n-\tfrac{k(3k+1)}2-mk)\big]$ is a *finite* sum. So substituting Rademacher's series for $p$ "trivially" gives an exact (double) series. The content of Theorems 1–2 is different: they give a *single* absolutely convergent circle-method series whose terms are explicit Bessel integrals. Its $k=1$ term carries the asymptotic expansion, with the expected cancellation built in. The same caveat applies to the published exact formulas for $u(n)$, $p_2(n)$ and Cesana's $\mathcal A_{j,N}$: each of those generating functions is also a theta-type series divided by an eta-product.

---

## 2. Statements

**Notation.**
- $e(x)=e^{2\pi i x}$ and $q=e(\tau)$.
- $\omega_{h,k}=e^{\pi i s(h,k)}$, where $s(h,k)$ is the Dedekind sum.
- $h'$ denotes a solution of $hh'\equiv-1\pmod k$.
- Rademacher's Kloosterman sum is
$$A_k(m)=\sum_{h \bmod k,\ (h,k)=1}\omega_{h,k}\,e(-mh/k),\qquad m\in\mathbb Z .$$
- Let $\psi:\mathbb Z\to\mathbb C$ be odd and $12$-periodic, with $\nu^2 \bmod 24$ constant on its support. Put
$$\Psi[\psi](\tau)=\sum_{n\ge1}\psi(n)q^{n^2/24}=\tfrac12\sum_{n\in\mathbb Z}\operatorname{sgn}(n)\psi(n)q^{n^2/24},\qquad \frac{\Psi[\psi]}{\eta}=\sum_{n\ge0}\alpha_\psi(n)\,q^{n+\delta},$$
where $\delta\in[0,1)$ and $\delta\equiv(\nu^2-1)/24 \pmod 1$ on the support. Write $\hat n:=n+\delta$.
- The two basic cases are
  - $\psi_1(n)=\chi_{-4}(n)\,[3\nmid n]$, with $\delta=0$, so $\Psi_1=q^{1/24}(1+q-q^2-q^5+q^7+\dots)$;
  - $\psi_3(n)=\chi_{-4}(n/3)\,[3\mid n]$, with $\delta=\tfrac13$, so $\Psi_3=q^{3/8}(1-q^3+q^9-\dots)$.

  Write $\alpha_1=\alpha_{\psi_1}$ and $\alpha_3=\alpha_{\psi_3}$.

### Theorem 1 (exact formula for weight-0 false theta quotients with "$N=6$")

For $\hat n>0$:
$$\boxed{\ \alpha_\psi(n)=\sum_{k\ge1}\frac{2\pi}{k\sqrt{12k}}\sum_{0<\nu<6k}\psi(\nu)\,A_k\!\Big(\hat n+\frac{1-\nu^2}{24}\Big)\int_{-1}^{1}\frac{\sin\!\big(\pi y(1-\frac{\nu}{6k})\big)}{\sin \pi y}\sqrt{\frac{1-y^2}{24\hat n}}\;I_1\!\Big(\frac{\pi}{k}\sqrt{\tfrac{2\hat n(1-y^2)}{3}}\Big)\,dy\ }$$

- The arguments of $A_k$ are integers.
- The integrand is analytic on $[-1,1]$. The poles of the kernel at $y=\pm1$ are cancelled by the zero of $\sqrt{1-y^2}\,I_1(c\sqrt{1-y^2})$.
- The series converges absolutely. Its $k$-th term is $O_{n,\varepsilon}\big(k_0\,k^{-3/2+\varepsilon}\big)$, where $k_0$ is the $\{2,3\}$-part of $k$.

The $k=1$ terms are
$$T_1[\alpha_1](n)=\frac{\pi}{\sqrt3}\int_{-1}^1\frac{\cos(\pi y/3)}{\cos(\pi y/2)}\sqrt{\frac{1-y^2}{24n}}\,I_1\!\Big(\pi\sqrt{\tfrac{2n(1-y^2)}3}\Big)dy,$$
$$T_1[\alpha_3](n)=\frac{\pi}{\sqrt3}\int_{-1}^1\frac{1}{2\cos(\pi y/2)}\sqrt{\frac{1-y^2}{24\hat n}}\,I_1\!\Big(\pi\sqrt{\tfrac{2\hat n(1-y^2)}3}\Big)dy .$$

Theorem 1 also holds, with the same proof, for each $\psi_j=\mathbf 1_{j\bmod 12}-\mathbf 1_{-j\bmod12}$, $j=1,\dots,5$, that is, for Cesana's $\mathcal A_{j,6}$ with $\hat n=n+\frac{j^2-1}{24}$. This is the $N=6$ case excluded in her Theorem 1.1. It is checked numerically in §9.4.

### Theorem 2 (exact formula for $N(m,n)$)

Let $m\ge0$ and $n\ge1$. For an odd integer $a$, put
$$\chi_a(\nu)=(-1)^{\frac{\nu-a}6-1}[\nu\equiv a\ (6)],\qquad \psi^{(a)}(\nu)=\tfrac12\big(\chi_a(\nu)-\chi_a(-\nu)\big),\qquad \hat n_a=n+\frac{a^2-1}{24}.$$
Let $\mathfrak A_k[\psi](\hat n)$ denote the $k$-th term in Theorem 1. Let
$$\mathfrak P_k(n)=\frac{2\pi}{(24n-1)^{3/4}}\frac{A_k(n)}{k}I_{3/2}\Big(\frac{\pi\sqrt{24n-1}}{6k}\Big)$$
be Rademacher's $k$-th term for $p(n)$. Then
$$\boxed{\ N(m,n)=\sum_{k\ge1}T_k(m,n),\qquad T_k(m,n)=\sum_{a\in\{2m-1,\,2m+1\}}s_a\Big[\mathfrak A_k[\psi^{(a)}](\hat n_a)+\sum_{0\le j<a/6}(-1)^j\,\mathfrak P_k\big(n+\tfrac{j(a-3j)}2\big)\Big]\ }$$
with $s_{2m-1}=+1$ and $s_{2m+1}=-1$. The series converges absolutely.

Explicitly, $\psi^{(a)}=c_a\psi_{b}$. Write $a=r+6t$ with $r\in\{-1,1,3\}$. Then:
- $r=-1$: $b=1$, $c_a=\tfrac{(-1)^t}{2}$;
- $r=1$: $b=1$, $c_a=-\tfrac{(-1)^t}{2}$;
- $r=3$: $b=3$, $c_a=-(-1)^t$.

The requested cases are
$$\begin{aligned}
N(0,n)&=\alpha_1(n)-p(n),\\
N(1,n)&=\alpha_3(n)-\tfrac12\alpha_1(n),\\
N(2,n)&=\tfrac12\alpha_1(n+1)-\alpha_3(n),\\
N(5,n)&=\alpha_3(n+3)-\tfrac12\alpha_1(n+5)-p(n+3)+p(n+4).
\end{aligned}$$
Each $\alpha$ is replaced by the series of Theorem 1, and each $p$ by Rademacher's series, all summed over the same $k$.

### Corollary 3 (leading asymptotics)

For fixed $m$: $N(m,n)=T_1(m,n)\big(1+O(e^{-\pi\sqrt{2n/3}/2}n^C)\big)$. In $T_1(m,n)$ the terms of size $p(n)$ cancel exactly, and
$$N(m,n)=\frac{\beta}{4}\,p(n)\big(1+O(n^{-1/2})\big),\qquad \beta=\frac{\pi}{\sqrt{6n}}.$$
I verified this in exact arithmetic for $0\le m\le 200$ (§8). It is the fixed-$m$ case of Dousse–Mertens. Their statement is uniform in $m$; Corollary 3 is not.

---

## 3. The generating function and the decomposition

**Proposition 1.** For $m\ge0$,
$$\sum_{n\ge1}N(m,n)q^n=\frac1{(q)_\infty}\sum_{k\ge1}(-1)^{k-1}q^{k(3k-1)/2+mk}(1-q^k).$$
- There are no boundary terms. The empty partition is not counted, and the identity holds for every $n\ge1$, $m=0$ included.
- I checked it against brute-force rank counts for $1\le n\le30$ and all $m$: `rank_data.py`.

Proposition 1 implies the decomposition behind Theorem 2.

*Proof of the decomposition.* Complete the square: $k(3k\mp1)/2+mk=\big((6k+2m\mp1)^2-(2m\mp1)^2\big)/24$. So the numerator equals $P_{2m-1}-P_{2m+1}$, where
$$P_a=q^{-a^2/24}\sum_{k\ge1}(-1)^{k-1}q^{(6k+a)^2/24}.$$

For $a\ge-1$, split the sum as $\sum_{k\ge1}=\sum_{6k+a>0}-\sum_{-a/6<k\le0}$, and write $\sum_{6k+a>0}=\frac12\sum_{k\in\mathbb Z}\big(1+\operatorname{sgn}(6k+a)\big)$. This gives
$$P_a=q^{-a^2/24}\Big[\tfrac12\Theta_a+\tfrac12F_a-\mathrm{Fin}_a\Big],$$
with
- $\Theta_a=\sum_k(-1)^{k-1}q^{(6k+a)^2/24}$,
- $F_a=\sum_k\operatorname{sgn}(6k+a)(-1)^{k-1}q^{(6k+a)^2/24}=\sum_{\nu}\operatorname{sgn}(\nu)\chi_a(\nu)q^{\nu^2/24}$, so that $\tfrac12F_a=\Psi[\psi^{(a)}]$,
- $\mathrm{Fin}_a$ the finite sum over $-a/6<k\le0$.

Reindexing against Euler's $\eta=\sum(-1)^kq^{(6k+1)^2/24}$ gives:
- $\Theta_a=-(-1)^t\eta$ if $3\nmid a$;
- $\Theta_a=0$ if $3\mid a$, because $k\mapsto-1-k$ reverses the sign.

Hence $q^{1/24}\eta^{-1}\cdot q^{-a^2/24}\tfrac12\Theta_a$ is a single monomial of exponent $\le0$. It does not affect $n\ge1$.

The $\mathrm{Fin}_a$ part gives $\sum_{0\le j<a/6}(-1)^jq^{j(3j-a)/2}/(q)_\infty$.

Finally,
$$q^{(1-a^2)/24}\,\Psi[\psi^{(a)}]/\eta=\sum_{n'}\alpha_{\psi^{(a)}}(n')\,q^{\,n'+\delta-(a^2-1)/24}.$$
So the coefficient of $q^n$ is $\alpha_{\psi^{(a)}}(n')$ with $n'+\delta=n+\frac{a^2-1}{24}=\hat n_a$. In the notation of Theorem 1, the "$\hat n$" of this piece is $\hat n_a$. $\square$

`decomposition.py` checks the resulting identity
$$N(m,n)=\sum_a s_a\Big[\alpha_{\psi^{(a)}}\big(\hat n_a-\delta\big)+\sum_j(-1)^jp\big(n+\tfrac{j(a-3j)}{2}\big)\Big]$$
in exact integers for $0\le m\le12$ and $n<400$. It also checks the reduction $\psi^{(a)}=c_a\psi_b$ for $a<80$.

---

## 4. The transformation law at every cusp

**Lemma 2.** Let $\psi$ be odd and 12-periodic. Let $(h,k)=1$, $k\ge1$, $\operatorname{Re}z>0$, and $\tau=(h+iz)/k$. Then
$$\frac{\Psi[\psi]}{\eta}(\tau)=\frac{\omega_{h,k}\,e(-\frac{h}{24k})}{\sqrt{12k}}\,F_p(q_1)\sum_{0<\nu<6k}\psi(\nu)\,e\Big(\frac{h\nu^2}{24k}\Big)\,\mathcal M_{k,\nu}(z),$$
where
$$\mathcal M_{k,\nu}(z)=\mathrm{PV}\!\int_{\mathbb R}e^{\frac{\pi(1-y^2)}{12kz}}\,\kappa_{k,\nu}(y)\,dy,\qquad\kappa_{k,\nu}(y)=\frac{\sin(\pi y(1-\frac{\nu}{6k}))}{\sin\pi y},$$
and $F_p(q)=1/(q;q)_\infty$, $q_1=e(h'/k)e^{-2\pi/(kz)}$. The principal value is taken at the nonzero integers.

Equivalently, in "cot form": with $G_{h,k}(\lambda)=\sum_{\nu\bmod 12k}\psi(\nu)\,e\big(\frac{h\nu^2+2\lambda\nu}{24k}\big)$,
$$\sum_{0<\nu<6k}\psi(\nu)e\Big(\frac{h\nu^2}{24k}\Big)\kappa_{k,\nu}(y)=\frac{i}{24k}\sum_{\lambda\bmod 12k}G_{h,k}(\lambda)\cot\frac{\pi(y-\lambda)}{12k}\qquad(y\notin\mathbb Z).\tag{4.1}$$

*Proof.* The proof replaces the Bringmann–Nazaroglu completion (arXiv:1904.05377 §4; Cesana §2, eqs. (2.1)–(2.14)) with direct Poisson summation. The two give the same Mordell integral; compare Cesana (2.14)–(2.15).

1. **Split into residue classes.** Write $F=2\Psi=\sum_n\operatorname{sgn}(n)\psi(n)q^{n^2/24}$ and $L=12k$. At $\tau=(h+iz)/k$ we have $q^{n^2/24}=e(hn^2/24k)\,e^{-\pi t n^2}$ with $t=z/12k$, and the phase is $L$-periodic in $n$. So
$$F=\sum_{\nu\bmod L}\psi(\nu)\,e\Big(\frac{h\nu^2}{24k}\Big)\sum_{n\equiv\nu\,(L)}f(n),\qquad f(x)=\operatorname{sgn}(x)e^{-\pi tx^2}.$$

2. **Poisson summation.** $f$ has bounded variation, and its only jump is at $0\notin\nu+L\mathbb Z$, since $\psi(\nu)\ne0$ forces $\nu\not\equiv0\ (12)$. So Poisson summation holds with symmetric summation:
$$\sum_{n\equiv\nu}f(n)=\frac1L\sum_\mu\hat f(\mu/L)\,e(\mu\nu/L).$$

3. **The Fourier transform.** For $t>0$, the Dawson-function evaluation of $\int_0^\infty e^{-at^2}\sin bt$ and the Hilbert transform of a Gaussian give
$$\hat f(\xi)=\frac{i}{\pi\sqrt t}\,\mathrm{PV}\!\int\frac{e^{-\pi x^2/t}}{x-\xi}\,dx .$$
This is Cesana's identity $e^{-\pi s^2V}\operatorname{erf}(is\sqrt{\pi V})=-\frac i\pi\mathrm{PV}\!\int\frac{e^{-\pi Vx^2}}{x-s}dx$. It extends to $\operatorname{Re}t>0$ by analytic continuation.

4. **Collect terms.** Substituting $x=y/L$ gives
$$F(\tau)=\frac{i}{\pi\sqrt{12kz}}\sum_\mu G_{h,k}(\mu)\,\mathrm{PV}\!\int\frac{e^{-\pi y^2/(12kz)}}{y-\mu}\,dy .$$
$G$ is $L$-periodic and odd in $\mu$, and $\sum_{\mu\bmod L}G(\mu)=0$. Group $\mu$ by residue classes, using symmetric partial sums and dominated convergence (the Gaussian factor). With $\sum^{\rm sym}_{\mu\equiv\lambda}\frac1{y-\mu}=\frac\pi L\cot\frac{\pi(y-\lambda)}L$ this gives
$$F(\tau)=\frac{i}{12k\sqrt{12kz}}\sum_\lambda G(\lambda)\,\mathrm{PV}\!\int e^{-\pi y^2/12kz}\cot\frac{\pi(y-\lambda)}{12k}\,dy .$$

5. **Multiply by $\eta^{-1}$.** Use $\eta((h+iz)/k)^{-1}=e(-\frac h{24k})\,\omega_{h,k}\,z^{1/2}e^{\pi/(12kz)}F_p(q_1)$ (Apostol, *Modular functions and Dirichlet series*, Thm. 5.1). The powers of $z$ cancel, as they must in weight 0.

6. **Pass to the sine kernel.** This is Lemma 3 below. $\square$

**Lemma 3 (kernel identity).** For $0<\nu<L$ and $y\notin\mathbb Z$:
$$\sum_{\lambda\bmod L}e\Big(\frac{\lambda\nu}L\Big)\cot\frac{\pi(y-\lambda)}{L}=\frac{L\,e^{-\pi iy(1-2\nu/L)}}{\sin\pi y}.$$
*Proof.* By partial fractions the left side equals $\frac L\pi\sum^{\rm sym}_{\mu\in\mathbb Z}\frac{e(\mu\nu/L)}{y-\mu}$. Then use the Fourier series $\sum^{\rm sym}_\mu\frac{e^{i\mu\theta}}{y-\mu}=\frac{\pi e^{i(\theta-\pi)y}}{\sin\pi y}$, valid for $0<\theta<2\pi$; the Fourier coefficients of the right side are computed directly. $\square$

**Finishing the proof of Lemma 2.** Insert Lemma 3 into $G(\lambda)=\sum_\nu\psi(\nu)e(h\nu^2/24k)e(\lambda\nu/L)$. Pair $\nu$ with $L-\nu$, using $\psi(L-\nu)=-\psi(\nu)$, $e(h(L-\nu)^2/24k)=e(h\nu^2/24k)$ and $\psi(6k)=0$. This gives
$$\sum_\lambda G_{h,k}(\lambda)\cot\tfrac{\pi(y-\lambda)}{12k}=-24ik\sum_{0<\nu<6k}\psi(\nu)e\big(\tfrac{h\nu^2}{24k}\big)\kappa_{k,\nu}(y),$$
which is (4.1).

Steps 4–5 give $\Psi/\eta=\frac12F/\eta=\frac{i\,\omega_{h,k}e(-h/24k)}{24k\sqrt{12k}}F_p(q_1)\sum_\lambda G(\lambda)\,\mathrm{PV}\!\int e^{\pi(1-y^2)/(12kz)}\cot(\cdot)\,dy$. Multiplying the constant by $-24ik$ gives $\omega_{h,k}e(-h/24k)/\sqrt{12k}$, the constant in Lemma 2.

`transform.py` checks Lemma 2, in both forms, against the $q$-series to about 20 digits. The test cases are $\psi_1,\psi_3$ at $h/k\in\{0/1,1/2,1/3,2/5,3/7\}$ with complex $z$ (`transform_output.md`).

---

## 5. Kloosterman sums

For $\lambda,\ell\in\mathbb Z$ define
$$K_k(\lambda,\ell)=\sum_{h\bmod k}^{*}\omega_{h,k}\,e\Big(\frac{\ell h'-(\hat n+\frac1{24})h}{k}\Big)G_{h,k}(\lambda).$$
The summand is $k$-periodic in $h$, because $(\nu^2-1-24\hat n)/24\in\mathbb Z$ on $\operatorname{supp}\psi$. For a set $I$ of consecutive residues mod $k$, let $K_k^{I}(\lambda,\ell)$ be the same sum restricted to $h'\bmod k\in I$, or to $-h'\in I$.

**Lemma 4.** Write $k=k_0k_1$, where $k_0\mid 6^\infty$ and $(k_1,6)=1$. Uniformly in $\lambda$, $\ell$ and $I$:
$$|K_k(\lambda,\ell)|\le 12\,k_0\,k\,\tau(k_1)\,(24\hat n,k_1)^{1/2},\qquad |K^I_k(\lambda,\ell)|\le 12(1+\log k)\,k_0\,k\,\tau(k_1)\,(24\hat n,k_1)^{1/2}.$$
The trivial bound is about $k^{3/2}$.

*Proof.*

1. **Representatives.** Write $h\leftrightarrow(a,h_1)\in(\mathbb Z/k_0)^*\times(\mathbb Z/k_1)^*$. For each $a$, fix an integer $a^*\equiv a\ (k_0)$ coprime to $6$. Take the representative $h\equiv a^*\pmod{24k_0}$, $h\equiv h_1\pmod{k_1}$, with $h>0$. Choose $h'$ with $hh'\equiv-1\pmod{24k}$; then $h'\equiv a'^*:=-a^{*-1}\pmod{24k_0}$ and $h'\equiv-\bar h_1\pmod{k_1}$. The summand does not depend on these choices.

2. **CRT splitting.** Pick $u,w$ with $uk_1+24k_0w=1$. Then $e(X/24k)=e(uX/24k_0)\,e(wX/k_1)$.

3. **The Gauss sum.** Put $D=1+24\hat n$ and $X_\nu=h(\nu^2-D)+2\lambda\nu$. Split $\nu\bmod12k$ as $(\nu\bmod 12k_0,\ \nu\bmod k_1)$:
$$e\big(-(\hat n+\tfrac1{24})h/k\big)G_{h,k}(\lambda)=g_0(a,\lambda)\cdot\Big(\frac{wh_1}{k_1}\Big)\varepsilon_{k_1}\sqrt{k_1}\;e\Big(-\frac{w(Dh_1+\lambda^2\bar h_1)}{k_1}\Big),$$
with $|g_0|\le 12k_0$. The $k_1$-part is completed as a square and evaluated as a classical quadratic Gauss sum.

4. **The eta multiplier.** Use Rademacher's formula for $\omega_{h,k}$ (as quoted in Bridges–Bringmann, arXiv:2304.01377, (2.1)):
   - for $k$ odd, $\omega_{h,k}=(\frac{-h}{k})e^{-\pi i[\frac{k-1}4+\frac{k^2-1}{12k}Y]}$;
   - for $h$ odd, $\omega_{h,k}=(\frac{-k}h)e^{-\pi i[\frac{2-hk-h}4+\frac{k^2-1}{12k}Y]}$;

   where $Y=2h-h'+h^2h'$. In both cases:
   - $(\frac{-h}{k})=(\frac{-a^*}{k_0})(\frac{-1}{k_1})(\frac{h_1}{k_1})$;
   - $(\frac{-k}h)=(\frac{-k_0}h)(\frac{k_1}h)$, where $(\frac{-k_0}h)$ depends only on $h\bmod 4k_0$, and $(\frac{k_1}h)=(\frac h{k_1})(-1)^{\frac{(h-1)(k_1-1)}4}$ by reciprocity;
   - $Y\bmod 24k_0$ is fixed by $(a^*,a'^*)$, and $Y\equiv h_1+\bar h_1\pmod{k_1}$.

   Hence $\omega_{h,k}=c_\omega(a)\,(\frac{h_1}{k_1})\,e\big(-w(k^2-1)(h_1+\bar h_1)/k_1\big)$ with $|c_\omega|=1$.

5. **Assemble.** The Jacobi symbols $(\frac{h_1}{k_1})^2=1$ cancel. Together with $e(\ell h'/k)=e(u\ell a'^*/k_0)\,e(-24w\ell\bar h_1/k_1)$ this gives
$$K_k(\lambda,\ell)=\sum_{a}^{*}C(a,\lambda,\ell)\,\Big(\frac w{k_1}\Big)\varepsilon_{k_1}\sqrt{k_1}\;S(A,B_a;k_1),\qquad A=-w(k^2+24\hat n),$$
with $|C|\le12k_0$ and $S$ the classical Kloosterman sum.

6. **Weil bound.** Weil's bound $|S(A,B;c)|\le\tau(c)(A,B,c)^{1/2}c^{1/2}$ (Iwaniec–Kowalski, Cor. 11.12), with $(A,k_1)=(24\hat n,k_1)$, gives the first bound.

7. **Incomplete sums.** Write $\mathbf 1_{h'\in I}=\frac1k\sum_{t\bmod k}\sum_{x\in I}e(t(h'-x)/k)$. This shifts $\ell\mapsto\ell+t$, and $\sum_t\big|\sum_{x\in I}e(-tx/k)\big|\le k(1+\log k)$. $\square$

`kloosterman_check.py` tabulates $\max_{\lambda,\ell}|K_k|/k$ for 46 values of $k\le131$, including primes, prime powers, and powers of 2 and 3, for $\psi_1$ ($n=1,7$) and $\psi_3$ ($n=0$). The ratio stays below 18. The maximum, $18.0$, occurs at $k=49$, where $(24\hat n,k)=7$ with $n=7$. For 6-smooth $k$ the ratio is $\le11.3$. So the true size is about $k$, and the factor $k_0$ is only an artifact of the proof (`kloosterman_output.md`).

---

## 6. Bounds for the Mordell-type integrals

**Lemma 5.** Let $L=12k$, $A>0$ and $B\ge1$. Let $\phi:\mathbb R\to\mathbb C$ be continuous and piecewise $C^1$, with
$$|\phi(y)|\le Ae^{-\pi y^2/12},\qquad |\phi'(y)|\le AB(1+|y|)e^{-\pi y^2/12}.$$
Then $Q_\lambda=\mathrm{PV}\!\int\phi(y)\cot\frac{\pi(y-\lambda)}{L}dy$ exists and
$$\sum_{\lambda\bmod L}|Q_\lambda|\le C\,A\,L\log(2BL),$$
with $C$ absolute.

*Proof.* Split $\mathbb R$ into the intervals $|y-m|\le L/2$, $m\equiv\lambda\ (L)$. Then
$$Q_\lambda=\sum_{m\equiv\lambda}\int_0^{L/2}\big(\phi(m+u)-\phi(m-u)\big)\cot\frac{\pi u}{L}\,du .$$
Use $0<\cot\frac{\pi u}L\le\frac{L}{\pi u}$:
- on $u\le1/B$, bound the difference by $2uAB\,w(m)$, where $w(m)=\max_{|t-m|\le1}(1+|t|)e^{-\pi t^2/12}$;
- on $u>1/B$, bound it by $|\phi(m+u)|+|\phi(m-u)|$.

As $\lambda$ runs mod $L$, $m$ runs over all of $\mathbb Z$. Since $\sum_mw(m)<\infty$ and $\sup_u\sum_m|\phi(m\pm u)|\le CA$, summing gives $\frac L\pi\big(2A\sum w+CA\log(BL)\big)$. $\square$

Lemma 5 is applied on the circle $K_k=\{|z-\frac1{2k}|=\frac1{2k}\}$, where $V=\frac1{kz}$ satisfies $\operatorname{Re}V=1$. There it covers three functions, each with $B=\max(1,|V|)$:
- $\phi_P=(e^{\pi V(1-y^2)/12}-1)\mathbf 1_{|y|\le1}$, the principal part, with $A=3e^{\pi/12}$;
- $\phi_E=\mathbf 1_{|y|<1}+e^{\pi V(1-y^2)/12}\mathbf 1_{|y|\ge1}$, with the same $A$;
- $\phi_\ell=e^{\pi V(1-24\ell-y^2)/12}$ for $\ell\ge1$, with $A=e^{\pi/12}e^{-2\pi\ell}$.

---

## 7. The circle method: proof of Theorem 1

The plan follows Rademacher's weight-0 argument for $J(\tau)$ (Amer. J. Math. 60 (1938)), as adapted to mixed objects in Bridges–Bringmann §4 and Cesana §4. Bringmann–Nazaroglu §3 is the false-theta template.

### 7.1 Setup

Let $f=\Psi/\eta$. The function $f(\tau)e^{-2\pi i\hat n\tau}$ is holomorphic and 1-periodic. So
$$\alpha(n)=\int_{P(N)}f(\tau)e^{-2\pi i\hat n\tau}d\tau,$$
where $P(N)$ is Rademacher's path: the upper arcs $\gamma_{h,k}$ of the Ford circles $C(h,k)$, $h/k\in\mathcal F_N$.

On $\gamma_{h,k}$ put $\tau=(h+iz)/k$. Then $z$ runs clockwise on $K_k$ from $z_1$ to $z_2$ through $1/k$ (the "long arc"). The facts needed (Apostol Thm. 5.9, rescaled by $z\mapsto z/k$):
- $\operatorname{Re}(1/z)=k$ on $K_k$;
- $|z_j|=(k^2+k_j^2)^{-1/2}<\sqrt2/N$, where $k_1,k_2\in(N-k,N]$ are the denominators of the Farey neighbours, with $k_1\equiv-h'$ and $k_2\equiv h'\pmod k$;
- the complementary "short arc" (through $0$) has length $<\pi\sqrt2/N$, and $|z|<\sqrt2/N$ on it.

Insert Lemma 2, expand $F_p(q_1)=\sum_\ell p(\ell)e(h'\ell/k)e^{-2\pi\ell/(kz)}$ (note $|q_1|=e^{-2\pi}$), and split $\mathcal M^{(0)}=P+E^{(0)}$, where
$$P_{k,\nu}(z)=\int_{-1}^1\big(e^{\frac{\pi(1-y^2)}{12kz}}-1\big)\kappa_{k,\nu}(y)\,dy,\qquad E^{(\ell)}_{k,\nu}=\mathrm{PV}\!\int\phi\,\kappa_{k,\nu}\quad(\phi=\phi_E\text{ or }\phi_\ell).$$
The principal part is $P$. It is a proper integral: at $y=\pm1$ the factor $e^{\cdots}-1$ vanishes and cancels the poles of $\kappa$. The boundary poles at $y=\pm1$ are the "$N=6$" degeneracy; subtracting the constant $1$ is the device that handles them.

### 7.2 Main term

On the full circle $K_k$, oriented clockwise, substitute $w=1/z$; this maps $K_k$ onto $\operatorname{Re}w=k$, traversed upward. Then expand $e^{2\pi\hat n/(kw)}$; the termwise integration is dominated by $|w|^{-2}$. Using $\frac1{2\pi i}\int_{(k)}e^{aw}w^{-s}dw=\frac{a^{s-1}}{\Gamma(s)}$ and $\int_{(k)}w^{-2-i}dw=0$:
$$\frac ik\oint_{K_k}\big(e^{\frac{2\pi c}{kz}}-1\big)e^{\frac{2\pi\hat nz}k}dz=\frac{2\pi}k\sqrt{\frac c{\hat n}}\,I_1\Big(\frac{4\pi\sqrt{c\hat n}}k\Big),\qquad c=\frac{1-y^2}{24}>0 .$$
The double integral converges absolutely: near $y=\pm1$ the integrand is $\ll\min(1,|V|(1-|y|))/(1-|y|)$, which is integrable after $\oint\log(2+|V|)|dz|$. So Fubini applies.

The $h$-sum of $\omega_{h,k}e(-\frac h{24k})e(-\frac{\hat nh}k)e(\frac{h\nu^2}{24k})$ is $A_k(m_\nu)$ with $m_\nu=\hat n+\frac{1-\nu^2}{24}$. Hence the full-circle integrals of the principal parts add up to $\sum_{k\le N}\mathfrak A_k[\psi](\hat n)$, the partial sum of Theorem 1.

### 7.3 Non-principal parts integrate to zero on the full circle

For each fixed real $y$, $\phi_E(y)$ and $\phi_\ell(y)$ are $e^{2\pi c/(kz)}$ with $c\le0$, or $1$. Closing $\operatorname{Re}w=k$ to the right gives
$$\oint_{K_k}e^{2\pi c/(kz)}e^{2\pi\hat nz/k}dz=0 .$$
Write each PV as $\sum_m\int_0^{1/2}(\phi(m+u)-\phi(m-u))\kappa\,du$; the double integral is $\ll\oint\log(2+|V|)$, so Fubini applies. Thus the full-circle integral of every non-principal part vanishes, and

> **long arc $=$ full circle $-$ short arc.**

This is Rademacher's weight-0 device. Therefore
$$\alpha(n)=\sum_{k\le N}\mathfrak A_k[\psi](\hat n)+R_N,$$
where $R_N$ is minus the sum, over $(h,k)$, of the short-arc integrals of $P$, $E^{(0)}$ and $E^{(\ell)}$.

### 7.4 Error estimate

**Converting to Kloosterman sums.** Convert each $\nu$-sum to the cot form (4.1). The $h$-dependence then sits entirely in the coefficients $\omega\,e(\cdot)\,e(\ell h'/k)\,G_{h,k}(\lambda)$, whose $h$-sum is $K_k(\lambda,\ell)$. The integrals $Q^{(\ell)}_\lambda(z)$ depend only on $(k,\lambda,\ell,z)$.

**Incomplete sums.** The short arc of $(h,k)$ consists of:
- a part common to all $h$, namely $|z|\le(k^2+N^2)^{-1/2}$;
- segments $S_j$, given by $(k^2+(j+1)^2)^{-1/2}<|z|\le(k^2+j^2)^{-1/2}$, which belong to it exactly when $k_1\le j$ (or $k_2\le j$ on the lower half).

These are conditions $\mp h'\bmod k\in I_j$ with $I_j$ an interval of residues. So the $h$-sums are the complete and incomplete sums of Lemma 4.

**Integrand bounds.** By Lemma 5,
$$\sum_\lambda|Q_\lambda^{(\ell)}(z)|\le C\,k\,e^{-2\pi\ell}\log\big(2+k+\tfrac1{|z|}\big),$$
and $\int_{\text{short}}\log(N/|z|)\,|dz|\ll(\log N)/N$. Also $|e^{2\pi\hat nz/k}|\le e^{2\pi\hat n}$.

**Assembling.** Collect the factors $\frac1k\cdot\frac1{\sqrt{12k}}\cdot\frac1{24k}$ (from $d\tau$, Lemma 2 and (4.1)) and $\sum_\ell p(\ell)e^{-2\pi\ell}<\infty$. This gives
$$|R_N|\ll_{n}\sum_{k\le N}\frac{1}{k^{5/2}}\cdot k_0k\,\tau(k)\log k\cdot k\cdot\frac{\log N}{N}\ll\frac{\log N}{N}\sum_{k\le N}k_0\tau(k)\log k\;k^{-1/2}\ll N^{-1/2+\varepsilon}\to0 .$$
The last step uses $\sum_{k\le N}k_0k^{-1/2+\varepsilon}\ll N^{1/2+\varepsilon}\#\{k_0\le N\}\ll N^{1/2+2\varepsilon}$.

### 7.5 Absolute convergence

By (4.1) and Lemma 4 with $\ell=0$,
$$|\mathfrak A_k|\le\frac{2\pi}{k\sqrt{12k}}\cdot\frac{1}{24k}\sum_\lambda|K_k(\lambda,0)|\,\Big|\int_{-1}^1\cot\tfrac{\pi(y-\lambda)}{12k}\,B_k(y)\,dy\Big|,$$
where $B_k(y)$ is the Bessel factor $\sqrt{(1-y^2)/24\hat n}\,I_1(\cdot)$ of Theorem 1. Since $B_k(y)\ll(1-y^2)e^{X/k}/k$, with $X=\pi\sqrt{2\hat n/3}$, and $\sum_\lambda\int|\cot|(1-y^2)\ll k\log k$, this gives
$$\mathfrak A_k\ll\sqrt{\hat n}\,k_0\tau(k)\log k\;k^{-3/2}e^{X/k},$$
which is summable. $\square$

---

## 8. Proof of Theorem 2 and Corollary 3

**Theorem 2.** It is Proposition 1 plus Theorem 1 applied to $\psi^{(a)}$, which satisfies the hypothesis: $\nu^2\equiv a^2\pmod{24}$ on its support. Add Rademacher's series for the finitely many $p(n+j(a-3j)/2)$, whose arguments are $\ge n\ge1$. Finitely many absolutely convergent series may be added termwise.

**Corollary 3.**
- *The terms $k\ge2$.* By §7.5, $\sum_{k\ge2}|T_k|\ll n^Ce^{X/2}$.
- *Sonine's integral.* For the $k=1$ term, Sonine's first finite integral in $I$-Bessel form (Watson §12.11) gives
$$\int_{-1}^1y^{2j}\sqrt{1-y^2}\,I_1(X\sqrt{1-y^2})\,dy=2^{j+\frac12}\Gamma(j+\tfrac12)X^{-j-\frac12}I_{j+\frac32}(X).$$
This was checked numerically (`asymptotics.py`).
- *Kernel expansion.* Expand the $k=1$ kernel $K_b(y)=\kappa_0+\kappa_1y^2+O(y^4)$, with $(\kappa_0,\kappa_1)=(1,\frac{5\pi^2}{72})$ for $b=1$ and $(\frac12,\frac{\pi^2}{16})$ for $b=3$. Then
$$T_1[\alpha_\psi](\hat n)=R(24\hat n)\big[\kappa_0+\kappa_1X^{-1}+O(X^{-2})\big],\qquad R(D)=2\pi D^{-3/4}I_{3/2}(\pi\sqrt D/6),$$
where $R$ is exactly the shape of Rademacher's $k=1$ term.
- *First-order expansion.* With $\varepsilon=1/\sqrt{24n}$ and $R(D+\Delta)=R(D)\big(1+\frac{\pi\Delta}{12}\varepsilon+O(\varepsilon^2)\big)$, each piece of $T_1(m,n)$ is $R(24n)(c_0+c_1\varepsilon+\dots)$. In `asymptotics.py`, exact rational arithmetic (coefficients of $\pi$) shows, for all $0\le m\le200$:
  - $\sum c_0=0$: the size-$p(n)$ terms cancel;
  - $\sum c_1=\pi/2$ after dividing by $p(n)/R(24n)=1-\frac\pi{12}\varepsilon+\dots$.

  Hence $N(m,n)=\frac\pi2\varepsilon\,p(n)(1+O(\varepsilon))=\frac\beta4p(n)(1+O(n^{-1/2}))$.

The conceptual reason is that the partial theta function satisfies $P_a(e^{-t})=\frac12-\frac a8t+O(t^2)$ (Abel sums). So the numerator is $\frac t4+O(t^2)$ near $q=1$, and the saddle point $t=\beta$ gives $\frac\beta4p(n)$. For $m=0$ the bookkeeping is $\frac{5\pi}{24}+\frac{5\pi}{24}+\frac{2\pi}{24}=\frac\pi2$. $\square$

---

## 9. Numerical verification

### 9.1 Convergence of Theorem 2

The table entries are $S_K-N(m,n)$, with $S_K=\sum_{k\le K}T_k(m,n)$. Precision:
- terms with $k\le12$: mpmath at 60 digits, with 192-node Gauss–Legendre quadrature;
- terms with $k>12$: double precision, with 48 nodes.

The run takes 5 s per $(m,n)$ at $K=300$ on 10 cores (`verify.py`, `verify_results.json`, `verify_output.md`).

**m = 0**

| n | N(0,n) | K=1 | K=3 | K=10 | K=50 | K=100 | K=300 |
|---|---|---|---|---|---|---|---|
| 1 | 1 | -0.684 | -0.289 | -0.125 | -0.0264 | -0.013 | -0.00461 |
| 10 | 4 | 0.504 | 0.309 | 0.0737 | 2.35e-5 | 0.000955 | 0.000326 |
| 50 | 9502 | 19.6 | 0.288 | -0.0796 | 0.00972 | -0.00117 | 0.000386 |
| 100 | 6228740 | 359 | -0.177 | -0.0488 | -0.0117 | -0.00411 | -0.00361 |
| 200 | 91291981506 | 3.82e4 | -3.79 | -0.0103 | -0.00299 | 0.000858 | 0.000746 |
| 400 | 108862127654283688 | 3.49e7 | -97.5 | -0.0974 | -0.0101 | -0.00459 | -0.00266 |
| 600 | 6041035204265916675768 | 7.44e9 | -1.33e3 | 0.112 | -0.00925 | -0.00295 | 0.00112 |

**m = 1**

| n | N(1,n) | K=1 | K=3 | K=10 | K=50 | K=100 | K=300 |
|---|---|---|---|---|---|---|---|
| 1 | 0 | 0.278 | -0.0501 | 0.00542 | 0.00131 | -2e-6 | 0.000175 |
| 10 | 5 | -0.675 | -0.221 | -0.0844 | -0.0248 | -0.0133 | -0.00438 |
| 100 | 6203548 | -390 | -0.432 | -0.052 | -0.0206 | -0.0139 | -0.00754 |
| 300 | 172923386001654 | -1.55e6 | 5.92 | 0.104 | 0.0338 | 0.0135 | 0.00327 |
| 600 | 6036870271742036214929 | -7.63e9 | 481 | -0.152 | 0.00465 | 0.000329 | -0.00108 |

**m = 2**

| n | N(2,n) | K=1 | K=3 | K=10 | K=50 | K=100 | K=300 |
|---|---|---|---|---|---|---|---|
| 1 | 0 | 0.181 | 0.235 | 0.0524 | 0.012 | 0.00631 | 0.00213 |
| 10 | 3 | 0.832 | 0.123 | 0.0932 | 0.0264 | 0.0134 | 0.00414 |
| 100 | 6125805 | 379 | 0.65 | 0.0874 | 0.0338 | 0.0213 | 0.00893 |
| 300 | 172208157364752 | 1.49e6 | 5.32 | -0.177 | -0.0451 | -0.0266 | -0.00989 |
| 600 | 6024398308945223059176 | 7.43e9 | 280 | 0.0119 | -0.000193 | -0.000528 | -0.00119 |

**m = 5**

| n | N(5,n) | K=1 | K=3 | K=10 | K=50 | K=100 | K=300 |
|---|---|---|---|---|---|---|---|
| 1 | 0 | -0.0554 | -0.265 | -0.122 | -0.0242 | -0.0132 | -0.00424 |
| 10 | 2 | -0.265 | 0.00814 | 0.0219 | 0.000224 | -3.5e-5 | -1e-4 |
| 100 | 5621377 | -369 | 1.06 | -0.0445 | -0.00293 | 0.00264 | -0.000335 |
| 300 | 167309564732496 | -1.53e6 | 23.1 | -0.0162 | 0.0156 | 0.000944 | 0.000899 |
| 600 | 5938044400983172460584 | -7.57e9 | 911 | -0.0789 | 0.0101 | 0.000951 | -0.000331 |

The full table, with 12 values of $n$ and cutoffs $K\in\{1,2,3,5,10,20,50,100,200,300\}$, is in `verify_output.md`.

**What the tables show.**
- For every $(m,n)$ tested, $|S_{300}-N|<0.01$.
- The tail behaves roughly like $C/K$ with $C$ of order 1, nearly independently of $n$. This is faster than the proven $K^{-1/2+\varepsilon}$, because the Kloosterman sums cancel further on average.
- The few terms $k\lesssim\sqrt n/3$ carry all the size.
- The individual series $\alpha_1,\alpha_3$ converge to the right integers as well, e.g. $\alpha_1(60)=1007460$ and $\alpha_3(60)=544510$.

### 9.2 Leading asymptotics against Dousse–Mertens

Here $T_1/N-1$ is the relative error of the $k=1$ term, and "DM main term" is $\frac\beta4\operatorname{sech}^2(\frac{\beta m}2)p(n)$ (`asymptotics.py`, `asymptotics_output.md`).

| m | n | $T_1/N-1$ | $N/\text{DM main term}$ | $N/[\frac\beta4p(n)]$ |
|---|---|---|---|---|
| 0 | 100 | 5.8e-5 | 1.01937 | 1.01937 |
| 0 | 1000 | 1.7e-16 | 1.00588 | 1.00588 |
| 0 | 5000 | 1.3e-37 | 1.00260 | 1.00260 |
| 1 | 1000 | -1.7e-16 | 1.00588 | 1.00546 |
| 2 | 1000 | 1.7e-16 | 1.00587 | 1.00422 |
| 5 | 1000 | -1.7e-16 | 1.00583 | 0.99556 |
| 5 | 5000 | -8.7e-37 | 1.00260 | 1.00054 |

- The $k=1$ term alone is accurate to about $e^{-X/2}$, as Corollary 3 predicts.
- $N/\text{DM}\to1$ like $1+0.18\,n^{-1/2}$, consistent with the $O(\beta)$ relative error.
- The exact symbolic check, zeroth-order cancellation and first-order coefficient $\pi/2$ for $m\le200$, passes.

### 9.3 Transformation law and Kloosterman bound

- Lemma 2 agrees with the $q$-series to $10^{-20}$ in all 14 test cases (§4).
- Lemma 4: $\max|K_k|/k\le18$ for all 138 tested $(\psi,n,k)$ (§5).

### 9.4 Cesana's excluded case $N=6$ (all $j=1,\dots,5$)

Entries are $S_K-a_j(n)$ (`cesana_N6_check.py`, `cesana_N6_output.md`).

| j | n | $a_j(n)$ | K=10 | K=50 | K=200 |
|---|---|---|---|---|---|
| 1 | 100 | 162775101 | -0.0708 | -0.0294 | -0.0115 |
| 2 | 100 | 134340774 | -0.0244 | -0.0149 | -0.00394 |
| 3 | 100 | 104602564 | -0.0759 | -0.0264 | -0.0124 |
| 4 | 100 | 72845867 | 0.0658 | 0.0239 | 0.00353 |
| 5 | 100 | 38279662 | 0.00297 | -0.000758 | -0.00589 |

The output file also has $n=1,10$.

---

## 10. Gaps, caveats and remarks

**Routine steps that are stated rather than written out in full.** None of them is expected to hide a difficulty. Together with the numerics in §9.3 they support every step.
1. Poisson summation with a jump off the lattice, and the Dawson/Hilbert-transform evaluation of $\hat f$, extended to complex $t$ by analytic continuation.
2. The regrouping of the conditionally convergent $\mu$-sum into residue classes.
3. The Fubini interchanges in §7.2–7.3, where the PV is written in symmetrised form.
4. Lemma 5 has an unspecified absolute constant.
5. Rademacher's explicit $\omega_{h,k}$ formulas and the standard Ford-circle geometry are cited rather than re-derived.

**Strength and scope of the results.**
- *Lemma 4 is lossy on the $\{2,3\}$-part.* It bounds the $k_0$-part trivially, giving $k_0k^{1+\varepsilon}$. That suffices, because $\sum_{k\le N}k_0k^{-1/2+\varepsilon}\ll N^{1/2+2\varepsilon}$. The numerics say the truth is $\ll k^{1+\varepsilon}$.
- *No uniformity in $m$.* The number of $p$-terms and the shifts $\hat n_a=n+\frac{a^2-1}{24}$ grow with $m$. The error bounds are for fixed $m$ and are not effective.
- *The $p$-terms.* For $m\ge3$ (and $m=0$) the formula still contains Rademacher series for about $2m/3$ shifted values $p(n+s)$, with $s\ge0$. They come from the finitely many terms $0<6k+a\le a$ that separate the partial theta function $\sum_{k\ge1}$ from the false theta function $\frac12\sum\operatorname{sgn}(6k+a)$. This decomposition cannot avoid them. For $m=1,2$ the formula is purely false-theta.
- *Corollary 3 for general $m$.* The general-$m$ statement relies on the finite symbolic identity, checked for $m\le200$, or equivalently on the Abel-sum argument. A closed-form proof of $\sum c_1=\pi/2$ for all $m$ was not written.

**Relation to Cesana.** Cesana's Theorem 1.1 needs $\sqrt{N/6}\notin\mathbb Z$, so that no pole of the Mordell integral lies on the boundary $|y|=\sqrt{N/6}$ of the principal interval. Rank needs $N=6$.

The two devices that remove that hypothesis are:
- the sine-kernel form of the transformation (Lemma 3), whose main-term Kloosterman sums are Rademacher's $A_k$;
- subtracting $1$ from the principal exponential, which makes the boundary poles harmless.

The same argument appears to give Cesana's theorem for every $N$, with a simpler formula. I have not checked this beyond $N=6$.

**Crank: not an open target.** The same decomposition holds for the crank, checked for $2\le n\le25$ in `crank_decomposition.py`:
$$M(m,n)=(-1)^m\big[\gamma(n+\tbinom m2)+\gamma(n+\tbinom{m+1}2)\big]+(\text{finitely many }p(n+s)),\qquad \Phi/\eta=\sum\gamma(n)q^{n+1/12},$$
where $\Phi=\sum_{n\ge1}\chi_{-4}(n)q^{n^2/8}=F_{1,2}$. The full-theta part vanishes identically here. Since $N=2$ satisfies $\sqrt{N/6}\notin\mathbb Z$, an exact formula for $M(m,n)$ at fixed $m$ looks like an immediate corollary of Cesana's Theorem 1.1. For the larger programme, the crank is therefore not an open target, while the rank needed the new $N=6$ case.

**Assessment for the larger programme.**
- Weight-0 mixed false forms whose numerators are unary false thetas of level 12 or 24 are tractable.
- The Poisson-summation route is more direct than the completion route.
- Lemma 4's method should work for any such numerator. In the main term the Kloosterman sums are those of $\eta^{-1}$; the general sums are reduced to classical Kloosterman sums through a CRT factorisation.
- The real work per new target is the bookkeeping of boundary or degenerate poles and a Weil-type bound. The bound is easy whenever the multiplier is $\omega_{h,k}$ times a theta Gauss sum, because the Jacobi symbols cancel.

---

## 11. Files (all in `scripts/circle/rank_exact/`)

| file | content |
|---|---|
| `rank_data.py` | exact $p(n)$ and $N(m,n)$; check of Proposition 1 against brute force |
| `decomposition.py` | $\psi_1$, $\psi_3$, $\alpha_b(n)$; check of the decomposition (§3) |
| `transform.py` | Lemma 2 (cot form and sine form) against the $q$-series |
| `exact_formula.py` | Theorems 1–2 (terms $\mathfrak A_k$, $\mathfrak P_k$, $T_k(m,n)$), Selberg's formula for $A_k$, Gauss–Legendre quadrature |
| `verify.py` | §9.1 run (10 processes); output in `verify_results.json` and `verify_output.md` |
| `asymptotics.py` | Corollary 3: exact first-order check for $m\le200$, kernel Taylor coefficients, Sonine identity, comparison with Dousse–Mertens |
| `kloosterman_check.py` | Lemma 4 numerics (`kloosterman_output.md`) |
| `cesana_N6_check.py` | Theorem 1 for Cesana's $\mathcal A_{j,6}$, $j=1..5$ |
| `crank_decomposition.py` | crank analogue (§10) |

Run with `.venv/bin/python <script>` from this directory. Only mpmath and cue_series are needed; numpy is not installed.
