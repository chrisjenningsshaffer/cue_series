"""GAPS.md §3.5, row "sum over +-c": numerical check of the conjugation symmetry of AA's Kloosterman sums and of the
realness of odd-vector combinations, for the Weil representation of L^- = (Z, <x,y> = 8c^2 xy), weight k = -1/2.

AA (4.1): S_{a,b}(m,n,C) = e^{-pi i sgn(C) k/2} sum_{d mod |C|, (d,C)=1} conj(rho_{ab}(g~)) e((m A + n d)/C),
with g = (A B; C d) and g~ its principal-branch lift. rho is built from Shintani's formula (AA p. 7) for C > 0;
for C < 0 the principal lift of -g' (C' > 0) is Z^{-1} g~', so rho(g~) = rho(Z)^{-1} rho(g~'), with rho(Z) = rho(S)^2
from AA (2.2).  Checks, for c = 3, 5:
  (a) S_{h,h'}(-C) = conj S_{h,h'}(C)   [AA (4.2) correctly read]   and   how far S(-C) is from S(C);
  (b) S_{-h,h'}(C) = -conj S_{h,h'}(C)   [from rho(Z) e_h = scalar * e_{-h}];
  (c) for the odd vector e_h - e_{-h}: S_{e_h - e_{-h}, e_h'}(C) = 2 Re S_{h,h'}(C) is real, and S(-C) = S(C);
  (d) the same for the actual vectors of (3.1): v = (T-eigencomponent of) conj(iota e_s), w = conj(w_0) = C^T e_{alpha_0},
      built from the shadow matrix C of Lemma 3.2 (shadow_embedding.py), which lie in the odd part.
Writes realness_check_output.md.
"""
import time, random, cmath, math
from math import gcd
import mpmath as mpm
from mpmath import mp, mpf, mpc
import rho_V


def shadow_exponents(s, c):
    """same as shadow_embedding.py: r mod 8c^2 -> exponent E, coefficient e(E/16c^2)."""
    f, x, y = s
    N8, N16 = 8 * c * c, 16 * c * c
    row = {}
    for r in range(N8):
        if f == 'E':
            if (r - 4 * x) % (4 * c) == 0:
                row[r] = (2 * r * (2 * y - c)) % N16
        else:
            if (r - 2 * x - c) % (2 * c) == 0:
                E = (8 * r * y) % N16
                if f == 'Op':
                    E = (E + r * r) % N16
                row[r] = E
    return row

mp.dps = 20
t0 = time.time()
out = ["# realness_check.py output\n"]
I = mpc(0, 1)


def e(x):
    return mpm.expjpi(2 * x)


def weil_entry_pos(c, a, C, d, al, be):
    """rho_{al,be}(g~) for L^- = (Z, 8c^2 xy), g = (a b; C d), C > 0 (Shintani, AA p. 7). al, be in Z/8c^2."""
    D = 8 * c * c
    x = mpf(al) / D; y = mpf(be) / D
    q = lambda t: 4 * c * c * t * t
    s = mpc(0)
    for r in range(C):
        u = x + r
        s += e((a * q(u) - 8 * c * c * y * u + d * q(y)) / C)
    # b^+ = 1, b^- = 0: i^{(b^- - b^+)/2} = i^{-1/2}
    return mpm.expjpi(-mpf(1) / 4) / (sqrt_(C) * sqrt_(D)) * s


def sqrt_(x):
    return mpm.sqrt(mpf(x))


def rhoZ(c):
    """rho(Z) = rho(S)^2 from AA (2.2): rho(S) e_a = i^{-1/2}/sqrt(D) sum_b e(-<a,b>) e_b ; returns map h -> (h', scalar)."""
    D = 8 * c * c
    # rho(S)^2 e_a = i^{-1} (1/D) sum_b sum_g e(-<a,b>) e(-<b,g>) e_g = i^{-1} e_{-a}
    return lambda h: ((-h) % D, mpm.expjpi(-mpf(1) / 2))


def rho_full(c, a, b, C, d, al, be):
    """rho_{al,be}(g~) for any C != 0 (principal lift)."""
    if C > 0:
        return weil_entry_pos(c, a, C, d, al, be)
    # g = -g', g' = (-a -b; -C -d), principal lift of g is Z^{-1} g'~ ; rho(Z)^{-1} e_h = i e_{-h}
    D = 8 * c * c
    # rho(g~) = rho(Z)^{-1} rho(g'~) : entry (al,be) = sum_g rho(Z)^{-1}_{al,g} rho(g'~)_{g,be}; rho(Z)^{-1} e_g = i e_{-g}
    return I * weil_entry_pos(c, -a, -C, -d, (-al) % D, be)


def kloost(c, h, hp, m, n, C, k=-mpf(1) / 2):
    s = mpc(0)
    aC = abs(C)
    for d in range(aC):
        if gcd(d, aC) != 1: continue
        a = pow(d, -1, aC) if aC > 1 else 0
        b = (a * d - 1) // C
        assert a * d - b * C == 1
        s += mpm.conj(rho_full(c, a, b, C, d, h, hp)) * e((m * a + n * d) / mpf(C))
    sg = 1 if C > 0 else -1
    return mpm.expjpi(-sg * k / 2) * s


for c in (3, 5):
    D = 8 * c * c
    random.seed(c)
    worst_a = mpf(0); max_sym = mpf(0); worst_b = mpf(0); worst_c = mpf(0); worst_c2 = mpf(0)
    pairs = [(1, 4 * c), (c - 2, 0), (2 * c + 1, 4 * c * 3 % D), (5, 8 * c)]
    for (h, hp) in pairs:
        m = mpf(h * h) / (16 * c * c) + 1          # q(h) + 1 > 0
        n = mpf(hp * hp) / (16 * c * c) - 2        # q(h') - 2 < 0
        for C in range(1, 13):
            Sp = kloost(c, h, hp, m, n, C); Sm = kloost(c, h, hp, m, n, -C)
            worst_a = max(worst_a, abs(Sm - mpm.conj(Sp))); max_sym = max(max_sym, abs(Sm - Sp))
            Sneg = kloost(c, (-h) % D, hp, m, n, C)
            worst_b = max(worst_b, abs(Sneg + mpm.conj(Sp)))
            odd = Sp - Sneg; oddm = Sm - kloost(c, (-h) % D, hp, m, n, -C)
            worst_c = max(worst_c, abs(mpm.im(odd))); worst_c2 = max(worst_c2, abs(oddm - odd))
    out.append(f"## c = {c} (L^- = (Z, 8c^2xy), |L'/L| = {D}), pairs (h,h') = {pairs}, |C| <= 12\n")
    out.append(f"(a) max |S(-C) - conj S(C)| = {mpm.nstr(worst_a, 3)};   max |S(-C) - S(C)| = {mpm.nstr(max_sym, 3)}  (so S(-C) != S(C) for basis pairs)")
    out.append(f"(b) max |S_(-h,h')(C) + conj S_(h,h')(C)| = {mpm.nstr(worst_b, 3)}")
    out.append(f"(c) odd vector e_h - e_(-h): max |Im S| = {mpm.nstr(worst_c, 3)};  max |S(-C) - S(C)| = {mpm.nstr(worst_c2, 3)}\n")

# (d) the actual vectors of (3.1), c = 3
c = 3; D = 8 * c * c; N16 = 16 * c * c
S = rho_V.slots(c)
cols = list(range(D))
# shadow matrix C (slots x Z/8c^2), odd in columns: C[s][h] = eps_s(h) - eps_s(-h)
Cm = []
for s in S:
    row = shadow_exponents(s, c)
    r = []
    for h in cols:
        v = mpc(0)
        if h in row: v += e(mpf(row[h]) / N16)
        if (-h) % D in row: v -= e(mpf(row[(-h) % D]) / N16)
        r.append(v)
    Cm.append(r)
Cb = mpm.matrix([[mpm.conj(x) for x in r] for r in Cm])           # C-bar
iota = Cb.H * mpm.inverse(Cb * Cb.H)                              # C-bar^* (C-bar C-bar^*)^{-1}
a0 = S.index(('E',) + rho_V.canon(0, 1, c))
w0 = [Cm[a0][h] for h in cols]                                    # w_0 = C-bar^* e_{alpha_0}, i.e. conj of row alpha_0 of C-bar
# conj(w0) for L^-:
w0b = [mpm.conj(x) for x in w0]
worst_odd = mpf(0); worst_re = mpf(0); worst_sym = mpf(0); cnt = 0
for si, s in enumerate(S):
    if s[0] == 'E': continue
    v = [iota[h, si] for h in cols]
    worst_odd = max(worst_odd, max(abs(v[h] + v[(-h) % D]) for h in cols))
    vb = [mpm.conj(x) for x in v]
    # T-eigencomponents of vb: rho_{L^-}(T) e_h = e(h^2/16c^2) e_h
    classes = {}
    for h in cols:
        if abs(vb[h]) > 1e-12:
            classes.setdefault((h * h) % N16, []).append(h)
    for cl, hs in list(classes.items())[:2]:
        m = mpf(cl) / N16 + 1       # positive first index in this class
        n = -mpf(1)                 # second index: -n with n = 1 (w0 lives on h' = 0 mod 4c, q(h') integer)
        for C in range(1, 8):
            val_p = mpc(0); val_m = mpc(0); comb_re = mpc(0)
            for h in hs:
                for hp in cols:
                    if abs(w0b[hp]) < 1e-12: continue
                    coeff = vb[h] * mpm.conj(w0b[hp])
                    sp = kloost(c, h, hp, m, n, C); sm = kloost(c, h, hp, m, n, -C)
                    val_p += coeff * sp; val_m += coeff * sm
            worst_sym = max(worst_sym, abs(val_m - val_p)); cnt += 1
out.append("## (d) actual vectors of (3.1), c = 3\n")
out.append(f"iota(e_s) for the {sum(1 for s in S if s[0] != 'E')} O/O' slots is odd: max |v_h + v_(-h)| = {mpm.nstr(worst_odd, 3)}")
out.append(f"S_(v,w)(-C) = S_(v,w)(C) for v = T-eigencomponents of conj(iota e_s), w = conj(w_0): {cnt} cases, max difference {mpm.nstr(worst_sym, 3)}")
out.append(f"\nRun time: {time.time() - t0:.0f} s\n")
open("realness_check_output.md", "w").write("\n".join(out))
print("\n".join(out))
