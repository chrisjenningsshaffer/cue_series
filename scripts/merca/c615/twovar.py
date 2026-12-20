"""Two-variable form of 6.15(iii).  With x = q^S, u = q^{R-S} (so Q = q^R = xu):
G_k(x,u) := -(T_- + T_+) is checked to lie in m_k * Z_{>=0}[[x,u]], m_k = x^{a_k+1-3k} u^{a_k},
a_k = k(3k-1)/2, and its zero set Z_k (exponents relative to m_k) is compared with
  k >= 2 : Z_k = {(a,b) : a >= 6k-1+2b}
  k = 1  : explicit list (printed).
Also checks the symmetric-unimodal shape in the (x, Q) variables.
Output: twovar.out
"""
import sys
import time
from biv import Box, G_direct, SH

D = int(sys.argv[1]) if len(sys.argv) > 1 else 150
KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 8
t0 = time.time()
box = Box(D)
lines = [f"# D={D} (box: x-exp <= D, u-exp <= D), k <= {KMAX}"]
for k in range(1, KMAX + 1):
    c = G_direct(box, k)
    neg = box.negatives(c)
    ak = k * (3 * k - 1) // 2
    mx, mu = ak + 1 - 3 * k, ak
    # support check: nothing below m_k componentwise
    below = [(i - SH, j) for i in range(box.n) for j in range(D + 1)
             if c[i][j] != 0 and (i - SH < mx or j < mu)]
    lead = c[mx + SH][mu]
    # zero set relative to m_k, inside the triangle a+b <= D - max(mx,mu) (fully inside box)
    lim = D - max(mx, mu, 0) - 1
    Z = {(a, b) for a in range(lim + 1) for b in range(lim + 1 - a)
         if c[a + mx + SH][b + mu] == 0}
    line = (f"k={k}: negatives={len(neg)} below_m_k={len(below)} coeff(m_k)={lead} "
            f"m_k=x^{mx} u^{mu} |Z|={len(Z)} (a+b<={lim})")
    if k >= 2:
        pred = {(a, b) for a in range(lim + 1) for b in range(lim + 1 - a) if a >= 6 * k - 1 + 2 * b}
        line += f"  Z == {{a>=6k-1+2b}}: {Z == pred}"
        edge = all(c[0 + mx + SH][b + mu] == 1 for b in range(lim + 1)) and \
            all(c[6 * k - 2 + 2 * b + mx + SH][b + mu] == 1
                for b in range(lim + 1) if 6 * k - 2 + 2 * b + b <= lim)
        line += f"  coeff=1 on edges a=0 and a=6k-2+2b: {edge}"
        lines.append(line)
    else:
        lines.append(line)
        for b in range(0, 12):
            row = [a for a in range(lim + 1 - b) if (a, b) in Z]
            # compress: list initial isolated zeros and the start of the final run
            run_start = None
            for a in range(lim - b, -1, -1):
                if (a, b) in Z:
                    run_start = a
                else:
                    break
            iso = [a for a in row if run_start is None or a < run_start]
            lines.append(f"   k=1, b={b}: isolated zeros a in {iso}, all a >= {run_start} (to a+b<={lim})")
        # general rule for b >= 4: zero iff a = 0 or a >= 2b+4
        ok = all(((a, b) in Z) == (a == 0 or a >= 2 * b + 4)
                 for b in range(4, lim + 1) for a in range(lim + 1 - b))
        lines.append(f"   k=1, b>=4: Z = {{a=0}} u {{a>=2b+4}}: {ok}")

# identity G_k = H_k / (Qx, Q/x; Q)_inf, checked in the (x,u) box against the definition
def H_over(k):
    h = box.zero()
    n = k
    while n * (3 * n - 1) // 2 <= D:
        a, b = n * (3 * n - 1) // 2, n * (3 * n + 1) // 2
        for s_ in range(-(3 * n - 1), 3 * n):
            box.add_mono(h, a + s_, a, 1)       # Q^a x^s = x^{a+s} u^a
        if b <= D:
            for s_ in range(-3 * n, 3 * n + 1):
                box.add_mono(h, b + s_, b, -1)
        n += 1
    for m_ in range(1, D + 2):
        box.divide(h, m_ + 1, m_)   # Q^m x
        box.divide(h, m_ - 1, m_)   # Q^m / x
    return h
hk_ok = all(box.equal(G_direct(box, k), H_over(k)) for k in range(1, KMAX + 1))
lines.append(f"G_k == H_k/(Qx,Q/x;Q) for k=1..{KMAX} in the box: {hk_ok}")
# symmetric quintuple identity: (Q;Q)(Qx,Q/x;Q)(Qx^2,Q/x^2;Q^2) = sum_{n>=0} Q^{b_n}[3n] - sum_{n>=1} Q^{a_n}[3n-1]
lhs_ = box.zero(); box.add_mono(lhs_, 0, 0, 1)
def mul1m(c, ex, eu):   # c <- c*(1 - x^ex u^eu), eu >= 1, ex >= 0 (rows updated top-down)
    for i in range(box.n - 1, -1, -1):
        if not (0 <= i - ex < box.n):
            continue
        for j in range(D, eu - 1, -1):
            c[i][j] -= c[i - ex][j - eu]
box.add_mono(lhs_, -1, 1, -1)      # factor (1 - Q/x^2) = (1 - x^{-1}u) first
for m_ in range(1, D + 1):
    mul1m(lhs_, m_, m_)            # Q^m
    mul1m(lhs_, m_ + 1, m_)        # Q^m x
    mul1m(lhs_, m_ - 1, m_)        # Q^m / x
for m_ in range(0, D + 1):
    e = 2 * m_ + 1
    mul1m(lhs_, e + 2, e)          # Q^e x^2
    if m_ >= 1:
        mul1m(lhs_, e - 2, e)      # Q^e / x^2
rhs_ = box.zero()
n = 0
while n * (3 * n - 1) // 2 <= D:
    a, b = n * (3 * n - 1) // 2, n * (3 * n + 1) // 2
    if b <= D:
        for s_ in range(-3 * n, 3 * n + 1):
            box.add_mono(rhs_, b + s_, b, 1)
    if n >= 1:
        for s_ in range(-(3 * n - 1), 3 * n):
            box.add_mono(rhs_, a + s_, a, -1)
    n += 1
lines.append(f"symmetric quintuple identity holds in the box: {box.equal(lhs_, rhs_)}")

# unimodality in (x, Q): G_k = H_k/(Qx, Q/x; Q), symmetric in x <-> 1/x
NP = min(D, 60)
T = NP + 3 * int((2 * NP / 3) ** 0.5) + 10
W = 2 * T + 1
for k in range(1, KMAX + 1):
    g = [[0] * W for _ in range(NP + 1)]
    n = k
    while n * (3 * n - 1) // 2 <= NP:
        a = n * (3 * n - 1) // 2
        b = n * (3 * n + 1) // 2
        for s in range(-(3 * n - 1), 3 * n):
            g[a][s + T] += 1
        if b <= NP:
            for s in range(-3 * n, 3 * n + 1):
                g[b][s + T] -= 1
        n += 1
    for m in range(1, NP + 1):
        for N in range(m, NP + 1):
            row, prev = g[N], g[N - m]
            for t in range(1, W):
                row[t] += prev[t - 1]
        for N in range(m, NP + 1):
            row, prev = g[N], g[N - m]
            for t in range(0, W - 1):
                row[t] += prev[t + 1]
    sym = all(g[N][T + t] == g[N][T - t] for N in range(NP + 1) for t in range(T + 1))
    uni = all(g[N][T + t] >= g[N][T + t + 1] >= 0 for N in range(NP + 1) for t in range(T))
    lines.append(f"(x,Q)-form k={k}: Q-degree<={NP}: symmetric x<->1/x: {sym}; "
                 f"coefficients of each Q^N nonincreasing in |t| and >=0: {uni}")
lines.append(f"# time {time.time()-t0:.1f}s")
open('twovar.out', 'w').write("\n".join(lines) + "\n")
print("\n".join(lines))
