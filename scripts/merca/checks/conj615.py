# Merca Exp. Math. Conjecture 6.15 as quoted by Ballantine-Feigon (arXiv 2401.04019, Sec. 7):
# T_pm(q,k,S,R) = 1/(q^S,q^{R-S};q^R)_inf * sum_{n>=k} q^{n(3n -/+ 1)R/2 +/- 3nS} (1 - q^{S +/- nR}).
# Claims: T_+ >= 0, -T_- >= 0 (proved by B-F), and T_- + T_+ >= 0 (part iii).
import sys
N = int(sys.argv[1]) if len(sys.argv) > 1 else 600
def inv_prod(res, mod):
    c = [0]*(N+1); c[0] = 1
    for n in range(1, N+1):
        if n % mod in res:
            for i in range(n, N+1): c[i] += c[i-n]
    return c
def mul(a, b):
    c = [0]*(N+1)
    for i, x in enumerate(a):
        if x:
            for j in range(N+1-i): c[i+j] += x*b[j]
    return c
def num(k, S, R, sgn):
    t = {}
    n = k
    while True:
        e = n*(3*n - sgn)*R//2 + sgn*3*n*S
        if e > N and n > k + 5 and e > N + 10*R*n: break
        if n > 200: break
        e2 = e + S + sgn*n*R
        for ee, c in ((e, 1), (e2, -1)):
            if 0 <= ee <= N: t[ee] = t.get(ee, 0) + c
            elif ee < 0: t.setdefault('neg', []).append(ee)
        n += 1
    v = [0]*(N+1)
    for ee, c in t.items():
        if ee != 'neg': v[ee] = c
    return v, t.get('neg')
bad = []
for R in range(2, 9):
    for S in range(1, R):
        d = inv_prod({S % R, (R-S) % R}, R)
        for k in range(1, 6):
            tp, n1 = num(k, S, R, +1); tm, n2 = num(k, S, R, -1)
            if n1 or n2: bad.append(('negative exponent', R, S, k)); continue
            Tp, Tm = mul(tp, d), mul(tm, d)
            s = [a+b for a, b in zip(Tp, Tm)]
            for name, ser in (('T+', Tp), ('-T-', [-x for x in Tm]), ('-(T- + T+)', [-x for x in s])):
                neg = [n for n in range(N+1) if ser[n] < 0]
                if neg: bad.append((name, R, S, k, neg[:6]))
print(bad if bad else "all OK")
