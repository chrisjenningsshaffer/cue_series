# Does the Chen-Yao finite-denominator strengthening (as reported by Liu-Liao, arXiv 2411.04726,
# Cor. 2.3/2.4: Z={1,4,9,11,19} or {2,3,7,13,17}) also hold for KMR Conj 42 with S=3..6?
N = 1500
def inv_fin(Z):
    c = [0]*(N+1); c[0] = 1
    for z in Z:
        for i in range(z, N+1): c[i] += c[i-z]
    return c
def mul(a, b):
    c = [0]*(N+1)
    for i, x in enumerate(a):
        if x:
            for j in range(N+1-i): c[i+j] += x*b[j]
    return c
def tail(R, S, k):
    t = [0]*(N+1); j = k
    while R*j*(j+1)//2 - j*S <= N:
        s = (-1)**(j+k); e1 = R*j*(j+1)//2 - j*S; e2 = R*j*(j+1)//2 + (j+1)*S
        t[e1] += s
        if e2 <= N: t[e2] -= s
        j += 1
    return t
for Z in ([1,4,9,11,19], [2,3,7,13,17]):
    d = inv_fin(Z)
    for R in (5, 7):
        for S in range(1, R):
            bad = []
            for k in range(1, 9):
                c = mul(tail(R, S, k), d)
                neg = [n for n in range(N+1) if c[n] < 0]
                if neg: bad.append((k, neg[:5]))
            print(Z, f"R={R} S={S}:", "OK" if not bad else bad)
