# Numerical checks: KMR Conj 40/41 and Zhou's Cor 2.2 (Merca Exp. Math. Conj 4.1/4.2).
N = 400
def series_prod(factors, N):
    # prod over (exponent, power) of (1-q^e)^power, power may be negative
    c = [0]*(N+1); c[0] = 1
    for e, p in factors:
        for _ in range(abs(p)):
            if p > 0:
                for i in range(N, e-1, -1): c[i] -= c[i-e]
            else:
                for i in range(e, N+1): c[i] += c[i-e]
    return c
def mul(a, b):
    c = [0]*(N+1)
    for i, x in enumerate(a):
        if x:
            for j in range(N+1-i): c[i+j] += x*b[j]
    return c
def trunc_pent(k):
    t = [0]*(N+1)
    for n in range(-(k-1), k+1):
        e = n*(3*n-1)//2
        if e <= N: t[e] += (-1)**n
    return t
P = series_prod([(n, -1) for n in range(1, N+1)], N)  # 1/(q;q)
def theta_prod(res, mod):
    return series_prod([(n, 1) for n in range(1, N+1) if n % mod in res], N)
def thing(k, prodseries):
    s = mul(P, trunc_pent(k)); s[0] -= 1
    s = [(-1)**(k-1)*x for x in s]
    return mul(s, prodseries)
g = lambda k: k*(3*k+1)//2
# Conj 40: product (q,q^6,q^7;q^7)
pr7 = theta_prod({0,1,6}, 7)
for k in range(1, 6):
    c = thing(k, pr7)
    zeros = [n for n in range(g(k), N+1) if c[n] == 0]
    neg = [n for n in range(N+1) if c[n] < 0]
    below = all(c[n] == 0 for n in range(g(k)))
    print(f"Conj40 k={k}: zero below g_k: {below}; zeros at n>=g_k: {zeros[:10]}; negatives: {neg[:10]}")
# Conj 41: A(n) generating function 1/((q,q^4;q^5)(q^2,q^3,q^4,q^5;q^7)); series = Conj40 series / (q,q^4;q^5)
inv145 = series_prod([(n, -1) for n in range(1, N+1) if n % 5 in (1, 4)], N)
for k in range(1, 6):
    c = mul(thing(k, pr7), inv145)
    neg = [n for n in range(N+1) if c[n] < 0]
    zeros = [n for n in range(g(k), N+1) if c[n] == 0]
    print(f"Conj41 k={k}: negatives {neg[:10]}; zeros at n>=g_k {zeros[:10]}")
# Merca Exp. Math. Conj 4.1/4.2 per Zhou Cor 2.2
for res, name in (({0,2,3}, '(q2,q3,q5;q5)'), ({0,1,4}, '(q,q4,q5;q5)')):
    pr = theta_prod(res, 5)
    for k in range(1, 5):
        c = thing(k, pr)
        neg = [(n, c[n]) for n in range(N+1) if c[n] < 0]
        print(f"{name} k={k}: negatives {neg[:10]}")
