# Numerical check of KMR Conjecture 42 (and R=5 analogue) for S=1..R-1, both RR denominators.
import sys
N = int(sys.argv[1]) if len(sys.argv) > 1 else 800
KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 6

def inv_prod(residues, mod, N):
    # 1/prod_{n = r mod m, n>=1} (1-q^n)
    c = [0]*(N+1); c[0] = 1
    for n in range(1, N+1):
        if n % mod in residues:
            for i in range(n, N+1):
                c[i] += c[i-n]
    return c

def tail(R, S, k, N):
    t = [0]*(N+1)
    j = k
    while True:
        e1 = R*j*(j+1)//2 - j*S
        if e1 > N: break
        s = (-1)**(j+k)   # include the (-1)^k
        t[e1] += s
        e2 = R*j*(j+1)//2 + (j+1)*S
        if e2 <= N: t[e2] -= s
        j += 1
    return t

def mul(a, b, N):
    c = [0]*(N+1)
    for i, x in enumerate(a):
        if x:
            for j in range(N+1-i):
                c[i+j] += x*b[j]
    return c

dens = {'(q,q4;q5)': inv_prod({1,4},5,N), '(q2,q3;q5)': inv_prod({2,3},5,N)}
for R in (7, 5):
    for S in range(1, R):
        for name, d in dens.items():
            bad = []
            for k in range(1, KMAX+1):
                c = mul(tail(R, S, k, N), d, N)
                neg = [n for n in range(N+1) if c[n] < 0]
                if neg: bad.append((k, neg[:8], len(neg)))
            print(f"R={R} S={S} den={name}: " + ("OK" if not bad else f"NEGATIVE {bad}"))
