"""Check: Bringmann's closed form (Sun's notation (1.11)-(1.15)) with the corrected signs
   B: (-1)^{lc+1}        ->  (-1)^{lc+1+(u+1)c/u}
   D: (-1)^{al+[a_(u) l]} ->  (-1)^{floor(al/u)}
reproduces the k-terms of rc.kterm for every u (odd and even)."""
import sys, math
sys.path.insert(0, '.')
from bringmann_sun import sun_kterm
from rc import kterm

n = int(sys.argv[1]) if len(sys.argv) > 1 else 29
UMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 30
KMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 150
bad = 0
count = 0
for u in range(2, UMAX + 1):
    for l in range(1, u):
        if math.gcd(l, u) != 1:
            continue
        for k in range(1, KMAX + 1):
            a, b = kterm(l, u, n, k)
            s = sun_kterm(l, u, n, k)
            if k % u == 0:
                g = u // math.gcd(u, k)
                old = (-1) ** ((l * k + 1) % 2)
                new = (-1) ** ((l * k + 1 + (u + 1) * (k // u)) % 2)
            else:
                ku = k // math.gcd(k, u); uk = u // math.gcd(k, u)
                old = (-1) ** ((k * l + (ku * l) % uk) % 2)
                new = (-1) ** (((k * l) // u) % 2)
            s_corr = s * new * old
            count += 1
            if abs(a - s_corr.real) > 1e-8 * max(1, abs(a)) or abs(b) > 1e-8 * max(1, abs(a)):
                bad += 1
                if bad < 10:
                    print('mismatch', l, u, k, a, s_corr)
print(f'n={n}: checked {count} (l,u,k) triples, u<={UMAX}, k<={KMAX}; mismatches: {bad}')
