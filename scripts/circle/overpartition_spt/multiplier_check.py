"""Check: for odd k and (h,k)=1,
   omega(h,k)^2/omega(2h,k) = conj(eps_k) * (h/k) * e( inv(16) inv(h) / k ),
eps_k = 1 (k = 1 mod 4), i (k = 3 mod 4), (h/k) Jacobi symbol, inverses mod k."""
import cmath, math
from kloosterman import omega, jacobi
worst = 0
for k in range(1, 200, 2):
    eps = 1 if k % 4 == 1 else 1j
    for h in range(k):
        if math.gcd(h, k) != 1: continue
        lhs = omega(h, k) ** 2 / omega(2 * h, k)
        if k == 1:
            rhs = 1
        else:
            rhs = eps.conjugate() * jacobi(h, k) * cmath.exp(2j * math.pi * pow(16, -1, k) * pow(h, -1, k) / k)
        worst = max(worst, abs(lhs - rhs))
print("max deviation over odd k < 200:", worst)
