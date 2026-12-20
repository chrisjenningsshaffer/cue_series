"""Numerical check of the integral evaluations in Andersen-Anderson, Lemma 5.5 (arXiv:2509.02777, pp. 27-28),
used in PROOF.md, Lemma 3.3.  For n < 0, k = +-1/2:
 (i)  I_n(y,s) := i^k int_R (x+i)^{-k} (x^2+1)^{k/2-s} e(-n x y) dx  =  pi (pi|n|y)^{s-1} W_{kappa,1/2-s}(4 pi |n| y) / Gamma(s-k/2)
      [GR 3.384.9]; the script determines which kappa in {k/2, -k/2} is correct;
 (ii) J(s) := int_0^inf y e^{2 pi n y} I_n(y,s) dy = Gamma(2s+1) / (4^{s+1} pi |n|^2 Gamma(s-k/2) Gamma(s+2+k/2))  [GR 7.621.11];
 (iii) Stirling: |Gamma(s-k/2) Gamma(s+2+k/2) / Gamma(2s+1)| ~ C |t|^{1/2}.
(x+i)^{-k}: principal branch (arg(x+i) in (0,pi)).
"""
import mpmath as mp
mp.mp.dps = 15
out = []
def In_num(k, n, s, y):
    f = lambda x: (x+1j)**(-k)*(x*x+1)**(k/2-s)*mp.expjpi(-2*n*x*y)
    return (1j)**k*mp.quadosc(f, [-mp.inf, mp.inf], omega=2*mp.pi*abs(n)*y)
def In_closed(k, n, s, y, kap):
    return mp.pi*(mp.pi*abs(n)*y)**(s-1)*mp.whitw(kap, mp.mpf(1)/2-s, 4*mp.pi*abs(n)*y)/mp.gamma(s-k/2)
cases = [(mp.mpf(1)/2, -mp.mpf('0.7'), mp.mpf('1.3')), (-mp.mpf(1)/2, -mp.mpf('1.25'), mp.mpf('1.6')),
         (mp.mpf(1)/2, -mp.mpf('0.4'), mp.mpc('1.2', '0.5'))]
for (k, n, s) in cases:
    for y in (mp.mpf('0.3'), mp.mpf('1.1')):
        a = In_num(k, n, s, y)
        e1 = abs(a - In_closed(k, n, s, y, k/2))/abs(a); e2 = abs(a - In_closed(k, n, s, y, -k/2))/abs(a)
        out.append('(i) k=%s n=%s s=%s y=%s: rel.err with kappa=+k/2: %s, kappa=-k/2: %s' % (k, n, s, y, mp.nstr(e1, 3), mp.nstr(e2, 3)))
for (k, n, s) in cases:
    # decide kappa from (i): use the one that matched
    best = None
    for kap in (k/2, -k/2):
        y = mp.mpf('0.7'); err = abs(In_num(k, n, s, y) - In_closed(k, n, s, y, kap))
        if best is None or err < best[1]: best = (kap, err)
    kap = best[0]
    J = mp.quad(lambda y: y*mp.exp(2*mp.pi*n*y)*In_closed(k, n, s, y, kap), [0, 1, mp.inf])
    Jc = mp.gamma(2*s+1)/(4**(s+1)*mp.pi*abs(n)**2*mp.gamma(s-k/2)*mp.gamma(s+2+k/2))
    out.append('(ii) k=%s n=%s s=%s (kappa=%s): J numeric %s, AA closed form %s, rel.err %s' % (k, n, s, kap, mp.nstr(J, 10), mp.nstr(Jc, 10), mp.nstr(abs(J-Jc)/abs(Jc), 3)))
for t in [10, 100, 1000, 10000]:
    s = mp.mpc('0.6', t); k = mp.mpf(1)/2
    r = abs(mp.gamma(s-k/2)*mp.gamma(s+2+k/2)/mp.gamma(2*s+1))/mp.sqrt(t)
    out.append('(iii) t=%d: |G(s-k/2)G(s+2+k/2)/G(2s+1)|/t^(1/2) = %s' % (t, mp.nstr(r, 8)))
print('\n'.join(out)); open('aa_lemma55_check_output.txt', 'w').write('\n'.join(out)+'\n')
