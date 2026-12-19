"""Exact series in x = q^(1/48), truncated at x^N, using flint fmpz_poly."""
import flint
class S:
    N=48*40
    def __init__(self, c=None):
        self.p = flint.fmpz_poly(c if c is not None else [])
    @staticmethod
    def mono(e, c=1):
        assert e>=0
        return S([0]*e+[c]) if e < S.N else S()
    def tr(self):
        c=self.p.coeffs()[:S.N]; self.p=flint.fmpz_poly(c); return self
    def __add__(s,o): return S(None)._set(s.p+o.p)
    def __sub__(s,o): return S(None)._set(s.p-o.p)
    def __neg__(s): return S(None)._set(-s.p)
    def __mul__(s,o):
        if isinstance(o,int): return S(None)._set(s.p*o)
        return S(None)._set(s.p*o.p).tr()
    __rmul__=__mul__
    def _set(self,p): self.p=p; return self
    def shift(self,e): return S.mono(e)*self
    def coeffs(self):
        c=[int(v) for v in self.p.coeffs()]; return c+[0]*(S.N-len(c))
    def __eq__(s,o): return s.coeffs()==o.coeffs()
def poch(e, step, n=None, sign=1):
    """prod_{i<n} (1 - sign x^{e+i step}), e>0 (n None infinite)"""
    out=flint.fmpz_poly([1]); i=0
    while (n is None or i<n):
        ex=e+i*step
        if ex>=S.N: break
        out=out*flint.fmpz_poly([1]+[0]*(ex-1)+[-sign]) if ex>0 else out*(1-sign)
        c=out.coeffs()[:S.N]; out=flint.fmpz_poly(c); i+=1
    return S(None)._set(out)
def inv(s):
    c=s.coeffs(); assert c[0]==1
    # power series inverse via Newton
    N=S.N
    g=flint.fmpz_poly([1]); prec=1
    f=s.p
    while prec<N:
        prec=min(2*prec,N)
        fg=(f*g); fg=flint.fmpz_poly(fg.coeffs()[:prec])
        g=g*(2-fg); g=flint.fmpz_poly(g.coeffs()[:prec])
    return S(None)._set(g)
