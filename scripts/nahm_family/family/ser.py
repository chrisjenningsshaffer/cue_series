"""Truncated q-series on the grid q^{1/N}: arrays of ints a[i] = coeff of q^{i/N}, i < T*N (exponents >= 0)."""
import flint
from fractions import Fraction as Fr

class S:
    def __init__(self, N, T, coeffs=None):
        self.N, self.T = N, T
        self.L = N*T
        c = list(coeffs or [])[:self.L]
        self.c = c + [0]*(self.L-len(c))
    @staticmethod
    def mono(N, T, e, coef=1):
        s = S(N, T); i = Fr(e)*N
        assert i.denominator == 1
        i = int(i)
        if 0 <= i < s.L: s.c[i] = coef
        return s
    def __add__(self, o):
        assert (self.N, self.T) == (o.N, o.T)
        return S(self.N, self.T, [a+b for a,b in zip(self.c,o.c)])
    def __sub__(self, o):
        return S(self.N, self.T, [a-b for a,b in zip(self.c,o.c)])
    def __neg__(self): return S(self.N,self.T,[-a for a in self.c])
    def scale(self, k): return S(self.N,self.T,[k*a for a in self.c])
    def __mul__(self, o):
        if isinstance(o, int): return self.scale(o)
        p = flint.fmpz_poly(self.c)*flint.fmpz_poly(o.c)
        return S(self.N, self.T, [int(x) for x in p.coeffs()[:self.L]])
    __rmul__ = __mul__
    def shift(self, e):
        i = Fr(e)*self.N; assert i.denominator==1; i=int(i)
        if i>=0: return S(self.N,self.T,[0]*i+self.c)
        assert all(x==0 for x in self.c[:-i])
        return S(self.N,self.T,self.c[-i:])
    def is_zero(self): return all(x==0 for x in self.c)
    def first_nonzero(self):
        for i,x in enumerate(self.c):
            if x: return Fr(i,self.N), x
        return None
    def regrid(self, N2):
        assert N2 % self.N == 0; r = N2//self.N
        c=[0]*(N2*self.T)
        for i,x in enumerate(self.c): c[i*r]=x
        return S(N2,self.T,c)
    def subs_power(self, k):
        """q -> q^k (k positive integer)."""
        c=[0]*self.L
        for i,x in enumerate(self.c):
            if i*k < self.L: c[i*k]=x
        return S(self.N,self.T,c)

def qpoch_inf(N, T, a=1, step=1, e0=None):
    """(q^a; q^step)_oo with a, step rationals (exponents on grid)."""
    s = S.mono(N,T,0)
    a=Fr(a); step=Fr(step)
    e=a
    while e < T:
        s = s - s.shift(e)
        e += step
    return s

def inv_series(s):
    """1/s for s with s.c[0] = +-1."""
    assert s.c[0] in (1,-1)
    p = flint.fmpz_poly(s.c)
    # Newton via power series inverse: use fmpz_poly? do naive recursion with flint nmod? use fmpq_series
    L=s.L; c0=s.c[0]
    out=[0]*L; out[0]=c0
    a=s.c
    for n in range(1,L):
        acc=0
        for k in range(1,n+1):
            if a[k]: acc += a[k]*out[n-k]
        out[n] = -c0*acc
    return S(s.N,s.T,out)

def inv_qpoch_inf(N,T,a=1,step=1):
    """1/(q^a;q^step)_oo via repeated division by (1 - q^e)."""
    c=[0]*(N*T); c[0]=1
    a=Fr(a); step=Fr(step); e=a
    while e < T:
        i=int(e*N)
        for j in range(i, N*T): c[j]+=c[j-i]
        e+=step
    return S(N,T,c)

def rank1_nahm(N, T, A, B, cond=None):
    """sum_{j>=0, cond(j)} q^{A j^2/2 + B j}/(q)_j."""
    A=Fr(A); B=Fr(B)
    tot=S(N,T)
    # running 1/(q)_j
    cur=[0]*(N*T); cur[0]=1
    j=0
    while True:
        e = A*j*j/2 + B*j
        if j>0:
            i=j*N
            for k in range(i,N*T): cur[k]+=cur[k-i]
        if e >= T and j > 2: break
        if cond is None or cond(j):
            tot = tot + S(N,T,cur).shift(e) if e < T else tot
        j+=1
    return tot
