"""Exact q-expansions of F_g = f_{A,(0,0)} - f_{A,(1,0)} + f_{A,(1,1)}, A_g = [[8g,4g-1],[4g-1,2g]]."""
import sys, pickle, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from qser import combo, split_classes

def A_of(g):
    g = Fr(g)
    return [[8*g, 4*g-1], [4*g-1, 2*g]]

def F_series(g, T, N=None):
    g = Fr(g)
    if N is None:
        N = 2*g.denominator*g.numerator if g.denominator % 2 else 2*g.denominator
        N = 2*g.denominator
    return combo(A_of(g), [(1,(0,0),0),(-1,(1,0),0),(1,(1,1),0)], T, N)

def cached(g, T):
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cache", f"cache_F_{Fr(g).numerator}_{Fr(g).denominator}_{T}.pkl")
    if os.path.exists(fn):
        return pickle.load(open(fn,'rb'))
    s = F_series(g, T)
    pickle.dump(s, open(fn,'wb'))
    return s

if __name__ == "__main__":
    T = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    for n in range(1, 8):
        s = cached(Fr(1, n), T)
        cl = split_classes(s)
        print("n =", n, "N =", s[0], {str(k): (str(v[0]), v[1][:16]) for k, v in sorted(cl.items())})
