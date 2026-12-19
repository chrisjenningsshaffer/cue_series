"""Independent re-verification of identities (1) and (2) for A=(1/3)[[8,1],[1,2]]."""
from fractions import Fraction as Fr
from ps import *
L = 900  # p^900 = q^300
f = lambda b: nahm(b, L)
# (1): f00 - f10 + f11 = [j(q^10;q^21) - q j(q^4;q^21) + 2 q^{4/3} j(q^3;q^21)]/(q)_oo
em, lhs = combine([(1, f((0,0))), (-1, f((1,0))), (1, f((1,1)))], L)
assert em == 0
rhs = mul(add(jtrip(10,21,L), shift(scal(-1, jtrip(4,21,L)),3,L), shift(scal(2, jtrip(3,21,L)),4,L), L=L), inv(poch(3,3,None,L),L), L)
print("(1) holds through q^%d:" % (L//3), lhs == rhs)
# (2): f(-1/3,1/3) + f(1/3,-1/3) - f(2/3,1/3) = [2 j(q^9;q^21) + q^{2/3} j(q^5;q^21) + q^{5/3} j(q^2;q^21)]/(q)_oo
em, lhs2 = combine([(1, f((Fr(-1,3),Fr(1,3)))), (1, f((Fr(1,3),Fr(-1,3)))), (-1, f((Fr(2,3),Fr(1,3))))], L)
print("emin", em)
rhs2 = mul(add(scal(2,jtrip(9,21,L)), shift(jtrip(5,21,L),2,L), shift(jtrip(2,21,L),5,L), L=L), inv(poch(3,3,None,L),L), L)
print("(2) holds through q^%d:" % (L//3), lhs2 == rhs2)
# chi normalization check: q^{1/84} * LHS2 = -(chi2+chi5+2chi9) means LHS of (2) as written in task (f(2/3,1/3)-f(-1/3,1/3)-f(1/3,-1/3)) has a minus
for a in (2,5,9,10,4,3):
    print("h_a", a, Fr((21-2*a)**2,168)-Fr(1,24))
