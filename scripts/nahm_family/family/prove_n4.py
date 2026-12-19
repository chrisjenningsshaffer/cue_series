"""n = 4: F_{1/4} = sum_k q^{5k^2/4}/(q)_oo.

F_{1/4} = f(0,0) - f(1,0) + f(1,1) with A = diag(2, 1/2) factorizes: with G, H the Rogers-Ramanujan functions and
R0 = sum q^{n^2/4}/(q)_n, R1 = sum q^{n^2/4 + n/2}/(q)_n,
   F = G R0 - H (R0 - R1') ... = G R0 - q^{1/4} H R1     (rank-one functional equation R0 - R0(b=1) = q^{1/4} R1).
Rogers (Slater (20), (16)):  R0(q^4) = 1/((-q^2;q^2)(q,q^4;q^5)),  R1(q^4) = 1/((-q^2;q^2)(q^2,q^3;q^5)).
So F(q^4) (-q^2;q^2)_oo = G(q)G(q^4) - q H(q)H(q^4), and the claim is the eta-quotient identity
   G(q)G(q^4) - q H(q)H(q^4) = (q^10;q^10)^5 / ((q^2;q^2)(q^5;q^5)^2(q^20;q^20)^2),
proved here by the valence formula on Gamma_1(N).
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../src'))
from cue_series.generalized_eta import GeneralizedEtaQuotient as GE, prove_gamma1_identity
from fractions import Fraction as Fr
from ser import S, inv_qpoch_inf, qpoch_inf, rank1_nahm

T1 = GE({(5, 1): -1, (20, 4): -1})
T2 = GE({(5, 2): -1, (20, 8): -1})
T3 = GE({10: 5, 2: -1, 5: -2, 20: -2})
res = prove_gamma1_identity([(1, GE()), (-1, T2/T1), (-1, T3/T1)], level=20)   # divided by T1
print("valence-formula proof of G(q)G(q^4) - qH(q)H(q^4) = eta-quotient:", res.holds, " level", res.level,
      " checked through q^", res.bound)

# numerical checks of the Rogers identities and of the reduction, to q^T
T = 200; N = 4
R0 = rank1_nahm(N, T, Fr(1,2), 0); R1 = rank1_nahm(N, T, Fr(1,2), Fr(1,2)); R0b1 = rank1_nahm(N, T, Fr(1,2), 1)
print("rank-one functional equation R0 - R0(b=1) = q^{1/4} R1:", (R0 - R0b1 - R1.shift(Fr(1,4))).is_zero())
# Rogers S.20 / S.16 in q -> q^{1/4}:  R0 = 1/((-q^{1/2};q^{1/2})(q^{1/4},q;q^{5/4}))
negq12 = qpoch_inf(N, T, 1, 1)*inv_qpoch_inf(N, T, Fr(1,2), Fr(1,2))      # (-q^{1/2};q^{1/2}) = (q;q)/(q^{1/2};q^{1/2})
r0 = inv_qpoch_inf(N, T, Fr(1,4), Fr(5,4))*inv_qpoch_inf(N, T, 1, Fr(5,4))
r1 = inv_qpoch_inf(N, T, Fr(1,2), Fr(5,4))*inv_qpoch_inf(N, T, Fr(3,4), Fr(5,4))
inv_neg = qpoch_inf(N, T, Fr(1,2), Fr(1,2))*inv_qpoch_inf(N, T, 1, 1)
print("Rogers S.20 (q -> q^{1/4}):", (R0 - r0*inv_neg).is_zero(), "  Rogers S.16:", (R1 - r1*inv_neg).is_zero())
