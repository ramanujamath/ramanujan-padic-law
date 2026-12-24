r"""Targets at 2: k=(k1,k2) -> (omega_1(k1) (x) omega_2(k2) Char(L_2+mu))(0) on the 144 coset pairs of
B(Z_2)^2 \ SL_2(Z_2)^2 / K(8)^2, for the four 2-parts mu of L'/L; ORIENT=-1 swaps the two places
(sqrt17 -> -T), which is the other choice of the CM structure."""
from weil2 import *
from rank2 import reps
import os
ORIENT = int(os.environ.get('ORIENT', '1'))
Aord = (A1, A2) if ORIENT == 1 else (A2, A1)
proj = (e1, e2) if ORIENT == 1 else (e2, e1)
REP = [Rep(A, fix_w(A)[0][2]) for A in Aord]
def charvec(mu):
    """Char(L_2+mu) as a set of pairs (x1, x2) in A_1 x A_2."""
    sup = set()
    for c in itertools.product(range(2), repeat=4):
        y = [mu[i] + sum(Fr(c[j])*BL[j][i] for j in range(4)) for i in range(4)]
        sup.add((Aord[0].fromvec(proj[0](y)), Aord[1].fromvec(proj[1](y))))
    return sup
MUS = {(b, g): [Fr(0), Fr(b, 2), Fr(g), Fr(0)] for b in range(2) for g in range(2)}
R = reps()
PAIRS = [(k1, k2) for k1 in R for k2 in R]
def target(mu):
    sup = charvec(MUS[mu])
    assert len(sup) == 4, len(sup)          # [L_2 : L^-] = 4
    rows = [[REP[i].omega(k)[0] for k in R] for i in range(2)]
    out = []
    for i1 in range(len(R)):
        for i2 in range(len(R)):
            v = Cy()
            for (x1, x2) in sup: v = v + rows[0][i1][x1]*rows[1][i2][x2]
            out.append(v)
    return out
if __name__ == '__main__':
    for mu in MUS:
        t = target(mu)
        print(mu, 'support', sorted(charvec(MUS[mu])), ' value at (1,1):', t[0])
