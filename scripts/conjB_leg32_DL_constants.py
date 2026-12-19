"""(E)-thread, round 5 (2026-12-19). The nine constant congruences (L1)-(L9) to which thm:DLleg32red reduces (DL_p)
for Leg32, checked at every prime 11 <= p < P (default 300). q = q_p(2), B = B_{p-3}, N = (p-1)/2, C_r = binom(2r,r),
H'_{2r} omits the term 1/p.  (L1)-(L3) are Z.-W. Sun, J. Number Theory 134 (2014), Thm 1.1, with Lehmer's congruence.
Usage: python3 scripts/conjB_leg32_DL_constants.py [P]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import comb, factorial
from sympy import primerange
from conjB_E_deformed_lucas import Bp3, vp
def checks(p):
    N = (p-1)//2; q = Fr(pow(2, p-1)-1, p); B = Fr(Bp3(p))
    H1 = [Fr(0)]; H2 = [Fr(0)]; Hp1 = [Fr(0)]; Hp2 = [Fr(0)]
    for i in range(1, 2*p):
        H1.append(H1[-1]+Fr(1, i)); H2.append(H2[-1]+Fr(1, i*i))
        Hp1.append(Hp1[-1]+(Fr(1, i) if i % p else 0)); Hp2.append(Hp2[-1]+(Fr(1, i*i) if i % p else 0))
    lo = range(1, N+1); hi = range(N+1, p)
    a = {r: Fr(comb(2*r, r)**2, r*16**r) for r in lo}
    Y = {r: 4*(H1[2*r]-H1[r])-Fr(1, r) for r in lo}
    L = {}
    L[1] = (sum(a.values()), 4*q-2*p*q**2+Fr(4, 3)*p**2*q**3-Fr(7, 3)*p**2*B, 3)
    L[2] = (sum(Fr(16**r, r**3*comb(2*r, r)**2) for r in lo), -14*B, 1)
    L[3] = (sum(Fr(comb(2*r, r)**2, r*16**r) for r in hi)/p**2, Fr(7, 2)*B, 1)
    L[4] = (sum(a[r]*Y[r] for r in lo), 8*q**2-8*p*q**3-Fr(28, 3)*p*B, 2)
    L[5] = (sum(a[r]*Y[r]**2 for r in lo), Fr(32, 3)*q**3-Fr(188, 3)*B, 1)
    L[6] = (sum(a[r]*(8*H2[2*r]-4*H2[r]-Fr(1, r*r)) for r in lo), -Fr(32, 3)*q**3-Fr(112, 3)*B, 1)
    d = {r: Fr(p**2*16**r, r**3*comb(2*r, r)**2) for r in hi}; A = {r: Hp1[2*r]-H1[r] for r in hi}
    L[7] = (sum(d.values()), -16*q-24*p*q**2-16*p**2*q**3+Fr(68, 3)*p**2*B, 3)
    L[8] = (sum(d[r]*(Fr(3, r)+4*A[r]) for r in hi), -32*q**2-Fr(32, 3)*p*q**3-64*p*B, 2)
    L[9] = (sum(d[r]*(Fr(6, r*r)+8*A[r]**2+4*Hp2[2*r]-2*H2[r]+12*A[r]/r) for r in hi), -Fr(128, 3)*q**3+Fr(152, 3)*B, 1)
    return {k: vp(x-y, p) >= e for k, (x, y, e) in L.items()}
if __name__ == '__main__':
    P = int(sys.argv[1]) if len(sys.argv) > 1 else 300; bad = []
    ps = list(primerange(11, P))
    for p in ps:
        c = checks(p)
        if not all(c.values()): bad.append((p, [k for k, v in c.items() if not v]))
    print(f'(L1)-(L9) for Leg32 at all {len(ps)} primes 11 <= p < {P}; failures: {bad}')
