"""Zeros of F(q) (= poles of x, where c t^2 = 1) for the C-families, and their CM discriminants.
Needs mpmath. F(q) from the mirror map (companion_eisenstein helpers), 70 terms, 30 digits."""
import os, sys
from fractions import Fraction as Fr
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H
import companion_eisenstein as CE
mp.mp.dps = 30
def Fq_series(a, b, c, N):
    CE.N = N
    r = H.r_coeffs(a, b, c, N, 2)
    F0 = [r[n][0] for n in range(N)]; F1 = [r[n][1] for n in range(N)]
    qx = [Fr(0)] + CE.exp0(CE.mul(F1, CE.inv(F0)))[:N-1]
    xq = CE.revert(qx); return CE.compose(F0, xq), xq
def disc(tau):
    for A in range(1, 60):
        B = -2*A*tau.real
        if abs(B - mp.nint(B)) < 1e-15:
            B = int(mp.nint(B)); C = (B*B + 4*A*A*tau.imag**2) / (4*A)
            for m in range(1, 13):
                if abs(m*C - mp.nint(m*C)) < 1e-12: return (m*A, m*B, int(mp.nint(m*C)), (m*B)**2 - 4*m*A*int(mp.nint(m*C)))
    return None
if __name__ == '__main__':
    for nm, abc in [('(10,3,9)', (10, 3, 9)), ('6A', (7, 2, -8)), ('L8', (12, 4, 32)), ('L5', (11, 3, -1)), ('(17,6,72)', (17, 6, 72)),
                    ('L9', (9, 3, 27)), ('Leg32', (32, 12, 256)), ('Leg54', (54, 21, 729))]:
        Fq, xq = Fq_series(*abc, 70)
        co = [mp.mpf(v.numerator)/v.denominator for v in Fq]; xc = [mp.mpf(v.numerator)/v.denominator for v in xq]
        f = lambda q: sum(cc*q**n for n, cc in enumerate(co))
        r = abs(xc[60]/xc[63])**(mp.mpf(1)/3); seen = set()
        for k in range(24):
            try: q0 = mp.findroot(f, r*mp.exp(2j*mp.pi*k/24))
            except Exception: continue
            if abs(q0) >= 0.6: continue
            tau = mp.log(q0)/(2j*mp.pi)
            if tau.real < -1e-12: tau += 1
            key = (round(float(tau.real), 8), round(float(tau.imag), 8))
            if key in seen: continue
            seen.add(key); print(nm, 'tau =', mp.nstr(tau, 12), ' form (A,B,C,disc) =', disc(tau))
