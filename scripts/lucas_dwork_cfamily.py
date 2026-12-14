"""All-m version of Proposition prop:defect (the Frobenius defect has no terms in degrees >= 2p).
Checks, for the eight C-families and the toy triple:
 (Claim)  v_{mp+k} == v_m r_k(mp) + p^2 m(2m-1) R_k v_{m-1}  (mod p^3),  0 <= k < p,  R_k = alpha v_k - 4c eps s_k,
          alpha = 2(u_p - b)/p^2, eps = u_{p-1} mod p   [2205/2205 for p = 13,17,19, m <= 5]
 (L2)     v_{mp-1} == -eps p (2m-1) v_{m-1}  (mod p^2)  [135/135]
 (F)      [v^1] r_{p-1}(v) == -2 eps  (mod p)           [27/27]
 (L1)     u_{mp} == u_m + m^2 (u_p - u_1) u_{m-1}  (mod p^3)  for the Zagier sequence u  [945/945, 5 <= p < 60, m <= 7]
(Claim) follows from (L1), (L2) and the exact identity v_{mp+k} = v_{mp} r_k(mp) + v_{mp-1} sigma_k(mp); (L2) follows from
(Claim) at m-1, k = p-1, together with (F) and v_{p-1} == -eps p (mod p^2).  So everything rests on (L1) and (F)."""
import os, sys
from math import comb
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anomaly_second_solution import zag, FAMS, second_solution
import h1_frobenius as H
def md(x, M): x = Fr(x); return x.numerator*pow(x.denominator, -1, M) % M
def run():
    fams = dict(FAMS); fams['toy'] = (2, 1, 1)
    c1 = [0, 0]; c2 = [0, 0]; c3 = [0, 0]; c4 = [0, 0]
    for nm, (a, b, c) in fams.items():
        for p in (13, 17, 19):
            K = 6*p + 2; u = zag(a, b, c, K); v = [comb(2*n, n)*u[n] for n in range(K)]
            alpha = ((u[p] - b)//(p*p))*2 % p; eps = u[p-1] % p
            s = second_solution(a, b, c, p); R = [(alpha*v[k] - 4*c*eps*s[k]) % p for k in range(p)]
            r = H.r_coeffs(a, b, c, p, 3); P3 = p**3
            for m in range(1, 6):
                for k in range(p):
                    rk = sum(md(r[k][i], P3)*pow(m*p, i, P3) for i in range(3)) % P3
                    c1[1] += 1; c1[0] += (v[m*p + k] - v[m]*rk - p*p*m*(2*m - 1)*R[k]*v[m-1]) % P3 == 0
                c2[1] += 1; c2[0] += v[m*p-1] % p == 0 and ((v[m*p-1]//p) + eps*(2*m - 1)*v[m-1]) % p == 0
            c3[1] += 1; c3[0] += (md(r[p-1][1], p) + 2*eps) % p == 0
        for p in [q for q in range(5, 60) if all(q % d for d in range(2, q))]:
            if c % p == 0: continue
            u = zag(a, b, c, 8*p + 2)
            for m in range(1, 8):
                c4[1] += 1; c4[0] += (u[m*p] - u[m] - m*m*(u[p] - b)*u[m-1]) % p**3 == 0
    return dict(Claim=c1, L2=c2, F=c3, L1=c4)
if __name__ == '__main__': print(run())
