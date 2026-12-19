"""(E)-thread, round 9 (2026-12-19). Checks for Lemma lem:legharm3 and Proposition prop:L10 ((L10) for Leg32).
 (1) exact, n <= 14: the identities (i)-(iv) of lem:legharm3, the intermediate formulas for sum t H^2/(n+r) and
     sum t H U/(n+r) used in the proof, and the recursion check for (iv);
 (2) mod p, 11 <= p < P: barH_N = -q + p q^2/2 - p(-1)^N E_{p-3} (mod p^2), barH2_N = 2(-1)^N E_{p-3},
     K = 40 q^3 - 24 q sigma - 14 B, P = -9B - 16 q sigma, and (L10) itself;
 (3) the alternative (unused) reduction of round 8: 2H_N(2,-1) - H_N(-2,1) = -3/8 B.
Usage: python3 scripts/conjB_leg32_L10.py [P]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import comb
from sympy import primerange, euler
from conjB_E_deformed_lucas import Bp3, vp
def t(n, r): return (-1)**r*comb(n, r)*comb(n+r, r)
def H(k, e=1): return sum((Fr(1, i**e) for i in range(1, k+1)), Fr(0))
def Hb(k, e=1): return sum((Fr((-1)**i, i**e) for i in range(1, k+1)), Fr(0))
def U(k): return sum((Fr(1, 2*i+1) for i in range(k)), Fr(0))
def Uo(n): return sum((Fr(1, k) for k in range(1, n+1, 2)), Fr(0))
def exact(n0=14):
    ok = True
    for n in range(1, n0+1):
        sg = (-1)**n; T = [t(n, r) for r in range(n+1)]; D = lambda s: H(2*s)-H(s)
        ok &= sum(T[r]*H(r) for r in range(n+1)) == 2*sg*H(n)
        ok &= sum(T[r]*U(r) for r in range(n+1)) == sg*2*Uo(n)
        ok &= sum(Fr(T[r], n+r)*H(r) for r in range(n+1)) == Fr(sg, n*n)
        ok &= sum(Fr(T[r], n+r)*U(r) for r in range(n+1)) == -Fr(1-sg, 2*n*n)
        ok &= sum(Fr(T[r], r)*H(r) for r in range(1, n+1)) == 2*Hb(n, 2)
        ok &= sum(Fr(T[s], 2*s+1) for s in range(n+1)) == Fr(1, 2*n+1)
        ok &= sum(Fr(T[s], 2*s+1)*H(s) for s in range(n+1)) == 2*Hb(n)/(2*n+1)
        ok &= sum(Fr(T[r], r)*H(r)**2+2*Fr(T[r], r*r)*H(r) for r in range(1, n+1)) == 2*H(n, 3)+8*H(n)*Hb(n, 2)
        ok &= sum(Fr(T[s], 2*s+1)*(4*H(s)*D(s)-H(s)**2) for s in range(n+1))*(2*n+1) == -8*H(n)*Hb(n)-4*Hb(n)**2-6*H(n, 2)
        ok &= sum(Fr(T[s], n+s)*H(s)**2 for s in range(n+1)) == (4*sg*H(n)-Fr(2*sg, n)+Fr(1, n))/n**2
        ok &= sum(Fr(T[s], n+s)*H(s)*U(s) for s in range(n+1)) == 2*sg*Uo(n)/n**2+Fr(1-sg, 2*n**3)-(-sg*H(n-1)+Hb(n-1))/n**2
    return ok
def modp(p):
    N = (p-1)//2; B = Fr(Bp3(p)); q = Fr(pow(2, p-1)-1, p); sig = (-1)**N*int(euler(p-3)); Q = Fr(16**(p-1)-1, p)
    Hh = [Fr(0)]; H2 = [Fr(0)]
    for i in range(1, p): Hh.append(Hh[-1]+Fr(1, i)); H2.append(H2[-1]+Fr(1, i*i))
    T = [t(N, r) for r in range(N+1)]; D = lambda s: Hh[2*s]-Hh[s]
    K = sum(Fr(T[s], 2*s+1)*(4*Hh[s]*D(s)-Hh[s]**2) for s in range(N))
    P = sum(Fr(T[r], r*r)*Hh[r]-4*Fr(T[r], r)*Hh[r]*D(r) for r in range(1, N+1))
    a = {r: Fr(comb(2*r, r)**2, r*16**r) for r in range(1, N+1)}; Y = {r: 4*D(r)-Fr(1, r) for r in a}
    L10 = sum(a[r]*(Hh[r-1]*(Q-Y[r])+H2[r-1]) for r in a)
    R = sum((-1)**k*2*H2[k-1]/k-Hb(k-1, 2)/k for k in range(1, N+1))
    return all([vp(Hb(N)-(-q+p*q*q/2-p*sig), p) >= 2, vp(Hb(N, 2)-2*sig, p) >= 1, vp(K-(40*q**3-24*q*sig-14*B), p) >= 1,
                vp(P-(-9*B-16*q*sig), p) >= 1, vp(L10-(Fr(32, 3)*q**3-Fr(11, 3)*B), p) >= 1, vp(R+Fr(3, 8)*B, p) >= 1])
if __name__ == '__main__':
    Pm = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    print('(1) exact identities of lem:legharm3 and the proof, n <= 14:', exact())
    ps = list(primerange(11, Pm)); bad = [p for p in ps if not modp(p)]
    print(f'(2),(3) at all {len(ps)} primes 11 <= p < {Pm}; failures: {bad}')
