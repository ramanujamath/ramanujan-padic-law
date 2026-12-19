"""(E)-thread, round 8 (2026-12-19). What (L10) for Leg32 comes down to (remark after (L1)-(L10) in sec/digits.tex):
 (1) exact identities, n <= 12: sum_r t(n,r) H_r/r^2 = 4 H_n H_n(-2) - 4 H_n(1,-2) - 2 H_n(-3) and
     sum_r t(n,r) H_r (H_2r - H_r)/r = 2 H_n(2,-1) + 2 H_n(-2,-1) - 2 H_n(-1)(H_n(2) + H_n(-2)) + H_n(-3);
 (2) mod p, 11 <= p < P: H_N(-2,-1) = 11/8 B, 2 H_N(2,-1) - H_N(-2,1) = -3/8 B, and the convolution
     sum_{i even} binom(p-2,i+1) 2^i B_i E_{p-3-i} = -2 q E_{p-3}.
H_n(s1,s2) = sum_{j<k<=n} sgn(s1)^j sgn(s2)^k / (j^|s1| k^|s2|).  Usage: python3 scripts/conjB_leg32_L10.py [P]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import comb
from sympy import primerange, bernoulli, euler, binomial
from conjB_E_deformed_lucas import Bp3, vp
def t(n, r): return (-1)**r*comb(n, r)*comb(n+r, r)
def Hs(n, s):
    e = abs(s); sg = 1 if s > 0 else -1
    return sum((Fr(sg**k, k**e) for k in range(1, n+1)), Fr(0))
def H2(n, s1, s2):
    tot = Fr(0); inner = Fr(0); e1, g1 = abs(s1), (1 if s1 > 0 else -1); e2, g2 = abs(s2), (1 if s2 > 0 else -1)
    for k in range(1, n+1):
        tot += inner*Fr(g2**k, k**e2); inner += Fr(g1**k, k**e1)
    return tot
def exact(n0=12):
    ok = True
    for n in range(1, n0+1):
        H = [Hs(m, 1) for m in range(2*n+1)]
        P3 = sum(Fr(t(n, r), r*r)*H[r] for r in range(1, n+1)); P2 = sum(Fr(t(n, r), r)*H[r]*(H[2*r]-H[r]) for r in range(1, n+1))
        ok &= P3 == 4*H[n]*Hs(n, -2)-4*H2(n, 1, -2)-2*Hs(n, -3)
        ok &= P2 == 2*H2(n, 2, -1)+2*H2(n, -2, -1)-2*Hs(n, -1)*(Hs(n, 2)+Hs(n, -2))+Hs(n, -3)
    return ok
def modp(p):
    N = (p-1)//2; B = Fr(Bp3(p)); q = Fr(pow(2, p-1)-1, p); E = int(euler(p-3))
    conv = sum(Fr(int(binomial(p-2, i+1))*2**i)*Fr(bernoulli(i))*int(euler(p-3-i)) for i in range(0, p-2, 2))
    return (vp(H2(N, -2, -1)-Fr(11, 8)*B, p) >= 1 and vp(2*H2(N, 2, -1)-H2(N, -2, 1)+Fr(3, 8)*B, p) >= 1
            and vp(conv+2*q*E, p) >= 1)
if __name__ == '__main__':
    P = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    print('(1) exact identities n <= 12:', exact())
    ps = list(primerange(11, P)); bad = [p for p in ps if not modp(p)]
    print(f'(2) at all {len(ps)} primes 11 <= p < {P}; failures: {bad}')
