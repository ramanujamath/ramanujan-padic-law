# (G64) at 1/64, brief D round 3 (2026-12-30): the Gamma_p structure of the one-index form
#   g(eps) = (p-1) 4^{-h} sum_{t<h} C(h-1,t) 3^t rho_t/(2t+1)^3,  rho_t = -(1/W_t) sum_{s<=t, s==t (2)} (4s+1) W_s.
# Split, exactly:  g = Y_p - S_A Sigma_A,  where
#   Sigma_A = (p-1)4^{-h} sum_{t<h, t==h (2)} C(h-1,t)3^t/((2t+1)^3 W_t),  Sigma_B the same over t =/= h (2),
#   Y_p = g + S_A Sigma_A  (rho_t replaced by the tail (1/W_t) sum_{t<s<=h, s==t} (4s+1)W_s for t == h (2)).
# Checks (G = Gamma_p(1/4)^4, chi = chi_{-4}(p), E = E_{p-3}, q2 = q_p(2), qt2 = (2^{p-1}-1)/p mod p^2):
#  (a) Sigma_A, Sigma_B are p-integral;
#  (b) Sigma_B == -(3/4)(1 + G^{-1}) (p==1 mod 4),  G/32 (p==3 mod 4)   (mod p)            [proved]
#      and the binomial forms used in its proof;
#  (c) Sigma_A == -(1/4) chi E G (p==1),  6 chi E G^{-1} - 3/4 (p==3)   (mod p)              [numerical]
#  (c') p==1: Sigma_A == (G/4) sum_{r<(p-1)/4} 16^r/((2r+1)^2 C(2r,r)^2) [proved], and that sum == -E [numerical];
#  (d) Y_p == -qt2/2 + p( (3/8) q2^2 - [p==3] G/32 )   (mod p^2)                              [numerical]
#  (e) with S_A == p L_A (L_A = -G^{-1}, resp. G/24): (c),(d) give (G64); the G terms cancel. [consistency]
import sys
from fractions import Fraction as Fr
from math import comb, factorial
from sympy import primerange, euler
def red(x, M): return x.numerator*pow(x.denominator, -1, M) % M
def vp(x, p):
    if x == 0: return 10**9
    a, b, c = x.numerator, x.denominator, 0
    while a % p == 0: a //= p; c += 1
    while b % p == 0: b //= p; c -= 1
    return c
def gam(num, den, p):
    x = num*pow(den, -1, p) % p or p; f = 1
    for i in range(1, x): f = f*i % p
    return (-1)**x*f % p
def pieces(p):
    h = (p-1)//2
    W = [Fr(1), Fr(1)]
    for s in range(2, h+1): W.append(W[s-2]*Fr(9*(2*s-3)**3, 4*(s-1)*s*(2*s-1)))
    pre = Fr(p-1, 4**h)
    c = [pre*Fr(comb(h-1, t)*3**t, (2*t+1)**3)/W[t] for t in range(h)]
    head = [Fr(0)]*(h+1)
    for t in range(h+1): head[t] = (head[t-2] if t >= 2 else 0) + (4*t+1)*W[t]
    SA = head[h]
    tailA = lambda t: SA - head[t]              # sum_{t<s<=h, s==h} (4s+1)W_s, for t == h (2)
    g = sum(-c[t]*head[t] for t in range(h))
    SigA = sum(c[t] for t in range(h) if (t-h) % 2 == 0); SigB = sum(c[t] for t in range(h) if (t-h) % 2)
    Y = sum(c[t]*tailA(t) for t in range(h) if (t-h) % 2 == 0) + sum(-c[t]*head[t] for t in range(h) if (t-h) % 2)
    return h, SA, SigA, SigB, Y, g
if __name__ == '__main__':
    PMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    PMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    sys.path.insert(0, __file__.rsplit('/', 1)[0])
    from l8_micro64 import g_eps
    cnt = dict(n=0, exact=0, integ=0, sB=0, sBbin=0, sA=0, sAbin=0, Y=0, G64=0, gcheck=0, T=0, n1=0)
    for p in primerange(PMIN, PMAX):
        h, SA, SigA, SigB, Y, g = pieces(p); P2 = p*p; cnt['n'] += 1
        cnt['exact'] += g == Y - SA*SigA
        if p < 60: cnt['gcheck'] += g == g_eps(p)
        cnt['integ'] += vp(SigA, p) >= 0 and vp(SigB, p) >= 0
        G = pow(gam(1, 4, p), 4, p); Gi = pow(G, -1, p); inv = lambda x: pow(x, -1, p)
        chi = 1 if p % 4 == 1 else -1; E = int(euler(p-3)) % p
        q2 = ((pow(2, p-1, P2)-1)//p) % p; qt2 = ((pow(2, p-1, p**3)-1)//p) % P2
        if p % 4 == 1:
            m = (p-1)//4
            sB = -3*inv(4)*(1+Gi); sA = -chi*E*inv(4)*G; LA = -Gi; dY = 0
            binB = Fr(1, 6)*sum(Fr(comb(3*m-1-i, 2*m), comb(3*m-1, 2*m))**2 for i in range(m))
            binB2 = 3*inv(4)*(inv(comb(3*m, m))**2 - 1)
            binA = -sum(Fr(comb(3*m, 2*m+1), comb(3*m-i, 2*m+1))**2 for i in range(m))
            T = sum(pow(16, r, p)*pow((2*r+1)**2*comb(2*r, r)**2, -1, p) for r in range(m)) % p
            cnt['n1'] += 1; cnt['T'] += (T + E) % p == 0 and (red(binA, p) - G*inv(4)*T) % p == 0
        else:
            m = (p-3)//4
            sB = G*inv(32); sA = 6*chi*E*Gi - 3*inv(4); LA = G*inv(24); dY = G*inv(32)
            binB = -sum(Fr(comb(2*m+1, m-i), comb(2*m+1, m))**2 for i in range(m+1))
            binB2 = inv(2)*inv(comb(2*m+1, m))**2
            binA = Fr(1, 6)*sum(Fr(factorial(m+1+i)*factorial(m-1-i), factorial(m+1)*factorial(m-1))**2 for i in range(m))
        cnt['sB'] += (red(SigB, p) - sB) % p == 0
        cnt['sBbin'] += (red(SigB, p) - red(binB, p)) % p == 0 and (red(binB, p) - binB2) % p == 0
        cnt['sA'] += (red(SigA, p) - sA) % p == 0
        cnt['sAbin'] += (red(SigA, p) - red(binA, p)) % p == 0
        cnt['Y'] += (red(Y, P2) - (-qt2*pow(2, -1, P2) + p*((3*inv(8)*q2*q2 - dY) % p))) % P2 == 0
        g64 = (-qt2*pow(2, -1, P2) + p*((3*inv(8)*q2*q2 - chi*E*inv(4)) % p)) % P2
        Ylaw = (-qt2*pow(2, -1, P2) + p*((3*inv(8)*q2*q2 - dY) % p)) % P2
        cnt['G64'] += (Ylaw - p*(LA*sA % p) - g64) % P2 == 0
    n = cnt['n']
    print(f"primes {PMIN}<=p<{PMAX}: {n}")
    print(f"g = Y - S_A Sigma_A exactly: {cnt['exact']}/{n};  g equals the triangle-sum g(eps) (p<60): {cnt['gcheck']}")
    print(f"(a) Sigma_A, Sigma_B p-integral: {cnt['integ']}/{n}")
    print(f"(b) Sigma_B law [proved]: {cnt['sB']}/{n};  binomial forms of its proof: {cnt['sBbin']}/{n}")
    print(f"(c) Sigma_A law [numerical]: {cnt['sA']}/{n};  inverse-binomial form of Sigma_A: {cnt['sAbin']}/{n}")
    print(f"(c') p==1 mod 4: Sigma_A == (G/4) T_p with T_p = sum_(r<(p-1)/4) 16^r/((2r+1)^2 C(2r,r)^2), and T_p == -E_(p-3) [numerical]: {cnt['T']}/{cnt['n1']}")
    print(f"(d) Y_p law mod p^2 [numerical]: {cnt['Y']}/{n}")
    print(f"(e) S_A law + (c) + (d) reproduce (G64), Gamma_p terms cancelling: {cnt['G64']}/{n}")
