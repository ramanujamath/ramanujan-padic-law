"""hat Y on the good side (sec/digits.tex, lem:leggoodw, prop:leggoodwmodp, prop:leg576wz, obs:leggoodpieces).

 (1) exact good-side form of the deformed companion: rho_n(w) = (1+w)^3 sum_k (-1)^k lam^(n-k) binom(n+w-1/2,n-k) Zhat_k(w),
     at rational w, n<=15, Leg32 and Leg54 (lem:leggoodw);
 (2) E_k(w) mod (p,w^2) = nat_k (alpha+beta k) + w (nat_k B + eps_k), all five series, 13<=p<PMAX (prop:leggoodwmodp(1));
 (3) hat Y = 2T_1 + Pi_A + Pi_3 + Pi_4 mod p against the definition of hat Y, all five series (prop:leggoodwmodp(3));
 (4) Leg32 at 1/576: deformed WZ identity and partial-sum identity exactly at w=2/7, the product e_j g(j,k), and
     Pi_A == (3/2)(2/p)(Q_1-Q_2-Q_3) mod p, 13<=p<PMAX4 (prop:leg576wz); Q_1 == 3(2/p)chi L (obs:leggoodpieces).
Usage: python3 leg_hatY_good.py [PMAX] [PMAX4]   (defaults 200, 130)
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'leg_hatY'))
from fractions import Fraction as Fr
from math import comb, factorial
from deformed_pfaff_check import rho, poch, FAM
from yhat_modp import D, md, SER, yhat_direct
from gpieces import pieces, GOOD
import wz576
from wz576modp import run as wzrun

def isprime(n): return n > 1 and all(n % d for d in range(2, int(n**.5)+1))

def zhat_exact(fam, w, N):
    lam, R = GOOD[fam]; Z = [Fr(0)]
    for k in range(1, N+1):
        f = -Fr(lam)**(k-1)*poch(Fr(3, 2)+w, k-1)/factorial(k-1)
        Z.append((R(k-1+w)*Z[-1]+f)/(k+w)**3)
    return Z

def ek_check(ser, p, lam):
    fam, a, R, abc, z, A, B = ser; D.p = p; w = D(0, 1); h = (p-1)//2; zz = md(z, p); half = md(Fr(1, 2), p)
    w0q = -z/(1-lam*z); w0 = md(w0q, p); U = pow((1-lam*zz) % p, h, p)
    al = md(A-Fr(lam, 2)*B*w0q, p); be = md(B*(1-lam*w0q), p)
    for k in range(h+1):
        Ek = D(0); coef = D(1)
        for i in range(p-k):
            Ek = Ek+(D(A+B*(k+i))+B*w)*coef*D(pow(lam, i, p)*pow(zz, k+i, p))
            if i+1 < p-k: coef = coef*(D(k+half+i)+w)/D(i+1)
        M = h-k
        c = [sum((-1)**(d-i)*comb(M, d-i)*pow(i, -1, p) for i in range(max(1, d-M), d+1)) % p for d in range(p-k)]
        eps = sum((A+B*(k+d))*c[d]*pow(lam, d, p)*pow(zz, k+d, p) for d in range(p-k)) % p
        nat = (-1)**k*U*pow(w0, k, p)
        if not (Ek.a == nat*(al+be*k) % p and Ek.b == (nat*B+eps) % p): return False
    return True

def Lval(p):
    chi = 1 if p % 4 == 1 else -1
    return md(sum(Fr(1, i*i) for i in range(1, p//4+1))*chi/8, p), chi

def main():
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    PMAX4 = int(sys.argv[2]) if len(sys.argv) > 2 else 130
    out = []
    ok = True
    for fam, (a, Rr, abc) in FAM.items():
        lam = GOOD[fam][0]
        for w in [Fr(1, 7), Fr(-2, 9), Fr(3, 5)]:
            N = 15; r = rho(abc, w, N); Z = zhat_exact(fam, w, N)
            ok &= r == [(1+w)**3*sum((-1)**k*Z[k]*Fr(lam)**(n-k)*poch(k+w+Fr(1, 2), n-k)/factorial(n-k) for k in range(n+1)) for n in range(N+1)]
    out.append(f'(1) good-side form of the deformed companion, exact, n<=15, w=1/7,-2/9,3/5, Leg32 and Leg54: {ok}')
    for ser in SER:
        lam = GOOD[ser[0]][0]; z = ser[4]
        ps = [p for p in range(13, PMAX) if isprime(p) and z.numerator % p and z.denominator % p and (1-lam*z).numerator % p]
        n2 = sum(ek_check(ser, p, lam) for p in ps)
        n3 = 0
        for p in ps:
            T1, Y, PA, P3, P4 = pieces(ser, p); T1d, Yd = yhat_direct(ser, p)
            n3 += (T1-T1d) % p == 0 and Y == Yd and (2*T1+PA+P3+P4-Y) % p == 0
        out.append(f'(2),(3) {ser[0]} at {z}: E_k(w) formula {n2}/{len(ps)}, hat Y = 2T_1+Pi_A+Pi_3+Pi_4 {n3}/{len(ps)} primes, 13<=p<{PMAX}')
    w = Fr(2, 7)
    okwz = all(wz576.f(n, k-1, w)-wz576.f(n, k, w) == wz576.g(n+1, k, w)-wz576.g(n, k, w) for n in range(6) for k in range(1, 9))
    okps = all(sum(wz576.a(n, w) for n in range(m)) == sum(wz576.g(m, k, w)-wz576.g(0, k, w) for k in range(1, m+1))+sum(wz576.f(n, m, w) for n in range(m)) for m in range(1, 8))
    def e(j):
        fh = -Fr(64)**(j-1)*poch(Fr(3, 2)+w, j-1)/factorial(j-1); P = Fr(64)**j*(poch(Fr(1, 2)+w, j)/poch(1+w, j))**3
        return fh/((j+w)**3*P)
    def eg(j, k): return -Fr(1, 8)*Fr(-1, 8)**j*Fr(-2)**k*wz576.poch(1+w, j-1)/factorial(j-1)*wz576.poch(Fr(1, 2)+w, j+k-1)*wz576.poch(Fr(1, 2)+w, j-k)**2/((Fr(1, 2)+w)*wz576.poch(Fr(1, 2)+w, j)**2*wz576.poch(1+w, j-k))
    okeg = all(e(j)*wz576.g(j, k, w) == eg(j, k) for j in range(1, 8) for k in range(1, j+3))
    out.append(f'(4) 1/576 at w=2/7: WZ identity {okwz}, partial sums m<=7 {okps}, product e_j g(j,k) {okeg}')
    ps = [p for p in range(13, PMAX4) if isprime(p)]
    nA = nQ = 0
    for p in ps:
        Q1, Q2, Q3, PAr = wzrun(p); PA = pieces(SER[0], p)[2]
        L, chi = Lval(p); l2 = 1 if pow(2, (p-1)//2, p) == 1 else -1
        nA += PA == PAr; nQ += (Q1-3*l2*chi*L) % p == 0
    out.append(f'(4) 1/576: Pi_A == (3/2)(2/p)(Q1-Q2-Q3) {nA}/{len(ps)}, Q1 == 3(2/p)chi L {nQ}/{len(ps)}, 13<=p<{PMAX4}')
    print('\n'.join(out))

if __name__ == '__main__':
    main()
