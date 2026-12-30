# (G64) round 6 (2026-12-30): proof of X_p == 0 (mod p^2), hence of the S_A congruence (prop:L8Xproved).
#   F(k,j) = (16k+5-12j)(1/2)_k(5/4-3j)_{2k} / (k! (5/4-j)_k^2 36^k),  r(j) = (12j-1)(12j+7)/(9(4j-1)^2),
#   Rc(k,j) = 72k(2k-1)(k+1/4-j)^2/((2k+b-3)(2k+b-2)(2k+b-1)(16k+5-12j)),  b = 5/4-3j.
#  (1) WZ: F(k,j+1) - r(j)F(k,j) = r(j)[F(k+1,j)Rc(k+1,j) - F(k,j)Rc(k,j)]   (symbolic, as rational functions);
#  (2) the summands of rem:L8Xalg are F(k,0) (p==1) and F(k,-1/2) (p==3);
#  (3) Phi(N) = sum_{k<=N} F(k,(8N+5)/12) = 0 for N =/= 2 (mod 3), Phi'(N) = sum_{k<=N} F(k,(8N+9)/12) = 0 for N =/= 0 (mod 3), N<=60;
#      and Phi(N) = r(j-2) r(j-1) Phi(N-3), resp. Phi' likewise, j = (8N+5)/12 resp. (8N+9)/12, 3<=N<=40;
#  (4) the exact binomial form: with n=m-k the terms of B1 (resp. B3) equal c_p (-1)^k(-2m)_k(1-m)_{2k}(5m-4k)/(k!(1-m)_k^2(-36)^k)
#      (resp. c_p (-1)^k(-2m-1)_k(2-m)_{2k}(5m+1-4k)/(k!(1-m)_k^2(-36)^k)), checked exactly, 11<=p<400;
#  (5) mod p: B1 == c sum_{k<=K} F(k,p/12) = c Phi(K) or c Phi'(K);  B3 == c sum_{k<=K} F(k,p/12-1/2), termwise, 11<=p<400;
#  (6) X_p == 0 (mod p^2) and S_A == -p G^{-1}, resp. (p/24)G (mod p^2), G = Gamma_p(1/4)^4, 11<=p<PMAX.
import sys
from fractions import Fraction as Fr
from math import comb, factorial
from sympy import primerange, symbols, Rational, factor, together
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from g64_gamma_split import pieces, red, gam, vp
def rf(a, n):
    r = Fr(1)
    for i in range(n): r *= a+i
    return r
def F(k, j): return (16*k+5-12*j)*rf(Fr(1, 2), k)*rf(Fr(5, 4)-3*j, 2*k)/(rf(Fr(1), k)*rf(Fr(5, 4)-j, k)**2*36**k)
def r(j): return Fr((12*j-1)*(12*j+7), 9*(4*j-1)**2)
def Phi(N, s): j = Fr(8*N+s, 12); return sum(F(k, j) for k in range(N+1)), j
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    k, j = symbols('k j'); b = Rational(5, 4)-3*j
    sr = (12*j-1)*(12*j+7)/(9*(4*j-1)**2)
    rho = (16*k-7-12*j)/(16*k+5-12*j)*(b-3)*(b-2)*(b-1)/((b+2*k-3)*(b+2*k-2)*(b+2*k-1))*((Rational(1, 4)-j+k)/(Rational(1, 4)-j))**2
    kr = (16*k+21-12*j)/(16*k+5-12*j)*(k+Rational(1, 2))*(b+2*k)*(b+2*k+1)/((k+1)*(Rational(5, 4)-j+k)**2*36)
    Rc = lambda kk: 72*kk*(2*kk-1)*(kk+Rational(1, 4)-j)**2/((2*kk+b-3)*(2*kk+b-2)*(2*kk+b-1)*(16*kk+5-12*j))
    print('(1) WZ identity (rational functions in k, j):', factor(together(rho - sr - sr*(Rc(k+1)*kr - Rc(k)))) == 0)
    ok2 = all(F(kk, 0) == Fr(16*kk+5)*rf(Fr(1, 2), kk)*rf(Fr(5, 8), kk)*rf(Fr(9, 8), kk)/(rf(Fr(1), kk)*rf(Fr(5, 4), kk)**2*9**kk)
              and F(kk, Fr(-1, 2)) == Fr(16*kk+11)*rf(Fr(1, 2), kk)*rf(Fr(11, 8), kk)*rf(Fr(15, 8), kk)/(rf(Fr(1), kk)*rf(Fr(7, 4), kk)**2*9**kk) for kk in range(30))
    print('(2) summands are F(k,0), F(k,-1/2):', ok2)
    z1 = all((Phi(N, 5)[0] == 0) == (N % 3 != 2) for N in range(61)); z2 = all((Phi(N, 9)[0] == 0) == (N % 3 != 0) for N in range(61))
    rec = all(Phi(N, s)[0] == r(Phi(N, s)[1]-2)*r(Phi(N, s)[1]-1)*Phi(N-3, s)[0] for N in range(3, 41) for s in (5, 9))
    print(f'(3) Phi(N)=0 exactly for N=/=2 mod 3: {z1};  Phi\'(N)=0 exactly for N=/=0 mod 3: {z2} (N<=60);  three-step recurrence (3<=N<=40): {rec}')
    n = c4 = c5 = c6 = 0
    for p in primerange(11, PMAX):
        n += 1; m = p//4; P2 = p*p
        if p % 4 == 1:
            K = (m-1)//2; js = Fr(p, 12)
            a = lambda nn: Fr(comb(nn-1, m-nn)*(4*nn+m)*(-36)**nn, comb(m+nn, m+1)) if m-nn <= nn-1 else Fr(0)
            c = Fr(factorial(m-1)*factorial(m+1)*(-36)**m, factorial(2*m))
            ex = lambda kk: c*(-1)**kk*rf(Fr(-2*m), kk)*rf(Fr(1-m), 2*kk)*(5*m-4*kk)/(rf(Fr(1), kk)*rf(Fr(1-m), kk)**2*Fr(-36)**kk)
            rng = range(0, m)
        else:
            K = (m-2)//2; js = Fr(p, 12)-Fr(1, 2)
            a = lambda nn: Fr((nn-1)*comb(nn-2, m-nn)*(4*nn+m+1)*(-36)**nn, comb(m+nn+1, m+2)) if (nn >= 2 and m-nn <= nn-2) else Fr(0)
            c = Fr(factorial(m+2)*factorial(m-2)*(1-m)**2*(-36)**m, factorial(2*m+1))
            ex = lambda kk: c*(-1)**kk*rf(Fr(-2*m-1), kk)*rf(Fr(2-m), 2*kk)*(5*m+1-4*kk)/(rf(Fr(1), kk)*rf(Fr(1-m), kk)**2*Fr(-36)**kk)
            rng = range(0, m-1)
        c4 += all(a(m-kk) == ex(kk) for kk in rng)
        cc = red(c*Fr(-1, 4), p)
        c5 += all(red(a(m-kk), p) == cc*red(F(kk, js), p) % p for kk in range(K+1)) and all(a(m-kk) == 0 for kk in range(K+1, m))
        h, SA, SigA, SigB, Y, g = pieces(p)
        G = pow(gam(1, 4, p), 4, p); LA = (-pow(G, -1, p)) % p if p % 4 == 1 else G*pow(24, -1, p) % p
        c6 += vp(SA, p) >= 1 and red(SA/p, p) == LA
    print(f'(4) exact binomial forms: {c4}/{n};  (5) termwise == c F(k, j*) mod p and truncation: {c5}/{n};  (6) S_A == p L_A mod p^2: {c6}/{n}   (11<=p<{PMAX})')
