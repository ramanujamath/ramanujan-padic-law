# (H_z) at 1/8748 (Leg54, 17+160n): split of the micro double sum into the deformation part D and the good-side part E.
#   g(w) = -(1-p)(80/81)^h/(108(1/2+w)) sum_{1<=j<=k<=h} (18+162(k+w)) w0^k 108^k (1/2+w)_k
#           (1/3+w+j)_{k-j}(2/3+w+j)_{k-j}(1+w)_{j-1}^3/((1+w)_k^3 (j-1)!),   w0 = -1/8640,
#   D = (g(-p/2) - g(0))/p,  E = (g(0) - T_1)/p  (mod p),  so  (H_z): Yhat == (2/p)(T_1 - g(-p/2)) == -2(D+E).
# Laws (found by lattice reduction on 13<=p<260 in an independent basis; checked here on all primes 13<=p<PMAX):
#   180 D == -[216q2+432q3-604q2^2+756q3^2+25q5^2-600q2q3-120q2q5-240q3q5+88Li(-2)+30Li(1/5)+20Li(-1/5)+3645 chi L]
#   180 E ==  [216q2+432q3-388q2^2+864q3^2+25q5^2-492q2q3-120q2q5-240q3q5-20Li(-2)+30Li(1/5)+20Li(-1/5)+171 chi L]
#   10(D+E) == 12q2^2+6q3^2+6q2q3-6Li(-2)-193 chi L,   chi = chi_{-3}(p), L = L(3-p, chi_{-3}).
import sys
from fractions import Fraction as Fr
from math import factorial
from sympy import primerange, kronecker_symbol as kr
sys.path.insert(0, '.')
from leg8748_micro import T1, L3, Li2, red

lam, z = 108, Fr(1, 8748); w0 = Fr(-1, 8640)
def poch(a, n):
    r = Fr(1)
    for t in range(n): r *= a+t
    return r
def g(p, eps):
    h = (p-1)//2; S = Fr(0)
    for k in range(1, h+1):
        base = (18+162*(k+eps))*w0**k*Fr(108)**k*poch(Fr(1, 2)+eps, k)/poch(1+eps, k)**3
        for j in range(1, k+1):
            S += base*poch(Fr(1, 3)+eps+j, k-j)*poch(Fr(2, 3)+eps+j, k-j)*poch(1+eps, j-1)**3/factorial(j-1)
    return -(1-p)*(1-lam*z)**h/(108*(Fr(1, 2)+eps))*S

def check(p):
    P2 = p*p; ge, g0, t1 = red(g(p, Fr(-p, 2)), P2), red(g(p, Fr(0)), P2), red(T1(p), P2)
    D, E = ((ge-g0) % P2)//p, ((g0-t1) % P2)//p
    inv = lambda a: pow(a % p, -1, p); q = lambda a: ((pow(a, p-1, P2)-1)//p) % p
    q2, q3, q5 = q(2), q(3), q(5); cL = kr(-3, p)*L3(p)
    l2, l5, lm5 = Li2(p-2, p), Li2(inv(5), p), Li2(p-inv(5), p)
    five = 25*q5*q5-120*q2*q5-240*q3*q5+30*l5+20*lm5
    okD = (180*D+216*q2+432*q3-604*q2*q2+756*q3*q3-600*q2*q3+88*l2+3645*cL+five) % p == 0
    okE = (180*E-(216*q2+432*q3-388*q2*q2+864*q3*q3-492*q2*q3-20*l2+171*cL+five)) % p == 0
    okH = (10*(D+E)-(12*q2*q2+6*q3*q3+6*q2*q3-6*l2-193*cL)) % p == 0
    return okD, okE, okH

if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    P = list(primerange(13, PMAX)); R = [check(p) for p in P]
    for i, nm in enumerate(['D law', 'E law', 'D+E (H_z) law']):
        print(f'{nm}: {sum(r[i] for r in R)}/{len(P)} primes 13<=p<{PMAX}')
