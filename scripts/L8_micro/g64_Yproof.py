# (G64) wave 5, task 1 (2026-12-30): the law for Y_p.  Round 8: the dual form of Y_p modulo p.
#  With t = h-2u (parity of h) and t = h-1-2v (other parity):
#   c_{h-2u} * tail_{h-2u}  == alpha * wA(u-1) * P_A(u)                      (1 <= u <= floor(h/2)),
#   -c_{h-1-2v} * head_{h-1-2v} == beta * wB(v) * sum_{v<=k<=K_B} R_B(k)       (0 <= v <= K_B = floor((h-1)/2)),
#  where wA(r) = 16^r/((2r+1)^2 C(2r,r)^2) (== C(h-1,r)^-2), wB(v) = C(2v,v)^2/16^v (== C(h,v)^2),
#   P_A(u) = sum_{k<u} (8k+1)(1/4)_k(1/2)_k(3/4)_k/(k!^3 9^k)   (Ramanujan's level-4 series, sum 2 sqrt3/pi),
#   R_B(k) = (8k+5) k!(3/4)_k(5/4)_k/((3/2)_k^3 9^k)              (the series of prop:L8SBproved, sum pi sqrt3),
#   alpha = T_A G/4, beta = T_A G/24 (p==1);  alpha = 6 T_A/G, beta = T_A/G (p==3);  T_A = (4h+1)W_h, G = Gamma_p(1/4)^4.
#  Hence Y_p == alpha*sum_u wA(u-1)P_A(u) - beta*sum_v wB(v)P_B(v) (mod p), P_B(v) = sum_{k<v} R_B(k) (as S_B == 0),
#  and this is == -q_p(2)/2 (prop:L8Ypequiv).  All checked termwise at 11 <= p < PMAX.
import sys
from fractions import Fraction as Fr
from math import comb
from sympy import primerange
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from g64_gamma_split import red, gam, pieces
def rf(a, n):
    r = Fr(1)
    for i in range(n): r *= a+i
    return r
def RA(k): return (8*k+1)*rf(Fr(1, 4), k)*rf(Fr(1, 2), k)*rf(Fr(3, 4), k)/(rf(Fr(1), k)**3*9**k)
def RB(k): return (8*k+5)*rf(Fr(1), k)*rf(Fr(3, 4), k)*rf(Fr(5, 4), k)/(rf(Fr(3, 2), k)**3*9**k)
def wA(r): return Fr(16**r, (2*r+1)**2*comb(2*r, r)**2)
def wB(v): return Fr(comb(2*v, v)**2, 16**v)
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    # the WZ pair for Ramanujan's series in the same family: F_R(k,j) = (8k+1-6j)(1/2)_k(1/2-3j)_{2k}/(k!(1-j)_k^2 36^k),
    # r_R(j) = (6j+1)(6j+5)/(36 j^2), certificate 36k(2k-1)(k-j)^2/((2k+c-3)(2k+c-2)(2k+c-1)(8k+1-6j)), c = 1/2-3j
    from sympy import symbols, Rational, factor, together
    k, j = symbols('k j'); c = Rational(1, 2)-3*j; sr = (6*j+1)*(6*j+5)/(36*j**2)
    rho = (8*k-5-6*j)/(8*k+1-6*j)*(c-3)*(c-2)*(c-1)/((c+2*k-3)*(c+2*k-2)*(c+2*k-1))*((k-j)/(-j))**2
    kr = (8*k+9-6*j)/(8*k+1-6*j)*(k+Rational(1, 2))*(c+2*k)*(c+2*k+1)/((k+1)*(1-j+k)**2*36)
    Rc = lambda kk: 36*kk*(2*kk-1)*(kk-j)**2/((2*kk+c-3)*(2*kk+c-2)*(2*kk+c-1)*(8*kk+1-6*j))
    print('WZ pair for Ramanujan\'s level-4 series at 1/9 (rational identity):', factor(together(rho - sr - sr*(Rc(k+1)*kr - Rc(k)))) == 0)
    n = cA = cB = cY = cW = 0
    for p in primerange(11, PMAX):
        n += 1; h = (p-1)//2; KB = (h-1)//2
        W = [Fr(1), Fr(1)]
        for s in range(2, h+1): W.append(W[s-2]*Fr(9*(2*s-3)**3, 4*(s-1)*s*(2*s-1)))
        pre = Fr(p-1, 4**h); c = [pre*Fr(comb(h-1, t)*3**t, (2*t+1)**3)/W[t] for t in range(h)]
        head = [Fr(0)]*(h+1)
        for t in range(h+1): head[t] = (head[t-2] if t >= 2 else 0)+(4*t+1)*W[t]
        SA = head[h]; G = pow(gam(1, 4, p), 4, p); Gi = pow(G, -1, p); TA = red((4*h+1)*W[h], p)
        al = TA*G*pow(4, -1, p) % p if p % 4 == 1 else 6*TA*Gi % p
        be = TA*G*pow(24, -1, p) % p if p % 4 == 1 else TA*Gi % p
        PA = [Fr(0)]
        for k in range(h): PA.append(PA[-1]+RA(k))
        RBs = [RB(k) for k in range(KB+1)]
        cA += all(red(c[h-2*u]*(SA-head[h-2*u]), p) == al*red(wA(u-1)*PA[u], p) % p for u in range(1, h//2+1))
        cB += all(red(-c[h-1-2*v]*head[h-1-2*v], p) == be*red(wB(v)*sum(RBs[v:]), p) % p for v in range(KB+1))
        cW += all(red(wA(r), p) == pow(comb(h-1, r)**2, -1, p) and red(wB(r), p) == comb(h, r)**2 % p for r in range(h))
        D = (al*red(sum(wA(u-1)*PA[u] for u in range(1, h//2+1)), p) - be*red(sum(wB(v)*sum(RBs[:v]) for v in range(KB+1)), p)) % p
        q2 = ((pow(2, p-1, p*p)-1)//p) % p
        _, _, _, _, Y, _ = pieces(p)
        cY += D == red(Y, p) and D == (-q2*pow(2, -1, p)) % p
    print(f'parity-h part termwise: {cA}/{n};  other parity termwise: {cB}/{n};  weights == C(h-1,r)^-2, C(h,v)^2: {cW}/{n};  dual form == Y_p == -q_p(2)/2 mod p: {cY}/{n}   (11<=p<{PMAX})')
