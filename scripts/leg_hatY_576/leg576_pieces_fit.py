# Laws for the two harmonic pieces of A_p (Remark after prop:leg576Fp), Leg32 at 1/576:
#   A'_p  = sum c_M (H_{M-1}/2) S_M,  A''_p = sum c_M sum_j w_{M,j} H_j,
#   c_M = 2(-1)^M/(M binom(h,M)),  w_{M,j} = 2^j binom(2M-1,j) binom(h,j),  S_M = sum_{j<M} w_{M,j}.
#   A'  = 2 q2^2 - 3 Li2(-2) - 3 Li2(2/3),   A'' = 2 q2^2 - 4 Li2(-2) - 6 Li2(2/3) + 8 chi_{-4}(p) L(3-p,chi_{-4})  (mod p)
# Usage: python3 leg576_pieces_fit.py PMIN PMAX
import sys
from sympy import primerange, binomial as C, bernoulli, Rational
def Li2(x, p): return sum(pow(x, k, p)*pow(k, -2, p) for k in range(1, p)) % p
def L4(p):
    n = p-2; v = -Rational(4)**(p-3)*(bernoulli(n, Rational(1, 4))-bernoulli(n, Rational(3, 4)))/(p-2)
    return int(v.p*pow(int(v.q), -1, p)) % p
lo, hi = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (7, 300)
bad = []
for p in primerange(max(lo, 7), hi):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    Hn = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p)
    A1 = A2 = 0
    for M in range(1, h+1):
        c = 2*(-1)**M*inv(M*int(C(h, M) % p)); s1 = s2 = 0
        for j in range(M):
            w = pow(2, j, p)*int(C(2*M-1, j) % p)*int(C(h, j) % p); s1 += w; s2 += w*Hn[j]
        A1 += c*s1*Hn[M-1]*inv(2); A2 += c*s2
    q2 = ((pow(2, p-1, p*p)-1)//p) % p; chi = 1 if p % 4 == 1 else -1
    lm2, l23 = Li2(p-2, p), Li2(2*inv(3), p)
    if (A1-(2*q2*q2-3*lm2-3*l23)) % p: bad.append(("A'", p))
    if (A2-(2*q2*q2-4*lm2-6*l23+8*chi*L4(p))) % p: bad.append(("A''", p))
print(lo, '<= p <', hi, ' failures:', bad)
