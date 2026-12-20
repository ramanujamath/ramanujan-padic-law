"""L9: proofs of (Y2), (B1), (B2) (lem:L9toLeg54(4), lem:leg54SP, lem:L9B12 in manuscript/journal/sec/digits.tex).

Checks, exactly in Q, for 11 <= p < 60:
 (a) lem:leg54SP: S_P = sum_{r=1}^{p-1} G_r(-P)/(P-r), G_r(x) = (1/3+x)_r(2/3+x)_r/(1+x)_r^2, satisfies
     S_P == s0 + P s1 - P^2 s2 (mod p^3) at P = p/3 and P = 2p/3 (the Leg54 forward-sum formula, now at non-integral multiples of p);
 (b) lem:L9B12: p^3 y_{kp} = (-1)^{k-1} 3^{kp} (1/k^3 + p/(3k^2) S_{kp/3}) exactly, k = 1, 2,
     y the solution of k^2 y_k + 27(k-1)(k-2) y_{k-3} = (-1)^{k-1} 3^k/k, y_0 = 0;
 (c) (B1) p^3 y_p == 3 + 2/3 p^3 B and (B2) p^3 y_{2p} == -9/8 - 2 p^3 B (mod p^4), B = B_{p-3};
 (d) lem:L9toLeg54(4): J' = sum G_r (3H_{3r}-H_r)/r^2 == 2Y - 2H^(3)_M, sum G_r H_r/r^2 == Y, and (Y2) Y2 == 8/3 B (mod p)
     (full harmonic numbers, M = floor(p/3), Y = sum_{r<=M} t(M,r) H_r/r^2).
Also the polynomial identity in k of the last step of lem:L9B12 (sympy)."""
import sys
from fractions import Fraction as Fr
from sympy import bernoulli, primerange, symbols, Rational, expand, factor

def vp(x, p):
    if x == 0: return 10**6
    n, d, v = x.numerator, x.denominator, 0
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v

def Gx(u, x):
    g = Fr(1)
    for i in range(u): g *= (Fr(1, 3)+x+i)*(Fr(2, 3)+x+i)/(1+x+i)**2
    return g

def ylist(N):
    y = [Fr(0)]*(N+1)
    for k in range(1, N+1):
        prev = y[k-3] if k >= 3 else Fr(0)
        y[k] = (Fr((-1)**(k-1)*3**k, k) - 27*(k-1)*(k-2)*prev)/k**2
    return y

def t(n, r):  # (-1)^r C(n,r) C(n+r,r)
    from math import comb
    return (-1)**r*comb(n, r)*comb(n+r, r)

P_, q_, B_, k_ = symbols('p q B k')
s0 = -3*q_+Rational(3, 2)*P_*q_**2-P_**2*q_**3-Rational(52, 27)*P_**2*B_
s1 = Rational(9, 2)*q_**2-Rational(9, 2)*P_*q_**3+Rational(26, 3)*P_*B_
s2 = Rational(9, 2)*q_**3+Rational(8, 3)*B_
e = k_*P_/3
binom = 1+k_*P_*q_+k_*(k_-1)/2*P_**2*q_**2+k_*(k_-1)*(k_-2)/6*P_**3*q_**3
ex = expand(binom*(1+e*(s0+e*s1-e**2*s2))-1-Rational(2, 9)*k_**3*P_**3*B_)
ex = sum(ex.coeff(P_, i)*P_**i for i in range(4))
print('last step of lem:L9B12, difference mod p^4 as polynomial in k:', factor(expand(ex)))

bad = []
pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 60
for p in primerange(11, pmax):
    q = Fr(3**(p-1)-1, p); B = Fr(bernoulli(p-3)); M = p//3
    y = ylist(2*p)
    H = [Fr(0)]*(3*p); H3 = [Fr(0)]*(3*p)
    for n in range(1, 3*p): H[n] = H[n-1]+Fr(1, n); H3[n] = H3[n-1]+Fr(1, n**3)
    G = [Gx(r, Fr(0)) for r in range(p)]
    res = {}
    for k in (1, 2):
        P = Fr(k*p, 3)
        S = sum(Gx(r, -P)/(P-r) for r in range(1, p))
        form = (-3*q+Fr(3, 2)*p*q*q-p*p*q**3-Fr(52, 27)*p*p*B+P*(Fr(9, 2)*q*q-Fr(9, 2)*p*q**3+Fr(26, 3)*p*B)-P*P*(Fr(9, 2)*q**3+Fr(8, 3)*B))
        res['SP%d' % k] = vp(S-form, p) >= 3
        res['id%d' % k] = (p**3*y[k*p] == (-1)**(k-1)*3**(k*p)*(Fr(1, k**3)+Fr(p, 3*k*k)*S))
    res['B1'] = vp(p**3*y[p]-3-Fr(2, 3)*p**3*B, p) >= 4
    res['B2'] = vp(p**3*y[2*p]+Fr(9, 8)+2*p**3*B, p) >= 4
    Jp = sum(G[r]*(3*H[3*r]-H[r])/r**2 for r in range(1, p))
    Y = sum(t(M, r)*H[r]/Fr(r)**2 for r in range(1, M+1))
    res['Jprime'] = vp(Jp-2*Y+2*H3[M], p) >= 1
    res['GHr2'] = vp(sum(G[r]*H[r]/r**2 for r in range(1, p))-Y, p) >= 1
    res['H3M'] = vp(H3[M]+4*B, p) >= 1
    res['Y2'] = vp(sum(G[r]*(H[3*r]-H[r])/r**2 for r in range(1, p))-Fr(8, 3)*B, p) >= 1
    print(p, ' '.join('%s:%s' % (a, 'ok' if b else 'FAIL') for a, b in res.items()))
    if not all(res.values()): bad.append(p)
print('failures:', bad)
