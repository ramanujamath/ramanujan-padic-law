#!/usr/bin/env python3
"""alpha_p for (17,6,72): checks for prop:f72alphared and lem:f72W.

u_n: n^2 u_n = (17n^2-17n+6)u_{n-1} - 72(n-1)^2 u_{n-2}, u_0=1, u_1=6.
alpha_p = (v_p - v_1)/p^2 == 2(u_p-u_1)/p^2 (mod p), v_n = C(2n,n)u_n.
Checks (all exact integer / modular arithmetic):
 (1) Gorodetsky's multinomial form of u_n for n<=6.
 (2) (u_p-u_1)/p^2 == -8*Sigma_T + 12*A  (mod p), 5<=p<PMAX2,
     Sigma_T = sum_{w1+w2+w3=p, w_i>=1} prod (2w_i-1)!/w_i!,  A = sum_{j<=h} (-1)^j/j^2.
 (3) the steps of the evaluation Sigma_T == A - W (mod p), W = W3 - W1.
 (4) W1 == q2^2/2 + A/2 and the full-range sum Y1 == q2^2 (mod p).
 (5) W3 == q2^2/2 + (45/8) chi_{-3}(p) L(3-p,chi_{-3}) (mod p), 5<=p<PMAX5 (numerical only).
 (6) alpha_p == 16 W3 - 8 q2^2 and alpha_p == 90 chi L directly from u_p.
"""
import sys
from math import comb, factorial as F
from fractions import Fraction as Fr

PMAX2 = int(sys.argv[1]) if len(sys.argv) > 1 else 160
PMAX5 = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
def primes(a, b): return [q for q in range(a, b) if q > 1 and all(q % d for d in range(2, int(q**.5) + 1))]
def inv(x, p): return pow(x % p, p - 2, p)
def useq(N):
    a = [1, 6]
    for n in range(2, N):
        a.append(((17*n*n - 17*n + 6)*a[-1] - 72*(n-1)**2*a[-2]) // (n*n))
    return a
out = []
def log(s): print(s); out.append(s)

# (1) Gorodetsky (1.8)
def vecs(n): return [(i, j, n-i-j) for i in range(n+1) for j in range(n+1-i)]
def mult(n, v): return F(n)//(F(v[0])*F(v[1])*F(v[2]))
def gor(n):
    V = vecs(n); s = 0
    for a in V:
        for b in V:
            for c in V:
                for d in V:
                    e = []
                    for i in range(3):
                        r = 2*n - a[i] - b[i] - c[i] - d[i]
                        if r < 0 or r % 2: break
                        e.append(r//2)
                    else:
                        if sum(e) == n:
                            s += mult(n,a)*mult(n,b)*mult(n,c)*mult(n,d)*mult(n,e)*(-1)**(a[0]+b[1]+c[2])
    return s
U = useq(max(PMAX2, 720) + 2)
ok1 = all(gor(n) == U[n] for n in range(7))
log(f"(1) Gorodetsky form = u_n for n<=6: {ok1}")

def chiL(p):  # chi_{-3}(p) L(3-p,chi_{-3}) == (2/9) H^{(2)}_{floor(p/3)} (mod p)
    return sum(inv(k*k, p) for k in range(1, p//3 + 1)) * 2 * inv(9, p) % p

# (2), (3)
bad2 = bad3 = 0; P2 = primes(5, PMAX2)
for p in P2:
    h = (p-1)//2
    fac = [1]*(2*p)
    for i in range(1, 2*p): fac[i] = fac[i-1]*i % p
    t = lambda w: fac[2*w-1]*inv(fac[w], p) % p if 2*w-1 < p else 0
    ST = sum(t(w1)*t(w2)*t(p-w1-w2) for w1 in range(1, p) for w2 in range(1, p-w1)) % p
    A = sum((-1)**j*inv(j*j, p) for j in range(1, h+1)) % p
    lhs = ((U[p]-6)//p**2) % p
    if lhs != (-8*ST + 12*A) % p: bad2 += 1
    # step (i): binomial form of T
    a = 0
    for w1 in range(1, h+1):
        for w2 in range(1, h+1):
            w3 = p - w1 - w2
            if 1 <= w3 <= h:
                a += (-1)**w3*comb(h,w1)*comb(h,w2)*comb(h,w3)*inv(w1*w2*comb(w1+w2,w1), p)
    a = -a*inv(2, p) % p
    # step (ii): 2(-1)^h sum_n C(h,n) J_{n-1}/n
    b = 2*(-1)**h*sum(comb(h,n)*inv(n,p)*sum(comb(n-1,i)*inv(2*i+1,p) for i in range(n)) for n in range(1,h+1)) % p
    # step (iii): (-1)^h sum_n (-1)^n S_{n-1}/n^2, S_m = sum_{j<=m} C(2j,j)/2^j
    S = 0; c = 0
    for n in range(1, h+1):
        S = (S + comb(2*(n-1), n-1)*inv(2**(n-1), p)) % p
        c = (c + (-1)**n*S*inv(n*n, p)) % p
    c = (-1)**h*c % p
    # step (iv)/(v): A - W, W = sum_{i<=N<=h} (-1)^N (3^i-1)/(iN)
    W = 0; lam = 0
    for N in range(1, h+1):
        lam = (lam + (pow(3,N,p)-1)*inv(N,p)) % p
        W = (W + (-1)**N*inv(N,p)*lam) % p
    if not (ST == a == b == c == (A - W) % p): bad3 += 1
log(f"(2) (u_p-u_1)/p^2 == -8 Sigma_T + 12 A at {len(P2)} primes 5<=p<{PMAX2}: failures {bad2}")
log(f"(3) Sigma_T == step(i) == step(ii) == step(iii) == A - W at the same primes: failures {bad3}")
# exact identities used
okK = all(sum(Fr(comb(n,i),2*i+1) for i in range(n+1)) == Fr(4**n, (2*n+1)*comb(2*n,n))*sum(Fr(comb(2*j,j),2**j) for j in range(n+1)) for n in range(40))
log(f"    exact: K_n = sum_i C(n,i)/(2i+1) = 4^n/((2n+1)C(2n,n)) sum_j C(2j,j)/2^j, n<40: {okK}")
def Fh(m):
    E = [Fr(0)]
    for n in range(1, m+1): E.append(E[-1] + Fr((-1)**n, n*n))
    return sum(comb(m,j)*(-2)**j*E[j] for j in range(m+1))
okF = all(Fh(m) == -Fh(m-1) + Fr(1,m)*sum(Fr(3**i-1, i) for i in range(1,m+1)) for m in range(1, 40))
log(f"    exact: F_m = -F_(m-1) + (1/m) sum_(i<=m)(3^i-1)/i, F_m = sum_j C(m,j)(-2)^j E_j, m<40: {okF}")

# (4), (5), (6)
bad4 = bad5 = bad6 = 0; P5 = primes(5, PMAX5)
for p in P5:
    h = (p-1)//2
    q2 = (pow(2,p-1,p*p)-1)//p % p
    A = sum((-1)**j*inv(j*j,p) for j in range(1,h+1)) % p
    W1 = W3 = Hn = T3 = 0
    for N in range(1, h+1):
        Hn = (Hn + inv(N,p)) % p; T3 = (T3 + pow(3,N,p)*inv(N,p)) % p
        s = (-1)**N*inv(N,p); W1 = (W1 + s*Hn) % p; W3 = (W3 + s*T3) % p
    Y1 = 0; Hn = 0
    for N in range(1, p):
        Hn = (Hn + inv(N,p)) % p; Y1 = (Y1 + (-1)**N*inv(N,p)*Hn) % p
    L2half = sum(inv(pow(2,k,p)*k*k, p) for k in range(1,p)) % p
    if not (W1 == (q2*q2 + A)*inv(2,p) % p and Y1 == q2*q2 % p == (-2*L2half) % p and Y1 == (2*W1 - A) % p): bad4 += 1
    cL = chiL(p)
    if W3 != (q2*q2*inv(2,p) + 45*inv(8,p)*cL) % p: bad5 += 1
    if p < len(U):
        al = 2*((U[p]-6)//p**2) % p
        if not (al == (16*W3 - 8*q2*q2) % p == 90*cL % p): bad6 += 1
log(f"(4) W1 == q2^2/2 + A/2, Y1 == 2W1 - A == -2 Li_2(1/2) == q2^2 at {len(P5)} primes 5<=p<{PMAX5}: failures {bad4}")
log(f"(5) W3 == q2^2/2 + (45/8) chi L at the same primes: failures {bad5}")
log(f"(6) alpha_p == 16 W3 - 8 q2^2 == 90 chi L from u_p, primes 5<=p<{len(U)}: failures {bad6}")
import os
d = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'anomalous', 'outside')
os.makedirs(d, exist_ok=True)
open(os.path.join(d, 'f72_alpha_reduction.txt'), 'w').write('\n'.join(out) + '\n')
