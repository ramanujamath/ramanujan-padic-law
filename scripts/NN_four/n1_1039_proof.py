"""(N1) for (10,3,9): lem:Tpm1, lem:A2sums, thm:N11039 (sec/digits.tex, after prop:N11039red).
 (1) Newton coefficients: sum_i (-1)^{j-i} C(j,i) H2_i = (-1)^{j-1} H_j/j, same for H_i^2 = (-1)^j (H_j-2/j)/j (exact, j<=40);
 (2) lem:Tpm1 in Z[w]/p^3 (w^2=-1-w): D(zeta) == -L2(1-zeta) mod p, MT11 Thm 4.3 value of L2(1-zeta), the class-sum and
     Lehmer steps, and T_{p-1} = sum C(p-1,k)^2 w^{2p-2-k} == chi 3^{p-1} - p^2 L/2 mod p^3, 7<=p<400;
 (3) lem:A2sums: MT11 (36) at t=1, (41) at t=3, sum C(2k,k)H2_k == -chi X, sum C(2k,k)H_k^2 == chi(X-2X1), X1 == -q3^2/2+chi L,
     and the two weight-two laws, 7<=p<300;
 (4) thm:N11039: u_{p-1} == 2T_{p-1} - A0 + p^2 A2a and the law for u_{p-1} mod p^3, 7<=p<300."""
import sys
from fractions import Fraction as Fr
from math import comb
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
def primes(lo, hi):
    return [q for q in range(max(lo, 2), hi) if all(q % r for r in range(2, int(q ** .5) + 1))]
def Lm3(p):
    chi = 1 if p % 3 == 1 else -1
    h = sum(pow(i * i, -1, p) for i in range(1, p // 3 + 1)) % p
    return h * 2 * chi * pow(9, -1, p) % p, chi
def H(n, s=1): return sum(Fr(1, i ** s) for i in range(1, n + 1))
# (1)
ok = all(sum((-1)**(j-i)*comb(j, i)*H(i, 2) for i in range(j+1)) == (-1)**(j-1)*H(j)/j and
         sum((-1)**(j-i)*comb(j, i)*H(i)**2 for i in range(j+1)) == (-1)**j*(H(j)-Fr(2, j))/j for j in range(1, 41))
say('(1) Newton coefficients j<=40:', ok)
# (2)
def mul(x, y, M): a, b = x; c, d = y; return ((a*c-b*d) % M, (a*d+b*c-b*d) % M)
def add(x, y, M): return ((x[0]+y[0]) % M, (x[1]+y[1]) % M)
def sc(s, x, M): return (s*x[0] % M, s*x[1] % M)
def pw(x, n, M):
    r = (1, 0)
    while n:
        if n & 1: r = mul(r, x, M)
        x = mul(x, x, M); n >>= 1
    return r
W = (0, 1); Z = (-1, -1)
res = dict(D=0, MT43=0, classes=0, lehmer=0, T=0); tot = 0
for p in primes(7, 400):
    L, chi = Lm3(p); q3 = ((pow(3, p-1, p*p)-1)//p) % p; m = p//3; M2 = p*p
    x = (2, 1); L2 = (0, 0); xp = (1, 0)
    for k in range(1, p):
        xp = mul(xp, x, p); L2 = add(L2, sc(pow(k*k, -1, p), xp, p), p)
    i3 = (1, 2)
    pred = add(sc(-q3*q3*pow(16, -1, p) % p, add((3, 0), sc(chi, i3, p), p), p), sc(pow(4, -1, p)*L % p, add((3*chi, 0), sc(-1, i3, p), p), p), p)
    res['MT43'] += L2 == pred
    D = (0, 0); Hh = 0; zp = (1, 0)
    for j in range(1, p):
        zp = mul(zp, Z, p); D = add(D, sc(Hh*pow(j, -1, p) % p, zp, p), p); Hh = (Hh+pow(j, -1, p)) % p
    res['D'] += add(D, L2, p) == (0, 0)
    c = [sum(pow(i, -1, M2) for i in range(1, p) if i % 3 == a) % M2 for a in range(3)]
    d = [sum(pow(i*i, -1, p) for i in range(1, p) if i % 3 == a) % p for a in range(3)]
    d0 = d[0]
    if p % 3 == 1: okc = (c[1]+c[0]+p*d0) % M2 == 0 and (c[2]-p*d0) % M2 == 0 and d[1] == d0 and (d[2]+2*d0) % p == 0
    else: okc = (c[2]+c[0]+p*d0) % M2 == 0 and (c[1]-p*d0) % M2 == 0 and d[2] == d0 and (d[1]+2*d0) % p == 0
    res['classes'] += okc and (d0 - chi*L*pow(2, -1, p)) % p == 0 and (c[0]-sum(pow(i, -1, M2) for i in range(1, m+1))*pow(3, -1, M2)) % M2 == 0
    M3 = p**3; Q = ((pow(3, p-1, p**4)-1)//p) % M2
    Hm = sum(pow(i, -1, M3) for i in range(1, m+1)) % M3
    res['lehmer'] += (2*p*Hm*pow(3, -1, M3) - (-p*Q + p*p*q3*q3*pow(2, -1, M3) - chi*p*p*L)) % M3 == 0
    s = (0, 0)
    for k in range(p): s = add(s, sc(comb(p-1, k)**2 % M3, pw(W, (2*p-2-k) % 3, M3), M3), M3)
    res['T'] += s == ((chi*pow(3, p-1, M3)-p*p*L*pow(2, -1, p)) % M3, 0)
    tot += 1
say('(2) lem:Tpm1 steps at the', tot, 'primes 7<=p<400:', res)
# (3), (4)
def lucas_v(x, y, n, M):
    a, b = 2, x % M
    if n == 0: return a
    for _ in range(n-1): a, b = b, (x*b-y*a) % M
    return b
res = dict(MT36=0, MT41=0, rel=0, X1=0, A2a=0, A2b=0, uT=0, ulaw=0); tot = 0
for p in primes(7, 300):
    M = p**3; L, chi = Lm3(p); q3 = ((pow(3, p-1, M)-1)//p) % p
    Hk = [0]*p; H2 = [0]*p
    for k in range(1, p): Hk[k] = (Hk[k-1]+pow(k, -1, M)) % M; H2[k] = (H2[k-1]+pow(k*k, -1, M)) % M
    cc = [comb(2*k, k) % M for k in range(p)]
    A0 = sum(cc) % M; A2a = sum(cc[k]*Hk[k]*Hk[k] for k in range(p)) % p; A2b = sum(cc[k]*H2[k] for k in range(p)) % p
    X = sum(cc[j]*pow(3, -j, p)*Hk[j]*pow(j, -1, p) for j in range(1, p)) % p
    X1 = sum(cc[j]*pow(3, -j, p)*pow(j*j, -1, p) for j in range(1, p)) % p
    uk = lambda k: [0, 1, 1, 0, -1, -1][k % 6]
    res['MT36'] += (A2b+2*sum(uk(k)*pow(k*k, -1, p) for k in range(1, p))) % p == 0
    lhs = sum(cc[k]*pow(3, p-k, p)*pow(k*k, -1, p) for k in range(1, p))*pow(2, -1, p) % p
    num = (lucas_v(-1, 1, p, M)+2*lucas_v(3, 3, p, M)-pow(3, p, M)-2) % M
    res['MT41'] += num % (p*p) == 0 and (lhs-(num//(p*p)+sum(lucas_v(-1, 1, k, p)*pow(k*k, -1, p) for k in range(1, p)))) % p == 0
    res['rel'] += (A2b+chi*X) % p == 0 and (A2a-chi*(X-2*X1)) % p == 0
    res['X1'] += (X1+q3*q3*pow(2, -1, p)-chi*L) % p == 0
    res['A2a'] += (A2a-chi*q3*q3+L*pow(2, -1, p)) % p == 0
    res['A2b'] += (A2b+3*L*pow(2, -1, p)) % p == 0
    T = [1, 1]+[0]*p
    for mm in range(2, p): T[mm] = ((2*mm-1)*T[mm-1]+3*(mm-1)*T[mm-2])*pow(mm, -1, M) % M
    u = sum(comb(p-1, k)**2*comb(2*k, k) for k in range(p)) % M
    res['uT'] += (u-(2*T[p-1]-A0+p*p*A2a)) % M == 0
    res['ulaw'] += (u-chi*pow(9, p-1, M)-3*p*p*L*pow(2, -1, p)) % M == 0
    tot += 1
say('(3),(4) at the', tot, 'primes 7<=p<300:', res)
open('/home/claude/ramanujan-padic-law/data/anomalous/outside/n1_1039_proof.txt', 'w').write('\n'.join(out) + '\n')
