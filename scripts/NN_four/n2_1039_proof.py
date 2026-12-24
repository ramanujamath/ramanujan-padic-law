"""(N2) for (10,3,9) (thm:N21039, lem:MTident) and the reduction of (N1) for (10,3,9) to three
binomial-harmonic sums (prop:N11039red, obs:N11039sums), sec/digits.tex after obs:NNsingle.
 (1) lem:MTident: C(2n,n) sum_{k<=n} t^{k-1}/(k C(2k,k)) = sum_k C(2n,n-k) u_k(t-2)/k, symbolically n<16, and at t=1 exactly n<80;
 (2) the steps of thm:N21039 at every prime 5<=p<PMAX: S = sum_j p j!^2/(2j+1)! == 2p sum_{k<p} 1/(kC(2k,k)) + 2/C(2p,p),
     C(2p,p-k) == -2p(-1)^k/k mod p^2, E = -sum_{k<p}(-1)^k (k/3)/k^2 == chi(H2_{p/6}/18 - H2_{p/3}/9) == 3L/4 mod p, S == chi + 3/2 p^2 L mod p^3;
 (3) A0=sum C(2k,k) == chi-3p^2L (mod p^3), A1=sum C(2k,k)H_k == -chi lam_3 - 2pL (mod p^2),
     A2a=sum C(2k,k)H_k^2 == chi q3^2 - L/2, A2b=sum C(2k,k)H2_k == -3L/2 (mod p), u_{p-1} == A0-2pA1+p^2(2A2a-A2b) (mod p^3),
     and u_{p-1} == chi 9^{p-1}(1+3/2 chi p^2 L) (mod p^3), at 11<=p<PMAX."""
import sys
from fractions import Fraction as Fr
from math import comb
import sympy as sp
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
def primes(lo, hi):
    return [q for q in range(max(lo, 2), hi) if all(q % r for r in range(2, int(q ** .5) + 1))]
def leg3(k): return (0, 1, -1)[k % 3]
def Lm3(p):
    chi = 1 if p % 3 == 1 else -1
    h = sum(pow(i * i, -1, p) for i in range(1, p // 3 + 1)) % p
    return h * 2 * chi * pow(9, -1, p) % p, chi   # H2_{p/3} == 9/2 chi L
def lam(x, p):
    M = p ** 4; y = pow(x, p - 1, M) - 1; s = 0; t = 1
    for k in range(1, 6):
        t = t * y % M; s = (s + (-1) ** (k - 1) * t * pow(k, -1, M)) % M
    return (s // p) % (p * p)

# (1)
t = sp.symbols('t')
def u(k, x):
    a, b = 0, 1
    if k == 0: return 0
    for _ in range(k - 1): a, b = b, sp.expand(x * b - a)
    return b
ok1 = all(sp.expand(comb(2*n, n)*sum(t**(k-1)/sp.Integer(k*comb(2*k, k)) for k in range(1, n+1))
                    - sum(comb(2*n, n-k)*u(k, t-2)/sp.Integer(k) for k in range(1, n+1))) == 0 for n in range(1, 16))
ok2 = all(comb(2*n, n)*sum(Fr(1, k*comb(2*k, k)) for k in range(1, n+1)) == sum(Fr(comb(2*n, n-k)*leg3(k), k) for k in range(1, n+1)) for n in range(1, 80))
say('(1) lem:MTident symbolic n<16:', ok1, '; at t=1 exact n<80:', ok2)

# (2)
tot = good = 0
for p in primes(5, min(PMAX, 400)):
    M = p ** 3; L, chi = Lm3(p)
    S = sum(Fr(p, (2*j+1)*comb(2*j, j)) for j in range(p))
    S2 = 2*p*sum(Fr(1, k*comb(2*k, k)) for k in range(1, p)) + Fr(2, comb(2*p, p))
    c1 = (S == S2)
    c2 = all((comb(2*p, p-k) + 2*p*(-1)**k*pow(k, -1, p*p)) % (p*p) == 0 for k in range(1, p))
    E = sum(-(-1)**k*leg3(k)*pow(k*k, -1, p) for k in range(1, p)) % p
    H6 = sum(pow(i*i, -1, p) for i in range(1, p//6+1)); H3 = sum(pow(i*i, -1, p) for i in range(1, p//3+1))
    c3 = (E - chi*(H6*pow(18, -1, p) - H3*pow(9, -1, p))) % p == 0 and (E - 3*L*pow(4, -1, p)) % p == 0
    Sm = S.numerator * pow(S.denominator, -1, M) % M
    c4 = (Sm - chi - p*p*3*L*pow(2, -1, p)) % M == 0
    tot += 1; good += c1 and c2 and c3 and c4
say('(2) steps of thm:N21039 and (N2\'_1039), 5<=p<%d:' % min(PMAX, 400), good, '/', tot)

# (3)
res = dict(A0=0, A1=0, A2a=0, A2b=0, u=0, law=0); tot = 0
for p in primes(11, PMAX):
    M = p ** 3; L, chi = Lm3(p); q3 = ((pow(3, p-1, p*p) - 1)//p) % p; l3 = lam(3, p)
    H = H2 = 0; A0 = A1 = A2a = A2b = 0
    for k in range(p):
        if k > 0:
            H = (H + pow(k, -1, M)) % M; H2 = (H2 + pow(k*k, -1, M)) % M
        ck = comb(2*k, k) % M
        A0 = (A0 + ck) % M; A1 = (A1 + ck*H) % M; A2a = (A2a + ck*H*H) % M; A2b = (A2b + ck*H2) % M
    uu = sum(comb(p-1, k)**2*comb(2*k, k) for k in range(p)) % M
    res['A0'] += (A0 - chi + 3*p*p*L) % M == 0
    res['A1'] += (A1 + chi*l3 + 2*p*L) % (p*p) == 0
    res['A2a'] += (A2a - chi*q3*q3 + L*pow(2, -1, p)) % p == 0
    res['A2b'] += (A2b + 3*L*pow(2, -1, p)) % p == 0
    res['u'] += (uu - (A0 - 2*p*A1 + p*p*(2*A2a - A2b))) % M == 0
    res['law'] += (uu - chi*pow(9, p-1, M)*(1 + 3*chi*p*p*L*pow(2, -1, p))) % M == 0
    tot += 1
say('(3) at the', tot, 'primes 11<=p<%d:' % PMAX, res)
open('/home/claude/ramanujan-padic-law/data/anomalous/outside/n2_1039_proof.txt', 'w').write('\n'.join(out) + '\n')
