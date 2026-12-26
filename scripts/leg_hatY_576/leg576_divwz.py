"""A terminating WZ pair for the divergent series sum (3k+1)C(2k,k)^3(-8)^(-k), and (W_p) at 1/576 as a double sum
without partial sums (sec/digits.tex: lem:leg576divwz, prop:leg576Wdouble, obs:leg576divwz, rem:leg576divwzleft).
 (1) H(n,k) = (-8)^n (-1/2)^k (1/2)_n^2 (1/2)_{n-k} / ((n+k)! (n-k)!^2), F = (3n-k+1)H, G = (n+k)H:
     F(n,k-1)-F(n,k) = G(n+1,k)-G(n,k) as a rational identity (sympy) and exactly for n <= 30, 1 <= k <= n+3;
 (2) Z_{M-1} = sum_{k<=M} G(M,k) = (2M C(2M,M)/4^M) A_M, A_M = sum_{j<M} C(2M-1,j)C(2j,j)(-1/2)^j, exactly for M < 200;
 (3) Z_h - p C(2h,h)/4^h == 0 mod p^2 and Z_h == chi_{-4}(p) p mod p^2 for 5 <= p < PMAX; Z_{p-1} == chi p mod p^3
     (Guillera-Zudilin) for p < 400 (information only);
 (4) s_{M-1} = -2(-2)^M A_M / C(2M,M)^2 (lem:leg576dual), exactly for M < 150;
 (5) W(h) = 2 sum_{M<=h} C(h,M)(-16)^M A_M/(M C(2M,M)^2) exactly for h < 60, and at h = (p-1)/2 the double sum
     sum_{j<M<=h} Pi_M 4^M (M-1)!^2 C(2j,j)(-1/2)^j/(j!(2M-1-j)!) equals W(h); (W_p) through it for 5 <= p < PMAX;
 (6) negative checks quoted in rem:leg576divwzleft: the deformed sums s_m(y) at y = 1/7 satisfy a recurrence of order 3
     (degree 9) and none of order 2 of degree <= 9; it has no hypergeometric solution (sympy rsolve_hyper).
Usage: python3 leg576_divwz.py [PMAX] [OUTFILE]   (defaults 2000, data/anomalous/outside/leg_hatY_576_divwz.txt)."""
import sys, os
from fractions import Fraction as Fr
from math import comb, factorial
import sympy as sp

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(__file__), '..', '..', 'data', 'anomalous',
                                                         'outside', 'leg_hatY_576_divwz.txt')
out = []
def poch(a, r):
    p = Fr(1)
    for i in range(r): p *= a+i
    return p
half = Fr(1, 2)
# (1)
n, k = sp.symbols('n k')
h2 = sp.Rational(1, 2)
r1 = -2*(n-k+h2)*(n+k)/(n-k+1)**2                   # H(n,k-1)/H(n,k)
r2 = -8*(n+h2)**2*(n-k+h2)/((n+k+1)*(n-k+1)**2)       # H(n+1,k)/H(n,k)
ok1 = sp.simplify((3*n-k+2)*r1-(3*n-k+1)-(n+1+k)*r2+(n+k)) == 0
def H(a, b):
    if b < 0 or b > a: return Fr(0)
    return Fr((-8)**a)*Fr(-1, 2)**b*poch(half, a)**2*poch(half, a-b)/(factorial(a+b)*factorial(a-b)**2)
Fz = lambda a, b: (3*a-b+1)*H(a, b)
Gz = lambda a, b: (a+b)*H(a, b)
ok1b = all(Fz(a, b-1)-Fz(a, b) == Gz(a+1, b)-Gz(a, b) for a in range(31) for b in range(1, a+4))
ok1c = all(Fz(a, 0) == Fr((3*a+1)*comb(2*a, a)**3, (-8)**a) for a in range(40)) and all(Gz(0, b) == 0 for b in range(1, 10))
out.append(f'(1) WZ identity: rational {ok1}, exact n<=30, k<=n+3: {ok1b}; F(n,0)=tau_n, G(0,k)=0: {ok1c}')
# (2)
NM = 200
tau = [Fr((3*j+1)*comb(2*j, j)**3, (-8)**j) for j in range(NM+2)]
Z = []; acc = Fr(0)
for t in tau: acc += t; Z.append(acc)
def A(M): return sum(comb(2*M-1, j)*comb(2*j, j)*Fr(-1, 2)**j for j in range(M))
AM = [None]+[A(M) for M in range(1, NM)]
ok2a = all(sum(Gz(M, b) for b in range(1, M+1)) == Z[M-1] for M in range(1, 60))
ok2b = all(Z[M-1] == Fr(2*M*comb(2*M, M), 4**M)*AM[M] for M in range(1, NM))
out.append(f'(2) Z_(M-1) = sum_k G(M,k) (M<60): {ok2a}; = (2M C(2M,M)/4^M) A_M (M<{NM}): {ok2b}')
# (3)
primes = list(sp.primerange(5, PMAX))
def zmod(p, e):
    q = p**e; h = (p-1)//2; s = 0
    for j in range(h+1):
        s = (s+(3*j+1)*pow(comb(2*j, j), 3, q)*pow(-8, -j, q)) % q
    return s
bad3 = []
for p in primes:
    h = (p-1)//2; q = p*p; chi = 1 if p % 4 == 1 else -1
    zh = zmod(p, 2)
    if (zh-chi*p) % q or (zh-p*comb(2*h, h)*pow(4, -h, q)) % q: bad3.append(p)
bad3b = []
for p in primes:
    if p >= 400: break
    q = p**3; chi = 1 if p % 4 == 1 else -1
    s = sum((3*j+1)*pow(comb(2*j, j), 3, q)*pow(-8, -j, q) for j in range(p)) % q
    if (s-chi*p) % q: bad3b.append(p)
out.append(f'(3) Z_h == p C(2h,h)/4^h == chi p mod p^2 for {len(primes)} primes 5<=p<{PMAX}: failures {bad3}; '
           f'Z_(p-1) == chi p mod p^3 (p<400): failures {bad3b}')
# (4)
def s(M):
    return sum(Fr(2)**r*poch(-M, r)*poch(M+Fr(3, 2), r)/poch(M+2, r)**2 for r in range(M+1))
ok4 = all(s(M-1) == -2*Fr((-2)**M)*AM[M]/comb(2*M, M)**2 for M in range(1, 150))
out.append(f'(4) s_(M-1) = -2(-2)^M A_M/C(2M,M)^2 for M<150: {ok4}')
# (5)
def Wdef(hh): return sum(comb(hh, M)*Fr((-64)**M, M*M*comb(2*M, M)**3)*Z[M-1] for M in range(1, hh+1))
ok5a = all(Wdef(hh) == 2*sum(comb(hh, M)*Fr((-16)**M, M*comb(2*M, M)**2)*AM[M] for M in range(1, hh+1)) for hh in range(1, 60))
def Wdouble(p):
    hh = (p-1)//2; tot = Fr(0); Pi = Fr(1)
    for M in range(1, hh+1):
        Pi *= 1-Fr(p, 2*M-1)
        tot += Pi*4**M*factorial(M-1)**2*sum(Fr(comb(2*j, j)*(-1)**j, 2**j*factorial(j)*factorial(2*M-1-j)) for j in range(M))
    return tot
ok5b = all(Wdouble(p) == Wdef((p-1)//2) for p in sp.primerange(5, 90))
out.append(f'(5) W(h) = 2 sum C(h,M)(-16)^M A_M/(M C^2) exactly for h<60: {ok5a}; double sum = W(h) at h=(p-1)/2, p<90: {ok5b}')
def inv(a, p): return pow(a % p, -1, p)
def Wp_check(p):
    # (W_p) via the double sum, modulo p^2
    q = p*p; hh = (p-1)//2
    fac = [1]*(p)
    for i in range(1, p): fac[i] = fac[i-1]*i % q
    cj = [comb(2*j, j)*pow(-2, -j, q)*inv(fac[j], q) % q for j in range(hh)]
    tot = 0; Pi = 1
    for M in range(1, hh+1):
        Pi = Pi*(1-p*inv(2*M-1, q)) % q
        inner = sum(cj[j]*inv(fac[2*M-1-j], q) for j in range(M)) % q
        tot = (tot+Pi*pow(4, M, q)*fac[M-1]**2 % q*inner) % q
    Li2 = sum(pow(-2, j, p)*inv(j*j, p) for j in range(1, p)) % p
    q2 = (pow(2, p-1, q)-1)//p % p; qt3 = (pow(3, p-1, p**3)-1)//p % q
    nn = p-3; E = [0]*(nn+1); E[0] = 1
    for m in range(2, nn+1, 2): E[m] = -sum(comb(m, i)*E[i] for i in range(0, m, 2)) % p
    L = E[nn]*inv(2, p) % p; chi = 1 if p % 4 == 1 else -1
    rhs = (-3*qt3+p*((Li2-q2*q2-8*chi*L) % p)) % q
    return (tot-rhs) % q == 0
pw = [p for p in primes if p < min(PMAX, 1000)]
bad5 = [p for p in pw if not Wp_check(p)]
out.append(f'    (W_p) through the double sum for {len(pw)} primes 5<=p<{min(PMAX,1000)}: failures {bad5}')
# (6)
y = Fr(1, 7)
def sy(m): return sum(Fr(2)**r*poch(-m, r)*poch(m+Fr(3, 2)+y, r)/poch(m+2, r)**2 for r in range(m+1))
seq = [sy(m) for m in range(70)]
mm = sp.symbols('m')
def guess(order, deg):
    rows = [[seq[i+a]*i**d for a in range(order+1) for d in range(deg+1)] for i in range(len(seq)-order)]
    return sp.Matrix(rows).nullspace()
ord2 = any(guess(2, d) for d in range(3, 10))
ns = guess(3, 9)
hyp = None
if ns:
    v = ns[0]; c = [sp.factor(sum(v[a*10+d]*mm**d for d in range(10))) for a in range(4)]
    from sympy.solvers.recurr import rsolve_hyper
    hyp = rsolve_hyper(c, 0, mm)
out.append(f'(6) s_m(1/7): order-2 recurrence of degree<=9: {ord2}; order 3, degree 9: {bool(ns)}; hypergeometric solutions: {hyp}')
txt = '\n'.join(out)
print(txt)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
open(OUT, 'w').write(txt+'\n')
