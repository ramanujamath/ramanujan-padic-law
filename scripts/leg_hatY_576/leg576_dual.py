"""The dual form of u_m and the mod p^2 form of (D_p) at 1/576 (sec/digits.tex: lem:leg576dual, prop:leg576W,
obs:leg576dual).
 (1) Zeilberger certificate: P0 s_m + P1 s_{m+1} + P2 s_{m+2} = 0 for s_m = sum_r 2^r(-m)_r(m+3/2)_r/(m+2)_r^2,
     checked as a rational identity (sympy) and exactly for m < 80;
 (2) sigma_m = (-8)^(m+1)/((m+1)C(2m+2,m+1)^3) and sigma_m Z_m solve the same recurrence (rational identities);
 (3) the dual form u_m = -2(-8)^(m+1) Z_m/((m+1)^3 C(2m+2,m+1)^3) exactly for m < 200;
 (4) -4h U(h) = sum_{M<=h} C(h,M)(-64)^M Z_{M-1}/(M^2 C(2M,M)^3) exactly for h < 60;
 (5) the congruence (W_p) mod p^2 at every prime 5 <= p < PMAX, and its agreement with delta_p (old definition) for p < 300;
 (6) the finite-dilogarithm relations Li2(2) == -q2^2, Li2(4) == -2Li2(-2) - 6 q2^2 (mod p) for p < PMAX;
 (7) the x-derivative G(h) of F(x;h): delta_p == G(h)/2 (mod p) for p < 200, and the characteristic polynomial
     of a recurrence for G found from its first 90 values.
Usage: python3 leg576_dual.py [PMAX] [--rec]   (default PMAX = 5000; --rec runs (7) recurrence guessing, ~1 min)."""
import sys
from fractions import Fraction as Fr
from math import comb
from sympy import primerange, symbols, Rational, simplify, together, factor, Matrix, Poly

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 5000
out = []
m, r = symbols('m r')
h32 = Rational(3, 2)
P0 = -(m+1)*(m+2)**2*(m+3)**2*(3*m+7)
P1 = -(m+3)**2*(21*m**4+142*m**3+354*m**2+387*m+157)
P2 = (m+2)**2*(2*m+5)**3*(3*m+4)
# (1) certificate R(m,r) with G = R F
Rc = -r*(m+1)*(m+2)**2*(m+3)**2*(18*m**4*r+3*m**4+24*m**3*r**2+126*m**3*r+24*m**3+6*m**2*r**3+128*m**2*r**2
     + 324*m**2*r+70*m**2+23*m*r**3+222*m*r**2+362*m*r+88*m+21*r**3+126*r**2+148*r+40) \
     / ((2*m+3)*(r-m-2)*(r-m-1)*(m+r+2)**2)
rho1 = lambda M: (M+1)/(M+1-r)*(M+r+h32)/(M+h32)*(M+2)**2/(M+r+2)**2   # F(M+1,r)/F(M,r)
step = 2*(r-m)*(m+h32+r)/(m+2+r)**2                                     # F(m,r+1)/F(m,r)
lhs = P0+P1*rho1(m)+P2*rho1(m)*rho1(m+1)
ok1 = simplify(together(Rc.subs(r, r+1)*step-Rc-lhs)) == 0
def s(M):
    tot = Fr(0); t = Fr(1)
    for k in range(M+1):
        tot += t; t = t*2*(k-M)*(M+Fr(3, 2)+k)/Fr((M+2+k)**2)
    return tot
S = [s(M) for M in range(205)]
ok1b = all(P0.subs(m, M)*S[M]+P1.subs(m, M)*S[M+1]+P2.subs(m, M)*S[M+2] == 0 for M in range(80))
out.append(f'(1) Zeilberger certificate: rational identity {ok1}; recurrence of s_m exact for m<80: {ok1b}')
# (2)
s1 = -8*(m+1)/(m+2)*((m+2)/(2*(2*m+3)))**3
s2 = s1*s1.subs(m, m+1)
tr = (3*m+7)/(3*m+4)*(2*(2*m+3)/(m+2))**3/(-8)
ok2 = simplify(P0+P1*s1+P2*s2) == 0 and simplify(P1*s1+P2*s2*(1+tr)) == 0
out.append(f'(2) sigma_m and sigma_m Z_m solve the recurrence (rational identities): {ok2}')
# (3)
t = [Fr((3*k+1)*comb(2*k, k)**3, (-8)**k) for k in range(205)]
Z = []; acc = Fr(0)
for k in range(205): acc += t[k]; Z.append(acc)
u = [2*S[M]/(M+1)**2 for M in range(205)]
ok3 = all(u[M] == -2*Fr((-8)**(M+1))*Z[M]/((M+1)**3*comb(2*M+2, M+1)**3) for M in range(200))
out.append(f'(3) dual form of u_m exact for m<200: {ok3}')
# (4)
ok4 = all(-4*hh*sum(comb(hh-1, M)*8**M*u[M] for M in range(hh))
          == sum(comb(hh, M)*Fr((-64)**M, M*M*comb(2*M, M)**3)*Z[M-1] for M in range(1, hh+1)) for hh in range(1, 60))
out.append(f'(4) -4hU(h) = W(h) exactly for 1<=h<60: {ok4}')
# (5),(6)
def inv(x, M): return pow(x % M, -1, M)
def Li2(x, p):
    s_ = 0; xk = 1
    for k in range(1, p): xk = xk*x % p; s_ += xk*inv(k*k, p)
    return s_ % p
def chiL(p): return sum(inv(i*i, p) for i in range(1, p//4+1))*inv(8, p) % p
def q2(p): return (pow(2, p-1, p*p)-1)//p % p
def Wmod(p):
    M2 = p*p; h = (p-1)//2; W = 0; Zc = 0; c = 1  # c = C(2M,M) mod p^2, Zc = Z_{M-1}, b = C(h,M)
    b = 1
    for M in range(1, h+1):
        Zc = (Zc+(3*(M-1)+1)*pow(comb(2*(M-1), M-1) % M2, 3, M2)*inv(pow(-8, M-1, M2), M2)) % M2
        c = c*2*(2*M-1) % M2*inv(M, M2) % M2
        b = b*(h-M+1) % M2*inv(M, M2) % M2
        W = (W+b*pow(-64, M, M2) % M2*inv(M*M*pow(c, 3, M2), M2) % M2*Zc) % M2
    return W
bad = []; n5 = 0; ok6 = True
for p in primerange(5, PMAX):
    M2 = p*p; qq3 = (pow(3, p-1, p**3)-1)//p % M2
    rhs = (-3*qq3+p*((Li2(p-2, p)-q2(p)**2-8*chiL(p)) % p)) % M2
    n5 += 1
    if Wmod(p) != rhs: bad.append(p)
    if (Li2(2, p)+q2(p)**2) % p or (Li2(4, p)+2*Li2(p-2, p)+6*q2(p)**2) % p: ok6 = False
out.append(f'(5) (W_p) mod p^2 at {n5-len(bad)}/{n5} primes 5<=p<{PMAX}; exceptions {bad}')
out.append(f'(6) Li2(2) == -q2^2 and Li2(4) == -2Li2(-2)-6q2^2 mod p at all primes 5<=p<{PMAX}: {ok6}')
# (5b) agreement with delta_p from its definition, p < 300
def Udef(p):  # U_p mod p^2 from the definition
    M2 = p*p; h = (p-1)//2; tot = 0
    for M in range(h):
        sm = 0; tt = 1
        for k in range(M+1):
            sm = (sm+tt) % M2; tt = tt*2*(k-M) % M2*(2*M+3+2*k) % M2*inv(2, M2) % M2*inv((M+2+k)**2, M2) % M2
        tot = (tot+comb(h-1, M)*pow(8, M, M2)*2*sm*inv((M+1)**2, M2)) % M2
    return tot
okb = True
for p in primerange(5, 300):
    M2 = p*p; if_ = (Wmod(p)*inv(2*(1-p), M2)-Udef(p)) % M2
    if if_: okb = False
out.append(f'(5b) U_p == W/(2(1-p)) mod p^2 (definition of U_p) at all primes 5<=p<300: {okb}')
# (8) the rewritten form: E_h == -16 L, Z_h == chi p (mod p^2), and sum_{k<=h} t_k E_k + p W_1 == 3q3 - p(Li2(-2)-q2^2) - 8p chi L
ok8 = True
for p in primerange(7, 600):
    M2 = p*p; h = (p-1)//2
    e_ = [0]+[pow(16, M, M2)*inv(M*M*comb(2*M, M)**2, M2) % M2 for M in range(1, h+1)]
    Zs = []; acc = 0
    for k in range(h+1):
        acc = (acc+(3*k+1)*comb(2*k, k)**3*inv(pow(-8, k, M2), M2)) % M2; Zs.append(acc)
    Ek = 0; St = 0; O = 0; W1 = 0
    for k in range(h+1):
        if k: Ek = (Ek+e_[k]) % M2
        St = (St+(Zs[k]-(Zs[k-1] if k else 0))*Ek) % M2
    for M in range(1, h+1):
        O = (O+inv(2*M-1, M2)) % M2; W1 = (W1+O*e_[M]*Zs[M-1]) % M2
    chi = 1 if p % 4 == 1 else -1; Lv = chi*chiL(p) % p
    qq3 = (pow(3, p-1, p**3)-1)//p % M2
    ok8 &= (Ek+16*Lv) % p == 0 and (Zs[h]-p*chi) % M2 == 0 and \
        (St+p*(W1 % p)-(3*qq3-p*(Li2(p-2, p)-q2(p)**2)-8*p*chiL(p))) % M2 == 0
out.append(f'(8) E_h == -16L(3-p,chi_-4), Z_h == chi_-4(p)p mod p^2, and the rewritten form of (W_p), at all primes 7<=p<600: {ok8}')
# (9) lattice reduction: W_1 mod p and the second digit of sum_{k<=h} tau_k E_k are not small combinations of the basis
def lattice_rel(vals, primes, W=10**40):
    import flint
    n = len(next(iter(vals.values()))); N = 1
    for p in primes: N *= p
    V = [sum(vals[p][i]*(N//p)*pow(N//p, -1, p) for p in primes) % N for i in range(n)]
    rows = [[1 if j == i else 0 for j in range(n)]+[W*V[i]] for i in range(n)]+[[0]*n+[W*N]]
    Mx = flint.fmpz_mat(rows).lll()
    rel = [[int(Mx[a, c]) for c in range(n)] for a in range(Mx.nrows()) if int(Mx[a, n]) == 0]
    return [x for x in rel if x[0]]
def qq(a, p): return (pow(a, p-1, p*p)-1)//p % p
def basis9(p):
    i = lambda x: inv(x, p); lp = 1 if p % 4 == 1 else p-1
    xs = [p-2, 3, 9, i(9), p-i(8), i(4), p-i(3), i(3), 9*i(8) % p, 8*i(9) % p, p-8, i(16)]
    return [Li2(x, p) for x in xs]+[qq(2, p)**2 % p, qq(3, p)**2 % p, qq(2, p)*qq(3, p) % p, chiL(p), (1 if p % 4 == 1 else p-1)*chiL(p) % p, qq(2, p), qq(3, p), 1]
pr9 = list(primerange(11, 200)); P9 = {}
for p in pr9:
    M2 = p*p; h = (p-1)//2; Zs = []; acc = 0
    for k in range(h+1):
        acc = (acc+(3*k+1)*comb(2*k, k)**3*inv(pow(-8, k, M2), M2)) % M2; Zs.append(acc)
    Ek = 0; St = 0; O = 0; W1 = 0
    for k in range(h+1):
        if k: Ek = (Ek+pow(16, k, M2)*inv(k*k*comb(2*k, k)**2, M2)) % M2
        St = (St+(Zs[k]-(Zs[k-1] if k else 0))*Ek) % M2
    for M in range(1, h+1):
        O = (O+inv(2*M-1, M2)) % M2; W1 = (W1+O*pow(16, M, M2)*inv(M*M*comb(2*M, M)**2, M2)*Zs[M-1]) % M2
    d = (St-3*((pow(3, p-1, p**3)-1)//p)) % M2
    P9[p] = (d//p, W1 % p)
for j, nm in [(0, 'second digit of sum tau_k E_k'), (1, 'W_1 mod p')]:
    rel = lattice_rel({p: [P9[p][j]]+basis9(p) for p in pr9}, pr9)
    out.append(f'(9) {nm}: smallest relation with the 20-element basis has height {min(max(abs(x) for x in r) for r in rel) if rel else None} (primes 11<=p<200)')
# (7)
def Fder(h):
    D = Fr(0)
    for M in range(h):
        c_ = comb(h-1, M)*8**M*Fr(2, (M+1)**2); sd = Fr(0); co = Fr(1)
        for k in range(M+1):
            v, d = Fr(1), Fr(0)
            for j in range(k):
                f = M+1-h+j; v, d = v*f, d*f+v
            sd += co*d; co = co*2*(k-M)/Fr((M+2+k)**2)
        D += c_*sd
    return D
Gs = {hh: Fder(hh) for hh in range(1, 100)}
ok7 = True
for p in primerange(5, 200):
    hh = (p-1)//2; g = Gs[hh]/2
    tgt = (inv(3, p)*2*Li2(p-2, p)+inv(12, p)*Li2(4, p)-4*chiL(p)) % p
    if (g.numerator*inv(g.denominator, p)-tgt) % p: ok7 = False
out.append(f'(7) delta_p == G(h)/2 == (D_p) right side mod p at all primes 5<=p<200: {ok7}')
if '--rec' in sys.argv:
    H = 90; R_, d_ = 5, 10; hs, T = symbols('h t')
    rows = [[Rational(Gs[i+j].numerator, Gs[i+j].denominator)*i**e for j in range(R_+1) for e in range(d_+1)] for i in range(1, H-R_+1)]
    ns = Matrix(rows).nullspace()
    for v in ns:
        Pp = [sum(v[j*(d_+1)+e]*hs**e for e in range(d_+1)) for j in range(R_+1)]
        dg = max(Poly(x, hs).degree() for x in Pp)
        out.append(f'(7) recurrence of order 5, degree 10 for G(h) from h<=90 (nullity {len(ns)}): characteristic '
                   + str(factor(sum(Poly(Pp[j], hs).coeff_monomial(hs**dg)*T**j for j in range(R_+1)))))
print('\n'.join(out))
