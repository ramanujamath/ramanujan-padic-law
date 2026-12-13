"""Numerical checks of the statements of the manuscript "Ramanujan's rational series for 1/pi modulo fourth powers of primes".

Notation is the manuscript's: a series is  sum_n (A n + B) a_n^{(s)} z^n = C sqrt(d)/pi,
so A is the SLOPE and B the CONSTANT TERM.  (The older scripts in this folder use the opposite letters.)

Only the check `main` (Proposition 8.1, the primes below 200 and p = 1103, 1123, 827) is part of the proof.
The other checks test intermediate statements independently of their proofs; see notes/numerical_companion.pdf.

  ops        (2.1), (2.2), (3.1)    theta J + M^T J + J M = 0, det J = a^3, beta_0 = N gamma_s, recurrence of r_n(v),
                                    D_0 F_0 = 0, D_v G = v^3, period equation (2.2)                [exact, symbolic]
  division   Lemma 3.2(a)           a^(k-2) c_{k,i} in Z[T] of degree <= k-2; a^(k-2) q_k of degree <= k-3   [exact]
  Hp         Lemma 3.1              r_{mp}(pv) = r_m(v)(1 - mu sigma_p p^3((m+v)^3 - v^3)) mod (p^4, v^4)   [exact]
  periods    Lemma 2.1              F_0(t(q)) = Theta, dt/t = F_0 rho dq/q, F_0^2 rho = M^(l)       [exact, q-series]
  genuschar  (2.4)                  chi_K = chi * chi_real on primes < 800                          [exact]
  weighted   Proposition 4.2        V g_0(t) = 0, D_{2,p} = 0, S_p = B chi(p) p - (beta_0 t/a) p^3 D_{3,p}  [exact]
  target     (4.1)                  D_{3,p}/a(t) = -c L(3-p,chi)/(beta_0 t) in F_p                    [exact]
  main       Theorem 1.1, Prop. 8.1 all 25 series, all primes 5 <= p < 200 with p not dividing den(z),
                                    and Row 20 at p = 1103, Row 21 at p = 1123, Row 25 at p = 827                       [exact]
  numerical  Lemma 4.1, Lemma 6.1,  delta_CM = -B/A and z(tau_0) = z; W of Table 3; c from the formula
             Theorem 1.2            of Theorem 1.2                                                   [30 digits]
  endpoint   Proposition 7.1        sum_a chi(a) Lambda_p(zeta^a) = G(chi) L(3-p,chi) mod p          [exact]
  example    companion note         the intermediate quantities for Rows 4 and 19 at p = 13

Usage:  python3 check_manuscript.py [check ...]      (default: all; needs sympy and mpmath)
"""
import sys, math
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp

# ---------------------------------------------------------------- data (Tables 1 and 4 of the manuscript)
# row, s, A (slope), B (constant), z, D_chi, D_real, c, Re tau_0, (Im tau_0)^2, W
ROWS = [
 (1, 2, 4, 1, Fr(-1), -4, 8, Fr(2), '1/2', '1/2', Fr(4)),
 (2, 2, 6, 1, Fr(1, 4), -4, 12, Fr(-2), '0', '3/4', Fr(6)),
 (3, 2, 6, 1, Fr(-1, 8), -8, 8, Fr(1), '1/2', '1', Fr(8)),
 (4, 2, 42, 5, Fr(1, 64), -4, 28, Fr(-2), '0', '7/4', Fr(14)),
 (5, 3, 5, 1, Fr(-9, 16), -3, 1, Fr(5, 2), '1/2', '3/4', Fr(2)),
 (6, 3, 6, 1, Fr(1, 2), -3, 8, Fr(-15, 4), '0', '2/3', Fr(3)),
 (7, 3, 15, 2, Fr(2, 27), -4, 12, Fr(-20, 9), '0', '4/3', Fr(6)),
 (8, 3, 33, 4, Fr(4, 125), -3, 5, Fr(-78, 25), '0', '5/3', Fr(195, 16)),
 (9, 3, 51, 7, Fr(-1, 16), -3, 17, Fr(15, 2), '1/2', '17/12', Fr(51, 8)),
 (10, 3, 9, 1, Fr(-1, 80), -15, 5, Fr(1, 4), '1/2', '25/12', Fr(75, 8)),
 (11, 4, 20, 3, Fr(-1, 4), -4, 5, Fr(6), '1/2', '5/4', Fr(5, 2)),
 (12, 4, 8, 1, Fr(1, 9), -3, 8, Fr(-15, 8), '0', '3/2', Fr(3)),
 (13, 4, 28, 3, Fr(-1, 48), -3, 12, Fr(15, 8), '1/2', '9/4', Fr(9, 2)),
 (14, 4, 10, 1, Fr(1, 81), -8, 5, Fr(-1, 3), '0', '5/2', Fr(5)),
 (15, 4, 7, 1, Fr(32, 81), -4, 1, Fr(-10, 3), '0', '1', Fr(3, 4)),
 (16, 4, 65, 8, Fr(-256, 3969), -7, 1, Fr(20, 3), '1/2', '7/4', Fr(21, 16)),
 (17, 4, 260, 23, Fr(-1, 324), -4, 13, Fr(10, 3), '1/2', '13/4', Fr(13, 2)),
 (18, 4, 40, 3, Fr(1, 2401), -3, 24, Fr(-45, 392), '0', '9/2', Fr(9)),
 (19, 4, 280, 19, Fr(1, 9801), -11, 8, Fr(-5, 24), '0', '11/2', Fr(11)),
 (20, 4, 26390, 1103, Fr(1, 99**4), -8, 29, Fr(-5, 1089), '0', '29/2', Fr(29)),
 (21, 4, 21460, 1123, Fr(-1, 882**2), -4, 37, Fr(50, 147), '1/2', '37/4', Fr(37, 2)),
 (22, 4, 644, 41, Fr(-1, 25920), -20, 5, Fr(1, 6), '1/2', '25/4', Fr(25, 2)),
 (23, 3, 615, 53, Fr(-1, 1024), -3, 41, Fr(15, 4), '1/2', '41/12', Fr(123, 8)),
 (24, 3, 165, 13, Fr(-1, 3024), -7, 21, Fr(5, 18), '1/2', '49/12', Fr(147, 8)),
 (25, 3, 14151, 827, Fr(-1, 250000), -3, 89, Fr(39, 50), '1/2', '89/12', Fr(267, 8)),
]
EXTRA_P = {20: 1103, 21: 1123, 25: 827}   # rows with a prime factor > 200 in their data
# Table 2: family s -> constants
FAM = {
 4: dict(ell=2, N=256, beta=(24, 176, 384), mu=10, eps=12, parts=lambda n: [(4, 4*n, 1), (1, n, -4)]),
 3: dict(ell=3, N=108, beta=(12, 78, 162), mu=5, eps=6, parts=lambda n: [(2, 2*n, 1), (3, 3*n, 1), (1, n, -5)]),
 2: dict(ell=4, N=64, beta=(8, 48, 96), mu=3, eps=4, parts=lambda n: [(2, 2*n, 3), (1, n, -6)]),
}
for s, F in FAM.items():
    F['gamma'] = Fr(1, 2)*Fr(1, s)*(1 - Fr(1, s)); F['Lambda'] = Fr(240, F['ell']**2 - 1)

def Cn(s, n):
    """C_n = N^n a_n^{(s)}: (4n)!/n!^4, (2n)!(3n)!/n!^5, (2n)!^3/n!^6"""
    parts = FAM[s]['parts'](n)
    return Fr(math.prod(math.factorial(M)**e for _, M, e in parts if e > 0),
              math.prod(math.factorial(M)**(-e) for _, M, e in parts if e < 0))

def modp(x, M):
    x = Fr(x); return (x.numerator*pow(x.denominator, -1, M)) % M

def vp(x, p):
    x = Fr(x)
    if x == 0: return 10**9
    a, b, v = x.numerator, x.denominator, 0
    while a % p == 0: a //= p; v += 1
    while b % p == 0: b //= p; v -= 1
    return v

def kron(D, n): return int(sp.kronecker_symbol(D, n))

def report(name, ok, detail=''):
    print(f"[{'PASS' if ok else 'FAIL'}] {name:10s} {detail}")
    return ok

# ---------------------------------------------------------------- ops: (2.1)-(2.3)
def check_ops():
    t, v = sp.symbols('t v'); allok = True
    for s, F in FAM.items():
        N, (b0, b1, b2), eps = F['N'], F['beta'], F['eps']
        a = 1 - N*t
        M = sp.Matrix([[0, 1, 0], [0, 0, 1], [b0*t/a, b1*t/a, b2*t/a]])
        J = sp.Matrix([[-2*b0*t, -sp.Rational(N, 2)*t, a], [-sp.Rational(N, 2)*t, -a, 0], [a, 0, 0]])
        rel = (t*J.diff(t) + M.T*J + J*M).applyfunc(sp.simplify)
        ok1 = rel == sp.zeros(3, 3) and sp.expand(J.det() - a**3) == 0
        ok2 = b0 == N*F['gamma']
        # D_0 F_0 = 0 to O(t^K)
        K = 25; F0 = sum(sp.Rational(Cn(s, n))*t**n for n in range(K))
        th = lambda f: sp.expand(t*sp.diff(f, t))
        D0 = sp.expand(a*th(th(th(F0))) - b2*t*th(th(F0)) - b1*t*th(F0) - b0*t*F0)
        ok3 = all(D0.coeff(t, k) == 0 for k in range(K))
        # deformation: r_n(v), recurrence and D_v G = v^3 to O(t^K2)
        K2 = 7
        def r(n):
            num = sp.Integer(1); den = sp.Integer(1)
            for m, Mx, e in F['parts'](n):
                prod = sp.prod([m*v + j for j in range(1, Mx + 1)]) if Mx else 1
                if e > 0: num *= prod**e
                else: den *= prod**(-e)
            return num/den
        rs = [sp.factor(r(n)) for n in range(K2)]
        ok4 = all(sp.simplify((n + v)**3*rs[n] - N*(n + v - sp.Rational(1, 2))*(n + v - sp.Rational(1, s))*(n + v - 1 + sp.Rational(1, s))*rs[n - 1]) == 0 for n in range(1, K2))
        G = sum(rs[n]*t**n for n in range(K2))
        thv = lambda f: sp.expand(t*sp.diff(f, t) + v*f)
        DvG = a*thv(thv(thv(G))) - b2*t*thv(thv(G)) - b1*t*thv(G) - b0*t*G
        DvG = sp.expand(DvG)
        ok5 = sp.simplify(DvG.coeff(t, 0) - v**3) == 0 and all(sp.simplify(sp.together(DvG.coeff(t, k))) == 0 for k in range(1, K2))
        # period equation (2.3) for omega = F_0^(1/2)
        om = sp.series(sp.sqrt(F0), t, 0, K).removeO()
        PE = sp.expand(a*th(th(om)) - sp.Rational(N, 2)*t*th(om) - eps*t*om)
        ok6 = all(PE.coeff(t, k) == 0 for k in range(K))
        allok &= report('ops', ok1 and ok2 and ok3 and ok4 and ok5 and ok6,
                        f"s={s}: Jrel {ok1}, beta0=N*gamma {ok2}, D0F0 {ok3}, recurrence {ok4}, DvG=v^3 {ok5}, (2.3) {ok6}")
    return allok

# ---------------------------------------------------------------- division: Lemma 3.2
def check_division(kmax=12):
    T = sp.symbols('T'); allok = True
    for s, F in FAM.items():
        N, beta = F['N'], F['beta']; a = 1 - N*T
        c = [sp.Integer(1), sp.Integer(0), sp.Integer(0)]          # d^0
        rows = {0: list(c)}
        cur = [sp.Integer(1), 0, 0]; q = sp.Integer(0)
        ok = True
        for k in range(1, kmax + 1):
            # d * (c0 + c1 d + c2 d^2) = theta(c0) + (c0 + theta c1) d + (c1 + theta c2) d^2 + c2 d^3,  d^3 = a^{-1}D_0 + (T/a)(b0+b1 d+b2 d^2)
            # constant term of Q_k:  q_k = theta(q_{k-1}) + c_{k-1,2}/a
            th = lambda f: sp.together(T*sp.diff(f, T))
            c0, c1, c2 = cur
            q = sp.factor(th(q) + c2/a)
            new = [th(c0) + c2*beta[0]*T/a, c0 + th(c1) + c2*beta[1]*T/a, c1 + th(c2) + c2*beta[2]*T/a]
            cur = [sp.factor(x) for x in new]
            if k >= 3:
                for x, dmax in [(cur[0], k - 2), (cur[1], k - 2), (cur[2], k - 2), (q, k - 3)]:
                    P = sp.cancel(x*a**(k - 2))
                    if not P.is_polynomial(T): ok = False; continue
                    P = sp.Poly(P, T)
                    if P.degree() > dmax or any(not cf.is_integer for cf in P.coeffs()): ok = False
        allok &= report('division', ok, f"s={s}: a^(k-2) c_(k,i) in Z[T] of degree <= k-2, a^(k-2) q_k of degree <= k-3, 3 <= k <= {kmax}")
    return allok

# ---------------------------------------------------------------- Hp: Lemma 3.1
def ps_mul(f, g, K=4): return [sum(f[i]*g[k - i] for i in range(k + 1)) for k in range(K)]
def ps_inv(f, K=4):
    g = [Fr(0)]*K; g[0] = 1/f[0]
    for k in range(1, K): g[k] = -sum(f[i]*g[k - i] for i in range(1, k + 1))/f[0]
    return g
def r_series(s, n, scale):
    """power series in v (mod v^4) of r_n(scale * v)"""
    num = [Fr(1), 0, 0, 0]; den = [Fr(1), 0, 0, 0]
    for m, Mx, e in FAM[s]['parts'](n):
        for j in range(1, Mx + 1):
            fac = [Fr(j), Fr(m*scale), Fr(0), Fr(0)]
            for _ in range(abs(e)):
                if e > 0: num = ps_mul(num, fac)
                else: den = ps_mul(den, fac)
    return ps_mul(num, ps_inv(den))
def check_Hp(primes=(5, 7, 11, 13, 17, 19, 23)):
    allok = True
    for s, F in FAM.items():
        ok = True
        for p in primes:
            sig = sum(Fr(1, j*j) for j in range(1, p))/p
            for m in (1, 2):
                lhs = r_series(s, m*p, p)
                rm = r_series(s, m, 1)
                corr = [1 - F['mu']*sig*p**3*m**3, -F['mu']*sig*p**3*3*m**2, -F['mu']*sig*p**3*3*m, Fr(0)]
                rhs = ps_mul(rm, corr)
                ok &= all(vp(x - y, p) >= 4 for x, y in zip(lhs, rhs))
                ok &= vp(sig, p) >= 0
        allok &= report('Hp', ok, f"s={s}: mu={F['mu']}, m=1,2, p in {primes}")
    return allok

# ---------------------------------------------------------------- periods: Lemma 2.1 (q-series)
NQ = 30
def qmul(f, g): return [sum(f[i]*g[k - i] for i in range(k + 1)) for k in range(NQ)]
def qinv(f):
    g = [Fr(0)]*NQ; g[0] = 1/Fr(f[0])
    for k in range(1, NQ): g[k] = -sum(f[i]*g[k - i] for i in range(1, k + 1))/f[0]
    return g
def qpow(f, e):
    out = [Fr(1)] + [Fr(0)]*(NQ - 1)
    for _ in range(e): out = qmul(out, f)
    return out
def qtheta(f): return [k*f[k] for k in range(NQ)]
def sigma(k, n): return sum(d**k for d in range(1, n + 1) if n % d == 0)
def E(k, step=1):
    c = {2: -24, 4: 240}[k]; f = [Fr(0)]*NQ; f[0] = Fr(1)
    for n in range(1, NQ):
        if n % step == 0: f[n] = Fr(c*sigma(k - 1, n//step))
    return f
def eta_prod(step, exps):   # prod (1 - q^{step n})^{exps}
    f = [Fr(1)] + [Fr(0)]*(NQ - 1)
    for n in range(1, NQ):
        if n*step >= NQ: break
        g = [Fr(0)]*NQ; g[0] = Fr(1); g[n*step] = Fr(-1)
        if exps > 0: f = qmul(f, qpow(g, exps))
        else: f = qmul(f, qinv(qpow(g, -exps)))
    return f
def check_periods():
    allok = True
    for s, F in FAM.items():
        ell, N = F['ell'], F['N']
        if ell == 4:
            th3 = [Fr(0)]*NQ
            for n in range(-6, 7):
                if n*n < NQ: th3[n*n] += 1
            th2_4 = [Fr(0)]*NQ   # theta_2^4 = 16 q prod... = 16 q (sum q^{n(n+1)})^4
            base = [Fr(0)]*NQ
            for n in range(0, 6):
                if n*(n + 1) < NQ: base[n*(n + 1)] += 1
            b4 = qpow(base, 4)
            for k in range(NQ - 1): th2_4[k + 1] = 16*b4[k]
            Theta = qpow(th3, 4); x = qmul(th2_4, qinv(Theta))
        elif ell == 3:
            aB = [Fr(0)]*NQ
            for m in range(-7, 8):
                for n in range(-7, 8):
                    e = m*m + m*n + n*n
                    if e < NQ: aB[e] += 1
            c3 = [Fr(0)]*NQ   # c(q)^3 = 27 q prod (1-q^{3n})^9 / (1-q^n)^3
            pr = qmul(eta_prod(3, 9), eta_prod(1, -3))
            for k in range(NQ - 1): c3[k + 1] = 27*pr[k]
            Theta = qpow(aB, 2); x = qmul(c3, qinv(qpow(aB, 3)))
        else:
            h = [Fr(0)]*NQ    # h = q prod (1+q^n)^24 = q prod (1-q^{2n})^24/(1-q^n)^24
            pr = qmul(eta_prod(2, 24), eta_prod(1, -24))
            for k in range(NQ - 1): h[k + 1] = pr[k]
            onep = [Fr(1)] + [64*h[k] for k in range(1, NQ)]
            x = qmul([64*hh for hh in h], qinv(onep))
            Theta = None
        one = [Fr(1)] + [Fr(0)]*(NQ - 1)
        rho = [one[k] - 2*x[k] for k in range(NQ)]
        z = [4*y for y in qmul(x, [one[k] - x[k] for k in range(NQ)])]
        t = [y/N for y in z]
        F0 = [Fr(0)]*NQ; tp = list(one)
        for n in range(NQ):
            c = Cn(s, n)
            F0 = [F0[k] + c*tp[k] for k in range(NQ)]; tp = qmul(tp, t)
        if Theta is None:
            Theta = [2*a_ - b_ for a_, b_ in zip(E(2, 2), E(2))]       # 2E_2(q^2) - E_2(q)
        ok1 = F0 == Theta
        # dt/t = F0 rho dq/q :  theta_q t = t F0 rho
        ok2 = qtheta(t) == qmul(t, qmul(F0, rho))
        Mell = [(ell**2*a_ - b_)/Fr(ell**2 - 1) for a_, b_ in zip(E(4, ell), E(4))]
        ok3 = qmul(qmul(F0, F0), rho) == Mell
        allok &= report('periods', ok1 and ok2 and ok3, f"level {ell}: F0=Theta {ok1}, dt/t=F0 rho dq/q {ok2}, F0^2 rho=M {ok3}  (to O(q^{NQ}))")
    return allok

# ---------------------------------------------------------------- genuschar: (2.6)
def check_genuschar():
    ok = True
    for row, s, A, B, z, Dc, Dr, c, re, y2, W in ROWS:
        x = Fr(sp.Rational(re)); y2f = Fr(sp.Rational(y2))
        # tau_0 = x + i sqrt(y2): primitive form (a,b,c) with root tau_0 has disc D
        den = math.lcm((2*x).denominator, y2f.denominator)
        # a tau^2 + b tau + c = 0 with tau = x + i y : b = -2 a x, c = a (x^2 + y2)
        for a_ in range(1, 400):
            b_ = -2*a_*x; c_ = a_*(x*x + y2f)
            if b_.denominator == 1 and c_.denominator == 1 and math.gcd(a_, int(b_), int(c_)) == 1: break
        D = int(b_)**2 - 4*a_*int(c_)
        bad = set(sp.primefactors(z.numerator*z.denominator*A*B*(1 - z).numerator*D*Dr)) | {2, 3}
        for p in sp.primerange(5, 800):
            if p in bad: continue
            if kron(D, p) != kron(Dc, p)*(kron(Dr, p) if Dr != 1 else 1): ok = False
    return report('genuschar', ok, f'chi_K(p) = chi(p) chi_real(p) for all {len(ROWS)} rows, good p < 800')

# ---------------------------------------------------------------- weighted: Proposition 4.2
def Lneg_exact(D, p):
    """L(3-p, chi_D) = -B_{p-2,chi}/(p-2), exact rational (B_1 = -1/2)."""
    k = p - 2; f = abs(D)
    def bern(j):
        b = sp.bernoulli(j); return Fr(-1, 2) if j == 1 else Fr(int(b.p), int(b.q))
    Bs = [bern(j) for j in range(k + 1)]
    tot = sum(kron(D, a)*sum(math.comb(k, j)*Bs[j]*Fr(a, f)**(k - j) for j in range(k + 1)) for a in range(1, f + 1))
    return -Fr(f)**(k - 1)*tot/k
def Lneg_modp(D, p):
    """L(3-p, chi_D) mod p for p not dividing D, by Bernoulli numbers mod p."""
    k = p - 2; f = abs(D); Bm = [1]
    for m in range(1, k + 1):
        Bm.append((-pow(m + 1, -1, p)*sum(math.comb(m + 1, j)*Bm[j] for j in range(m))) % p)
    finv = pow(f, -1, p); tot = 0
    for a in range(1, f + 1):
        ch = kron(D, a)
        if ch == 0: continue
        xa = a*finv % p
        tot += ch*sum(math.comb(k, j)*Bm[j]*pow(xa, k - j, p) for j in range(k + 1))
    return (-pow(f, k - 1, p)*tot*pow(k, -1, p)) % p

def Sp_modp4(row, p):
    _, s, A, B, z, *_ = row; P4 = p**4
    a3 = (Fr(1, 2), Fr(1, s), 1 - Fr(1, s)); term = 1; S = 0; zm = modp(z, P4)
    for n in range(p):
        S = (S + term*(A*n + B)) % P4
        if n == p - 1: break
        num = Fr(1)
        for x in a3: num *= (x + n)
        term = term*modp(num/Fr((n + 1)**3), P4) % P4*zm % P4
    return S

def weighted_data(row, p):
    _, s, A, B, z, Dc, *_ = row; F = FAM[s]
    t = z/F['N']; gs = [[0]*p for _ in range(4)]
    for n in range(p):
        base = Cn(s, n); l = [Fr(0)]*4
        for k in range(1, 4):
            l[k] = Fr((-1)**(k + 1), k)*sum(e*m**k*sum(Fr(1, j**k) for j in range(1, M + 1)) for m, M, e in F['parts'](n))
        ex = [Fr(1), l[1], l[2] + l[1]**2/2, l[3] + l[1]*l[2] + l[1]**3/6]
        for k in range(4): gs[k][n] = base*ex[k]
    tp = modp(t, p)
    g = [sum(modp(cf, p)*pow(tp, n, p) for n, cf in enumerate(G)) % p for G in gs]
    thg = [sum(modp(cf, p)*n*pow(tp, n, p) for n, cf in enumerate(G)) % p for G in gs]
    V = [(A*thg[k] + B*g[k]) % p for k in range(4)]
    q = modp((t**(p - 1) - 1)/p, p); sg = modp(sum(Fr(1, j*j) for j in range(1, p))/p, p)
    i2, i6 = pow(2, -1, p), pow(6, -1, p)
    D3 = (V[3] + A*g[2] + q*(V[2] + A*g[1]) + q*q*i2*(V[1] + A*g[0]) + (q**3*i6 - F['mu']*sg)*V[0]) % p
    D2 = (V[2] + A*g[1] + q*(V[1] + A*g[0]) + q*q*i2*V[0]) % p
    at = modp(1 - z, p)
    S = Sp_modp4(row, p); chi = kron(Dc, p)
    return dict(t=tp, a=at, q=q, sigma=sg, g=g, thg=thg, V=V, D2=D2, D3=D3, S=S, chi=chi)

def check_weighted(pmin=11, pmax=100):
    allok = True
    for row in ROWS:
        rn, s, A, B, z, Dc, Dr, *_ = row; F = FAM[s]; n = 0; ok = True
        for p in sp.primerange(pmin, pmax):
            if (z.numerator*z.denominator*A*B*(1 - z).numerator*Dc*Dr) % p == 0: continue
            d = weighted_data(row, p); P4 = p**4
            rest = (d['S'] - B*d['chi']*p) % P4
            pred = (-F['beta'][0]*modp(z/F['N'], p)*pow(d['a'], -1, p)*d['D3']) % p
            ok &= d['V'][0] == 0 and d['D2'] == 0 and rest % p**3 == 0 and (rest//p**3) % p == pred
            n += 1
        allok &= report('weighted', ok, f"Row {rn:2d}: {n} primes in [{pmin},{pmax})")
    return allok

def check_target(pmin=11, pmax=100):
    allok = True
    for row in ROWS:
        rn, s, A, B, z, Dc, Dr, c, *_ = row; F = FAM[s]; n = 0; ok = True
        for p in sp.primerange(pmin, pmax):
            if (z.numerator*z.denominator*A*B*(1 - z).numerator*Dc*Dr) % p == 0: continue
            d = weighted_data(row, p)
            lhs = d['D3']*pow(d['a'], -1, p) % p
            rhs = (-modp(c, p)*Lneg_modp(Dc, p)*pow(F['beta'][0]*modp(z/F['N'], p), -1, p)) % p
            ok &= lhs == rhs; n += 1
        allok &= report('target', ok, f"Row {rn:2d}: (4.3) at {n} primes in [{pmin},{pmax})")
    return allok

# ---------------------------------------------------------------- main: Theorem 1.1
def check_main(pmax=200):
    allok = True
    for row in ROWS:
        rn, s, A, B, z, Dc, Dr, c, *_ = row; n = 0; ok = True
        for p in sp.primerange(5, pmax):
            if z.denominator % p == 0: continue
            L = Lneg_exact(Dc, p)
            rhs = B*kron(Dc, p)*p + c*p**3*L
            ok &= vp(rhs, p) >= 0 and (Sp_modp4(row, p) - modp(rhs, p**4)) % p**4 == 0; n += 1
        extra = ''
        if rn in EXTRA_P:
            p = EXTRA_P[rn]
            rhs = (B*kron(Dc, p)*p + modp(c, p**4)*p**3*Lneg_modp(Dc, p)) % p**4
            okx = (Sp_modp4(row, p) - rhs) % p**4 == 0; ok &= okx; extra = f" and p={p}: {okx}"
        allok &= report('main', ok, f"Row {rn:2d}: all {n} primes 5<=p<{pmax}, p not dividing den(z){extra}")
    return allok

# ---------------------------------------------------------------- numerical: cm, genus, cformula
mp.mp.dps = 30
def tau0(re, y2): return mp.mpf(sp.Rational(re)) + 1j*mp.sqrt(mp.mpf(sp.Rational(y2)))
def F0num(s, z): return mp.hyp3f2(0.5, mp.mpf(1)/s, 1 - mp.mpf(1)/s, 1, 1, z)
def eta(t): q = mp.exp(2j*mp.pi*t); return mp.exp(2j*mp.pi*t/24)*mp.qp(q)
def zfun(s, t):
    if s == 4: h = (eta(2*t)/eta(t))**24; return 256*h/(1 + 64*h)**2
    if s == 3:
        a = mp.nsum(lambda m, n: mp.exp(2j*mp.pi*t)**(m*m + m*n + n*n), [-25, 25], [-25, 25]); c = 3*eta(3*t)**3/eta(t); x = c**3/a**3
    if s == 2:
        q = mp.exp(2j*mp.pi*t); th3 = 1 + 2*mp.nsum(lambda n: q**(n*n), [1, mp.inf])
        x = 16*q*mp.nsum(lambda n: q**(n*(n + 1)), [0, mp.inf])**4/th3**4
    return 4*x*(1 - x)
def Lchi(D, s): return sum(kron(D, k)*mp.zeta(s, mp.mpf(k)/abs(D)) for k in range(1, abs(D) + 1))/mp.mpf(abs(D))**s
def _inner(x, b):
    S = mp.sinh(2*mp.pi*b); C = mp.cosh(2*mp.pi*b); co = mp.cos(2*mp.pi*x)
    return -(mp.pi*(2*mp.pi*C*b*(C - co) - S*((C - co) + b*2*mp.pi*S))/(b**2*(C - co)**2))/(2*b)
def Gcal(t):
    """G(tau) = (Im tau)^2/(4 pi^2) sum' |m + n tau|^{-4}"""
    x, y = mp.re(t), mp.im(t); tot = 2*mp.zeta(4) + mp.pi*mp.zeta(3)/y**3; n = 1
    while True:
        R = _inner(n*x, n*y) - mp.pi/(2*(n*y)**3); tot += 2*R
        if abs(R) < mp.mpf(10)**-28: break
        n += 1
    return y**2/(4*mp.pi**2)*tot
def check_numerical():
    ok_cm = ok_W = ok_c = True; worst = [0, 0, 0]
    for row in ROWS:
        rn, s, A, B, z, Dc, Dr, c, re, y2, W = row; F = FAM[s]; ell = F['ell']; t0 = tau0(re, y2)
        zz = zfun(s, t0); rz = mp.sqrt(1 - zz)
        Th = lambda t: F0num(s, zfun(s, t))
        d = (1/(2j*mp.pi*Th(t0)*rz))*(2/(2j*mp.im(t0)) + mp.diff(Th, t0)/Th(t0))
        e0 = abs(d - (-mp.mpf(B)/A)) + abs(zz - mp.mpf(z.numerator)/z.denominator)
        Dl = Gcal(ell*t0) - Gcal(t0); Lr = mp.zeta(2) if Dr == 1 else Lchi(Dr, 2)
        Wn = Dl*mp.pi**2/(Lchi(Dc, 2)*Lr); e1 = abs(Wn - mp.mpf(W.numerator)/W.denominator)
        zf = mp.mpf(z.numerator)/z.denominator
        cf = -mp.mpf(F['gamma'].numerator)/F['gamma'].denominator*mp.mpf(F['Lambda'].numerator)/F['Lambda'].denominator*zf*A*Dl/(mp.sqrt(1 - zf)*Lchi(Dc, 2))
        e2 = abs(cf - mp.mpf(c.numerator)/c.denominator)
        ok_cm &= e0 < 1e-10; ok_W &= e1 < 1e-25; ok_c &= e2 < 1e-25
        worst = [max(worst[0], e0), max(worst[1], e1), max(worst[2], e2)]
    report('cm', ok_cm, f"delta_CM = -B/A and z(tau_0) = z at all {len(ROWS)} points (max error {mp.nstr(worst[0], 3)})")
    report('genus', ok_W, f"W as in Table 3 for all {len(ROWS)} rows (max error {mp.nstr(worst[1], 3)})")
    report('cformula', ok_c, f"c as in Table 1 for all {len(ROWS)} rows (max error {mp.nstr(worst[2], 3)})")
    return ok_cm and ok_W and ok_c

# ---------------------------------------------------------------- endpoint: Proposition 7.1
def endpoint(D, p):
    x = sp.symbols('x'); f = abs(D); Phi = sp.Poly(sp.cyclotomic_poly(f, x), x, modulus=p)
    red = lambda P: sp.Poly(P, x, modulus=p).rem(Phi); pw = lambda e: red(sp.Poly(x**(e % f), x, modulus=p))
    Z = sp.Poly(0, x, modulus=p)
    Gs = red(sum((kron(D, a)*sp.Poly(x**a, x, modulus=p) for a in range(1, f + 1)), Z))
    tot = Z
    for a in range(1, f + 1):
        ch = kron(D, a)
        if ch == 0: continue
        num = red(sum((sp.Poly(pow(n*n, -1, p), x, modulus=p)*pw(a*n) for n in range(1, p)), Z))
        den = red(sp.Poly(1, x, modulus=p) - pw(a*p))
        inv = sp.Poly(sp.invert(den.as_expr(), Phi.as_expr(), domain=sp.GF(p)), x, modulus=p)
        tot = red(tot + ch*red(num*inv))
    return red(tot - red(Gs*sp.Poly(Lneg_modp(D, p), x, modulus=p))).is_zero
def check_endpoint():
    allok = True
    for D in [-3, -4, -7, -8, -11, -15]:
        r = [endpoint(D, p) for p in sp.primerange(17, 60) if D % p]
        allok &= report('endpoint', all(r), f"chi_{D}: {len(r)} primes 17 <= p < 60")
    return allok

# ---------------------------------------------------------------- example: Appendix B
def example(rows=(4, 19), p=13):
    for rn in rows:
        row = ROWS[rn - 1]; _, s, A, B, z, Dc, Dr, c, *_ = row; F = FAM[s]
        d = weighted_data(row, p); P4 = p**4
        L = Lneg_modp(Dc, p); rest = ((d['S'] - B*d['chi']*p) % P4)
        print(f"\nRow {rn}: ({A}n+{B}), s={s}, z={z}, p={p}")
        print(f"  t = {d['t']},  a(t) = {d['a']},  q_p = {d['q']},  sigma_p = {d['sigma']}  (all in F_{p})")
        print(f"  g_j(t)       j=0..3: {d['g']}")
        print(f"  (theta g_j)(t)     : {d['thg']}")
        print(f"  (V g_j)(t)         : {d['V']}    [V = A theta + B]")
        print(f"  D_2p = {d['D2']},  D_3p = {d['D3']}")
        print(f"  S_p mod p^4 = {d['S']},  chi(p) = {d['chi']},  (S_p - B chi(p) p)/p^3 = {rest//p**3 % p if rest % p**3 == 0 else 'not divisible'} (mod p)")
        print(f"  -(beta0 t/a) D_3p = {(-F['beta'][0]*d['t']*pow(d['a'], -1, p)*d['D3']) % p}")
        print(f"  L(3-p,chi) = {L},  c = {c},  c L(3-p,chi) = {modp(c, p)*L % p}  (mod p)")

CHECKS = dict(ops=check_ops, division=check_division, Hp=check_Hp, periods=check_periods, genuschar=check_genuschar,
              weighted=check_weighted, target=check_target, main=check_main, numerical=check_numerical,
              endpoint=check_endpoint, example=example)
if __name__ == '__main__':
    which = sys.argv[1:] or list(CHECKS)
    for w in which: CHECKS[w]()
