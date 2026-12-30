"""Wave 7 task 2 (brief notes/handoff_2026-12-30h_2_AGfree_s34.md): reflections of the upper half for s = 3, 4.

Rows 5-25 of tab:series with s in {3, 4}:  S_p = sum_{k<p} (A k + B) a_k z^k,  a_k = (1/2)_k (1/s)_k (1-1/s)_k / k!^3.
p >= 5, h = (p-1)/2, J = floor(p/s), N = h-J-1, a in {1/s, 1-1/s} with a == J+1 (mod p) (Lemma lem:halfmid),
S_mid = sum_{h<k<p-J}, S_top = sum_{p-J<=k<p}  (Lemma lem:halftop).  w = 1/z.

Checked here, in exact arithmetic, at every prime 19 <= p < PMAX prime to 6 z (1-z) A B (default 400):
 (a) top reflection (lem:s34refl(a)):  S_top/p^3 == mu_s z^{-J} c_top * sum_{i=1}^{J} (A i - A a + B) T_-(i) z^i  (mod p),
     T_-(i) = (i-1)! (1/2-a)_i (1-2a)_i / (1-a)_i^3,  c_top = J!^3 / ((1/2)_{J+1} (1-a)_J (a)_{J+1});
     termwise, and the term identity j <-> i = J+1-j modulo p.
 (b) middle reflection (lem:s34refl(b)):  exact identity of the factorial sum of lem:halfmid under n -> N-m, and
     S_mid/p^2 == kappa * sum_{m=0}^{N} (A m + B + A/2) T_+(m) z^m (mod p),
     T_+(m) = m! (a+1/2)_m (3/2-a)_m / (3/2)_m^3,  kappa = -(-1)^N z^{1-h} (h-1)!^3 / (2 s h! N! (h+J)!);
     for s = 4, T_+(m) = (4m+1) C(4m,2m) / ((2m+1)^3 C(2m,m)^2) exactly.
 (c) calibration: Row 12: the reflected middle sum == 0 (mod p) (from prop:halfsplitGZ);
     Row 11: kappa * sum == -(-1/p) q_p(2) (mod p) (from prop:halfsplitWZ, S_top == 0 mod p^3 there).
     All rows: S_hi/p^2 == S_mid/p^2 (mod p) and its value against the P_2 of tab:halfsplit is NOT re-fitted here.
 (d) Guillera's non-terminating pairs cut at p (Zudilin's scheme S_p = sum_{n<p} G(n,K) - sum_{k<K} F(p,k)):
     valuations of F(p,k) for Row 9 (both pairs of [Gui09, (25)-(26), (29)-(30)]).
 (e) Row 12's terminating pair (lem:halfsplitWZ12) cut at p:  S_p = F(p-1,p-1) + sum_{k=1}^{p-1} G(p,k) exactly;
     valuations of the pieces k <= h, k = h+1, k >= h+2 and F(p-1,p-1).
Pure Python.  Usage: python3 scripts/halfsplit_s34_refl.py [PMAX]   -> data/anomalous/outside/halfsplit_s34_refl.txt
"""
import sys, os
from fractions import Fraction as Fr
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
F = Fr
ROWS = {
 5: (3, 5, 1, F(-9, 16)), 6: (3, 6, 1, F(1, 2)), 7: (3, 15, 2, F(2, 27)), 8: (3, 33, 4, F(4, 125)), 9: (3, 51, 7, F(-1, 16)),
 10: (3, 9, 1, F(-1, 80)), 11: (4, 20, 3, F(-1, 4)), 12: (4, 8, 1, F(1, 9)), 13: (4, 28, 3, F(-1, 48)), 14: (4, 10, 1, F(1, 81)),
 15: (4, 7, 1, F(32, 81)), 16: (4, 65, 8, F(-256, 3969)), 17: (4, 260, 23, F(-1, 324)), 18: (4, 40, 3, F(1, 2401)),
 19: (4, 280, 19, F(1, 9801)), 20: (4, 26390, 1103, F(1, 99 ** 4)), 21: (4, 21460, 1123, F(-1, 882 ** 2)),
 22: (4, 644, 41, F(-1, 25920)), 23: (3, 615, 53, F(-1, 1024)), 24: (3, 165, 13, F(-1, 3024)), 25: (3, 14151, 827, F(-1, 250000)),
}
def isprime(n): return n > 1 and all(n % d for d in range(2, int(n ** .5) + 1))
def primes(a, b): return [q for q in range(a, b) if isprime(q)]
def md(x, M): x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M
def vp(x, p):
    x = Fr(x)
    if x == 0: return 10 ** 6
    n, d, c = x.numerator, x.denominator, 0
    while n % p == 0: n //= p; c += 1
    while d % p == 0: d //= p; c -= 1
    return c
def poch(a, n):
    r = Fr(1)
    for i in range(n): r *= a + i
    return r
def fact(n):
    r = 1
    for i in range(2, n + 1): r *= i
    return r
def binom(n, k): return fact(n) // (fact(k) * fact(n - k))
def leg(a, p):
    t = pow(a % p, (p - 1) // 2, p); return 1 if t == 1 else -1
def primefactors(n):
    n = abs(n); out = set(); d = 2
    while d * d <= n:
        while n % d == 0: out.add(d); n //= d
        d += 1
    if n > 1: out.add(n)
    return out

out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

say(f'# halfsplit_s34_refl.py, PMAX={PMAX}')
# ---------- (a), (b), (c) ----------
tot = {}
for row, (s, A, B, z) in ROWS.items():
    bad = set(primefactors(6)) | primefactors(z.numerator) | primefactors(z.denominator) | \
          primefactors((1 - z).numerator) | primefactors((1 - z).denominator) | primefactors(A) | primefactors(B)
    ok = {'a_term': 0, 'a_sum': 0, 'b_exact': 0, 'b_sum': 0, 's4binom': 0, 'cal': 0, 'n': 0}
    for p in primes(19, PMAX):
        if p in bad: continue
        ok['n'] += 1
        h = (p - 1) // 2; J = p // s; N = h - J - 1; P4 = p ** 4
        a = F(1, s) if (J + 1 - F(1, s)) % p == 0 or md(J + 1 - F(1, s), p) == 0 else F(s - 1, s)
        assert md(a - (J + 1), p) == 0
        # a_k mod p^4 relative: compute exactly as Fractions for k < p (fine for p < 400? use ratio recursion mod p^8 with valuations)
        al = (F(1, 2), F(1, s), F(s - 1, s)); mu = F(s - 1, 2 * s * s)
        # exact a_k as Fraction is heavy; use p-adic (valuation, unit mod p^6)
        M6 = p ** 6
        vk = [0]; uk = [1]
        for k in range(1, p):
            num = 1; den = k ** 3; v = vk[-1] - 3 * vp(k, p)
            for x in al:
                y = x + k - 1; e = vp(y, p); v += e; num *= y / Fr(p) ** e
            u = md(num, M6) * pow(den // p ** (3 * vp(k, p)), -1, M6) % M6
            vk.append(v); uk.append(uk[-1] * u % M6)
        def term(k, prec):  # (A k + B) a_k z^k mod p^prec, as integer (v_k >= 0)
            v = vk[k]
            if v >= prec: return 0
            return (A * k + B) * uk[k] % p ** prec * md(z ** k, p ** prec) * p ** v % p ** prec
        Stop = sum(term(k, 4) for k in range(p - J, p)) % P4
        Smid = sum(term(k, 4) for k in range(h + 1, p - J)) % P4
        assert Stop % p ** 3 == 0 and Smid % p ** 2 == 0
        # (a) top reflection
        ctop = F(fact(J) ** 3) / (poch(F(1, 2), J + 1) * poch(1 - a, J) * poch(a, J + 1))
        Tm = lambda i: F(fact(i - 1)) * poch(F(1, 2) - a, i) * poch(1 - 2 * a, i) / poch(1 - a, i) ** 3
        good = True
        for i in range(1, J + 1):
            j = J + 1 - i
            lhs = md((A * j - B) * z ** (-j) / (j ** 3 * poch(F(1, 2), j) * poch(F(1, s), j) * poch(F(s - 1, s), j) / F(fact(j)) ** 3), p)
            rhs = md(z ** (-J - 1) * ctop * (A * i - A * a + B) * Tm(i) * z ** i, p)
            if lhs != rhs: good = False
        ok['a_term'] += good
        rhs = md(mu * z ** (-J) * ctop * sum((A * i - A * a + B) * Tm(i) * z ** i for i in range(1, J + 1)), p)
        ok['a_sum'] += (Stop // p ** 3 - rhs) % p == 0
        # (b) middle reflection: exact identity of lem:halfmid's factorial sum
        lhs_ex = sum((-1) ** n * (B - A * (J + 1 + n)) * F(fact(J + n) ** 3 * fact(N - n), fact(n) * fact(2 * J + 1 + n)) * z ** (-n) for n in range(N + 1))
        pref = (-1) ** N * F(fact(h - 1) ** 3, fact(N) * fact(h + J)) * z ** (-N)
        rhs_ex = pref * sum((B - A * h + A * m) * fact(m) * poch(F(-N), m) * poch(F(-h - J), m) / poch(F(1 - h), m) ** 3 * z ** m for m in range(N + 1))
        ok['b_exact'] += lhs_ex == rhs_ex
        Tp = lambda m: F(fact(m)) * poch(a + F(1, 2), m) * poch(F(3, 2) - a, m) / poch(F(3, 2), m) ** 3
        kappa = -(-1) ** N * z ** (1 - h) * F(fact(h - 1) ** 3, 2 * s * fact(h) * fact(N) * fact(h + J))
        refl = sum((A * m + B + F(A, 2)) * Tp(m) * z ** m for m in range(N + 1))
        ok['b_sum'] += (Smid // p ** 2 - md(kappa * refl, p)) % p == 0
        if s == 4:
            ok['s4binom'] += all(Tp(m) == F((4 * m + 1) * binom(4 * m, 2 * m), (2 * m + 1) ** 3 * binom(2 * m, m) ** 2) for m in range(N + 1))
        # (c) calibration
        if row == 12: ok['cal'] += md(refl, p) == 0
        elif row == 11:
            q2 = (pow(2, p - 1, p * p) - 1) // p % p
            ok['cal'] += (md(kappa * refl, p) + leg(-1, p) * q2) % p == 0
        else: ok['cal'] += 1
    say(f'row {row:2d} s={s} z={z}: primes {ok["n"]}; (a) termwise {ok["a_term"]}, sum {ok["a_sum"]}; (b) exact {ok["b_exact"]}, '
        f'mod p {ok["b_sum"]}' + (f', s=4 binomial form {ok["s4binom"]}' if s == 4 else '') +
        (f'; (c) calibration {ok["cal"]}' if row in (11, 12) else ''))
    tot[row] = ok

# ---------- (d) Guillera's pairs for Row 9 ----------
say('# (d) Row 9, Guillera pairs [Gui09]: G(n,k+1)-G(n,k)=F(n+1,k)-F(n,k); valuations of F(p,k), k = 0..p-1')
def B9_1(n, k):
    k = Fr(k)
    return (poch(F(1, 2) - k, n) * poch(F(1, 2) + k, n) * poch(F(1, 3), n) * poch(F(2, 3), n)
            / (poch(F(1, 2) + k / 2, n) * poch(1 + k / 2, n) * poch(1 + k, n) * poch(1, n))) * poch(F(1, 3), int(k)) * poch(F(2, 3), int(k)) / poch(1, int(k)) ** 2
def B9_2(n, k):
    k = Fr(k)
    return (poch(F(1, 2), n) * poch(F(1, 2) + 2 * k, n) * poch(F(1, 3) + k, n) * poch(F(2, 3) + k, n)
            / (poch(F(1, 2) + k / 2, n) * poch(1 + k / 2, n) * poch(1 + k, n) * poch(1, n))) * poch(F(1, 4), int(k)) * poch(F(3, 4), int(k)) / poch(1, int(k)) ** 2
z9 = F(-1, 16)
pairs = {
 'sol1 (25)-(26)': (lambda n, k: z9 ** n * B9_1(n, k) * ((51 * n + 7) * (2 * n + 1) + k * (90 * n + 24 * k + 28)) / (2 * n + k + 1),
                    lambda n, k: z9 ** n * B9_1(n, k) * 16 * n * (6 * n - 3 * k - 2) / (2 * n - 2 * k - 1)),
 'sol2 (29)-(30)': (lambda n, k: z9 ** n * B9_2(n, k) * ((51 * n + 7) * (2 * n + 1) + k * (114 * n + 36 * k + 37)) / (2 * n + k + 1),
                    lambda n, k: z9 ** n * B9_2(n, k) * (-9) * n * (6 * n * n + 30 * n * k + 13 * n - 7 * k - 3) / ((3 * k + 1) * (3 * k + 2))),
}
for name, (G, Fp) in pairs.items():
    badrel = sum(G(n, k + 1) - G(n, k) != Fp(n + 1, k) - Fp(n, k) for n in range(8) for k in range(6))
    say(f'  {name}: WZ relation fails at {badrel} of 48 points (n<8, k<6); G(n,0) = Row-9 summand: {all(G(n,0) == (51*n+7)*poch(F(1,2),n)*poch(F(1,3),n)*poch(F(2,3),n)/F(fact(n))**3*z9**n for n in range(10))}')
    for p in [19, 23, 29, 31]:
        say(f'    p={p}: v_p F(p,k) =', [vp(Fp(p, k), p) for k in range(p)])
        say(f'    p={p}: v_p sum_(n<p) G(n,K), K=0..p-1 =', [vp(sum(G(n, K) for n in range(p)), p) for K in range(p)])

# ---------- (e) Row 12 terminating pair cut at p ----------
say('# (e) Row 12 pair of lem:halfsplitWZ12 cut at p: S_p = F(p-1,p-1) + sum_{k=1}^{p-1} G(p,k) exactly')
def F12(n, k):
    if n < k: return F(0)
    return F(4, 3) ** k * (8 * n - 2 * k + 1) * poch(F(1, 2), n - k) * poch(F(1, 2), 2 * n + k) / (36 ** n * fact(n - k) * fact(n) ** 2 * poch(F(1, 2), k))
def G12(n, k):
    if n < k or n == 0: return F(0)
    return 18 * F(4, 3) ** k * poch(F(1, 2), n - k) * poch(F(1, 2), 2 * n + k - 1) / (36 ** n * fact(n - 1) ** 2 * fact(n - k) * poch(F(1, 2), k))
for p in primes(19, 80):
    h = (p - 1) // 2
    Sp = sum(F12(n, 0) for n in range(p)); Ff = F12(p - 1, p - 1); Gs = [G12(p, k) for k in range(1, p)]
    lo = sum(Gs[:h]); mid = Gs[h]; hi = sum(Gs[h + 1:])
    say(f'  p={p}: identity {Sp == Ff + lo + mid + hi}; v(F(p-1,p-1))={vp(Ff,p)}, v(sum k<=h)={vp(lo,p)}, v(G(p,h+1))={vp(mid,p)}, v(sum k>=h+2)={vp(hi,p)}')
# ---------- (f) Row 12 full law reduced to (I) and (II) ----------
say('# (f) Row 12: X = sum_{n=h}^{p-1} F(n,h) = F(h,h)(1 + (3p/4) Sigma_p) exactly; Glo = sum_{k<=h} G(p,k);')
say('#     (I)  Sigma_p == 2q3 - 8/3 q2 + p(q3^2/2 - 4 q2 q3 + 4 q2^2) (mod p^2)   [<=> X == chi_-3(p) p (mod p^4)]')
say('#     (II) sum_{j<=h} 3^j/(j^2 C(2j,j)) == (15/2) chi_-3(p) L(3-p,chi_-3) (mod p)   [<=> Glo == -(15/8) p^3 L (mod p^4)]')
Ltab = {}
fn = os.path.join(ROOT, 'data', 'lvals', 'odd_-3.txt')
for line in open(fn):
    u = line.split()
    if len(u) == 2 and u[1] != 'ERR': Ltab[int(u[0])] = int(u[1])
def Lm3(p):
    if p in Ltab: return Ltab[p]
    f = 3; n = p - 2; M = p * p
    S = sum(((1 if a % 3 == 1 else -1) if a % 3 else 0) * pow(a, n, M) for a in range(1, f * p + 1)) % M
    return (-(S // p) * pow(f, -1, p) * pow(n, -1, p)) % p
cnt = {k: 0 for k in ('exactX', 'termG', 'refl', 'I', 'II', 'Xlaw', 'Glaw', 'full', 'n')}
for p in primes(5, PMAX):
    h = (p - 1) // 2; chi = leg(-3, p); P4 = p ** 4; P2 = p * p
    cnt['n'] += 1
    q2 = F(2 ** (p - 1) - 1, p); q3 = F(3 ** (p - 1) - 1, p)
    Fhh = F12(h, h)
    Sig = F(0); num = F(1); den = F(1)
    for j in range(1, h + 1):
        for m in (2 * j - 3, 2 * j - 2):
            if m >= 1: num *= 1 + F(3 * p, 2 * m)
        den *= (1 + F(p, 2 * j - 1)) ** 2
        Sig += F(8 * j + 3 * p - 2, 2 * j * (2 * j - 1) * 9 ** j) * num / den
    X = sum(F12(n, h) for n in range(h, p))
    cnt['exactX'] += X == Fhh * (1 + F(3 * p, 4) * Sig)
    tgt = 2 * q3 - F(8, 3) * q2 + p * (q3 ** 2 / 2 - 4 * q2 * q3 + 4 * q2 ** 2)
    cnt['I'] += md(Sig - tgt, P2) == 0
    cnt['Xlaw'] += md(X - chi * p, P4) == 0
    Lv = Lm3(p)
    S3 = sum(F(3 ** j, j * j * binom(2 * j, j)) for j in range(1, h + 1))
    cnt['II'] += (md(S3, p) - md(F(15, 2), p) * chi * Lv) % p == 0
    good = all(md(G12(p, k) / p ** 3 + F(3, 8) * F(16, 3) ** k / (k * (2 * k - 1) * binom(2 * k, k)), p) == 0 for k in range(1, h + 1))
    cnt['termG'] += good
    cnt['refl'] += all(md(F(16 ** j, j * (2 * j - 1) * binom(2 * j, j)) - 2 * leg(-1, p) * F(1, (h + 1 - j) ** 2 * binom(2 * (h + 1 - j), h + 1 - j)), p) == 0 for j in range(1, h + 1))
    Glo = sum(G12(p, k) for k in range(1, h + 1))
    cnt['Glaw'] += (md(Glo / p ** 3, p) + md(F(15, 8), p) * Lv) % p == 0 if vp(Glo, p) >= 3 else False
    Sp = sum(F12(n, 0) for n in range(p))
    cnt['full'] += (md(Sp - chi * p, P4) // p ** 3 + md(F(15, 8), p) * Lv) % p == 0 and md(Sp - chi * p, P4) % p ** 3 == 0
say(f"  primes 5<=p<{PMAX}: {cnt['n']}; X = F(h,h)(1+(3p/4)Sigma_p) exactly: {cnt['exactX']}; (I): {cnt['I']}; X == chi p (mod p^4): {cnt['Xlaw']};")
say(f"  G(p,k)/p^3 == -(3/8)(16/3)^k/(k(2k-1)C_k) termwise: {cnt['termG']}; reflection (*): {cnt['refl']}; (II): {cnt['II']}; Glo == -(15/8)p^3 L: {cnt['Glaw']}; S_p == chi p - (15/8)p^3 L (mod p^4): {cnt['full']}")

# ---------- (g) proof of (I): the p-digit as a finite-dilogarithm relation, with an exact certificate ----------
say('# (g) (I) modulo p^2: P0 + p P1 with P0 = (4/3)l1(1/3)+(2/3)l1(-1/3) exactly; P1 reduced by lem:row12FE(1) to Li2 at {2,3}-units;')
say('#     the remaining relation R == 0 is a combination of instances of lem:row12FE(1)+stuffle (D(x,y)+D(y,x)=l1(x)l1(y)-Li2(xy)) and of inversion')
from collections import defaultdict
def _isprime(n): return n>1 and all(n%d for d in range(2,int(n**.5)+1))
def _md(x,M): x=F(x); return x.numerator*pow(x.denominator,-1,M)%M
def is23(t):
    t=abs(F(t))
    if t==0: return False
    for d in (t.numerator,t.denominator):
        while d%2==0: d//=2
        while d%3==0: d//=3
        if d!=1: return False
    return True
def qvec(t):  # q_t = sum e_l q_l (t^{p-1} = 1 + p q_t);  sign irrelevant (p-1 even)
    t=abs(F(t)); e={'q2':0,'q3':0}
    for d,s in ((t.numerator,1),(t.denominator,-1)):
        while d%2==0: d//=2; e['q2']+=s
        while d%3==0: d//=3; e['q3']+=s
    return e
def lam(t): # lambda(t) == -t q_t - (1-t) q_{1-t}  (mod p), linear form
    t=F(t); r=defaultdict(F)
    for k,v in qvec(t).items(): r[k]+=-t*v
    if t!=1:
        for k,v in qvec(1-t).items(): r[k]+=-(1-t)*v
    return r
def mulq(a,b):
    r=defaultdict(F)
    for k1,v1 in a.items():
        for k2,v2 in b.items(): r[('qq',)+tuple(sorted((k1,k2)))]+=v1*v2
    return r
def addto(r,c,d):
    for k,v in d.items(): r[k]+=c*v
def Li(t):
    t=F(t)
    if t in (0,1,-1): return {}
    return {('Li2',t):F(1)}
S=sorted({s*F(2**a*3**b) for a in range(-4,5) for b in range(-3,4) for s in (1,-1) if is23(1-s*F(2**a*3**b)) and s*F(2**a*3**b) not in (1,)})

rels=[]; inst=[]
for x in S:
    for y in S:
        cy=y/(y-1); cx=x/(x-1)
        r=defaultdict(F)
        addto(r,-y,Li(1-x)); addto(r,y-1,Li(cy*(1-x))); addto(r,-(y-1),Li(cy))
        addto(r,-x,Li(1-y)); addto(r,x-1,Li(cx*(1-y))); addto(r,-(x-1),Li(cx))
        addto(r,1,mulq(lam(x),lam(y))); addto(r,1,Li(x*y))
        rels.append({k:v for k,v in r.items() if v!=0}); inst.append(('stuffle',x,y))
syms=set(k for r in rels for k in r if k[0]=='Li2')
for k in sorted(syms):
    t=k[1]; r=defaultdict(F); addto(r,1,Li(1/t)); addto(r,-1/t,Li(t)); rels.append({k:v for k,v in r.items() if v!=0}); inst.append(('inversion',t,None))
def evalrel(e,p):
    q={'q2':(pow(2,p-1,p*p)-1)//p%p,'q3':(pow(3,p-1,p*p)-1)//p%p}; s_=0
    for k,v in e.items():
        if k[0]=='qq': s_+=md(v,p)*q[k[1]]*q[k[2]]
        else: s_+=md(v,p)*sum(md(k[1]**m/(m*m),p) for m in range(1,p))
    return s_%p
R={('Li2',F(2,3)):F(-2),('Li2',F(4,3)):F(-1,3),('Li2',F(1,3)):F(-10,3),('Li2',F(1,2)):F(4),('Li2',F(-1,3)):F(2,3),('qq','q2','q2'):F(4,9),('qq','q2','q3'):F(8,3),('qq','q3','q3'):F(-5,2)}
keys=sorted(set(k for r in rels for k in r)|set(R),key=str); idx={k:i for i,k in enumerate(keys)}
basis=[]
def red(v,combo):
    for piv,b,cb in basis:
        if v[piv]!=0:
            f=v[piv]; v=[a-f*bb for a,bb in zip(v,b)]; combo=dict(combo)
            for kk,cc in cb.items(): combo[kk]=combo.get(kk,F(0))-f*cc
    return v,combo
for i,r in enumerate(rels):
    v=[F(0)]*len(keys)
    for k,c in r.items(): v[idx[k]]=c
    v,cb=red(v,{i:F(1)}); piv=next((j for j,a in enumerate(v) if a!=0),None)
    if piv is None: continue
    f=v[piv]; basis.append((piv,[a/f for a in v],{k:c/f for k,c in cb.items()}))
vR=[F(0)]*len(keys)
for k,c in R.items(): vR[idx[k]]=c
res,cb=red(vR,{}); cert_={k:-c for k,c in cb.items() if c!=0}
chk=defaultdict(F)
for i,c in cert_.items(): addto(chk,c,rels[i])
chk={k:v for k,v in chk.items() if v!=0}
say(f'  instances {len(rels)} (stuffle pairs over the {len(S)} {{2,3}}-units t with 1-t a {{2,3}}-unit, and inversion); R in their span: {all(a==0 for a in res)}; formal check sum = R: {chk==R}')
say('  certificate R = sum c_i (instance_i):')
for i,c in sorted(cert_.items()): say(f'    {c} * {inst[i]}')
okrel=0; nrel=0
for pp in primes(5,PMAX if PMAX<200 else 200):
    nrel+=1; okrel+= all(evalrel(rels[i],pp)==0 for i in cert_) and evalrel(R,pp)==0
say(f'  each instance used, and R itself, == 0 (mod p) at all primes 5<=p<{min(PMAX,200)}: {okrel} of {nrel}')

cntg={'P0':0,'P1':0,'n':0}
def Li2p(t,pp): return sum(md(F(t)**m/(m*m),pp) for m in range(1,pp))%pp
for pp in primes(5,PMAX if PMAX<200 else 200):
    cntg['n']+=1; h=(pp-1)//2; P2=pp*pp
    q2=F(2**(pp-1)-1,pp); q3=F(3**(pp-1)-1,pp)
    l1=lambda x: sum(F(x)**m/m for m in range(1,pp))
    P0=F(4,3)*l1(F(1,3))+F(2,3)*l1(F(-1,3))
    P0f=2*q3-F(8,3)*q2+pp*(-2*q3**2+F(8,3)*q2*q3-F(8,9)*q2**2)
    cntg['P0']+=(md(P0-P0f,P2)+pp*(md(F(4,3),pp)*Li2p(F(2,3),pp)+md(F(2,3),pp)*Li2p(F(4,3),pp)))%P2==0
    H=[F(0)]
    for i in range(1,pp): H.append(H[-1]+F(1,i))
    O=[F(0)]
    for j in range(1,h+1): O.append(O[-1]+F(1,2*j-1))
    P1=sum(F(1,9**j)*(F(3,2*j*(2*j-1))+(F(1,j)+F(2,2*j-1))*(F(3,2)*H[2*j-2]-2*O[j])) for j in range(1,h+1))
    Sig=F(0); num=F(1); den=F(1)
    for j in range(1,h+1):
        for m in (2*j-3,2*j-2):
            if m>=1: num*=1+F(3*pp,2*m)
        den*=(1+F(pp,2*j-1))**2
        Sig+=F(8*j+3*pp-2,2*j*(2*j-1)*9**j)*num/den
    P1f=(md(F(-2,3),pp)*Li2p(F(2,3),pp)+md(F(1,3),pp)*Li2p(F(4,3),pp)-md(F(10,3),pp)*Li2p(F(1,3),pp)+4*Li2p(F(1,2),pp)
         +md(F(2,3),pp)*Li2p(F(-1,3),pp)+md(F(16,3)*q2*q2-4*q2*q3,pp))%pp
    cntg['P1']+=md(P1,pp)==P1f and md(Sig-P0-pp*P1,P2)==0
say(f"  P0 == 2q3-8q2/3+p(-2q3^2+8q2q3/3-8q2^2/9-(4/3)Li2(2/3)-(2/3)Li2(4/3)) (mod p^2): {cntg['P0']} of {cntg['n']} primes 5<=p<{min(PMAX,200)};")
say(f"  Sigma_p == P0+pP1 (mod p^2) and P1 == -(2/3)Li2(2/3)+(1/3)Li2(4/3)-(10/3)Li2(1/3)+4Li2(1/2)+(2/3)Li2(-1/3)+16q2^2/3-4q2q3 (mod p): {cntg['P1']} of {cntg['n']}")
open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'halfsplit_s34_refl.txt'), 'w').write('\n'.join(out) + '\n')
