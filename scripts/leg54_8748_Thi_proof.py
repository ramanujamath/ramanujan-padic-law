"""Leg54 at 1/8748, good side: the upper half T_hi of T_p and the reflection k = p - j.

Notation: p >= 7 prime, h = (p-1)/2, w0 = -1/8640, g_k = C(2k,k)^2 C(3k,k) = 108^k A(k),
A(k) = (1/2)_k (1/3)_k (2/3)_k / k!^3, T_hi = sum_{h<k<p} (18+162k) g_k w0^k.
B_p(j) = (1/2-p)_j (1/3-p)_j (2/3-p)_j / j!^3 (the Pochhammer symbols of A shifted by -p).

Checked here, each statement separately, with exact arithmetic:
 (L1) exact reflection, 1 <= j <= p-1:  g_j g_{p-j} = g_p (-1)^j C(p,j)^3 A(j)/B_p(j)       [exact, 7 <= p < 60]
 (L2) 1 <= j <= h:  j^3 g_j g_{p-j} == eps_j p^3 (1 + p X_j)  (mod p^5),
      eps_j = -12 (j < p/3), +6 (p/3 < j <= h),  X_j = 3H'_{3j} + 2H_{2j} - 5H_j + 3/j,
      H' omitting the term 1/p; and v_p(g_j) = 0 resp. 1                                   [19 <= p < PMAX]
 (P1) exact: T_hi = g_p w0^p sum_{j=1}^h (18+162(p-j)) 80^j C(p,j)^3 / B_p(j)                 [exact, 7 <= p < 60;
                                                                                               mod p^4, 19 <= p < PMAX]
 (P2) T_hi == (p^3/720) Sigma_A - (p^2/1440) (1 + p q_p(w0)) Sigma_B  (mod p^4),
      Sigma_A = sum_{j<p/3} (18-162j) (-80)^j / (j^3 A(j))                    (mod p),
      Sigma_B = sum_{p/3<j<=h} (18+162p-162j) (1+pX_j) (-80)^j p / (j^3 A(j))  (mod p^2),
      q_p(w0) = -6 q_p(2) - 3 q_p(3) - q_p(5)                                                 [19 <= p < PMAX]
 (F)  the fitted law of T_hi (scripts/leg54_8748_halves.py) rewritten through (P2):
      (1/720) p Sigma_A - (1/1440)(1 + p q_p(w0)) Sigma_B == chi_{-15}(p)(P2 + P3 p) + (9/2) p L(3-p,chi_{-15})  (mod p^2)
      This is the open step; it is checked, not proved.                                       [19 <= p < PMAX]
 --fit: lattice test (needs fpylll) whether Sigma_A mod p alone lies in the span of
      {1, chi_{-3}, (5/p), chi_{-15}} x {q_l q_m, Li(-2), Li(1/5), Li(-1/5), L(3-p,chi_d), d = -15,-3,-20,-4}.
--lo:  the lower half T_lo = Poly + Harm + Mid, with Poly the terminating sum over k <= floor(p/3) of
      (18+162k) A'(k) (-1/80)^k, A'(k) = (-1)^k C(h,k) C(N_1,k) C(N_2,k), N_a in [0,p), N_a == -a mod p (a = 1/3, 2/3),
      Harm = the same range with A(k) - A'(k), Mid = the terms floor(p/3) < k <= h.  Each piece is == 0 mod p and their
      first digits add up to 18 chi_{-15}(p); lattice test (needs fpylll) whether each first digit alone lies in the span of
      {1, chi_{-3}, (5/p), chi_{-15}} x {1, q_p(2), q_p(3), q_p(5)}.
Usage: python3 scripts/leg54_8748_Thi_proof.py [PMAX] [--fit] [--lo]     (default PMAX = 400)"""
import sys, os
from fractions import Fraction as F
from math import comb, factorial
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
A3 = (F(1, 2), F(1, 3), F(2, 3))
W0 = F(-1, 8640)

def primes(a, b):
    s = bytearray([1]) * b; out = []
    for i in range(2, b):
        if s[i]:
            if i >= a: out.append(i)
            s[i*i::i] = bytearray(len(s[i*i::i]))
    return out
def jac(a, n):
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0
def md(x, M): x = F(x); return x.numerator * pow(x.denominator, -1, M) % M
def tab(d): return {int(a.split()[0]): int(a.split()[1]) for a in open(os.path.join(ROOT, 'data', 'lvals', f'odd_{d}.txt')) if a.split()[1] != 'ERR'}
def li2(x, p):
    xv = md(x, p); s = 0; t = 1
    for k in range(1, p): t = t * xv % p; s += t * pow(k * k, -1, p)
    return s % p
def qp(l, p, M): return (pow(l, p - 1, p * M) - 1) // p % M
def gex(n): return [comb(2*k, k)**2 * comb(3*k, k) for k in range(n)]
def Aex(j): return F(comb(2*j, j)**2 * comb(3*j, j), 108**j)
def Bp(j, p):
    b = F(1)
    for a in A3:
        for i in range(j): b *= a - p + i
    return b / factorial(j)**3
def harm(n, p, M):
    H = [0] * (n + 1); s = 0
    for k in range(1, n + 1):
        if k % p: s = (s + pow(k, -1, M)) % M
        H[k] = s
    return H
def vp(x, p):
    v = 0
    while x % p == 0: x //= p; v += 1
    return v

def exact_checks(PE=60):
    ok1 = ok3 = n = 0
    for p in primes(7, PE):
        g = gex(p + 1); h = (p - 1) // 2
        ok1 += all(F(g[j] * g[p-j]) == g[p] * (-1)**j * comb(p, j)**3 * Aex(j) / Bp(j, p) for j in range(1, p))
        Thi = sum((18 + 162*k) * g[k] * W0**k for k in range(h + 1, p))
        S = sum((18 + 162*(p - j)) * F(80)**j * comb(p, j)**3 / Bp(j, p) for j in range(1, h + 1))
        ok3 += Thi == g[p] * W0**p * S; n += 1
    return ok1, ok3, n

def modular_checks(p, L15):
    P = p**4; M2 = p * p; h = (p - 1) // 2; g = gex(p); w0 = md(W0, P)
    Thi = sum((18 + 162*k) * g[k] * pow(w0, k, P) for k in range(h + 1, p)) % P
    H = harm(3 * h, p, p)
    gp = comb(2*p, p)**2 * comb(3*p, p)
    okL2 = True; SA = 0; SB = 0; S = F(0)
    for j in range(1, h + 1):
        low = 3 * j < p; eps = -12 if low else 6
        X = (3*H[3*j] + 2*H[2*j] - 5*H[j] + 3 * pow(j, -1, p)) % p
        okL2 &= (j**3 * g[j] * g[p-j] - eps * p**3 * (1 + p * X)) % p**5 == 0
        okL2 &= vp(g[j], p) == (0 if low else 1) and vp(g[p-j], p) == (3 if low else 2)
        A = Aex(j)
        if low: SA = (SA + (18 - 162*j) * md(F((-80)**j) / (j**3 * A), p)) % p
        else: SB = (SB + (18 + 162*p - 162*j) * (1 + p * X) * md(F((-80)**j * p) / (j**3 * A), M2)) % M2
        S += (18 + 162*(p - j)) * F(80)**j * comb(p, j)**3 / Bp(j, p)
    okP1 = (md(gp * W0**p * S, P) - Thi) % P == 0
    qw = (-6*qp(2, p, p) - 3*qp(3, p, p) - qp(5, p, p)) % p
    okP2 = (md(F(1, 720), P) * p**3 * SA - md(F(1, 1440), P) * M2 * (1 + p * qw) * SB - Thi) % P == 0
    # fitted law (F), mod p^2
    c15 = jac(-3, p) * jac(5, p)
    q2, q3, q5 = (qp(l, p, M2) for l in (2, 3, 5))
    P2 = (md(F(6, 5), M2) * q2 - md(F(27, 5), M2) * q3 + 3 * q5) % M2
    r2, r3, r5 = q2 % p, q3 % p, q5 % p
    P3 = (md(F(-18, 5), p)*r2*r2 + md(F(27, 4), p)*r3*r3 - md(F(15, 4), p)*r5*r5 + md(F(27, 5), p)*r2*r3
          - md(F(3, 5), p)*r2*r5 + md(F(27, 10), p)*r3*r5 + md(F(12, 5), p)*li2(F(-2), p)
          + 3*li2(F(1, 5), p) - 6*li2(F(-1, 5), p)) % p
    lhs = (md(F(1, 720), M2) * p * SA - md(F(1, 1440), M2) * (1 + p * qw) * SB) % M2
    rhs = (c15 * (P2 + P3 * p) + md(F(9, 2), M2) * p * L15[p]) % M2
    okF = lhs == rhs
    okT = (Thi - M2 * rhs) % P == 0
    return okL2, okP1, okP2, okF, okT, SA

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    PMAX = int(args[0]) if args else 400
    L15 = tab(-15)
    e1, e3, ne = exact_checks()
    print(f'(L1) exact reflection g_j g_(p-j) = g_p (-1)^j C(p,j)^3 A(j)/B_p(j), all 1<=j<p: {e1}/{ne} primes 7<=p<60')
    print(f'(P1) exact T_hi = g_p w0^p sum_(j<=h) (18+162(p-j)) 80^j C(p,j)^3/B_p(j): {e3}/{ne} primes 7<=p<60')
    PS = [p for p in primes(19, PMAX) if p in L15]
    cnt = [0] * 5; SAs = {}
    for p in PS:
        r = modular_checks(p, L15); SAs[p] = r[5]
        for i in range(5): cnt[i] += bool(r[i])
    n = len(PS)
    print(f'(L2) j^3 g_j g_(p-j) == eps_j p^3 (1+p X_j) mod p^5 and valuations, all j<=h: {cnt[0]}/{n} primes 19<=p<{PMAX}')
    print(f'(P1) the same identity mod p^4: {cnt[1]}/{n}')
    print(f'(P2) T_hi == (p^3/720) Sigma_A - (p^2/1440)(1+p q_p(w0)) Sigma_B mod p^4: {cnt[2]}/{n}')
    print(f'(F)  reduced law for (1/720) p Sigma_A - (1/1440)(1+p q_p(w0)) Sigma_B mod p^2 [fitted, open]: {cnt[3]}/{n}')
    print(f'     (the T_hi law of leg54_8748_halves.py on the same primes: {cnt[4]}/{n})')
    if '--fit' in sys.argv:
        try:
            from fpylll import IntegerMatrix, LLL
        except ImportError:
            print('--fit needs fpylll'); sys.exit()
        L = {d: tab(d) for d in (-15, -3, -20, -4)}
        FP = [p for p in PS if all(p in L[d] for d in L)]
        def basis(p):
            ch = {'1': 1, 'c3': jac(-3, p), 'c5': jac(5, p), 'c15': jac(-3, p) * jac(5, p)}
            q2, q3, q5 = (qp(l, p, p) for l in (2, 3, 5))
            mono = {'q2^2': q2*q2, 'q3^2': q3*q3, 'q5^2': q5*q5, 'q2q3': q2*q3, 'q2q5': q2*q5, 'q3q5': q3*q5,
                    'Li(-2)': li2(F(-2), p), 'Li(1/5)': li2(F(1, 5), p), 'Li(-1/5)': li2(F(-1, 5), p)}
            mono.update({f'L({d})': L[d][p] for d in L})
            return {f'{c}*{m}': ch[c] * v % p for m, v in mono.items() for c in ch}
        names = list(basis(FP[0]))
        nfit = min(len(FP) - 10, len(names) + 50)
        def crt(rs, ms):
            x, Mm = 0, 1
            for r, m in zip(rs, ms): t = ((r - x) * pow(Mm, -1, m)) % m; x += Mm * t; Mm *= m
            return x % Mm, Mm
        fitp = FP[:nfit]; bs = {p: basis(p) for p in FP}
        T, Mm = crt([SAs[p] for p in fitp], fitp)
        vec = [T] + [(-crt([bs[p][nm] for p in fitp], fitp)[0]) % Mm for nm in names]
        k = len(vec); Wt = 10**8
        rows = [[int(i == r) for i in range(k)] + [vec[r] * Wt] for r in range(k)] + [[0] * k + [Mm * Wt]]
        Am = IntegerMatrix.from_matrix(rows); LLL.reduction(Am)
        best = 0
        for i in range(Am.nrows):
            r = list(Am[i])
            if r[-1] or not r[0]: continue
            sol = {nm: F(c, r[0]) for nm, c in zip(names, r[1:k]) if c}
            good = sum(1 for p in FP if all(c.denominator % p for c in sol.values())
                       and sum(md(c, p) * bs[p][nm] for nm, c in sol.items()) % p == SAs[p])
            best = max(best, good)
        print(f'--fit: Sigma_A mod p in a {len(names)}-term basis, fitted on {nfit} primes: best candidate holds at {best}/{len(FP)} primes '
              f'({"no relation" if best < len(FP) else "relation found"})')

    if '--lo' in sys.argv:
        try:
            from fpylll import IntegerMatrix, LLL
        except ImportError:
            print('--lo needs fpylll'); sys.exit()
        def lo_pieces(p):
            M = p**2; h = (p - 1) // 2; N1 = md(F(-1, 3), p); N2 = md(F(-2, 3), p); Ns = min(N1, N2)
            out = [F(0), F(0), F(0)]
            for k in range(h + 1):
                A = Aex(k); Ap = (-1)**k * comb(h, k) * comb(N1, k) * comb(N2, k); t = (18 + 162*k) * F(-1, 80)**k
                if k <= Ns: out[0] += t * Ap; out[1] += t * (A - Ap)
                else: out[2] += t * A
            return [md(x, M) for x in out]
        LP = [p for p in primes(19, PMAX)]
        dig = {}; ok0 = 0
        for p in LP:
            r = lo_pieces(p); ok0 += all(x % p == 0 for x in r) and sum(x // p for x in r) % p == 18 * jac(-3, p) * jac(5, p) % p
            dig[p] = [x // p % p for x in r]
        print(f'--lo: Poly, Harm, Mid == 0 mod p and first digits sum to 18 chi_-15(p): {ok0}/{len(LP)} primes 19<=p<{PMAX}')
        def bas1(p):
            ch = {'1': 1, 'c3': jac(-3, p), 'c5': jac(5, p), 'c15': jac(-3, p) * jac(5, p)}
            qq = {'1': 1, 'q2': qp(2, p, p), 'q3': qp(3, p, p), 'q5': qp(5, p, p)}
            return {f'{a}*{b}': ch[a] * qq[b] % p for a in ch for b in qq}
        def crt2(rs, ms):
            x, Mm = 0, 1
            for r_, m in zip(rs, ms): t_ = ((r_ - x) * pow(Mm, -1, m)) % m; x += Mm * t_; Mm *= m
            return x % Mm, Mm
        for idx, nm in enumerate(('Poly', 'Harm', 'Mid')):
            names = list(bas1(LP[0])); fp = LP[:45]; B = {p: bas1(p) for p in LP}
            T, Mm = crt2([dig[p][idx] for p in fp], fp)
            vec = [T] + [(-crt2([B[p][n] for p in fp], fp)[0]) % Mm for n in names]
            k = len(vec)
            rows = [[int(i == r_) for i in range(k)] + [vec[r_] * 10**8] for r_ in range(k)] + [[0] * k + [Mm * 10**8]]
            Am = IntegerMatrix.from_matrix(rows); LLL.reduction(Am); best = 0
            for i in range(Am.nrows):
                r_ = list(Am[i])
                if r_[-1] or not r_[0]: continue
                sol = {n: F(c, r_[0]) for n, c in zip(names, r_[1:k]) if c}
                best = max(best, sum(1 for p in LP if all(c.denominator % p for c in sol.values())
                                     and sum(md(c, p) * B[p][n] for n, c in sol.items()) % p == dig[p][idx]))
            print(f'--lo: first digit of {nm}/p in the 16-term weight-one basis, fitted on 45 primes: best candidate {best}/{len(LP)} '
                  f'({"no relation" if best < len(LP) else "relation found"})')
