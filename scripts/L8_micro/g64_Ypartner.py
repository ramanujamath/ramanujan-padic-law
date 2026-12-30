# (G64), wave 7 task 3 (2026-12-30): the law for Y_p, partner-point and exact-identity round.
# Self-contained (no sympy/flint): exact rationals, arithmetic mod p^k, a small integral LLL.
#  (1) Partner point.  Modulo p, the summands R_A(k) (Ramanujan's level-4 series at 1/9, sum 2 sqrt3/pi) and R_B(k)
#      (the pi sqrt3 series) vanish for top < k < h, and reversing them over [0,top] gives a unit times the mirror
#      terms at 9 of Prop. L8micro64R: R(top-k) == kappa * (8k+1)v_k or (8k+5)v'_k  (v_k = 9^k(1/4)_k^3/(k!(1/2)_k(3/4)_k),
#      v'_k = 9^k(3/4)_k^3/(k!(3/2)_k(5/4)_k)), top = floor(h/2) (A), resp. floor(h/2) or h/2-1 (B).
#      So the partner series at 9 of the dual form of rem:L8Ypdual are the sequences W_t of Y_p itself.
#  (2) Cross sums.  With the symmetry of the weights C(h-1,r)^-2, C(h,v)^2, each parity part of the dual form
#      is a lawful term plus  X_A = sum_k R_A(k) sum_{r<k} C(h-1,r)^-2,  X_B = sum_k R_B(k) sum_{v<=k} C(h,v)^2.
#      Lattice fit mod p against {1,q2,q3,E} x {1,G,1/G} x {1,(3/p)} (G = Gamma_p(1/4)^4): control Y_p == -q2/2 found,
#      no law for the parity part Y_A, X_A or X_B (45 fitting primes per class, rest as test, 13 <= p < 800).
#  (3) Multiplicative form.  p Y_p == (2/p) 2^{-h} - 1 - [p==3 mod 4] p^2 G/32 (mod p^3), 11 <= p < PMAX
#      (= obs:L8gammasplit, since (2/p)2^{-h} = (1+p qt2)^{-1/2} = 1 - p qt2/2 + (3/8)p^2 q2^2 mod p^3).
#  (4) Prime powers and composites n = 2h+1 (Y(h) is defined for every h): v_l(nY+1-(2/n)2^{-h}) at l | n.
#  (5) No exact identity: Y(h+1)-Y(h), Y(h+2)-Y(h) not hypergeometric; no linear recurrence in h (step 2, each
#      parity class) of order <= 8 and degree d with (r+1)(d+1) <= 220, from Y(h) mod 2^61-1, h <= 500.
import sys
from fractions import Fraction as Fr
from math import comb
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
HREC = int(sys.argv[2]) if len(sys.argv) > 2 else 500
def primes(a, b): return [n for n in range(max(a, 2), b) if all(n % d for d in range(2, int(n**.5)+1))]
def leg(a, p): return 1 if pow(a % p, (p-1)//2, p) == 1 else -1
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
def gam(num, den, p):
    x = num*pow(den, -1, p) % p or p; f = 1
    for i in range(1, x): f = f*i % p
    return (-1)**x*f % p
def euler_mod(p):
    n = (p-3)//2; E = [1]
    for m in range(1, n+1): E.append(-sum(comb(2*m, 2*k)*E[k] for k in range(m)) % p)
    return E[n]
def rf(a_num, a_den, n, p):
    a = a_num*pow(a_den, -1, p) % p; r = 1
    for i in range(n): r = r*(a+i) % p
    return r
def vp(x, l):
    if x == 0: return 99
    a, b, c = x.numerator, x.denominator, 0
    while a % l == 0: a //= l; c += 1
    while b % l == 0: b //= l; c -= 1
    return c
# ---- Y_p modulo p^k (all denominators are p-adic units, prop:L8gammasplit(1)) and exactly
def Ymod(p, k=3, parts=False):
    M = p**k; h = (p-1)//2; inv = lambda x: pow(x % M, -1, M)
    W = [1, 1]
    for s in range(2, h+1): W.append(W[s-2]*9*(2*s-3)**3 % M*inv(4*(s-1)*s*(2*s-1)) % M)
    pre = (p-1)*inv(pow(4, h, M)) % M
    c = [pre*comb(h-1, t) % M*pow(3, t, M) % M*inv((2*t+1)**3) % M*inv(W[t]) % M for t in range(h)]
    head = [0]*(h+1)
    for t in range(h+1): head[t] = ((head[t-2] if t >= 2 else 0)+(4*t+1)*W[t]) % M
    YA = sum(c[t]*(head[h]-head[t]) for t in range(h) if (t-h) % 2 == 0) % M
    YB = sum(-c[t]*head[t] for t in range(h) if (t-h) % 2) % M
    return (YA, YB) if parts else (YA+YB) % M
def Yexact(h):
    W = [Fr(1), Fr(1)]
    for s in range(2, h+1): W.append(W[s-2]*Fr(9*(2*s-3)**3, 4*(s-1)*s*(2*s-1)))
    pre = Fr(2*h, 4**h)
    c = [pre*Fr(comb(h-1, t)*3**t, (2*t+1)**3)/W[t] for t in range(h)]
    head = [Fr(0)]*(h+1)
    for t in range(h+1): head[t] = (head[t-2] if t >= 2 else 0)+(4*t+1)*W[t]
    return sum(c[t]*(head[h]-head[t]) for t in range(h) if (t-h) % 2 == 0)+sum(-c[t]*head[t] for t in range(h) if (t-h) % 2)
# ---- integral LLL (Cohen 2.6.7) and a CRT lattice fit
def lll(B):
    b = [list(x) for x in B]; n = len(b); dot = lambda x, y: sum(i*j for i, j in zip(x, y))
    d = [0]*(n+1); lam = [[0]*n for _ in range(n)]; d[0] = 1; d[1] = dot(b[0], b[0]); k = 1; kmax = 0
    def red(k, l):
        if 2*abs(lam[k][l]) > d[l+1]:
            q = (2*lam[k][l]+d[l+1])//(2*d[l+1]); b[k] = [x-q*y for x, y in zip(b[k], b[l])]; lam[k][l] -= q*d[l+1]
            for i in range(l): lam[k][i] -= q*lam[l][i]
    while k < n:
        if k > kmax:
            kmax = k
            for j in range(k+1):
                u = dot(b[k], b[j])
                for i in range(j): u = (d[i+1]*u-lam[k][i]*lam[j][i])//d[i]
                if j < k: lam[k][j] = u
                else: d[k+1] = u
        red(k, k-1)
        if 4*d[k+1]*d[k-1] < 3*d[k]*d[k]-4*lam[k][k-1]**2:
            b[k], b[k-1] = b[k-1], b[k]
            for j in range(k-1): lam[k][j], lam[k-1][j] = lam[k-1][j], lam[k][j]
            l = lam[k][k-1]; Bn = (d[k-1]*d[k+1]+l*l)//d[k]
            for i in range(k+1, kmax+1):
                t = lam[i][k]; lam[i][k] = (d[k+1]*lam[i][k-1]-l*t)//d[k]; lam[i][k-1] = (Bn*t+l*lam[i][k])//d[k+1]
            d[k] = Bn; k = max(1, k-1)
        else:
            for l in range(k-2, -1, -1): red(k, l)
            k += 1
    return b
def crt(res, mods):
    M = 1
    for m in mods: M *= m
    return sum(r*(M//m)*pow(M//m, -1, m) for r, m in zip(res, mods)) % M, M
def fit(target, basis, ps, names):
    T, M = crt([target[p] for p in ps], ps); Bj = [crt([b[p] for p in ps], ps)[0] for b in basis]; nb = len(basis)+1
    rows = [[int(i == j) for j in range(nb)]+[M*v] for i, v in enumerate([T]+Bj)]+[[0]*nb+[M*M]]
    best = min(((max(map(abs, r[:-1])), r) for r in lll(rows) if r[-1] == 0 and r[0]), default=None)
    if best is None: return None
    return {names[j]: Fr(-best[1][j+1], best[1][0]) for j in range(len(basis)) if best[1][j+1]}, best[0]
if __name__ == '__main__':
    print(f'# g64_Ypartner.py  PMAX={PMAX}  HREC={HREC}')
    # (1)
    cnt = {}
    for p in primes(11, PMAX):
        h = (p-1)//2; m = h//2; inv = lambda x: pow(x % p, -1, p)
        def RA(k): return (8*k+1)*rf(1, 4, k, p)*rf(1, 2, k, p)*rf(3, 4, k, p) % p*inv(rf(1, 1, k, p)**3*pow(9, k, p)) % p
        def RB(k): return (8*k+5)*rf(1, 1, k, p)*rf(3, 4, k, p)*rf(5, 4, k, p) % p*inv(rf(3, 2, k, p)**3*pow(9, k, p)) % p
        def v(i): return (8*i+1)*pow(9, i, p)*rf(1, 4, i, p)**3 % p*inv(rf(1, 1, i, p)*rf(1, 2, i, p)*rf(3, 4, i, p)) % p
        def v1(i): return (8*i+5)*pow(9, i, p)*rf(3, 4, i, p)**3 % p*inv(rf(1, 1, i, p)*rf(3, 2, i, p)*rf(5, 4, i, p)) % p
        def s(R, k):
            try: return R(k)
            except ValueError: return None
        for nm, R, top in (('A', RA, m), ('B', RB, m if p % 4 == 3 else m-1)):
            mir = v if (nm == 'A') == (p % 4 == 1) else v1
            kap = s(R, top)*inv(mir(0)) % p
            ok = all(s(R, k) in (0, None) for k in range(top+1, h)) and all((s(R, top-k)-kap*mir(k)) % p == 0 for k in range(top+1))
            key = (nm, p % 4); cnt[key] = cnt.get(key, [0, 0]); cnt[key][0] += ok; cnt[key][1] += 1
    for (nm, c), (a, b) in sorted(cnt.items()):
        print(f"(1) R_{nm} reversed == kappa*{'(8k+1)v_k' if (nm == 'A') == (c == 1) else "(8k+5)v'_k"} mod p, p == {c} mod 4: {a}/{b}")
    # (2)
    data = {}
    for p in primes(13, 800):
        h = (p-1)//2; U = h//2; KB = (h-1)//2; inv = lambda x: pow(x % p, -1, p)
        RAl = [(8*k+1)*rf(1, 4, k, p)*rf(1, 2, k, p)*rf(3, 4, k, p) % p*inv(rf(1, 1, k, p)**3*pow(9, k, p)) % p for k in range(U+1)]
        RBl = [(8*k+5)*rf(1, 1, k, p)*rf(3, 4, k, p)*rf(5, 4, k, p) % p*inv(rf(3, 2, k, p)**3*pow(9, k, p)) % p for k in range(KB+1)]
        Hw = [0]
        for r in range(U+1): Hw.append((Hw[-1]+inv(comb(h-1, r)**2)) % p)
        Gs = [0]
        for vv in range(KB+1): Gs.append((Gs[-1]+comb(h, vv)**2) % p)
        YA, YB = Ymod(p, 1, parts=True)
        data[p] = dict(Y=(YA+YB) % p, YA=YA, XA=sum(RAl[k]*Hw[k] for k in range(U)) % p, XB=sum(RBl[k]*Gs[k+1] for k in range(KB)) % p,
                       q2=((pow(2, p-1, p*p)-1)//p) % p, q3=((pow(3, p-1, p*p)-1)//p) % p, E=euler_mod(p), G=pow(gam(1, 4, p), 4, p), l3=leg(3, p))
    names, fns = [], []
    for bn in ('1', 'q2', 'q3', 'E'):
        for gn in ('', 'G', 'Gi'):
            for tn in ('', 'l3'):
                names.append(bn+gn+tn)
                fns.append((lambda bn, gn, tn: lambda d, p: (1 if bn == '1' else d[bn])*(1 if gn == '' else d['G'] if gn == 'G' else pow(d['G'], -1, p))*(d['l3'] if tn else 1) % p)(bn, gn, tn))
    for cls in (1, 3):
        ps = [p for p in data if p % 4 == cls]; tr, te = ps[:45], ps[45:]
        for key in ('Y', 'YA', 'XA', 'XB'):
            r = fit({p: data[p][key] for p in tr}, [{p: f(data[p], p) for p in tr} for f in fns], tr, names)
            if r is None: print(f'(2) p=={cls} mod 4, {key}: no relation'); continue
            co, hgt = r; idx = {n: i for i, n in enumerate(names)}
            good = sum((data[p][key]-sum(c.numerator*pow(c.denominator, -1, p)*fns[idx[n]](data[p], p) for n, c in co.items())) % p == 0 for p in te)
            print(f'(2) p=={cls} mod 4, {key}: best relation height {hgt}, holds at {good}/{len(te)} test primes' + (f'  LAW: {co}' if good == len(te) else '  (no law)'))
    # (3)
    ok = n = 0
    for p in primes(11, PMAX):
        M = p**3; h = (p-1)//2; Y = Ymod(p, 3); G = pow(gam(1, 4, p), 4, p)
        rhs = (leg(2, p)*pow(pow(2, h, M), -1, M)-1-(p*p*G*pow(32, -1, p) if p % 4 == 3 else 0)) % M
        n += 1; ok += (p*Y-rhs) % M == 0
    print(f'(3) p Y_p == (2/p)2^-h - 1 - [p==3(4)] p^2 G/32 mod p^3: {ok}/{n} primes 11<=p<{PMAX}')
    # (4)
    out = []
    for nn in [25, 35, 49, 55, 65, 77, 85, 91, 95, 115, 119, 121, 125, 133, 143, 169]:
        h = (nn-1)//2; y = Yexact(h); D = nn*y+1-jac(2, nn)*Fr(1, 2**h)
        out.append(f"{nn}:" + ",".join(f"v_{l}={vp(D, l)}" for l in primes(5, nn+1) if nn % l == 0))
    print('(4) v_l(nY+1-(2/n)2^-h):', '  '.join(out))
    # (5)
    Ys = [Yexact(hh) for hh in range(1, 40)]
    hyp = []
    for st in (1, 2):
        dd = [Ys[i+st]-Ys[i] for i in range(len(Ys)-st)]
        rat = [dd[i+1]/dd[i] for i in range(len(dd)-1)]
        # a hypergeometric difference would make rat a rational function of low degree; test degree <= 6 by interpolation
        from itertools import combinations
        def interp_ok(vals, deg):
            # fit rat(n) = P(n)/Q(n), deg P, Q <= deg, on first 2deg+2 points, test the rest (mod a prime)
            P_ = (1 << 61)-1; pts = [(i+1, v.numerator*pow(v.denominator, -1, P_) % P_) for i, v in enumerate(vals)]
            nun = 2*deg+2; rows = [[pow(x, j, P_) for j in range(deg+1)]+[(-y*pow(x, j, P_)) % P_ for j in range(deg+1)] for x, y in pts]
            A = [r[:] for r in rows[:nun+8]]; rank = 0
            for col in range(nun):
                piv = next((i for i in range(rank, len(A)) if A[i][col]), None)
                if piv is None: continue
                A[rank], A[piv] = A[piv], A[rank]; iv = pow(A[rank][col], P_-2, P_); A[rank] = [x*iv % P_ for x in A[rank]]
                for i in range(len(A)):
                    if i != rank and A[i][col]: f = A[i][col]; A[i] = [(a-f*b_) % P_ for a, b_ in zip(A[i], A[rank])]
                rank += 1
            return rank < nun
        hyp.append(any(interp_ok(rat, dg) for dg in range(0, 7)))
    print(f'(5a) Y(h+1)-Y(h) hypergeometric (ratio rational of degree<=6): {hyp[0]};  Y(h+2)-Y(h): {hyp[1]}')
    P = (1 << 61)-1; inv = lambda x: pow(x % P, P-2, P); H = HREC
    W = [1, 1]
    for s_ in range(2, H+2): W.append(W[s_-2]*9*(2*s_-3)**3 % P*inv(4*(s_-1)*s_*(2*s_-1)) % P)
    Wi = [inv(w) for w in W]; fact = [1]*(H+2)
    for i in range(1, H+2): fact[i] = fact[i-1]*i % P
    ifact = [inv(f) for f in fact]; head = [0]*(H+2)
    for t in range(H+2): head[t] = ((head[t-2] if t >= 2 else 0)+(4*t+1)*W[t]) % P
    Yr = []
    for hh in range(1, H+1):
        pre = 2*hh*pow(inv(4), hh, P) % P; acc = 0
        for t in range(hh):
            c = pre*fact[hh-1] % P*ifact[t] % P*ifact[hh-1-t] % P*pow(3, t, P) % P*inv((2*t+1)**3) % P*Wi[t] % P
            acc += c*(head[hh]-head[t]) if (t-hh) % 2 == 0 else -c*head[t]
        Yr.append(acc % P)
    found = []
    for e in (0, 1):
        seq = Yr[e::2]
        for r in range(1, 9):
            for d in range(0, 60):
                nun = (r+1)*(d+1)
                if nun > 220 or nun > len(seq)-r-25: break
                rows = [[pow(nn+1, j, P)*seq[nn+i] % P for i in range(r+1) for j in range(d+1)] for nn in range(nun+20)]
                rank = 0
                for col in range(nun):
                    piv = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
                    if piv is None: continue
                    rows[rank], rows[piv] = rows[piv], rows[rank]; iv = inv(rows[rank][col]); rows[rank] = [x*iv % P for x in rows[rank]]
                    for i in range(len(rows)):
                        if i != rank and rows[i][col]: f = rows[i][col]; rows[i] = [(a-f*b_) % P for a, b_ in zip(rows[i], rows[rank])]
                    rank += 1
                if rank < nun: found.append((e, r, d))
    print(f'(5b) recurrences in h (step 2) of order<=8, (r+1)(d+1)<=220, h<={H}: {found if found else "none"}')
