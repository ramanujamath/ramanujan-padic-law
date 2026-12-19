"""(E)-thread, round 4 (2026-12-19). The v^3 term of the deformed binomial transforms (lem:binomv3) and the digit
expansion of T_{mp}(pv) modulo p^4 for Leg32 and Leg54 (rem:Eremain).
 (a) D_x[(1-lam x)^{-1} Z(x/(1-lam x))] = (D_good Z)(x/(1-lam x)) for L9, (17,6,72), Leg32, Leg54 (symbolic, Z = w^s);
 (b) rho_n - T_n = -v^3 e_n mod v^4, n<=12, with e_0=0, n^2 e_n-(a(n^2-n)+b)e_{n-1}+c(n-1)^2 e_{n-2}=lam^n/n; for Leg32 and
     Leg54 also e_n = sum_k C(n,k) lam^{n-k} g_k phi_k with phi_k = -sum_{i<=k} lam^i/(i^3|g_i|);
 (c) T_{mp}(pv) = sum_{b<=3} P_b(N) N(N-1)...(N-b+1) lam^b T_{m-b}(v) mod (p^4,v^4), 1<=m<p, Leg32 and Leg54, p=11,13,
     with P_b from the digit expansion (k=jp+r, Lemma defjac4 for r=0, exact products for r>0, falling factorials in m-j).
Usage: python3 scripts/conjB_binomial_v3.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import comb, factorial
import sympy as sp
from conjB_E_deformed_lucas import mul, inv, K, FAM, vp, Bp3
# ---------- (a)
def part_a():
    x, s, w = sp.symbols('x s w')
    th = lambda f, z: sp.expand(z*sp.diff(f, z))
    def D(f, a, b, c):
        t1 = th(f, x); t2 = th(t1, x)
        return t2 - x*(a*(t2+t1)+b*f) + c*x**2*(t2+2*t1+f)
    good = {'Leg32': lambda Z: th(th(Z, w), w)+4*w*(4*th(th(Z, w), w)+4*th(Z, w)+Z),
            'Leg54': lambda Z: th(th(Z, w), w)+3*w*(9*th(th(Z, w), w)+9*th(Z, w)+2*Z),
            'L9': lambda Z: th(th(Z, w), w)+27*w**3*(th(th(Z, w), w)+3*th(Z, w)+2*Z),
            '(17,6,72)': lambda Z: th(th(Z, w), w)+w*(7*(th(th(Z, w), w)+th(Z, w))+2*Z)-8*w**2*(th(th(Z, w), w)+2*th(Z, w)+Z)}
    for nm, Dg in good.items():
        a, b, c = FAM[nm]; lam = LAM[nm]; W = x/(1-lam*x)
        lhs = D(W**s/(1-lam*x), a, b, c); rhs = Dg(w**s).subs(w, W)
        r = sp.simplify(sp.expand(sp.simplify(lhs/W**s))-sp.expand(sp.simplify(rhs/W**s)))
        print('(a)', nm, 'operator identity:', r == 0)
LAM = {'Leg32': 16, 'Leg54': 27, 'L9': 3, '(17,6,72)': 8}
# ---------- sequences mod v^K
def lin(n, c): return [Fr(n), Fr(c)]+[Fr(0)]*(K-2)
def G(n, c):
    t = [Fr(1)]+[Fr(0)]*(K-1)
    for i in range(1, n+1): t = mul(t, lin(i, c))
    return t
def rhoseq(a, b, c, Nmax, s):
    r = [[Fr(1)]+[Fr(0)]*(K-1)]; prev = [Fr(0)]*K
    for n in range(1, Nmax+1):
        Nn = lin(n, s); N2 = mul(Nn, Nn); Nm = lin(n-1, s); Nm2 = mul(Nm, Nm)
        A = [a*(u-y) for u, y in zip(N2, Nn)]; A[0] += b
        t = [u-c*y for u, y in zip(mul(A, r[-1]), mul(Nm2, prev))]
        prev = r[-1]; r.append(mul(t, inv(N2)))
    return r
GG = {'Leg32': [(2, 2), (1, -4)], 'Leg54': [(3, 1), (1, -3)]}
def gdef(nm, k, s=1):
    if nm in GG:
        out = [Fr((-1)**k)]+[Fr(0)]*(K-1)
        for aa, ee in GG[nm]:
            t = G(aa*k, aa*s)
            for _ in range(abs(ee)): out = mul(out, t if ee > 0 else inv(t))
        return out
    if nm == 'L9':
        if k % 3: return [Fr(0)]*K
        q = k//3; t = G(q, Fr(s, 3)); return [(-1)**q*y for y in mul(G(k, s), inv(mul(mul(t, t), t)))]
    a, b, c = FAM['6A']; return [(-1)**k*y for y in rhoseq(a, b, c, k, s)[k]]
def T(nm, n, s=1):
    S = [Fr(0)]*K
    for k in range(n+1):
        bb = mul(G(n, s), inv(G(k, s))); f = factorial(n-k)
        S = [u+LAM[nm]**(n-k)*y/f for u, y in zip(S, mul(bb, gdef(nm, k, s)))]
    return S
def part_b():
    for nm in LAM:
        a, b, c = FAM[nm]; lam = LAM[nm]; rho = rhoseq(a, b, c, 12, 1)
        d = [[u-y for u, y in zip(T(nm, n), rho[n])] for n in range(13)]
        low = all(x == 0 for n in range(13) for x in d[n][:3])
        e = [x[3] for x in d]
        rec = all(n*n*e[n]-(a*(n*n-n)+b)*e[n-1]+(c*(n-1)**2*e[n-2] if n > 1 else 0) == Fr(lam**n, n) for n in range(1, 13))
        msg = f'(b) {nm}: rho = T mod v^3: {low}; v^3 term solves the forced recurrence (n<=12): {rec and e[0]==0}'
        if nm in GG:
            ga = [abs(gdef(nm, k)[0]) for k in range(13)]; phi = [Fr(0)]
            for k in range(1, 13): phi.append(phi[-1]-Fr(lam**k, k**3*ga[k]))
            ok = all(e[n] == sum(comb(n, k)*lam**(n-k)*gdef(nm, k)[0]*phi[k] for k in range(n+1)) for n in range(13))
            msg += f'; closed form via phi_k: {ok}'
        print(msg, flush=True)
# ---------- (c)
P, J, X, v, N = sp.symbols('P J X v N')
def trunc(e, deg=4):
    e = sp.expand(e); return sp.Add(*[t for t in sp.Add.make_args(e) if sp.degree(t, P) < deg])
def Hk(n, k, skip=None): return sum(sp.Rational(1, s**k) for s in range(1, n+1) if not (skip and s % skip == 0))
def prodlin(c, n, p, deg):
    pref = 1; poly = sp.Integer(1)
    for s in range(1, n+1):
        if s % p == 0: poly = poly*P*(c*J+s//p)
        else: pref *= s
    L = sum((-1)**(k+1)*(c*J*P)**k*Hk(n, k, skip=p)/k for k in range(1, deg))
    return pref, trunc(poly*sum(L**i/sp.factorial(i) for i in range(deg)), deg)
phi_ = lambda y: y**3-y
def expansion(nm, p):
    lam = LAM[nm]; Gl = GG[nm]; q = sp.Rational(pow(lam, p-1)-1, p); B = sp.Rational(Bp3(p)); tot = sp.Integer(1)
    for r in range(1, p):
        L1 = sum(-(X*P)**k*Hk(r-1, k)/k for k in range(1, 4)); L2 = sum((-1)**(k+1)*(J*P)**k*Hk(r, k)/k for k in range(1, 4))
        bpart = X*P*sp.Rational((-1)**(r-1), r)*trunc(sum((L1-L2)**i/sp.factorial(i) for i in range(4)), 3)
        gpart = sp.Integer((-1)**r)
        for aa, ee in Gl:
            pref, poly = prodlin(aa, aa*r, p, 4)
            if ee > 0: gpart = gpart*(sp.Integer(pref)*poly)**ee
            else: gpart = gpart*(sp.series(1/poly, P, 0, 4).removeO()/sp.Integer(pref))**(-ee)
        tot += trunc(sp.Rational(1, lam**r)*bpart*gpart, 4)
    jac = 1-P**3*B/3*((phi_(J+X)-phi_(v))/3-(phi_(J)-phi_(v))/3-phi_(X)/3+sum(ee*(phi_(aa*J)-phi_(aa*v))/3 for aa, ee in Gl))
    qpart = sum(sp.expand_func(sp.binomial(X, i))*(P*q)**i for i in range(4))
    return sp.expand(trunc(sp.expand(jac*qpart*tot), 4).subs(P, p))
def part_c(nm, p):
    lam = LAM[nm]; e = sp.expand(expansion(nm, p).subs(J, N-X)); Pb = {}; rem = e
    for bb in range(3, -1, -1):
        cb = sp.Poly(rem, X).coeff_monomial(X**bb) if bb > 0 else rem
        Pb[bb] = sp.expand(cb); rem = sp.expand(rem-cb*sp.expand_func(sp.ff(X, bb)))
    worst = 99
    for m in range(1, p):
        ex = T(nm, m*p, p); tot = [Fr(0)]*K
        for bb, cb in Pb.items():
            if m < bb: continue
            cp = sp.Poly(sp.expand((cb*sp.expand_func(sp.ff(N, bb))*lam**bb).subs(N, m+v)), v)
            cl = [Fr(*map(int, sp.fraction(cp.coeff_monomial(v**i)))) for i in range(K)]
            tot = [u+y for u, y in zip(tot, mul(cl, T(nm, m-bb)))]
        worst = min(worst, min(vp(u-y, p) for u, y in zip(ex, tot)))
    print(f'(c) {nm} p={p}: digit expansion of T_mp(pv), 1<=m<p, min valuation of the error: {worst}', flush=True)
if __name__ == '__main__':
    part_a(); part_b()
    for nm in ('Leg32', 'Leg54'):
        for p in (11, 13): part_c(nm, p)
