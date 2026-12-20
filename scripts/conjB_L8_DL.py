"""(E) for L8 at every prime p>=11 (thm:DLL8, prop:L8odd, lem:L8oddsums in sec/digits.tex). 2026-12-20.
L8 = (12,4,32), rho_n ~ T_n = sum_s binom(n+v,2s+v)deg 4^{n-2s} g_2s(v), g_2s(v)=Gamma_1(2s)^2/Gamma_{1/2}(s)^4 (lem:binomv3).
 (A) symbolic: digit expansion constants -> P_b(N); eliminate rho_{m-2}, rho_{m-3}; with the closed forms of the r-sums every
     condition on the coefficient of rho_m vanishes mod p^4 with h' = (5/12) p^3 B, i.e. h_p = -(1/4) p^3 B; P_3 == 0 mod p^4;
     the conditions on the coefficient of rho_{m-1} are solved by a cubic alpha with alpha in p^2, [w^3]alpha in p^3.
 (B) numeric: the values of the r-sums used in (A), primes 11<=p<60.
 (C) numeric: digit expansion of T_mp(pv) mod (p^4,v^4), p=11,13, 1<=m<p.
 (D) numeric: the v^3 term rho_mp(pv) == sum_b P_b N^(b) 4^b rho_{m-b} - (7/12) p^3 B v^3 u_m, p=11,13,17, 1<=m<p;
     its two halves (even part via the Leg32 block formula, odd part via prop:L8odd); the odd block formula, its
     Jacobsthal step (a), block step and base case; (O0)-(O2); the exact identities of lem:L8oddsums; omega_1.
Usage: python3 scripts/conjB_L8_DL.py [--fast]   (--fast skips (C) and (D) beyond p=13)"""
import sys
from fractions import Fraction as Fr
from math import comb, factorial
import sympy as sp
from sympy import bernoulli, euler
R = sp.Rational
FAST = '--fast' in sys.argv
def vp(x, p):
    if x == 0: return 99
    n, d = x.numerator, x.denominator; e = 0
    while n % p == 0: n //= p; e += 1
    while d % p == 0: d //= p; e -= 1
    return e
def md(x, p): x = Fr(x); return x.numerator*pow(x.denominator, -1, p) % p
def Bp3(p): return Fr(str(bernoulli(p-3)))
def H(n, k=1): return sum((Fr(1, i**k) for i in range(1, n+1)), Fr(0))
a8, b8, c8, lam = 12, 4, 32, 4
P, J, X, N, v, q, B, Qs = sp.symbols('P J X N v q B Q')
S0, S1, S2, S11, S12, S22, T1, T2, Chi, kap = sp.symbols('S0 S1 S2 S11 S12 S22 T1 T2 Chi kappa')
Us, sig = sp.symbols('U sigma')
phi = lambda y: y**3-y
def tr(e, d=4):
    e = sp.expand(e); return sp.expand(sum(e.coeff(P, i)*P**i for i in range(d)))
def Pb_of(rs, jacv=True):
    Jac = 1-P**3*B/3*((phi(2*J+X)-phi(v))/3+(phi(2*J)-phi(v))/3-phi(X)/3-4*(phi(J)-phi(v/2))/3)
    qp = sum(sp.expand_func(sp.binomial(X, i))*(P*Qs)**i for i in range(4))
    e = sp.expand(tr(Jac*qp*rs).subs(J, (N-X)/2))
    Pb = {}; rem = e
    for bb in range(3, -1, -1):
        cb = sp.Poly(rem, X).coeff_monomial(X**bb) if bb > 0 else rem
        Pb[bb] = sp.expand(cb); rem = sp.expand(rem-cb*sp.expand_func(sp.ff(X, bb)))
    return Pb
RS = 1-X*P/2*(S0+P*(-X*S1+2*J*S2)+P**2*(X**2*S11/2-2*X*J*S12+2*J**2*S22-X**2*T1/2-2*J**2*T2))+P**3*X*(X-1)*(2*J+1)*Chi
# closed forms (mod the needed powers of p); U = sum_r t_r H_r/r^2 and sigma = (-1)^{(p-1)/2} E_{p-3} stay symbolic
quad = {'rr': R(32, 3)*q**3+R(4, 3)*B, 'Dr': B, 'Hr': Us, 'DD': -R(7, 2)*B, 'DH': (Us+9*B+16*q*sig)/4,
        'HH': -4*B-32*q*sig-2*Us, 'H2': 4*B, 'E': -R(13, 2)*B}
quad['H22'] = quad['E']+quad['H2']
VAL = {S0: 4*q-2*P*q**2+R(4, 3)*P**2*q**3-R(7, 3)*P**2*B, Qs: 2*q+P*q**2,
       'S1S2': 4*q**2-4*P*q**3-R(14, 3)*P*B, 'S1': 4*sig+4*q**2,
       S11: quad['DD']+quad['HH']+quad['rr']/4+2*quad['DH']-quad['Dr']-quad['Hr'],
       S12: quad['DD']-quad['HH']-quad['Dr']/2+quad['Hr']/2, S22: quad['DD']-2*quad['DH']+quad['HH'],
       T1: quad['H22']-quad['rr']/4, T2: quad['E'], Chi: R(7, 4)*B, kap: -R(7, 12)*B}
def part_A():
    Pb = Pb_of(RS)
    P3 = tr(Pb[3].subs({S2: VAL['S1S2']-S1}).subs({S0: VAL[S0], Qs: VAL[Qs]}))
    P3 = tr(P3.subs({S1: VAL['S1'], S11: VAL[S11], S12: VAL[S12], S22: VAL[S22], T1: VAL[T1], T2: VAL[T2], Chi: VAL[Chi]}))
    coef = {bb: sp.expand(Pb[bb]*sp.expand_func(sp.ff(N, bb))*lam**bb) for bb in Pb}
    Tm, Tm1 = sp.symbols('Tm Tm1')
    Tm2 = ((a8*(N-1)*N+b8)*Tm1-N**2*Tm)/(c8*(N-1)**2)
    Tm3 = ((a8*(N-2)*(N-1)+b8)*Tm2-(N-1)**2*Tm1)/(c8*(N-2)**2)
    ex = sp.expand(coef[0]*Tm+coef[1]*Tm1+coef[2]*Tm2+coef[3]*Tm3)
    A_, B_ = sp.together(ex.coeff(Tm)), sp.together(ex.coeff(Tm1))
    h = sp.Symbol('h'); al = sp.symbols('al0:4'); s1x = sp.Symbol('s1x')
    nA, dA = sp.fraction(A_); nB, dB = sp.fraction(sp.together(B_*2*(2*N-1)/N))
    condA = sp.Poly(tr(nA+kap*P**3*v**3*dA-(1+h*P**3*(N**3-v**3))*dA), N).all_coeffs()
    condB = sp.Poly(tr(nB-sum(al[i]*N**i for i in range(4))*dB), N).all_coeffs()
    def Sb(e):
        e = tr(sp.expand(e.subs({S0: VAL[S0], Qs: VAL[Qs], S2: VAL['S1S2']-S1})))
        return tr(sp.expand(e.subs({S1: VAL['S1']+P*s1x, S11: VAL[S11], S12: VAL[S12], S22: VAL[S22], T1: VAL[T1],
                                     T2: VAL[T2], Chi: VAL[Chi], kap: VAL[kap]})))
    cA = [Sb(x) for x in condA]; hs = sp.solve(cA[0], h)[0]
    okA = all(tr(sp.expand(x.subs(h, hs))) == 0 for x in cA)
    cB = [Sb(x) for x in condB]; sol = {}
    for k, u in zip(range(4), (al[3], al[2], al[1], al[0])):
        sol[u] = sp.expand(sp.solve(cB[k].subs(sol), u)[0])
    okB = all(tr(sp.expand(x.subs(sol))) == 0 for x in cB)
    sizes = all(tr(sol[al[i]], 2) == 0 for i in range(3)) and tr(sol[al[3]], 3) == 0
    print("(A) P_3 == 0 mod p^4:", P3 == 0, "| rho_m-conditions vanish:", okA, "| h'/p^3 =", sp.factor(hs), "(h_p/p^3 =",
          sp.factor(hs-R(2, 3)*B), ") | rho_{m-1}-conditions solved by a cubic alpha:", okB, "| alpha in p^2, [w^3] in p^3:", sizes,
          flush=True)
def part_B(primes):
    worst = 99
    for p in primes:
        n0 = (p-1)//2; Bv = Bp3(p); qv = Fr(pow(2, p-1)-1, p); sg = Fr((-1)**n0*int(euler(p-3)))
        t = [Fr(comb(n0, r)*comb(n0+r, r)*(-1)**r) for r in range(n0+1)]
        a = [Fr(comb(2*r, r)**2, r*16**r) for r in range(1, p)]; a = [None]+a
        Uv = sum(t[r]*H(r)/r**2 for r in range(1, n0+1))
        D = lambda r: H(2*r)-H(r); A_ = lambda r: H(2*r)-2*H(r); H1 = lambda r: H(2*r-1)
        sub = {q: sp.Rational(qv.numerator, qv.denominator), B: sp.Rational(Bv.numerator, Bv.denominator),
               sig: sp.Rational(sg.numerator, sg.denominator), Us: sp.Rational(Uv.numerator, Uv.denominator), P: p}
        val = lambda e: Fr(str(sp.nsimplify(e.subs(sub)))) if not isinstance(e, Fr) else e
        rows = [(sum(a[r] for r in range(1, n0+1)), VAL[S0], 3),
                (sum(a[r]*(H1(r)+A_(r)) for r in range(1, n0+1)), VAL['S1S2'], 2),
                (sum(a[r]*H1(r) for r in range(1, n0+1)), VAL['S1'], 1),
                (sum(a[r]*H1(r)**2 for r in range(1, n0+1)), VAL[S11], 1),
                (sum(a[r]*H1(r)*A_(r) for r in range(1, n0+1)), VAL[S12], 1),
                (sum(a[r]*A_(r)**2 for r in range(1, n0+1)), VAL[S22], 1),
                (sum(a[r]*H(2*r-1, 2) for r in range(1, n0+1)), VAL[T1], 1),
                (sum(a[r]*(H(2*r, 2)-H(r, 2)) for r in range(1, n0+1)), VAL[T2], 1),
                (sum(a[r] for r in range(n0+1, p))/(2*p**2), VAL[Chi], 1)]
        for x, e, k in rows:
            worst = min(worst, vp(x-val(e), p)-k+1 if vp(x-val(e), p) < 99 else 99)
    print('(B) r-sum values used in (A), primes', primes[0], '..', primes[-1], ': all hold:', worst >= 1, flush=True)
# ---------- power series mod v^4
K = 4
def zz(): return [Fr(0)]*K
def one(): r = zz(); r[0] = Fr(1); return r
def mul(A, C):
    Rr = zz()
    for i in range(K):
        if A[i]:
            for j in range(K-i): Rr[i+j] += A[i]*C[j]
    return Rr
def inv(A):
    Rr = zz(); Rr[0] = 1/A[0]
    for k in range(1, K): Rr[k] = -sum(A[i]*Rr[k-i] for i in range(1, k+1))/A[0]
    return Rr
def lin(c0, c1): Z = zz(); Z[0] = Fr(c0); Z[1] = Fr(c1); return Z
def rhoseq(Nmax, s):
    r = [one()]; prev = zz()
    for n in range(1, Nmax+1):
        Nn = lin(n, s); N2 = mul(Nn, Nn); Nm = lin(n-1, s); Nm2 = mul(Nm, Nm)
        A = [a8*(u-y) for u, y in zip(N2, Nn)]; A[0] += b8
        t = [u-c8*y for u, y in zip(mul(A, r[-1]), mul(Nm2, prev))]
        prev = r[-1]; r.append(mul(t, inv(N2)))
    return r
def Gam(n, s0):
    Z = one()
    for t in range(1, n+1): Z = mul(Z, lin(t, s0))
    return Z
def g2(k, s0):
    if k % 2: return zz()
    s = k//2; A = Gam(k, s0); C = Gam(s, Fr(s0, 2)); C2 = mul(C, C)
    return mul(mul(A, A), inv(mul(C2, C2)))
def Tn(n, s0):
    S = zz()
    for k in range(0, n+1, 2):
        bb = [Fr(4**(n-k), factorial(n-k))*x for x in mul(Gam(n, s0), inv(Gam(k, s0)))]
        S = [x+y for x, y in zip(S, mul(bb, g2(k, s0)))]
    return S
def numeric_Pb(p):
    """RS with the actual r-sums at p (exact rationals), as a polynomial in X,J,v."""
    n0 = (p-1)//2
    rs = sp.Integer(1)
    for r in range(1, p):
        ar = R(comb(2*r, r)**2, r*16**r)
        if r <= n0:
            L = 0
            for k in (1, 2):
                L += -(X*P)**k*R(str(H(2*r-1, k)))/k+(-1)**(k+1)*(2*J*P)**k*R(str(H(2*r, k)))/k-4*(-1)**(k+1)*(J*P)**k*R(str(H(r, k)))/k
            rs += -X*P/2*ar*(1+L+L**2/2)
        else:
            rs += P**3*X*(X-1)*(2*J+1)*ar/(2*p**2)
    Pb = Pb_of(rs)
    sub = {B: R(str(Bp3(p))), Qs: R(4**(p-1)-1, p), P: p}
    return {bb: sp.expand(e.subs(sub)) for bb, e in Pb.items()}
def tolist(e):
    f = sp.Poly(sp.expand(e), v)
    return [Fr(int(sp.numer(f.coeff_monomial(v**i))), int(sp.denom(f.coeff_monomial(v**i)))) for i in range(K)]
def part_CD(p, doC):
    Pb = numeric_Pb(p); rho_p = rhoseq((p-1)*p, p); rho_1 = rhoseq(p, 1); Bv = Bp3(p)
    wT = wR = 99
    for m in range(1, p):
        totT = zz(); totR = zz()
        for bb, cb in Pb.items():
            if m < bb: continue
            cl = tolist((cb*sp.expand_func(sp.ff(N, bb))*lam**bb).subs(N, m+v))
            if doC: totT = [x+y for x, y in zip(totT, mul(cl, Tn(m-bb, 1)))]
            totR = [x+y for x, y in zip(totR, mul(cl, rho_1[m-bb]))]
        totR[3] -= Fr(7, 12)*p**3*Bv*rho_1[m][0]
        wR = min(wR, min(vp(x-y, p) for x, y in zip(rho_p[m*p], totR)))
        if doC: wT = min(wT, min(vp(x-y, p) for x, y in zip(Tn(m*p, p), totT)))
    print(f'(C/D) p={p}: T_mp(pv) digit expansion error valuation', wT if doC else '-', '| rho_mp(pv) incl. -(7/12)p^3Bv^3u_m:', wR, flush=True)
def part_E(primes):
    """the e-part: halves, odd block formula, (a), step, base, (O0)-(O2)"""
    ok = True
    for p in primes:
        n0 = (p-1)//2; Bv = Bp3(p); qv = Fr(pow(2, p-1)-1, p); Q = Fr(4**(p-1)-1, p); M = n0*p+p
        a = [Fr(comb(2*s, s)**2, 16**s) for s in range(M+1)]
        Psi = []; acc = Fr(0)
        for t in range(M+1): acc += a[t]/(2*t+1); Psi.append(acc)
        yo = lambda s: Psi[s]/((2*s+1)**2*a[s])
        Jg = lambda s: 1-p**3*Bv/9*(2*phi(Fr(2*s+1))-4*phi(Fr(2*s+1, 2)))
        F = [a[s*p+n0]/a[s]*(1+p*Q)**(-(2*s+1))*Jg(s) for s in range(n0)]
        ok &= all(vp(F[s]-F[0], p) >= 4 for s in range(n0)) and vp(F[0]-1, p) >= 3
        ok &= all(vp(p**3*yo(s*p+n0)*(1+p*Q)**(2*s+1)-yo(s)*Jg(s)-Fr(7, 12)*p**3*Bv, p) >= 4 for s in range(n0))
        for tau in range(1, n0):
            blk = p*sum(a[t]/(2*t+1) for t in range((tau-1)*p+n0+1, tau*p+n0+1))
            ok &= vp(blk-a[tau]*(F[0]/(2*tau+1)+Fr(7, 12)*p**3*Bv*(4*tau+1)), p) >= 4
        ok &= vp(p*Psi[n0]-F[0]-Fr(7, 12)*p**3*Bv, p) >= 4
        w = [a[r]/(2*r+1) for r in range(n0)]; D = [H(2*r)-H(r) for r in range(n0)]; Ep = [H(2*r, 2)-H(r, 2)/2 for r in range(n0)]
        L0 = sum(w); L1 = sum(w[r]*(4*D[r]-Fr(2, 2*r+1)) for r in range(n0))
        L2 = sum(w[r]*(8*D[r]**2-4*Ep[r]-8*D[r]/(2*r+1)+Fr(4, (2*r+1)**2)) for r in range(n0))
        cG = sum((a[r]/(2*r+1) for r in range(n0+1, p)), Fr(0))/p**2
        ok &= vp(L0-(-2*qv-p*qv**2+Fr(5, 12)*p**2*Bv), p) >= 3 and vp(L1-(-12*qv**2-Fr(4, 3)*p*qv**3+Fr(5, 3)*p*Bv), p) >= 2
        ok &= vp(cG+Fr(7, 4)*Bv, p) >= 1 and vp(L2-(Fr(19, 3)*Bv-Fr(112, 3)*qv**3), p) >= 1
        if p <= 23:   # halves of the v^3 term
            phiL = [Fr(0)]
            for t in range(1, M+1): phiL.append(phiL[-1]-Fr(16**t, t**3*comb(2*t, t)**2))
            for m in range(1, p):
                n = m*p
                ev = Fr(1, 8)*sum(comb(m, 2*s)*a[s]*(p**3*phiL[s*p]-phiL[s]) for s in range(m//2+1))
                um = sum(comb(m, 2*s)*a[s] for s in range(m//2+1))
                ok &= vp(ev-Fr(7, 12)*p**3*Bv*(um-Fr(2**m, 2)), p) >= 4
    print('(E) odd block formula, its step (a)/(b)/base, (O0)-(O2), even half via the Leg32 block formula, primes',
          primes[0], '..', primes[-1], ':', ok, flush=True)
def part_F():
    ok = True
    for n in range(0, 14):
        t = [Fr(comb(n, s)*comb(n+s, s)*(-1)**s) for s in range(n+1)]
        U = sum((Fr(1, 2*i+1) for i in range(n)), Fr(0))
        ok &= sum(t[s]*(H(2*s)-H(s))/(2*s+1) for s in range(n+1)) == -H(n)/(2*n+1)
        ok &= sum(t[s]/Fr(2*s+1)**2 for s in range(n+1)) == (2*U+Fr(1, 2*n+1))/(2*n+1)
        ok &= sum((t[r]/r for r in range(1, n+1)), Fr(0)) == -2*H(n)
    a = [Fr(comb(2*s, s)**2, 16**s) for s in range(30)]
    ok2 = all(sum((Fr(1, t**2)/a[t]-4*Fr(1, t)/a[t] for t in range(1, s+1)), Fr(0)) == 4-4/a[s] for s in range(30))
    # omega_1 of the Leg32 block formula
    Q = 4*q+6*P*q**2+4*P**2*q**3+P**3*q**4
    F0 = -16*q-24*P*q**2-16*P**2*q**3+R(68, 3)*P**2*B; F1 = -32*q**2-R(32, 3)*P*q**3-64*P*B; F2 = -R(128, 3)*q**3+R(152, 3)*B
    D1 = Q*F0-F1; D2 = Q**2/2*F0-Q*F1+F2; D2p = -Q**2/2*F0
    w1 = P**2*Q**2/2-P**3*Q**3/2+R(1, 4)*P*(P*D1-2*P**2*D2+P**2*D2p)
    print('(F) exact identities of lem:L8oddsums (n<=13) and sum t_r/r=-2H_n:', ok, '| Phi2-4Phi1 = 4-4/a\':', ok2,
          '| omega_1 =', sp.factor(tr(w1)), '(mod p^4)', flush=True)
if __name__ == '__main__':
    part_F(); part_A()
    part_B([p for p in sp.primerange(11, 60)])
    part_E([p for p in sp.primerange(11, 50 if FAST else 90)])
    for p in ((11,) if FAST else (11, 13, 17)):
        part_CD(p, doC=(p <= 13))
