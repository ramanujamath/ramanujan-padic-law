"""(E)-thread, round 11 (2026-12-20): reduction of (DL_p) for Leg54 to eight scalar congruences (thm:DLleg54red).
 Leg54: (a,b,c) = (54,21,729), lam = 27, g_k = (-1)^k (3k)!/k!^3, G_r = (3r)!/(r!^3 27^r).
 (A) the digit expansion of T_{mp}(pv) modulo p^4 with the r-sums as symbols (three ranges r<=M, M<r<=L, L<r<p)
     agrees with the exact expansion of conjB_binomial_v3.py at p = 11, 13, 17;
 (B) symbolic: after substituting (M1)-(M5), every condition on the coefficient of rho_m in (dagger) vanishes modulo p^4
     identically with h' = 6 p^3 B (so h_p = 16/3 p^3 B_{p-3}), and the conditions on rho_{m-1} are solved by a cubic
     alpha with coefficients in p^2 Z_p, [N^3] in p^3 Z_p (the other r-sums stay free symbols);
 (C) the v^3 term: the Jacobsthal factor has explicit v^3 coefficient (8/3) p^3 B; given (V1)-(V3), the omegas of the
     block formula are O(p^2), the y- and x-coefficients of their transform vanish mod p^4, and the U-coefficient is
     (26/3) p^3 B, consistent with h' = 6 p^3 B (8/3 - 26/3 = -6); the transforms E^{Phi_i}, E^Psi are checked as series;
 (D) numerical: the block formula for p^3 phi_{jp}, times g_j (p = 11..19, j < p), the Lucas congruence (Le) (p = 11, 13), and
     (M1)-(M5), (V1)-(V3) at all primes 11 <= p < PMAX (default 120).
Usage: python3 scripts/conjB_leg54_DL_reduction.py [PMAX]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from math import comb, factorial
from conjB_E_deformed_lucas import Bp3, vp
import conjB_binomial_v3 as BV
R = sp.Rational
P, J, X, N, v, B, Qs = sp.symbols('P J X N v B Q')
S0, SH, SD, SHH, SH2, SHD, SDD, SE, T0, TH, TD, U0 = sp.symbols('S0 SH SD SHH SH2 SHD SDD SE T0 TH TD U0')
lam, a, b, c = 27, 54, 21, 729
def tr(e, d=4):
    e = sp.expand(e); return sp.expand(sum(e.coeff(P, i)*P**i for i in range(d)))
phi = lambda y: y**3-y
def jac():
    G = [(3, 1), (1, -3)]
    return 1-P**3*B/3*((phi(J+X)-phi(v))/3-(phi(J)-phi(v))/3-phi(X)/3+sum(e*(phi(a_*J)-phi(a_*v))/3 for a_, e in G))
def Pexpr():
    qp = sum(sp.expand_func(sp.binomial(X, i))*(P*Qs)**i for i in range(4))
    rs = (1+X*P*S0+X*P**2*(-X*SH+J*SD)+X*P**3*(X**2*(SHH-SH2)/2-X*J*SHD+J**2*(SDD/2+SE))
          +X*P**2*(3*J+1)*(T0+P*(-X*TH+J*TD))+X*P**3*(3*J+1)*(3*J+2)*U0)
    return tr(jac()*qp*rs)
def Gr(r): return Fr(factorial(3*r), factorial(r)**3*27**r)
def gabs(k): return Fr(factorial(3*k), factorial(k)**3)
def consts(p):
    M = (p-1)//3; L = (2*p-1)//3
    H = [Fr(0)]; H2 = [Fr(0)]; Hp = [Fr(0)]; Hpp = [Fr(0)]; Hpp2 = [Fr(0)]
    for i in range(1, 3*p):
        H.append(H[-1]+Fr(1, i)); H2.append(H2[-1]+Fr(1, i*i)); Hp.append(Hp[-1]+(Fr(1, i) if i % p else 0))
        Hpp.append(Hpp[-1]+(Fr(1, i) if i not in (p, 2*p) else 0)); Hpp2.append(Hpp2[-1]+(Fr(1, i*i) if i not in (p, 2*p) else 0))
    d = {k: Fr(0) for k in 'S0 SH SD SHH SH2 SHD SDD SE T0 TH TD U0'.split()}
    for r in range(1, M+1):
        w = -Gr(r)/r; D = 3*H[3*r]-4*H[r]; E = -Fr(9, 2)*H2[3*r]+2*H2[r]
        d['S0'] += w; d['SH'] += w*H[r-1]; d['SD'] += w*D; d['SHH'] += w*H[r-1]**2; d['SH2'] += w*H2[r-1]
        d['SHD'] += w*H[r-1]*D; d['SDD'] += w*D*D; d['SE'] += w*E
    for r in range(M+1, L+1):
        w = -Gr(r)/r/p; D = 3*Hp[3*r]-4*H[r]; d['T0'] += w; d['TH'] += w*H[r-1]; d['TD'] += w*D
    for r in range(L+1, p): d['U0'] += -Gr(r)/r/(2*p**2)
    Q = Fr(27**(p-1)-1, p); d['Q'] = Q; d['B'] = Fr(Bp3(p)); d['q'] = Fr(pow(3, p-1)-1, p)
    d['U'] = Fr(str(sp.bernoulli(p-2, R(1, 3)))); d['eps'] = 1 if p % 3 == 1 else -1
    # block constants of the v^3 term
    d['c1'] = sum(1/(r**3*Gr(r)) for r in range(1, M+1))
    d['c2'] = sum(p/(r**3*Gr(r)) for r in range(M+1, L+1))
    d['c2b'] = sum(p*(Q+3*H[r]-Fr(3, r)-3*Hp[3*r])/(r**3*Gr(r)) for r in range(M+1, L+1))
    d0 = d1 = d2 = Fr(0)
    for r in range(L+1, p):
        w = 2*p*p/(r**3*Gr(r)); A = 3*H[r]-Fr(3, r)-3*Hpp[3*r]; Bq = 3*H2[r]-Fr(3, r*r)-9*Hpp2[3*r]
        d0 += w; d1 += w*(Q+A); d2 += w*((Q+A)**2-Bq)/2
    d['d0'], d['d1'], d['d2'] = d0, d1, d2
    return d
def S2(d, p): return {sp.Symbol(k): R(x.numerator, x.denominator) for k, x in d.items() if k in
                     'S0 SH SD SHH SH2 SHD SDD SE T0 TH TD U0 Q B'.split()} | {P: p}
def part_A():
    E = Pexpr()
    for p in (11, 13, 17):
        e1 = sp.expand(E.subs(S2(consts(p), p))); e2 = BV.expansion('Leg54', p)
        diff = sp.Poly(sp.expand(e1-e2), J, X, v)
        w = min((vp(Fr(int(sp.fraction(cf)[0]), int(sp.fraction(cf)[1])), p) for cf in diff.coeffs()), default=99)
        print(f'(A) p={p}: symbolic digit expansion = exact expansion mod p^4:', w >= 4)
    return E
def part_B(E):
    E0 = sp.expand(E.subs(J, N-X).subs(v, 0)); Pb = {}; rem = E0
    for bb in range(3, -1, -1):
        cb = sp.Poly(rem, X).coeff_monomial(X**bb) if bb > 0 else rem
        Pb[bb] = sp.expand(cb); rem = sp.expand(rem-cb*sp.expand_func(sp.ff(X, bb)))
    coef = {bb: sp.expand(Pb[bb]*sp.expand_func(sp.ff(N, bb))*lam**bb) for bb in Pb}
    Tm, Tm1 = sp.symbols('Tm Tm1')
    Tm2 = ((a*(N-1)*N+b)*Tm1-N**2*Tm)/(c*(N-1)**2)
    Tm3 = ((a*(N-2)*(N-1)+b)*Tm2-(N-1)**2*Tm1)/(c*(N-2)**2)
    ex = sp.expand(coef[0]*Tm+coef[1]*Tm1+coef[2]*Tm2+coef[3]*Tm3)
    A_, B_ = sp.together(ex.coeff(Tm)), sp.together(ex.coeff(Tm1))
    h = sp.Symbol('h'); al = sp.symbols('al0:4')
    nA, dA = sp.fraction(A_); nB, dB = sp.fraction(sp.together(B_*2*(2*N-1)/N))
    condA = [tr(x) for x in sp.Poly(tr(nA-(1+h*P**3*N**3)*dA), N).all_coeffs()]
    condB = [tr(x) for x in sp.Poly(tr(nB-sum(al[i]*N**i for i in range(4))*dB), N).all_coeffs()]
    q, eps, Ub, sH, k2, SY, SYY, TY = sp.symbols('q eps Ub sH k2 SY SYY TY')
    Qv = 3*q+3*P*q**2+P**2*q**3
    sub1 = {SD: SY-SH, SDD: SYY-2*SHD-SHH, TD: TY-TH}
    subE = {SE: (2*B+9*eps*q*Ub)/4+SHD/2+SHH/2-SYY/2+R(3, 2)*TH-3*TY-9*U0}                       # (M5)
    subH2 = {SH2: -Qs*SH+SHD+SHH+3*TH-(R(9, 2)*q**3-R(19, 3)*B)}                                   # (M4)
    subL = {S0: -(3*q-R(3, 2)*P*q**2+P**2*q**3+R(52, 27)*P**2*B)-P*T0-2*P**2*U0,                  # (M1)
            SH: -R(9, 2)*q**2-R(3, 2)*eps*Ub+P*sH-P*TH,                                             # (M2)
            SY: -R(9, 2)*q**2+P*(27*q**3-52*B)/6-3*T0-P*TY-9*P*U0+P**2*k2}                        # (M3)
    def red(x):
        y = sp.expand(x.subs(sub1)); y = sp.expand(y.subs(subE)); y = sp.expand(y.subs(subH2))
        y = sp.expand(y.subs(subL)); return tr(sp.expand(y.subs(Qs, Qv)))
    cA = [red(x.subs(h, 6*B)) for x in condA]
    cB = [red(x) for x in condB]; sol = {}
    for k, u in zip(range(4), (al[3], al[2], al[1], al[0])):
        sol[u] = sp.expand(sp.solve(cB[k].subs(sol), u)[0])
    okB = all(tr(sp.expand(x.subs(sol))) == 0 for x in cB[4:])
    integ = all(tr(sol[u], 2) == 0 for u in al) and tr(sol[al[3]], 3) == 0
    print("(B) coefficient of rho_m: all conditions vanish mod p^4 with h' = 6 p^3 B:", all(x == 0 for x in cA))
    print('(B) coefficient of rho_{m-1}: solved by a cubic alpha, alpha in p^2, [N^3]alpha in p^3:', okB and integ)
def series_checks(n=40):
    # D_0 = theta^2 - x(54 theta^2+54 theta+21) + 729 x^2 (theta+1)^2
    def solve(rhs):
        y = [Fr(0)]*(n+1)
        for k in range(1, n+1):
            y[k] = (rhs[k]+(54*k*k-54*k+21)*y[k-1]-(729*(k-1)**2*y[k-2] if k >= 2 else 0))/(k*k)
        return y
    u = [sum(comb(m, k)*27**(m-k)*(-1)**k*gabs(k) for k in range(m+1)) for m in range(n+1)]
    xs = [Fr(0)]*(n+1); xs[1] = Fr(1)
    y = solve(xs)
    y2 = [(Fr(i == 0)-u[i]+21*y[i])/729 for i in range(n+1)]
    y3 = [(xs[i]-y[i]+129*y2[i])/2916 for i in range(n+1)]
    def BT(f): return [sum(comb(m, k)*27**(m-k)*(-1)**k*gabs(k)*f(k) for k in range(m+1)) for m in range(n+1)]
    Phi = lambda i: (lambda j: sum(Fr(27**t)/(t**i*gabs(t)) for t in range(1, j+1)))
    Psi = lambda j: sum(Fr(27**s)/(gabs(s)*(3*s+1)) for s in range(j))
    ok = BT(Phi(2)) == [-27*y[i] for i in range(n+1)]
    ok &= BT(Phi(1)) == [-27*y[i]+729*y2[i] for i in range(n+1)]
    ok &= BT(Phi(0)) == [-27*y[i]+2187*y2[i]-39366*y3[i] for i in range(n+1)]
    ok &= BT(Psi) == [-6*y[i]+243*y2[i] for i in range(n+1)]
    ok &= BT(lambda j: Fr(27**j)/gabs(j)) == [Fr(i == 0) for i in range(n+1)]
    return ok
def part_C():
    Jv = sp.expand(jac()); print('(C) explicit v^3 coefficient of the Jacobsthal factor = (8/3) p^3 B:',
                                 sp.expand(Jv.coeff(v, 3)-R(8, 3)*P**3*B) == 0 and Jv.coeff(v, 1) == 0 and Jv.coeff(v, 2) == 0)
    print('(C) transforms E^{Phi_2} = -27y, E^{Phi_1} = -27y+729y_2, E^{Phi_0}, E^Psi (n <= 40):', series_checks())
    q, y, Uf, x, c1, c2, c2b = sp.symbols('q y U x c1 c2 c2b')
    Q = 3*q+3*P*q**2+P**2*q**3
    d0 = -27*q-27*P*q**2+P**2*(R(110, 3)*B-9*q**3)-2*P*c2-2*P**2*c1                               # (V1)
    d1 = -R(81, 2)*q**2+P*(30*B-162*q**3)-3*c2-P*(9*c1+2*c2b)                                      # (V2)
    d2 = -24*B-R(81, 2)*q**3-9*c1-3*c2b                                                             # (V3)
    w2 = P*Q-P**2*Q**2/2+P**3*Q**3/3+P/9*(d0-P*d1+P**2*d2+P**2*Q**2*d0/2)
    w1 = P**2*Q**2/2-P**3*Q**3/2+P/9*(P*d1-2*P**2*d2-P**2*Q**2*d0/2)
    w0 = P**3*Q**3/6+R(8, 3)*P**3*B+P**3/9*d2
    wP = P**2*c2-P**3/3*c2b; wS = P**3*c1+P**3/3*c2b
    y2 = (1-Uf+21*y)/729; y3 = (x-y+129*y2)/2916
    E0 = -27*y+2187*y2-39366*y3; E1 = -27*y+729*y2; E2 = -27*y; EP = -6*y+243*y2; ES = Uf+E0
    tot = sp.expand(-(w2*E2+w1*E1+w0*E0+wP*EP+wS*ES))
    ok = all(tr(w, 2) == 0 for w in (w2, w1, w0, wP, wS))
    ok2 = tr(tot.coeff(y)) == 0 and tr(tot.coeff(x)) == 0 and tr(tot.coeff(Uf)-R(26, 3)*P**3*B) == 0
    print('(C) given (V1)-(V3): all omegas = 0 mod p^2:', ok, '| y, x coefficients = 0 and U coefficient = 26/3 p^3 B mod p^4:', ok2,
          "| v^3 u_m coefficient 8/3 - 26/3 = -h'/(p^3 B):", R(8, 3)-R(26, 3) == -6)
def part_D(PMAX):
    worst = 99
    for p in (11, 13, 17, 19):
        d = consts(p); Q = d['Q']; BB = d['B']; p3 = Fr(p**3)
        w2 = p*Q-p**2*Q**2/2+p**3*Q**3/3+Fr(p, 9)*(d['d0']-p*d['d1']+p**2*d['d2']+p**2*Q**2*d['d0']/2)
        w1 = p**2*Q**2/2-p**3*Q**3/2+Fr(p, 9)*(p*d['d1']-2*p**2*d['d2']-p**2*Q**2*d['d0']/2)
        w0 = p**3*Q**3/6+Fr(8, 3)*p3*BB+p3/9*d['d2']
        wP = p**2*d['c2']-p3/3*d['c2b']; wS = p3*d['c1']+p3/3*d['c2b']
        phik = [Fr(0)]
        for i in range(1, p*(p-1)+1): phik.append(phik[-1]-Fr(27**i)/(i**3*gabs(i)))
        for j in range(1, p):
            Ph = lambda i: sum(Fr(27**t)/(t**i*gabs(t)) for t in range(1, j+1))
            Psi = sum(Fr(27**s)/(gabs(s)*(3*s+1)) for s in range(j))
            Dl = -w2*Ph(2)-w1*Ph(1)-w0*Ph(0)-wP*Psi-wS*(1+Ph(0)-Fr(27**j)/gabs(j))
            worst = min(worst, vp(gabs(j)*(p3*phik[j*p]-phik[j]-Dl), p))
    print('(D) block formula: g_j (p^3 phi_{jp} - phi_j - Delta_j) = 0 mod p^4, p = 11..19, 1 <= j < p:', worst >= 4)
    for p in (11, 13):
        ex = sp.expand(BV.expansion('Leg54', p).subs(v, 0).subs(J, N-X)); Pb = {}; rem = ex
        for bb in range(3, -1, -1):
            cb = sp.Poly(rem, X).coeff_monomial(X**bb) if bb > 0 else rem
            Pb[bb] = sp.expand(cb); rem = sp.expand(rem-cb*sp.expand_func(sp.ff(X, bb)))
        ph = [Fr(0)]
        for k in range(1, p*(p-1)+1): ph.append(ph[-1]-Fr(27**k)/(k**3*gabs(k)))
        def eu(n):
            return (sum(comb(n, k)*27**(n-k)*(-1)**k*gabs(k)*ph[k] for k in range(n+1)),
                    sum(comb(n, k)*27**(n-k)*(-1)**k*gabs(k) for k in range(n+1)))
        BB = Fr(Bp3(p)); w = 99
        for m in range(1, p):
            rhs = Fr(26, 3)*p**3*BB*eu(m)[1]
            for bb, cb in Pb.items():
                if m >= bb:
                    cc = sp.Rational(sp.expand(cb.subs(N, m)*sp.ff(m, bb)*27**bb)); rhs += Fr(int(cc.p), int(cc.q))*eu(m-bb)[0]
            w = min(w, vp(p**3*eu(m*p)[0]-rhs, p))
        print(f'(D) p={p}: Lucas congruence (Le) for p^3 e_mp, 1 <= m < p, holds mod p^4:', w >= 4)
    bad = []
    for p in sp.primerange(11, PMAX):
        d = consts(p); q = d['q']; BB = d['B']; e = d['eps']; U = d['U']; Q = d['Q']
        m = [-(d['S0']+p*d['T0']+2*p*p*d['U0'])-(3*q-Fr(3, 2)*p*q**2+p*p*q**3+Fr(52, 27)*p*p*BB),
             -(d['SH']+p*d['TH'])-(Fr(9, 2)*q**2+Fr(3, 2)*e*U),
             -(d['SD']+d['SH']+p*(d['TD']+d['TH'])+3*d['T0']+9*p*d['U0'])-(Fr(9, 2)*q**2-p*(27*q**3-52*BB)/6),
             (-Q*d['SH']+d['SHD']+d['SHH']-d['SH2']+3*d['TH'])-(Fr(9, 2)*q**3-Fr(19, 3)*BB),
             (d['SE']-d['SHD']/2-d['SHH']/2+(d['SDD']+2*d['SHD']+d['SHH'])/2-Fr(3, 2)*d['TH']+3*(d['TD']+d['TH'])+9*d['U0'])
             - (2*BB+9*e*q*U)/4,
             d['d0']+2*p*d['c2']+2*p*p*d['c1']-(-27*q-27*p*q**2+p*p*(Fr(110, 3)*BB-9*q**3)),
             d['d1']+3*d['c2']+p*(9*d['c1']+2*d['c2b'])-(-Fr(81, 2)*q**2+p*(30*BB-162*q**3)),
             d['d2']+9*d['c1']+3*d['c2b']-(-24*BB-Fr(81, 2)*q**3)]
        need = [3, 1, 2, 1, 1, 3, 2, 1]
        if any(vp(x, p) < k for x, k in zip(m, need)): bad.append(p)
    print(f'(D) (M1)-(M5), (V1)-(V3) at the primes 11 <= p < {PMAX}: failures', bad)
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 120
    part_B(part_A()); part_C(); part_D(PMAX)
