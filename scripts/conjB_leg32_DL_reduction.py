"""(E)-thread, round 5 (2026-12-19): the reduction of (DL_p) for Leg32 to (L1)-(L10) (thm:DLleg32red).
 (A) symbolic: the digit expansion T_mp(pv) = sum_b P_b(N) N^(b falling) 16^b T_{m-b}, with the constants of the r-sums as
     symbols, the recurrence N^2 rho_m = (32N(N-1)+12) rho_{m-1} - 256 (N-1)^2 rho_{m-2}, and the target
     (1+h'(N^3-v^3)) rho_m + alpha(N) rho_{m-1}; after substituting the closed forms (L1)-(L10) every condition vanishes
     modulo the needed power of p, with h' = (10/3) p^3 B, so h_p = (8/3) p^3 B_{p-3}.
 (B) the v^3 term: the omegas of the block expansion of p^3 phi_{jp} satisfy w1 = 0 mod p^3, 4 w2 + w1 = 0 mod p^4,
     w0 + p^3 C = 0 mod p^4 given (L2), (L7)-(L9), and the consistency of h' (symbolic);
     and the block formula for p^3 phi_{jp} itself holds mod p^4 (numerical, p = 11..43, j = 1..3).
Usage: python3 scripts/conjB_leg32_DL_reduction.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from math import comb, factorial
from conjB_E_deformed_lucas import Bp3, vp
R = sp.Rational
P, J, X, N, v, q, B, Qs = sp.symbols('P J X N v q B Q')
S0, SH, SD, SHH, SHD, SDD, SH2, SE, Chi = sp.symbols('S0 SH SD SHH SHD SDD SH2 SE Chi')
lam, a, b, c = 16, 32, 12, 256
def tr(e, d=4):
    e = sp.expand(e); return sp.expand(sum(e.coeff(P, i)*P**i for i in range(d)))
phi = lambda y: y**3-y
def part_A():
    G = [(2, 2), (1, -4)]
    Jac = 1-P**3*B/3*((phi(J+X)-phi(v))/3-(phi(J)-phi(v))/3-phi(X)/3+sum(e*(phi(a_*J)-phi(a_*v))/3 for a_, e in G))
    qp = sum(sp.expand_func(sp.binomial(X, i))*(P*Qs)**i for i in range(4))
    # r-sums: r<=N: w_r[1+P alpha+P^2(alpha^2/2+beta)], alpha=-X H_{r-1}+J D_r, beta=-X^2 H2_{r-1}/2+J^2 E_r; r>N: P^2(2J+1)^2 Chi
    rs = 1+X*P*S0+X*P**2*(-X*SH+J*SD)+X*P**3*(X**2*(SHH/2-SH2/2)-X*J*SHD+J**2*(SDD/2+SE))+P**3*X*(2*J+1)**2*Chi
    e = sp.expand(tr(Jac*qp*rs).subs(J, N-X).subs(v, 0))
    Pb = {}; rem = e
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
    condA = sp.Poly(tr(nA-(1+h*P**3*N**3)*dA), N).all_coeffs()
    condB = sp.Poly(tr(nB-sum(al[i]*N**i for i in range(4))*dB), N).all_coeffs()
    # closed forms (L1)-(L10); SD, SDD, SE, SH2 through the combinations SY, SYY, SZ, X
    Q = 4*q+6*P*q**2+4*P**2*q**3+P**3*q**4
    SY = -(8*q**2-8*P*q**3-R(28, 3)*P*B); SYY = -(R(32, 3)*q**3-R(188, 3)*B); SZ = -R(32, 3)*q**3-R(112, 3)*B
    Xc = R(32, 3)*q**3-R(11, 3)*B
    sub = {SD: SY-SH, SDD: SYY-2*SHD-SHH, SE: (SZ+SH2)/2}
    sub2 = {SH2: -Qs*SH+SHD+SHH-Xc}
    sub3 = {S0: -(4*q-2*P*q**2+R(4, 3)*P**2*q**3-R(7, 3)*P**2*B), Chi: -R(7, 2)*B, Qs: Q}
    def S(e): return tr(sp.expand(sp.expand(sp.expand(e.subs(sub)).subs(sub2)).subs(sub3)))
    cA = [S(x) for x in condA]; cB = [S(x) for x in condB]
    hs = sp.solve(cA[0], h)[0]   # leading coefficient (N^11) fixes h
    ok = True
    for x in cA:
        r = tr(sp.expand(x.subs(h, hs)))
        # the conditions are P^2*(...) + P^3*(...): need vanishing of P^2 coefficient mod p^2 and P^3 coefficient mod p
        ok &= all(sp.simplify(r.coeff(P, i)) == 0 for i in range(4))
    sol = {}
    for k, u in zip(range(4), (al[3], al[2], al[1], al[0])):
        sol[u] = sp.expand(sp.solve(cB[k].subs(sol), u)[0])
    okB = all(tr(sp.expand(x.subs(sol))) == 0 for x in cB)
    hp = tr(sp.expand(hs), 1)
    print('(A) mod (p^4,v^3): all conditions vanish under (L1)-(L10):', ok and okB, "| h'/p^3 =", hp,
          ' (SH, SHD, SHH eliminated:', not any(s in sp.expand(hs).free_symbols for s in (SH, SHD, SHH)), ')')
    return hp
def part_B(hp):
    Q = 4*q+6*P*q**2+4*P**2*q**3+P**3*q**4
    F0 = -16*q-24*P*q**2-16*P**2*q**3+R(68, 3)*P**2*B; F1 = -32*q**2-R(32, 3)*P*q**3-64*P*B; F2 = -R(128, 3)*q**3+R(152, 3)*B
    D0 = F0; D1 = Q*F0-F1; D2 = Q**2/2*F0-Q*F1+F2; D2p = -Q**2/2*F0; Clo = -14*B
    w2 = P*Q-P**2*Q**2/2+P**3*Q**3/3+R(4, lam)*P*(D0-P*D1+P**2*D2-P**2*D2p)
    w1 = P**2*Q**2/2-P**3*Q**3/2+R(4, lam)*P*(P*D1-2*P**2*D2+P**2*D2p)
    w0 = P**3*Q**3/6+R(4, 3)*P**3*B+R(4, lam)*P**3*D2
    v5 = tr(-Clo+sp.expand(tr(w1, 4)/P**3)*R(lam**2, c)-hp-R(4, 3)*B, 1)
    print('(B) w1 = 0 mod p^3:', tr(w1, 3) == 0, '| 4w2+w1 = 0 mod p^4:', tr(4*w2+w1, 4) == 0,
          '| w0+p^3 C = 0 mod p^4:', tr(w0+P**3*Clo, 4) == 0, "| v^3 coefficient consistent with h':", v5 == 0)
    def H(n, k=1, skip=None): return sum(Fr(1, i**k) for i in range(1, n+1) if not (skip and i % skip == 0))
    G = lambda k: comb(2*k, k)**2
    worst = 99
    for p in sp.primerange(11, 45):
        qq = Fr(pow(lam, p-1)-1, p); BB = Fr(Bp3(p)); Nh = (p-1)//2
        C = sum(Fr(lam**r, r**3*G(r)) for r in range(1, Nh+1)); d0 = d1 = d2 = Fr(0)
        for r in range(Nh+1, p):
            dd = Fr(lam**r)/(r**3*Fr(factorial(2*r)//p, factorial(r)**2)**2)
            A2 = 2*(H(2*r, 1, p)-H(r)); bb = 4*H(2*r, 2, p)-2*H(r, 2)
            d0 += dd; d1 += dd*(qq-Fr(3, r)-2*A2); d2 += dd*(qq**2/2+Fr(6, r*r)+2*A2*A2+bb-3*qq/r-2*qq*A2+6*A2/r)
        W2 = p*qq-p**2*qq**2/2+p**3*qq**3/3+Fr(4*p, lam)*(d0-p*d1+p**2*d2+p**2*qq**2/2*d0)
        W1 = p**2*qq**2/2-p**3*qq**3/2+Fr(4*p, lam)*(p*d1-2*p**2*d2-p**2*qq**2/2*d0)
        W0 = p**3*qq**3/6+Fr(4, 3)*p**3*BB+Fr(4*p**3, lam)*d2
        phi_ = lambda k: -sum(Fr(lam**i, i**3*G(i)) for i in range(1, k+1))
        for j in range(1, 4):
            Ph = lambda i: sum(Fr(lam**t, t**i*G(t)) for t in range(1, j+1))
            form = phi_(j)-W2*Ph(2)-W1*Ph(1)-W0*Ph(0)-p**3*C*(1+Ph(0)-Fr(lam**j, G(j)))
            worst = min(worst, vp(p**3*phi_(j*p)-form, p))
    print('(B) block formula for p^3 phi_{jp} mod p^4, p = 11..43, j = 1..3: min valuation of the error', worst)
if __name__ == '__main__':
    part_B(part_A())
