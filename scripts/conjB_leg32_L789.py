"""(E)-thread, round 7 (2026-12-19). Proof check for prop:L789: (L7)-(L9) for Leg32 from the half-range sums.
 (A) symbolic: with r = p - tau, d_r = -4 (1+pQ) (1-p/tau)^(-3) exp(-2 L_tau) a_tau, L_tau = 2p(H_{2tau-1}-H_{tau-1})
     + p^2 (2 H2_{2tau-1} - H2_{tau-1}) mod p^3, 1/r = -(1/tau)/(1-p/tau), A_r = H_{2tau-1}-H_{tau-1}+p(2H2_{2tau-1}-H2_{tau-1})
     mod p^2, H'2_{2r} = -H2_{2tau-1}, H2_r = -H2_{tau-1} mod p. Expanding, the summands are a_tau times polynomials in
     p, Q, 1/tau, D_tau, H2_tau, O_tau (H_tau cancels); substituting the proved values of sum a_tau w gives (L7)-(L9) exactly.
 (B) numerical: the termwise expansions at p = 11..43 (to p^3, p^2, p resp.) and the eight sum values at 11 <= p < P.
Usage: python3 scripts/conjB_leg32_L789.py [P]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from math import comb
from sympy import primerange
from conjB_E_deformed_lucas import Bp3, vp
R = sp.Rational
P, u, D, h1, h2, O, Q, q, B, x = sp.symbols('P u D h1 h2 O Q q B x')
def tr(e, k): e = sp.expand(e); return sum(e.coeff(P, i)*P**i for i in range(k))
g1 = D+h1; g2 = O+h2/4                                   # H_{2tau}, H2_{2tau}
Hm1, H2m1, Hsm1, Hs2m1 = h1-u, g1-u/2, h2-u**2, g2-u**2/4  # H_{tau-1}, H_{2tau-1}, H2_{tau-1}, H2_{2tau-1}
L = P*(2*H2m1-2*Hm1)+P**2*(2*Hs2m1-Hsm1)
F = tr(-4*(1+P*Q)*(1+3*P*u+6*P**2*u**2)*sp.series(sp.exp(-2*x), x, 0, 3).removeO().subs(x, L), 3)
invr = -u*(1+P*u+P**2*u**2); A = H2m1-Hm1+P*(2*Hs2m1-Hsm1)
W = {7: (F, 3), 8: (tr(F*(3*invr+4*A), 2), 2), 9: (tr(F*(6*invr**2+8*A**2-4*Hs2m1+2*Hsm1+12*A*invr), 1), 1)}
VALS = {1: 4*q-2*P*q**2+R(4, 3)*P**2*q**3-R(7, 3)*P**2*B, u: -8*q**2+8*P*q**3, D: -R(7, 3)*P*B,
        u**2: R(32, 3)*q**3+R(4, 3)*B, D*u: B, D**2: -R(7, 2)*B, h2: 4*B, O: -R(7, 2)*B}
RHS = {7: -16*q-24*P*q**2-16*P**2*q**3+R(68, 3)*P**2*B, 8: -32*q**2-R(32, 3)*P*q**3-64*P*B, 9: -R(128, 3)*q**3+R(152, 3)*B}
def part_A():
    out = {}
    for k, (w, e) in W.items():
        w = sp.expand(w); assert h1 not in w.free_symbols
        tot = 0
        for i in range(e):
            for mon, co in sp.Poly(w.coeff(P, i), u, D, h2, O).terms():
                tot += P**i*co*VALS[u**mon[0]*D**mon[1]*h2**mon[2]*O**mon[3]]
        out[k] = tr(sp.expand(tot.subs(Q, 4*q+6*P*q**2+4*P**2*q**3))-RHS[k], e) == 0
    return out
def harm(m, p):
    Hh = [Fr(0)]; H2 = [Fr(0)]; Hp = [Fr(0)]; Hp2 = [Fr(0)]
    for i in range(1, m+1):
        Hh.append(Hh[-1]+Fr(1, i)); H2.append(H2[-1]+Fr(1, i*i))
        Hp.append(Hp[-1]+(Fr(1, i) if i % p else 0)); Hp2.append(Hp2[-1]+(Fr(1, i*i) if i % p else 0))
    return Hh, H2, Hp, Hp2
def part_B_terms(p):
    N = (p-1)//2; Hh, H2, Hp, Hp2 = harm(2*p, p); worst = [99, 99, 99]
    fs = {k: sp.lambdify((P, u, D, h1, h2, O, Q), w) for k, (w, e) in W.items()}
    for tau in range(1, N+1):
        r = p-tau; a = Fr(comb(2*tau, tau)**2, tau*16**tau); d = Fr(p**2*16**r, r**3*comb(2*r, r)**2)
        args = (Fr(p), Fr(1, tau), Hh[2*tau]-Hh[tau], Hh[tau], H2[tau], H2[2*tau]-H2[tau]/4, Fr(16**(p-1)-1, p))
        A_ = Hp[2*r]-Hh[r]
        lhs = {7: d, 8: d*(Fr(3, r)+4*A_), 9: d*(Fr(6, r*r)+8*A_**2+4*Hp2[2*r]-2*H2[r]+12*A_/r)}
        for i, k in enumerate((7, 8, 9)): worst[i] = min(worst[i], vp(lhs[k]-a*fs[k](*args), p))
    return worst == [3, 2, 1] or all(w >= e for w, e in zip(worst, (3, 2, 1)))
def part_B_vals(p):
    N = (p-1)//2; Hh, H2, _, _ = harm(2*p, p); qq = Fr(pow(2, p-1)-1, p); BB = Fr(Bp3(p))
    a = {t: Fr(comb(2*t, t)**2, t*16**t) for t in range(1, N+1)}
    Dd = {t: Hh[2*t]-Hh[t] for t in a}; Oo = {t: H2[2*t]-H2[t]/4 for t in a}
    S = lambda f: sum(a[t]*f(t) for t in a)
    ev = lambda e: sp.Rational(str(sp.expand(e).subs({P: p, q: sp.Rational(qq.numerator, qq.denominator), B: sp.Rational(BB.numerator, BB.denominator)})))
    chk = [(S(lambda t: 1), VALS[1], 3), (S(lambda t: Fr(1, t)), VALS[u], 2), (S(lambda t: Dd[t]), VALS[D], 2),
           (S(lambda t: Fr(1, t*t)), VALS[u**2], 1), (S(lambda t: Dd[t]/t), VALS[D*u], 1), (S(lambda t: Dd[t]**2), VALS[D**2], 1),
           (S(lambda t: H2[t]), VALS[h2], 1), (S(lambda t: Oo[t]), VALS[O], 1)]
    return all(vp(x-Fr(str(ev(y))), p) >= e for x, y, e in chk)
if __name__ == '__main__':
    Pm = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    print('(A) (L7),(L8),(L9) follow from the eight sum values:', part_A())
    print('(B) termwise expansions at p = 11..43:', all(part_B_terms(p) for p in primerange(11, 44)))
    ps = list(primerange(11, Pm)); bad = [p for p in ps if not part_B_vals(p)]
    print(f'(B) the eight sum values at all {len(ps)} primes 11 <= p < {Pm}; failures: {bad}')
