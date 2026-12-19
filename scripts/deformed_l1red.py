"""Deformed (G0)-(G1) of Proposition prop:L1redv, with the undeformed constants phi_r, psi_r and j replaced by j+v.
 L9:      g_k(v) = (-1)^{k/3} Gam_1(k)/Gam_{1/3}(k/3)^3 (k = 0 mod 3), phi_{3s} = g_{3s}(H_{3s}-H_s), psi_r = -(-1)^{s'} r!/s'!^3, s' = (p+r)/3;
 Franel:  T^(lam)_k(v) = sum_i C°(k+v, i+lam v)^3 (lam = 0, 1/2) and g = rho^{6A}, phi_r = 3(f_r H_r - h_r), h_r = sum_b C(r,b)^3 H_b, psi = 0.
 Checks g_{jp+r}(pv) == g_j(v)(g_r + p(j+v)phi_r) + p(j+v) g_{j-1}(v) psi_r  mod (p^2, v^3), and g_{jp}(pv) == g_j(v) mod (p^3, v^3).
Usage: python3 scripts/deformed_l1red.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from deformed_lucas_binomial import rho, gam, mul, inv, sub_pv
from fractions import Fraction as Fr
from math import factorial, comb
def md(x, M): return x.numerator * pow(x.denominator, -1, M) % M
def H(n): return sum(Fr(1, t) for t in range(1, n + 1))
def gL9(k):
    if k % 3: return [Fr(0)] * 3
    h = gam(k // 3, Fr(1, 3))
    return [(-1)**(k // 3) * x for x in mul(gam(k, 1), inv(mul(mul(h, h), h)))]
def Tlam(k, lam):
    s = [Fr(0)] * 3
    for i in range(k + 1):
        c = mul(gam(k, 1), inv(mul(gam(i, lam), gam(k - i, 1 - lam)))); t = mul(mul(c, c), c)
        s = [s[q] + t[q] for q in range(3)]
    return s
def ok(lhs, rhs, P): return all(not ((lhs[i] - rhs[i]).denominator % P == 0 or md(lhs[i] - rhs[i], P)) for i in range(3))
def run(p, J=5):
    bad = tot = 0
    g9 = lambda k: gL9(k)
    g6 = rho(7, 2, -8, (J + 1) * p + 1)
    fams = [('L9', g9), ('T0', lambda k: Tlam(k, Fr(0))), ('T1/2', lambda k: Tlam(k, Fr(1, 2))), ('rho6A', lambda k: g6[k])]
    for name, g in fams:
        for j in range(J + 1):
            tot += 1; bad += not ok(sub_pv(g(j * p), p), g(j), p**3)
            for r in range(1, p):
                gj = g(j); jv = [Fr(j), Fr(1), Fr(0)]
                if name == 'L9':
                    if j % 3 == 0:
                        if r % 3: rhs = [Fr(0)] * 3
                        else:
                            g0 = gL9(r)[0]; phi = g0 * (H(r) - H(r // 3))
                            rhs = mul(gj, [g0 + p * j * phi, p * phi, Fr(0)])
                    elif j % 3 == 1 and (p + r) % 3 == 0:
                        s1 = (p + r) // 3; psi = Fr(-(-1)**s1 * factorial(r), factorial(s1)**3)
                        rhs = [p * psi * x for x in mul(jv, g(j - 1))]
                    else: rhs = [Fr(0)] * 3
                else:
                    f = sum(comb(r, b)**3 for b in range(r + 1)); h = sum(comb(r, b)**3 * H(b) for b in range(r + 1))
                    phi = 3 * (f * H(r) - h)
                    rhs = mul(gj, [f + p * j * phi, p * phi, Fr(0)])
                tot += 1; bad += not ok(sub_pv(g(j * p + r), p), rhs, p * p)
    return tot, bad
if __name__ == '__main__':
    T = B = 0
    for p in (7, 11, 13, 17, 19):
        t, b = run(p); T += t; B += b; print(p, t, b, flush=True)
    print('checks', T, 'failures', B)
