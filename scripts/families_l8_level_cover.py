"""L8 at 2: monodromy of V = Sym^2 H^1 near the poles, from the Hesse cover X(3) -> X(1),
j = 27 mu^3 (mu^3+8)^3/(mu^3-1)^3 (Galois with group PSL_2(F_3) = A_4 over C_2; Aut of the supersingular curve
mod +-1 acts on V through A_4, and the geometric monodromy at a point is the decomposition group of the cover there).

(a) t -> j8 is injective on rel(t,u) > 1/2, ord(j - j_u) = 7/2 + rel there, local degree 2 at rel = 1/2.
(b) mu -> j is injective on ord(mu - mu_1) > 1/2 with image ord(j - j_u) > 4, and the closed disc of radius 1/2
    around mu_1 contains exactly 4 of the 12 roots of j(mu) = j_u: decomposition group V_4 at ord(j - j_u) = 4.
(c) The residue extension at the Gauss point zeta = {rel = 1/2} of the t-line (Artin-Schreier of degree 2) is one of
    the three quadratic subextensions of the V_4-extension: Q = b2^3 m1^4 / (b1^6 m4) == 1 mod the maximal ideal.
    Hence D_zeta = C_2 and V^{D_zeta} is a line.
So V is constant on Delta = {rel > 1/2}, which contains both poles (mutual rel 1) and all points of Z_z.
Output: data/anomalous/families/g1z/l8_level_cover.json
"""
import json, os, cypari2
from fractions import Fraction
pari = cypari2.Pari(); pari.allocatemem(6 * 10**9)
out = {}
pari('jm(M)=27*M^3*(M^3+8)^3/(M^3-1)^3')
pari('J8(t)=(4096*t^4-2048*t^3-640*t^2+224*t+1)^3/(t*(4*t-1)*(8*t-1)^8)')
pari('B=nfinit(y^2-2); ju=lift(J8(Mod(y,y^2-2)/8))')
pari('P=27*x^3*(x^3+8)^3-ju*(x^3-1)^3')
pari('fa=nffactor(B,P)[,1]; f4=fa[1]; f4=f4/pollead(f4)')
out['factor_degrees_over_Q(sqrt2)'] = [int(d) for d in pari('apply(f->poldegree(f),fa~)')]
pari('rr=rnfequation(B,liftall(f4),1); pr=polredbest(rr[1],1)')
pari('Fpol=subst(pr[1],x,b); F=nfinit(Fpol); xo=subst(lift(pr[2]),x,b)')
pari('s2=Mod(subst(lift(rr[2]),x,xo),Fpol); mu=Mod(xo,Fpol)-rr[3]*s2')
assert pari('subst(subst(liftall(f4),y,s2),x,mu)') == 0 and pari('s2^2') == 2
pari('prs=idealprimedec(F,2)'); assert int(pari('#prs')) == 1
pari('pp=prs[1]; ee=pp.e')
def o(c):
    c = pari(f'lift({c})')
    return None if c == 0 else Fraction(int(pari.nfeltval(pari('F'), c, pari('pp'))), int(pari('ee')))
N = 40
pari(f'Sm=jm(mu+x+O(x^{N})); St=subst(J8(t),t,s2/8+x+O(x^{N})); Pd=subst(subst(P,y,s2),x,mu+x)/x')
m = [o(f'polcoef(Sm,{n})') for n in range(N)]
bt = [o(f'polcoef(St,{n})') for n in range(N)]
dist = [o(f'polcoef(Pd,{n})') for n in range(12)]
out['ord_mu1'] = str(o('mu')); out['ord_mu1^3-1'] = str(o('mu^3-1'))
out['mu_side_taylor_ords'] = [str(v) for v in m[:16]]
out['t_side_taylor_ords_in_t_minus_tu'] = [str(v) for v in bt[:12]]
out['distance_polynomial_coeff_ords'] = [str(v) for v in dist]
# Newton polygon of the distance polynomial: 3 roots at ord 1/2, 8 roots at ord 1/4
def newton(pts):
    pts = [(i, v) for i, v in enumerate(pts) if v is not None]; hull = [pts[0]]
    i = 0
    while hull[-1][0] < pts[-1][0]:
        x0, y0 = hull[-1]
        best = min(((y - y0) / (x - x0), -x, x, y) for x, y in pts if x > x0)
        hull.append((best[2], best[3]))
    return [(-(y1 - y0) / (x1 - x0), x1 - x0) for (x0, y0), (x1, y1) in zip(hull, hull[1:])]
np_ = newton(dist); out['distances_from_mu1'] = [[str(s), n] for s, n in np_]
assert np_ == [(Fraction(1, 2), 3), (Fraction(1, 4), 8)]
# tails: jm = cubic polynomial + principal parts at the cube roots of unity (|mu1 - zeta| = 1), coefficients of order
# n >= 4 have ord >= min of the principal-part coefficients; checked here up to N, and the bound below is uniform.
ordtu = Fraction(-5, 2)
b = [None if v is None else v + n * (ordtu) for n, v in enumerate(bt)]   # ords in w = t/t_u - 1
s_t = max((b[1] - b[n]) / (n - 1) for n in range(2, N) if b[n] is not None)
s_m = max((m[1] - m[n]) / (n - 1) for n in range(2, N) if m[n] is not None)
out['t_injective_rel_gt'] = str(s_t); out['mu_injective_ord_gt'] = str(s_m)
out['t_image_radius'] = str(b[1] + s_t); out['mu_image_radius'] = str(m[1] + s_m)
assert s_t == Fraction(1, 2) and s_m == Fraction(1, 2) and b[1] + s_t == 4 and m[1] + s_m == 4
out['t_local_degree_at_rel_1/2'] = max(n for n in range(1, N) if b[n] is not None and b[n] + n * s_t == 4)
assert out['t_local_degree_at_rel_1/2'] == 2
# tails, uniform in n: t-side, J8 = quadratic polynomial + simple poles at 0, 1/4 (residues -1, 1) + order-8 pole at 1/8.
# In w = t/t_u - 1 the n-th coefficient (n >= 3) of the simple poles has ord = ord(res) - ord(t_u - pole) = 5/2
# (|t_u/(t_u - pole)| = 1), and of the order-8 pole ord >= min_k(ord C_k + 3k) + n/2 >= 12.  So ord b_n >= 5/2 for n >= 3,
# whence (b_1 - b_n)/(n-1) <= 1/2 for n >= 3 and b_n + n/2 > 4 for n >= 4.
pari('h8=subst((4096*t^4-2048*t^3-640*t^2+224*t+1)^3/(t*(4*t-1)*8^8),t,1/8+e)+O(e^8)')
C = [pari(f'polcoef(h8,{8 - k},e)') for k in range(1, 9)]
assert min(int(pari.valuation(c, 2)) + 3 * k for k, c in zip(range(1, 9), C) if c != 0) >= 12
assert pari('polcoef(subst(J8(t)*t,t,0)+O(t),0)') == -1
assert all(b[n] is None or b[n] >= Fraction(5, 2) for n in range(3, N))
# mu-side: jm = cubic polynomial + principal parts of order 3 at the cube roots of unity, coefficients 729, 729, 243
# (2-adic units) up to roots of unity, and |mu_1 - zeta| = 1; so ord m_n >= 0 for n >= 4 and
# (m_1 - m_n)/(n-1) <= (7/2)/(n-1) <= 1/2 for n >= 8; smaller n are in the list above.
assert all(m[n] is None or m[n] >= 0 for n in range(4, N))
pari('Qv=polcoef(St,2)^3*polcoef(Sm,1)^4/(polcoef(St,1)^6*polcoef(Sm,4))')
out['ord_Q'] = str(o('Qv')); out['ord_Q_minus_1'] = str(o('Qv-1'))
assert o('Qv') == 0 and o('Qv-1') > 0
out['conclusion'] = ('V constant on rel > 1/2 (contains both poles and all points of Z_z); decomposition group V_4 at '
                     'ord(j-j_u)=4, C_2 at the Gauss point rel = 1/2 of the t-line; V^{C_2} = axis of an element of order 4 '
                     'of Aut(E~) (a square root of -1 in B_{2,inf})')
path = os.path.join(os.path.dirname(__file__), '..', 'data', 'anomalous', 'families', 'g1z', 'l8_level_cover.json')
json.dump(out, open(path, 'w'), indent=1); print(json.dumps(out, indent=1))
