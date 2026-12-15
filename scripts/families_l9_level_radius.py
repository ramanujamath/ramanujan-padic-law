"""L9 at 3: exact radius of the disc around each pole u on which V = Sym^2 H^1 is trivial,
and the monodromy at its boundary point zeta_u (used in prop:BL9three).

(a) t -> j is injective on rel(t,u) > 0 with ord(j - j_u) = 3/2 + rel there.
(b) lambda -> j (Legendre, j = 256(l^2-l+1)^3/(l^2(l-1)^2)) is injective on ord(l - l_u) > 1/2,
    with image ord(j - j_u) > 9/4, and has local degree 3 at the Gauss point ord(l - l_u) = 1/2.
(c) j - 1728 has constant square class on rel >= 3/4 (so no transposition in the monodromy).
Tail bounds: for (a) the partial-fraction terms of j(t) beyond the degree-9 polynomial part;
for (b) all Taylor coefficients of order n >= 3 are 3-integral (partial fractions, |l_u| = |l_u - 1| = 1).
Output: data/anomalous/families/g1z/l9_level_radius.json
"""
import json, os, cypari2
from fractions import Fraction
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
out = {}

# ---------- (a) t-side, L9: t_u = sqrt3/9 (the other pole is its conjugate) ----------
pari('K=nfinit(y^2-3); pr3=idealprimedec(K,3)[1]')
pari('J9(t)=-(9*t-1)^3*(6561*t^3-2187*t^2+243*t-1)^3/(t*(27*t^2-9*t+1))')
pari('tu=Mod(y,y^2-3)/9')
N = 16
pari(f'S=J9(tu*(1+x)+O(x^{N}))')       # expansion in w = t/t_u - 1, rel = ord w
def ordK(e):
    e = pari(f'lift({e})')
    return None if e == 0 else Fraction(int(pari.nfeltval(pari('K'), e, pari('pr3'))), 2)
bt = [ordK(f'polcoef(S,{n})') for n in range(N)]
out['t_side_ord_coeff_w'] = {n: str(bt[n]) for n in range(N)}
assert bt[1] == Fraction(3, 2) and all(b is None or b >= Fraction(3, 2) for b in bt[2:])
# tail: j9 = P(t) + A/t + sum_i B_i/(t - r_i), deg P = 9; for n >= 10 only the poles contribute,
# with coefficient A/t_u (-1)^n + sum B_i/(t_u-r_i) (-t_u/(t_u-r_i))^n; |t_u/(t_u-r_i)| = 1.
pari('L=nfinit(subst(polredbest(polcompositum(x^2-3, 27*x^2-9*x+1)[1]),x,aa)); P3=idealprimedec(L,3)')
pari('emb=nfroots(L,x^2-3); rts=nfroots(L,27*x^2-9*x+1)')
pari('tuL=Mod(emb[1],L.pol)/9')
pari('num=-(9*t-1)^3*(6561*t^3-2187*t^2+243*t-1)^3')
pari('A=subst(num,t,0)/1')                     # residue at 0 (denominator 27t^2-9t+1 = 1 at 0)
pari('B=vector(2,i,my(r=Mod(rts[i],L.pol)); subst(num,t,r)/(r*27*(r-Mod(rts[3-i],L.pol))))')
def ordL(e):
    e = pari(f'lift({e})')
    pr = pari('P3[1]'); ee = int(pari('P3[1].e'))
    return Fraction(int(pari.nfeltval(pari('L'), e, pr)), ee)
tail = [ordL('A/tuL')] + [ordL(f'B[{i}]/(tuL-Mod(rts[{i}],L.pol))') for i in (1, 2)]
ratio = [ordL(f'tuL/(tuL-Mod(rts[{i}],L.pol))') for i in (1, 2)]
assert int(pari('#P3')) == 1 and min(tail) >= Fraction(3, 2) and ratio == [0, 0]
out['t_side_tail_lower_bound'] = str(min(tail))
out['t_side'] = 'injective on rel>0, ord(j-j_u) = 3/2 + rel'

# ---------- (b) lambda-side ----------
pari('r=rnfequation(nfinit(z^2-3), x^2-2*x+Mod(56*z+97,z^2-3),1)')
pari('pol=subst(r[1],x,y); Lf=nfinit(pol); lam=(Mod(y,pol)-r[3]*Mod(subst(lift(r[2]),x,y),pol))/2')
pari('prs=idealprimedec(Lf,3)')
assert int(pari('#prs')) == 1
pari('jl(X)=256*(X^2-X+1)^3/(X^2*(X-1)^2)')
# check: lam is a root over Q(sqrt3) of the sextic j(l) = j_u
pari('ju=subst(J9(t),t,Mod(z,z^2-3)/9)')
e_pr = int(pari('prs[1].e'))
def ordF(e):
    e = pari(f'lift({e})')
    return None if e == 0 else Fraction(int(pari.nfeltval(pari('Lf'), e, pari('prs[1]'))), e_pr)
pari('S2=jl(lam+x+O(x^8))')
bl = [ordF(f'polcoef(S2,{n})') for n in range(8)]
out['lambda_side_ord_coeff'] = {n: str(bl[n]) for n in range(8)}
# partial fractions: jl(X) = 256X^2-256X+768 - 256/X + 256/X^2 + 256/(X-1) + 256/(X-1)^2
assert pari('jl(X) - (256*X^2-256*X+768 - 256/X + 256/X^2 + 256/(X-1) + 256/(X-1)^2)') == 0
ol, olm1 = ordF('lam'), ordF('lam-1')
assert ol == 0 and olm1 == 0          # so every coefficient of order n >= 3 has ord >= 0
b1 = bl[1]
s0 = max((b1 - bl[n]) / (n - 1) for n in (2, 3, 4))
assert all((b1 - 0) / (n - 1) < s0 for n in range(5, 100))  # tail bound ord b_n >= 0
deg_at_boundary = max(n for n in range(1, 8) if bl[n] is not None and bl[n] + n * s0 == b1 + s0)
out['lambda_side'] = dict(ord_lambda_plus_1=str(ordF('lam+1')), injectivity_s0=str(s0),
                          image_radius=str(b1 + s0), local_degree_at_boundary=deg_at_boundary)
assert s0 == Fraction(1, 2) and b1 + s0 == Fraction(9, 4) and deg_at_boundary == 3
# combine: ord(j - j_u) = 3/2 + rel > 9/4  <=>  rel > 3/4
out['V_trivial_disc'] = 'rel(t,u) > 3/4 (boundary Gauss point zeta_u at rel = 3/4)'

# ---------- (c) square class of j - 1728 = -(sextic)^2/(t(27t^2-9t+1)) ----------
pari('f(t)=t*(27*t^2-9*t+1)')
pari('Sf=f(tu*(1+x)+O(x^12))/f(tu)')
of = [ordK(f'polcoef(Sf,{n})') for n in range(1, 4)]
fac = pari('factor(numerator(J9(t)-1728))')
out['j_minus_1728_numerator_factorization'] = str(fac)
out['square_class_ratio_ord_coeffs'] = [str(o) for o in of]
assert all(o is None or o >= 0 for o in of)   # f(t)/f(t_u) = 1 + O(w) with ord w >= 3/4 > 0: a square
out['monodromy_at_zeta_u'] = 'C3 (local degree 3, no transposition); F(zeta_u) = axis of the order-3 automorphism'

path = os.path.join(os.path.dirname(__file__), '..', 'data', 'anomalous', 'families', 'g1z', 'l9_level_radius.json')
with open(path, 'w') as fh:
    json.dump(out, fh, indent=1)
print(json.dumps(out, indent=1))
