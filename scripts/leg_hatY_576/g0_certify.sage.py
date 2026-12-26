# Creative-telescoping certificate for the endpoint identity of deformation A:
#   g0(h) := sum_{0<=j<M<=h} F(h,M,j) = -2*4^h * sum_{t<h} 4^{-t}/(2t+1),
#   F(h,M,j) = T(M,j) (-h)_M/(1/2)_M (1/2-h)_{M-1}/(M-1)! j!/(-2h)_j.
# Substituting M = j+1+i (i>=0) makes every summation range natural except i=0,
# whose boundary term is hypergeometric.  Requires SageMath + ore_algebra.
# With Sage >= 10.10, ore_algebra needs a one-line patch: in ore_algebra.py, associated_commutative_algebra,
# catch NotImplementedError as well as ImportError around MPolynomialRing_libsingular (falls back to PolynomialRing).
import os, sys, time
sys.path.insert(0, os.environ.get('ORE_ALGEBRA_SRC', os.environ.get('CS_WORKDIR', '.') + '/.cache/ore_algebra/src'))
from sage.all import *
from ore_algebra import OreAlgebra

HMAX = int(os.environ.get('HMAX', 40))
def poch(a, n): return prod([a + t for t in range(n)], QQ(1))
def F(hh, MM, jj):
    if jj < 0 or MM < 1 or jj > 2*MM-1 or MM > hh: return QQ(0)   # (-h)_M = 0 for M > h
    T = QQ(4)**MM * factorial(MM-1)**2 / (factorial(jj)*factorial(2*MM-1-jj)) * binomial(2*jj, jj) * QQ(-1)**jj / QQ(2)**jj
    return T * poch(QQ(-hh), MM)/poch(QQ(1)/2, MM) * poch(QQ(1)/2-hh, MM-1)/factorial(MM-1) * factorial(jj)/poch(QQ(-2*hh), jj)
def H(hh, jj, ii): return F(hh, jj+1+ii, jj) if (ii >= 0 and hh >= 0) else QQ(0)
def Gt(hh, jj): return sum(H(hh, jj, ii) for ii in range(0, hh+3))
def g0(hh): return sum(Gt(hh, jj) for jj in range(0, hh+3))
def closed(hh): return -2*QQ(4)**hh*sum(QQ(4)**(-t)/(2*t+1) for t in range(hh))
assert all(g0(hh) == closed(hh) for hh in range(1, 16))

P3 = PolynomialRing(ZZ, 'h,j,i'); h, j, i = P3.gens(); K3 = P3.fraction_field()
Mv = j + 1 + i
rj = lambda h_, M_, j_: -(2*j_+1)*(2*M_-1-j_)/((j_+1)*(j_-2*h_))
rM = lambda h_, M_, j_: 4*M_*(2*M_-2*h_-1)*(M_-h_)/((2*M_+1-j_)*(2*M_-j_)*(2*M_+1))
rh = lambda h_, M_, j_: (j_-2*h_-2)*(j_-2*h_-1)/(2*(2*h_+3-2*M_)*(h_+1-M_))
rho = {'h': K3(rh(h, Mv, j)), 'j': K3(rM(h, Mv, j)*rj(h, Mv+1, j)), 'i': K3(rM(h, Mv, j))}
def sh(f, a=0, b=0, c=0): return K3(f).subs({h: h+a, j: j+b, i: i+c})
def ratio(e):     # H(h+e0, j+e1, i+e2) / H(h, j, i) as a rational function
    r = K3(1)
    for a in range(e[0]): r *= sh(rho['h'], a, 0, 0)
    for b in range(e[1]): r *= sh(rho['j'], e[0], b, 0)
    for c in range(e[2]): r *= sh(rho['i'], e[0], e[1], c)
    return r
for (hh, jj, ii) in [(12,3,2),(15,4,5),(20,6,3)]:
    for e in [(1,0,0),(0,1,0),(0,0,1),(1,2,1)]:
        assert H(hh+e[0], jj+e[1], ii+e[2]) == ratio(e).subs({h: hh, j: jj, i: ii})*H(hh, jj, ii)
A3 = OreAlgebra(P3, 'Sh', 'Sj', 'Si'); Sh3, Sj3, Si3 = A3.gens()
ann3 = [rho[v].denominator()*S - rho[v].numerator() for v, S in zip('hji', (Sh3, Sj3, Si3))]

def ev(f, pt):
    f = K3(f) if not hasattr(f, 'subs') else f
    d = f.denominator().subs(pt)
    return None if d == 0 else QQ(f.numerator().subs(pt))/QQ(d)

# ---- step 1: telescope in i;  P Gt(h,j) = -(Q H)(h,j,0)  =: w(h,j) * H(h,j,0)
t0 = time.time(); T1, C1 = A3.ideal(ann3).ct(Si3 - 1)
print('step 1 (i): %.1fs, %d telescopers' % (time.time()-t0, len(T1)), flush=True)
P2 = PolynomialRing(ZZ, 'h,j'); K2 = P2.fraction_field()
A2 = OreAlgebra(P2, 'Sh', 'Sj'); Sh2, Sj2 = A2.gens()
def toK2(f): return K2(K3(f).subs({i: 0}))
ops2, ws = [], []
for P, Q in zip(T1, C1):
    Pd = {tuple(e): K2(c) for e, c in P.dict().items()}
    Qd = {tuple(e): K3(c) for e, c in Q.dict().items()}
    w = toK2(-sum(c*ratio(e) for e, c in Qd.items()))
    # numerical check of P Gt = w H(h,j,0) on a grid
    bad = 0
    for hh in range(1, 18):
        for jj in range(0, hh+2):
            lhs = sum(c.subs({K2.gen(0): hh, K2.gen(1): jj})*Gt(hh+e[0], jj+e[1]) for e, c in Pd.items()
                      if c.denominator().subs({P2.gen(0): hh, P2.gen(1): jj}) != 0)
            if any(c.denominator().subs({P2.gen(0): hh, P2.gen(1): jj}) == 0 for c in Pd.values()): continue
            if w.denominator().subs({P2.gen(0): hh, P2.gen(1): jj}) == 0: continue
            rhs = w.subs({K2.gen(0): hh, K2.gen(1): jj})*H(hh, jj, 0)
            bad += (lhs != rhs)
    print('  telescoper', Pd.keys(), ' inhomogeneous check failures:', bad, flush=True)
    sig_h = w.subs({K2.gen(0): K2.gen(0)+1})/w * toK2(rho['h'])
    sig_j = w.subs({K2.gen(1): K2.gen(1)+1})/w * toK2(rho['j'])
    Bh = sig_h.denominator()*Sh2 - sig_h.numerator()
    Bj = sig_j.denominator()*Sj2 - sig_j.numerator()
    Pop = sum(c*Sh2**e[0]*Sj2**e[1] for e, c in Pd.items())
    Pop = Pop.parent()(Pop)
    den = lcm([c.denominator() for c in Pd.values()])
    Pop = sum((c*den).numerator()*Sh2**e[0]*Sj2**e[1] for e, c in Pd.items()) if all((c*den).denominator() == 1 for c in Pd.values()) else Pop
    ops2 += [Bh*Pop, Bj*Pop]

# ---- step 2: telescope in j over the annihilating ideal of Gt
t0 = time.time(); J = A2.ideal(ops2)
print('ideal of Gt built; dimension check:', flush=True)
T2, C2 = J.ct(Sj2 - 1, early_termination=True)
print('step 2 (j): %.1fs' % (time.time()-t0), flush=True)
Pout, Cout = T2[0], C2[0]
print('outer telescoper:', Pout, flush=True)
print('certificate parent:', Cout.parent(), flush=True)

# ---- step 3: boundary terms.  Pout Gt = (Sj-1)(Cout Gt) on the support; sum j>=0:
#      Pout g0(h) = lim_{j->oo} (Cout Gt)(h,j) - (Cout Gt)(h,0).
Cd = {tuple(e): K2(c) for e, c in Cout.dict().items()}
def apply_C(hh, jj):
    tot = QQ(0)
    for e, c in Cd.items():
        d = c.denominator().subs({P2.gen(0): hh, P2.gen(1): jj})
        if d == 0: return None
        tot += QQ(c.numerator().subs({P2.gen(0): hh, P2.gen(1): jj}))/QQ(d)*Gt(hh+e[0], jj+e[1])
    return tot
Pd_out = Pout.list()     # coefficients in h for Sh^0..Sh^r
r = len(Pd_out)-1
Rh = Pd_out[0].parent()
def apply_P(f, hh): return sum(QQ(Pd_out[k](hh))*f(hh+k) for k in range(r+1))
print('order of Pout:', r, flush=True)
viol, sing = [], []
for hh in range(1, HMAX+1):
    b0 = apply_C(hh, 0); btop = apply_C(hh, hh+3)
    if b0 is None or btop is None: sing.append(hh); continue
    if apply_P(g0, hh) != btop - b0: viol.append(hh)
    if b0 != 0 or btop != 0: print('  nonzero boundary at h =', hh, b0, btop)
print('Pout g0 = boundary: violations', viol, ' singular h', sing, flush=True)
# ---- step 4: Pout annihilates the closed form, and initial values agree
Rc = PolynomialRing(QQ, 'x'); x = Rc.gen()
Ac = OreAlgebra(Rc, 'Sx'); Sx = Ac.gen()
Lc = (2*x+3)*Sx**2 - (10*x+13)*Sx + 4*(2*x+1)
assert all(sum(QQ(Lc.list()[k](hh))*closed(hh+k) for k in range(3)) == 0 for hh in range(1, 30))
Pc = Ac([Rc(c(x)) if hasattr(c, '__call__') else Rc(c) for c in Pd_out])
q, rem = Pc.quo_rem(Lc)
print('Pout = Q*Lc + rem, rem =', rem, flush=True)
lead = Pd_out[-1]
print('leading coefficient of Pout:', lead.factor() if hasattr(lead, 'factor') else lead, flush=True)
print('g0 = closed for 1<=h<=%d:' % HMAX, all(g0(hh) == closed(hh) for hh in range(1, HMAX+1)), flush=True)

# ---- step 5: the lower boundary b0(h) = (Cout Gt)(h,0) is the constant -8.
# b0(h) = sum_i s(h,i),  s(h,i) = H(h,0,i) * sum_e c_e(h,0) ratio(e)|_{j=0}; prove (Sh-1) b0 = 0 by Zeilberger.
Rs = K3(sum(K3(c.numerator().subs({P2.gen(0): h, P2.gen(1): j}))/K3(c.denominator().subs({P2.gen(0): h, P2.gen(1): j}))*ratio((e[0], e[1], 0))
            for e, c in Cd.items()))
Rs = Rs.subs({j: 0})
P2b = PolynomialRing(ZZ, 'h,i'); hb, ib = P2b.gens(); K2b = P2b.fraction_field()
tohi = lambda f: K2b(K3(f).subs({j: 0}).subs({h: hb, i: ib}))
Rs2 = tohi(Rs)
sh_h = Rs2.subs({hb: hb+1})/Rs2 * tohi(rho['h'])
sh_i = Rs2.subs({ib: ib+1})/Rs2 * tohi(rho['i'])
Ab = OreAlgebra(P2b, 'Sh', 'Si'); Shb, Sib = Ab.gens()
Ib = Ab.ideal([sh_h.denominator()*Shb - sh_h.numerator(), sh_i.denominator()*Sib - sh_i.numerator()])
Tb, Cb = Ib.ct(Sib - 1)
print('b0 telescoper(s):', Tb, flush=True)
b0 = lambda hh: sum(Rs2.subs({hb: hh, ib: ii})*H(hh, 0, ii) for ii in range(0, hh) if H(hh, 0, ii) != 0)
# telescoper 1:  s = (Si-1)(c s), so b0(h) = -(c s)(h,0) = -c(h,0) Rs2(h,0) F(h,1,0),  F(h,1,0) = -8h
cb = K2b(list(Cb[0].dict().values())[0]) if len(Cb[0].dict()) == 1 else None
print('Cb is a pure rational function:', cb is not None, flush=True)
if cb is not None:
    val = -(cb*Rs2).subs({ib: 0})*(-8*hb)
    print('b0(h) from the certificate = ', val, flush=True)
    assert all(F(hh, 1, 0) == -8*hh for hh in range(1, 20))
print('b0(h) for h=1..12:', [b0(hh) for hh in range(1, 13)], flush=True)
print('Cb certificate:', [str(c)[:300] for c in Cb], flush=True)

# ---- denominators of all certificates (for the pole analysis)
print('step-1 certificate denominators:', [K3(c).denominator().factor() for Q in C1 for c in Q.dict().values()], flush=True)
print('step-2 certificate denominators:', [c.denominator().factor() for c in Cd.values()], flush=True)
print('b0 summand multiplier denominator:', Rs2.denominator().factor(), flush=True)

# ---- step 5b: redo step 5 with the base term H(h+E,0,i), E = largest h-shift in Cout, so that every
# term of b0 is a rational multiple of a base term that is nonzero wherever it is (no 0*infinity).
E = max(e[0] for e in Cd)
def ratio_signed(e):     # H(h+e0, j+e1, i) / H(h, j, i), e0 may be negative
    r = K3(1)
    if e[0] >= 0:
        for a in range(e[0]): r *= sh(rho['h'], a, 0, 0)
    else:
        for a in range(1, -e[0]+1): r /= sh(rho['h'], -a, 0, 0)
    for b in range(e[1]): r *= sh(rho['j'], e[0], b, 0)
    return r
mult = K3(0)
for e, c in Cd.items():
    cc = K3(c.numerator().subs({P2.gen(0): h-E, P2.gen(1): j}))/K3(c.denominator().subs({P2.gen(0): h-E, P2.gen(1): j}))
    mult += cc*ratio_signed((e[0]-E, e[1]))
mult2 = tohi(mult)        # b0(h-E) = sum_{i=0}^{h-1} mult2(h,i) H(h,0,i)
def b0_shift(hh): return sum(mult2.subs({hb: hh, ib: ii})*H(hh, 0, ii) for ii in range(hh))
print('E =', E, '  b0(h-E) for h=E+1..E+15:', [b0_shift(hh) for hh in range(E+1, E+16)], flush=True)
sh_h = mult2.subs({hb: hb+1})/mult2*tohi(rho['h']); sh_i = mult2.subs({ib: ib+1})/mult2*tohi(rho['i'])
Ib = Ab.ideal([sh_h.denominator()*Shb - sh_h.numerator(), sh_i.denominator()*Sib - sh_i.numerator()])
Tb, Cb = Ib.ct(Sib - 1)
print('telescoper:', Tb, flush=True)
if Tb[0] == Ab.one():
    cb = K2b(list(Cb[0].dict().values())[0])
    # sum_{i=0}^{h-1} s = (c s)(h,h) - (c s)(h,0); check that the top term vanishes and give the bottom term
    print('certificate denominator:', cb.denominator().factor(), flush=True)
    val = -(cb*mult2).subs({ib: 0})*(-8*hb)   # H(h,0,0) = F(h,1,0) = -8h
    print('b0(h-E) = -(c s)(h,0) + top =', val, flush=True)
    tops = [(cb*mult2).subs({hb: hh, ib: hh})*0 for hh in range(E+1, E+5)]
