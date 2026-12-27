# Creative-telescoping certificate for the endpoint of deformation D (Leg32 at 1/576):
#   gD(h) := sum_{0<=j<M<=h} T(M,j) Pi_M (-2h)_{M-1}/(M-1)! (2M-1-j)!/(-2h)_{2M-1-j}
#          = (3/2) 16^h/((4h+1) C(4h,2h)) * sum_{s<h} (8s+5) (9/16)^s C(4s+1,2s)/(s+1).
# Same two-step scheme as g0_certify.sage.py (M = j+1+i; telescope in i, then in j); the shift ratios of the
# summand are computed symbolically.  Requires SageMath + ore_algebra (see g0_certify.sage.py for the Sage 10.10 patch).
import os, sys, time
sys.path.insert(0, os.environ.get('ORE_ALGEBRA_SRC', os.environ.get('CS_WORKDIR', '.') + '/.cache/ore_algebra/src'))
from sage.all import *
from ore_algebra import OreAlgebra
HMAX = int(os.environ.get('HMAX', 30))
def poch(a, n): return prod([a+t for t in range(n)], QQ(1))
def F(hh, MM, jj):
    if jj < 0 or MM < 1 or jj > 2*MM-1 or MM > hh: return QQ(0)
    T = QQ(4)**MM*factorial(MM-1)**2/(factorial(jj)*factorial(2*MM-1-jj))*binomial(2*jj, jj)*(QQ(-1)/2)**jj
    n = 2*MM-1-jj
    return T*poch(QQ(-hh), MM)/poch(QQ(1)/2, MM)*poch(QQ(-2*hh), MM-1)/factorial(MM-1)*factorial(n)/poch(QQ(-2*hh), n)
def H(hh, jj, ii): return F(hh, jj+1+ii, jj) if (ii >= 0 and hh >= 0) else QQ(0)
def Gt(hh, jj): return sum(H(hh, jj, ii) for ii in range(0, hh+3))
def gD(hh): return sum(Gt(hh, jj) for jj in range(0, hh+3))
def closed(hh): return QQ(3)/2*QQ(16)**hh/((4*hh+1)*binomial(4*hh, 2*hh))*sum((8*s+5)*(QQ(9)/16)**s*binomial(4*s+1, 2*s)/(s+1) for s in range(hh))
assert all(gD(hh) == closed(hh) for hh in range(1, 14))
P3 = PolynomialRing(ZZ, 'h,j,i'); h, j, i = P3.gens(); K3 = P3.fraction_field()
# symbolic shift ratios of H(h,j,i) = F(h, j+1+i, j): product of the ratios of each factor
def pr(a, L, d):      # (a)_{L+d}/(a)_L, d in {-1,0,1,2}; a, L in K3
    return {0: K3(1), 1: K3(a+L), 2: K3((a+L)*(a+L+1)), -1: 1/K3(a+L-1)}[d]
def fact_r(L, d): return pr(1, L, d)          # (L+d)!/L!
def ratio_step(dh, dj, di):
    M = j+1+i; dM = dj+di; n = 2*M-1-j; dn = 2*dM-dj
    r = K3(4)**dM*fact_r(M-1, dM)**2/(fact_r(j, dj)*fact_r(n, dn))
    r *= (pr(QQ(1)/2, j, dj)*K3(4)**dj/fact_r(j, dj))*(QQ(-1)/2)**dj       # binom(2j,j) = 4^j (1/2)_j / j!
    # Pi_M = (-h)_M/(1/2)_M ; (1/2-h)_{M-1}/(M-1)! ; n!/(-2h)_n   (h-shift handled separately below)
    r *= pr(-h, M, dM)/pr(QQ(1)/2, M, dM)*pr(-2*h, M-1, dM)/fact_r(M-1, dM)*fact_r(n, dn)/pr(-2*h, n, dn)
    return r
rho_j = ratio_step(0, 1, 0); rho_i = ratio_step(0, 0, 1)
M_ = j+1+i; n_ = 2*M_-1-j
rho_h = (K3(-h-1+M_-1+1)/K3(-h-1+1-1+1)) if False else None
# h -> h+1:  (-h-1)_M/(-h)_M = (-h-1)/(-h-1+M);  (-1/2-h)_{M-1}/(1/2-h)_{M-1} = (-1/2-h)/(-1/2-h+M-1);  (-2h)_n/(-2h-2)_n
rho_h = K3(-h-1)/K3(-h-1+M_)*K3((-2*h-2)*(-2*h-1))/K3((-2*h+M_-3)*(-2*h+M_-2))*K3((-2*h+n_-2)*(-2*h+n_-1))/K3((-2*h-2)*(-2*h-1))
for (hh, jj, ii) in [(12, 3, 2), (15, 4, 5), (20, 6, 3), (9, 0, 4)]:
    s = {h: hh, j: jj, i: ii}
    assert H(hh, jj+1, ii) == rho_j.subs(s)*H(hh, jj, ii), 'rho_j'
    assert H(hh, jj, ii+1) == rho_i.subs(s)*H(hh, jj, ii), 'rho_i'
    assert H(hh+1, jj, ii) == rho_h.subs(s)*H(hh, jj, ii), 'rho_h'
rho = {'h': rho_h, 'j': rho_j, 'i': rho_i}
def sh(f, a=0, b=0, c=0): return K3(f).subs({h: h+a, j: j+b, i: i+c})
def ratio(e):
    r = K3(1)
    for a in range(e[0]): r *= sh(rho['h'], a, 0, 0)
    for b in range(e[1]): r *= sh(rho['j'], e[0], b, 0)
    for c in range(e[2]): r *= sh(rho['i'], e[0], e[1], c)
    return r
A3 = OreAlgebra(P3, 'Sh', 'Sj', 'Si'); Sh3, Sj3, Si3 = A3.gens()
ann3 = [rho[v].denominator()*S-rho[v].numerator() for v, S in zip('hji', (Sh3, Sj3, Si3))]
t0 = time.time(); T1, C1 = A3.ideal(ann3).ct(Si3-1); print('step 1 (i): %.1fs, %d telescopers' % (time.time()-t0, len(T1)), flush=True)
P2 = PolynomialRing(ZZ, 'h,j'); K2 = P2.fraction_field(); A2 = OreAlgebra(P2, 'Sh', 'Sj'); Sh2, Sj2 = A2.gens()
def toK2(f): return K2(K3(f).subs({i: 0}))
ops2 = []
for P, Q in zip(T1, C1):
    Pd = {tuple(e): K2(c) for e, c in P.dict().items()}; Qd = {tuple(e): K3(c) for e, c in Q.dict().items()}
    w = toK2(-sum(c*ratio(e) for e, c in Qd.items()))
    sig_h = w.subs({K2.gen(0): K2.gen(0)+1})/w*toK2(rho['h']); sig_j = w.subs({K2.gen(1): K2.gen(1)+1})/w*toK2(rho['j'])
    Pop = sum(c*Sh2**e[0]*Sj2**e[1] for e, c in Pd.items())
    ops2 += [(sig_h.denominator()*Sh2-sig_h.numerator())*Pop, (sig_j.denominator()*Sj2-sig_j.numerator())*Pop]
t0 = time.time(); T2, C2 = A2.ideal(ops2).ct(Sj2-1, early_termination=True); print('step 2 (j): %.1fs' % (time.time()-t0), flush=True)
Pout, Cout = T2[0], C2[0]; print('outer telescoper:', Pout, flush=True)
Cd = {tuple(e): K2(c) for e, c in Cout.dict().items()}
def apply_C(hh, jj):
    tot = QQ(0)
    for e, c in Cd.items():
        d = c.denominator().subs({P2.gen(0): hh, P2.gen(1): jj})
        if d == 0: return None
        tot += QQ(c.numerator().subs({P2.gen(0): hh, P2.gen(1): jj}))/QQ(d)*Gt(hh+e[0], jj+e[1])
    return tot
co = Pout.list(); r = len(co)-1
apply_P = lambda f, hh: sum(QQ(co[k](hh))*f(hh+k) for k in range(r+1))
viol = []; b0s = set()
for hh in range(1, HMAX+1):
    b0 = apply_C(hh, 0); bt = apply_C(hh, hh+3)
    if b0 is None or bt is None: viol.append(('singular', hh)); continue
    b0s.add(b0)
    if apply_P(gD, hh) != bt-b0: viol.append(hh)
    if apply_P(closed, hh) != bt-b0: viol.append(('closed', hh))
print('order', r, '; leading coefficient', co[-1].factor(), '; lower boundary values', b0s, '; violations', viol, flush=True)
print('gD = closed for h <= %d:' % HMAX, all(gD(hh) == closed(hh) for hh in range(1, HMAX+1)))
