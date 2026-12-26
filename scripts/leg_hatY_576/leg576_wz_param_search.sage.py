# Search for one-parameter deformations F_a(M,j) = F(M,j) * prod_i ((alpha_i + c_i a)_{L_i}/(alpha_i)_{L_i})^{e_i}
# of the WZ summand F(M,j) = 2M C(2M,M)4^{-M} C(2M-1,j)C(2j,j)(-1/2)^j whose telescoper in j (D = Sj - 1)
# has order 1 in S_M.  Then X_M(a) = sum_{j<M} F_a(M,j) is a hypergeometric term times a partial sum.
import os, sys, itertools, time
sys.path.insert(0, os.environ.get('ORE_ALGEBRA_SRC', os.environ.get('CS_WORKDIR', '.') + '/.cache/ore_algebra/src'))
from sage.all import *
from ore_algebra import OreAlgebra
R = PolynomialRing(QQ, 'a,M,j'); a, M, j = R.gens(); K = R.fraction_field()
A = OreAlgebra(PolynomialRing(ZZ, 'a,M,j'), 'SM', 'Sj'); SM, Sj = A.gens()
rj0 = K(2*M-1-j)/K(j+1)*K(2*(2*j+1))/K(j+1)*(QQ(-1)/2)
rM0 = K(M+1)/K(M)*K((2*M+1)*(2*M+2))/K((M+1)**2)/4*K((2*M+1)*(2*M))/K((2*M+1-j)*(2*M-j))
def poch_ratio(base, L, dL):     # (base)_{L+dL}/(base)_L for integer dL in {-1,0,1,2}
    if dL == 0: return K(1)
    if dL == 1: return K(base+L)
    if dL == 2: return K((base+L)*(base+L+1))
    if dL == -1: return 1/K(base+L-1)
    raise ValueError
LS = [((1, 0), 0), ((0, 1), 0), ((2, -1), -1), ((1, -1), -1), ((2, 0), 0), ((1, 0), -1)]
FACT = [(LL, al, c, e) for LL in LS for al in (QQ(1)/2, QQ(1)) for c in (1, -1, 2, -2) for e in (1, -1)]
if os.environ.get('JONLY'): FACT = [f for f in FACT if f[0][0][1] != 0]
def ratios(factors):
    rj, rM = rj0, rM0
    for ((u, v), w), al, c, e in factors:
        L = u*M+v*j+w
        for which, (dM, dj) in (('M', (1, 0)), ('j', (0, 1))):
            dL = u*dM+v*dj
            r = poch_ratio(al+c*a, L, dL)/poch_ratio(al, L, dL)
            r = r**e
            if which == 'M': rM = rM*r
            else: rj = rj*r
    return rj, rM
def tele(factors):
    rj, rM = ratios(factors)
    I = A.ideal([rj.denominator()*Sj-rj.numerator(), rM.denominator()*SM-rM.numerator()])
    T, C = I.ct(Sj-1, early_termination=True)
    return T[0], C[0]
def name(fs): return ' * '.join('(%s%+da)_{%s}^%d' % (al, c, '%dM%+dj%+d' % (LL[0][0], LL[0][1], LL[1]), e) for LL, al, c, e in [(f[0], f[1], f[2], f[3]) for f in fs])
if __name__ == '__main__':
    nmax = int(os.environ.get('NFAC', 1))
    hits = []; t0 = time.time(); cnt = 0
    for n in range(int(os.environ.get('NMIN', 1)), nmax+1):
        for fs in itertools.combinations(FACT, n):
            if len(set(f[0] for f in fs)) < n: continue
            cnt += 1
            try:
                P, Cc = tele(list(fs))
            except Exception as ex:
                continue
            od = P.order() if hasattr(P, 'order') else max((k if isinstance(k, int) else k[0]) for k in P.dict())
            if od == 1:
                hits.append((name(fs), str(P)[:200])); print('HIT', name(fs), '|', str(P)[:200], flush=True)
    print('tested', cnt, 'in %.0fs; hits %d' % (time.time()-t0, len(hits)))
