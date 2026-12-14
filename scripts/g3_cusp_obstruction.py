"""G3 cusp obstruction test (Gross-Kohnen-Zagier).  For every C-family series, find the CM point tau_z with x(tau_z) = z
(mirror map, 120 terms), its discriminant D_z, and for each weight-4 newform f at the levels LEVELS[family] (the level of the C-family curve and its divisors
with weight-4 cusp forms), the root number and central value of L(f x chi_D, s) at s = 2 (D = fundamental disc of tau_z).
If the cusp-form part of the higher Green function vanishes, GKZ predicts L(f x chi_D, 2) = 0.  Needs cypari2."""
import os, sys
import cypari2
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anomalous_catalogue as AC
pari = cypari2.Pari(); pari.allocatemem(2*10**9); pari.set_real_precision(40)
pari('mirror(a,b,c,NT)={my(R=vector(NT+2),F0,F1,m,num); R[1]=0; R[2]=1+O(v^2); for(n=1,NT, m=n+v-1; num=2*(2*(n+v)-1)*(a*m^2+a*m+b)*R[n+1] - 4*c*m*(4*m^2-1)*R[n]; R[n+2]=num/(n+v)^3); F0=sum(n=0,NT,polcoef(truncate(R[n+2]),0,v)*X^n)+O(X^(NT+1)); F1=sum(n=0,NT,polcoef(truncate(R[n+2]),1,v)*X^n)+O(X^(NT+1)); serreverse(X*exp(F1/F0));}')
FAMS = {'6A (7,2,-8)': (7, 2, -8), '(10,3,9)': (10, 3, 9), 'L5 (11,3,-1)': (11, 3, -1), 'L8 (12,4,32)': (12, 4, 32),
        '(17,6,72)': (17, 6, 72), 'L9 (9,3,27)': (9, 3, 27), 'Leg (32,12,256)': (32, 12, 256), 'Leg (54,21,729)': (54, 21, 729)}
def cm_points(NT=120):
    xq = {}
    for i, (nm, (a, b, c)) in enumerate(FAMS.items()):
        pari(f'XQ{i}=truncate(mirror({a},{b},{c},{NT}));'); xq[nm] = f'XQ{i}'
    out = []
    for i, (fam, z, A, B, D) in enumerate(AC.SERIES):
        if fam not in xq: continue
        v = xq[fam]; zz = f'({z.numerator}/{z.denominator})'
        q0 = pari(f'my(q=1.*{zz}); for(it=1,200, q=q-(subst({v},X,q)-{zz})/subst(deriv({v}),X,q)); q')
        tau = pari(f'log({q0}+0.*I)/(2*Pi*I)')
        a_, b_, c_ = [int(t) for t in pari(f'lindep([({tau})^2,{tau},1],25)')]
        if a_ < 0: a_, b_, c_ = -a_, -b_, -c_
        Dz = b_*b_ - 4*a_*c_
        out.append(dict(i=i, fam=fam, z=str(z), D=D, A=a_, B=b_, C=c_, Dz=Dz, Df=int(pari(f'quaddisc({Dz})')), absq=abs(complex(q0))))
    return out
_cache = {}
LEVELS = {'6A (7,2,-8)': [6], '(10,3,9)': [6], 'L5 (11,3,-1)': [5], 'L8 (12,4,32)': [8], '(17,6,72)': [6, 12],
          'L9 (9,3,27)': [9, 36], 'Leg (32,12,256)': [], 'Leg (54,21,729)': [6, 12]}
def twist(N, j, D):
    """root number and |L(f_j x chi_D, 2)| for the j-th rational newform of level N (None if none)."""
    key = (N, j, D)
    if key in _cache: return _cache[key]
    pari(f'NA={min(60000, 20*N*D*D)};')
    pari(f'mfN=mfinit([{N},4],0); BN=mfeigenbasis(mfN);')
    if j > int(pari('#BN')) or int(pari(f'poldegree(mfparams(BN[{j}])[4])')) > 1: _cache[key] = None; return None
    pari(f'an=mfcoefs(BN[{j}],NA); tw=vector(NA,n,an[n+1]*kronecker({D},n)); L=lfuncreate([tw,0,[0,1],4,1,0]);')
    cond = int(round(float(pari(f'lfunconductor(L,{max(4*N*D*D, 10**4)},1)'))))
    r = pari(f'L=lfuncreate([tw,0,[0,1],4,{cond},0]); [lfunrootres(L)[3], abs(lfun(L,2))]')
    _cache[key] = (cond, int(round(float(pari(f'real({r[0]})')))), float(r[1])); return _cache[key]
if __name__ == '__main__':
    pts = cm_points()
    for P in pts:
        levels = [d for d in LEVELS[P['fam']] if int(pari(f'mfdim([{d},4],0)')) > 0]
        res = []
        for N in levels:
            for j in range(1, int(pari(f'#mfeigenbasis(mfinit([{N},4],0))')) + 1):
                t = twist(N, j, P['Df'])
                if t: res.append((f'{N}.{j}', t[1], 'L=0' if t[2] < 1e-20 else f'L={t[2]:.3g}'))
        print(P['i'], P['fam'], P['z'], 'tau-form', (P['A'], P['B'], P['C']), 'Dz', P['Dz'], 'D_fund', P['Df'], res, flush=True)
