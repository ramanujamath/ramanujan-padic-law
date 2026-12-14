"""Archimedean form of G3.
EXACT FORM (2026-12-14): X_inf(z) := 2 c B z V / sqrt(1-4az+16cz^2) equals Im_k log W, no rational factor, for all 34
series of (10,3,9), L8, (17,6,72), with Im_k log alpha = (log|alpha| - log|alpha'|)/(2 sqrt m) for k = Q(sqrt m) real.
Imaginary k (6A, L5): X_inf is not sum c arg(alpha)/sqrt|m|, nor a small combination of logs, pi, L(2,chi) or Bloch-Wigner values.

Original description: the regularized higher-Green-type value at the CM point tau_z equals a rational multiple of
log|W|, with W the p-adic datum of Conjecture A.

g = 2 x h = 2 F theta_q x (weight 4, meromorphic, poles at the CM points where F = 0), E3 = theta^{-3} g, E2 = theta^{-2} g
(termwise q-series).  Phi = E3 - p0 is a weight -2 modular function with Fricke sign eps_N; p0 is fixed by the Fricke
relation N t^2 Phi(-1/(N t)) = eps_N Phi(t) near the fixed point i/sqrt(N) (it equals the Apery limit lim w_n/u_n).
V = Re[ E2(tau_z) + Phi(tau_z)/(2 pi y_z) ]   (= -(4 pi)^{-1} R_{-2} Phi).
Test: V * sqrt(|D_z D_pole|) / Im_k log W is rational, where Im_k log W = sum c_j (log|a_j| - log|a_j'|)/2 for real
quadratic k (terms from fit_quadsub_all.json) and = log W for rational W (fit_p3dilog.json).
Result (2026-12-14): (10,3,9) 13/13, L8 10/10, (17,6,72) 11/11 give V sqrt|D_z D_pole| / Im_k log W in Q or Q*sqrt2
(agreement to > 50 digits).  6A and L5 have imaginary k (not covered by this real-place test).  Needs cypari2."""
import os, sys, json, re
import cypari2
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import anomalous_catalogue as AC
pari = cypari2.Pari(); pari.allocatemem(4*10**9); pari.set_real_precision(80)
pari('gser(a,b,c,NT)={my(R=vector(NT+2),F0,F1,m,num,xq,Fq); R[1]=0; R[2]=1+O(v^2); for(n=1,NT, m=n+v-1; num=2*(2*(n+v)-1)*(a*m^2+a*m+b)*R[n+1] - 4*c*m*(4*m^2-1)*R[n]; R[n+2]=num/(n+v)^3); F0=sum(n=0,NT,polcoef(truncate(R[n+2]),0,v)*X^n)+O(X^(NT+1)); F1=sum(n=0,NT,polcoef(truncate(R[n+2]),1,v)*X^n)+O(X^(NT+1)); xq=serreverse(X*exp(F1/F0)); Fq=subst(F0,X,xq); [truncate(2*Fq*X*deriv(xq)), truncate(xq)];}')
pari('E3(tt)=my(qq=exp(2*Pi*I*tt)); sum(n=1,#Gv-1, Gv[n+1]*qq^n/n^3);')
pari('E2(tt)=my(qq=exp(2*Pi*I*tt)); sum(n=1,#Gv-1, Gv[n+1]*qq^n/n^2);')
# family: (a,b,c), level N, Fricke sign of g, pole discriminant
FAMS = {'6A (7,2,-8)': ((7, 2, -8), 6, -1, -8), '(10,3,9)': ((10, 3, 9), 6, -1, -3), 'L5 (11,3,-1)': ((11, 3, -1), 5, -1, -4),
        'L8 (12,4,32)': ((12, 4, 32), 8, -1, -32), '(17,6,72)': ((17, 6, 72), 12, -1, -96), 'L9 (9,3,27)': ((9, 3, 27), 36, 1, -144)}
# p0 = Apery limit lim w_n/u_n (checked = Fricke-determined value for 6A, (10,3,9), L5 to 80 digits). For L8 and (17,6,72)
# the Fricke fixed point lies on the circle of convergence (pole of x), so the Apery limit is used directly.
APERY = {'6A (7,2,-8)': 'zeta(2)/4', '(10,3,9)': 'lfun(-3,2)/2', 'L5 (11,3,-1)': 'zeta(2)/5', 'L8 (12,4,32)': 'lfun(-4,2)/2',
         '(17,6,72)': '5/8*lfun(-3,2)'}
RAT = {r['i']: r for r in json.load(open(os.path.join(ROOT, 'data/anomalous/fit_p3dilog.json')))}
QUAD = {r['i']: r for r in json.load(open(os.path.join(ROOT, 'data/anomalous/fit_quadsub_all.json')))}
def logW(i):
    if i in RAT:
        return '+'.join(f'({v})*log({k[1:]})' for k, v in RAT[i]['W'].items()), 'Q'
    r = QUAD[i]; tot = []; m = None
    for key, co in r['terms'].items():
        m = int(re.search(r'\[(-?\d+)\]', key).group(1)); expr = key.split('=', 1)[1]
        if m < 0: return None, f'Q(sqrt{m})'
        tot.append(f'({co})*(log(abs(subst({expr},x,sqrt({m}))))-log(abs(subst({expr},x,-sqrt({m})))))/2')
    return '+'.join(tot), f'Q(sqrt{m})'
def run(fam, NT=800):
    (a, b, c), N, eps, Dp = FAMS[fam]
    pari(f'[G,XT]=gser({a},{b},{c},{NT}); Gv=Vecrev(G);')
    if fam in APERY: pari(f'p0={APERY[fam]};')
    else: pari(f'p0=(()->my(tt=I/sqrt({N})+0.05, ww=-1/({N}*tt)); real(({N}*tt^2*E3(ww)-({eps})*E3(tt))/({N}*tt^2-({eps}))))();')
    out = []
    for i, (f, z, A, B, D) in enumerate(AC.SERIES):
        if f != fam: continue
        pari(f'zz={z.numerator}/{z.denominator}; qz=(()->my(q=1.*zz); for(it=1,300, q=q-(subst(XT,X,q)-zz)/subst(deriv(XT),X,q)); q)(); tz=log(qz+0.*I)/(2*Pi*I); if(imag(tz)<0,tz=conj(tz)); yz=imag(tz);')
        pari('Vz=real(E2(tz)+(E3(tz)-p0)/(2*Pi*yz)); fq=lindep([tz^2,tz,1],30); Dz=fq[2]^2-4*fq[1]*fq[3];')
        Dz = int(pari('Dz'))
        if i not in RAT and i not in QUAD: out.append((i, str(z), Dz, 'no W data')); continue
        L, k = logW(i)
        if not L: out.append((i, str(z), Dz, k, 'imaginary k: V =', float(pari('Vz')))); continue
        pari(f'RT=Vz*sqrt(abs({Dz}*{Dp}))/({L});')
        best = None
        for sc in ('1', 'sqrt(2)', 'sqrt(3)', 'sqrt(6)'):
            pari(f'RS=RT/{sc}; BA=bestappr(RS,10^6);')
            err = float(pari('abs(RS-BA)'))
            if err < 1e-50: best = (f"{pari('BA')}*{sc}", err); break
        out.append((i, str(z), Dz, k, best if best else ('no rational ratio', float(pari('RT')))))
    return float(pari('p0')), out
if __name__ == '__main__':
    for fam in (sys.argv[1:] or FAMS):
        p0, out = run(fam)
        print(fam, 'p0 =', p0, flush=True)
        for o in out: print('   ', o, flush=True)
