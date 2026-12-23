"""The real place for (17,6,72) (sec/families.tex, prop:f72arch, obs:f72ynum): high-precision X_inf(z; p0) for the
eleven series, the two family constants (C, p0) from two rational series, and the unit exponent y of the five series
with real quadratic W_z, assuming (Mot) for the family (the pole-cycle vanishing of lem:f17672heeg).

Coordinates: tau with q = e^{2 pi i tau}, x = q + O(q^2) (the mirror map); t(tau) = q P(-q), where
-q' P(q') = -eta(2t')eta(6t')^5/(eta(t')^5 eta(3t')) in tau' = tau + 1/2 (Lemma lem:famgeom).
x = t(1-17t+72t^2)/(1-72t^2)^2, g = 2 N(t)(theta t)^2/((1-72t^2)^2 t(1-17t+72t^2)), N = (1-6t)(1-12t)(1-16t+72t^2),
E_j = sum g_n q^n/n^j, V(tau; p0) = Re(E2 + (E3 - p0)/(2 pi y)), X_inf(z; p0) = k_z V(tau_z; p0), k_z = 144 B z/sqrt(P(z)),
P(z) = 1 - 68 z + 1152 z^2.  Prediction under (Mot) and (Arch'):
  rational W_z:  log W_z = C X_inf(z; p0);   quadratic W_z:  b_inf(W_z) + y b_inf(u_m) = C X_inf(z; p0).
Also: D_tau (discriminant of tau_z), m, and rho_z with sqrt(m) X_inf = -rho_z sqrt(|24 D_tau|) G^eps(tau'_z, u_+),
using V = -(1/(6 sqrt2)) G^eps (thm:f72green), so rho_z = 144 B z sqrt(m)/(6 sqrt2 sqrt(P(z)) sqrt(24|D_tau|)).
Usage: python3 scripts/f17672_y0/arch_constants.py [digits]  -> data/anomalous/families/f17672_y0/arch_constants.txt
"""
import os, sys, json, re
import cypari2
D = int(sys.argv[1]) if len(sys.argv) > 1 else 160
pari = cypari2.Pari(); pari.allocatemem(4*10**9); pari.set_real_precision(D+40)
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', '..')
NT = int(1.6*D)+120
for line in [
    f'NT={NT};',
    'Pp=prod(n=1,NT,(1-q^n+O(q^(NT+1)))^(-5)*(1-q^(2*n)+O(q^(NT+1)))*(1-q^(3*n)+O(q^(NT+1)))^(-1)*(1-q^(6*n)+O(q^(NT+1)))^5);',
    't=q*subst(Pp,q,-q); u=1-72*t^2; cub=1-17*t+72*t^2; Nt=(1-6*t)*(1-12*t)*(1-16*t+72*t^2); xq=t*cub/u^2;',
    'th(s)=q*deriv(s,q);',
    'g=2*Nt*th(t)^2/(u^2*t*cub); Gv=Vec(g); Xv=Vec(xq);',
    'xs(Q)=sum(n=1,#Xv,Xv[n]*Q^n);', 'dxs(Q)=sum(n=1,#Xv,n*Xv[n]*Q^(n-1));',
    'E(Q,j)=sum(n=1,#Gv,Gv[n]*Q^n/n^j);',
    'Fq=u*th(t)/(t*cub);', 'l10(x)=if(abs(x)==0,-9999.,log(abs(x))/log(10));',
]:
    pari(line)
out = []
def nn(expr, d=12):
    return str(pari(f'Strprintf("%.{d}g", real({expr}))'))
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
# sanity: F = sum u_n x^n (u_n = sum_k C(n,k)^2 C(2k,k) C(2n-2k,n-k)? -> compare with the recurrence of (17,6,72))
pari('Fx=subst(Fq,q,serreverse(xq));')
pari('rec=vector(12); rec[1]=1; rec[2]=6; for(n=2,11, rec[n+1]=((17*(n-1)^2+17*(n-1)+6)*(2*n-1)*rec[n]-72*(n-1)*(4*(n-1)^2-1)*rec[n-1]*2/2)/n^3);')
say('check F(x) coefficients:', pari('vector(8,n,polcoef(Fx,n-1))'))
say('g coefficients g_1..g_8 (tau):', pari('vector(8,n,Gv[n])'), '; x =', pari('vector(6,n,Xv[n])'))
fits = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_cm.json')))
RAT = {r['i']: r for r in json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p3dilog.json')))}
QUAD = {e['z']: e for e in json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_quadsub_all.json')))}
rows = []
for e in fits:
    if e['fam'] != '(17,6,72)': continue
    z = e['z']; B = e['B']; k = len(rows)+1
    pari(f'zz={z}; Qz=zz*1.; for(it=1,80, Qz=Qz-(xs(Qz)-zz)/dxs(Qz)); tz=log(Qz+0.*I)/(2*Pi*I); if(imag(tz)<0,tz=conj(tz)); yz=imag(tz);')
    pari(f'Pz=1-68*zz+1152*zz^2; kz=144*{B}*zz/sqrt(Pz); Uz=real(E(Qz,2)+E(Qz,3)/(2*Pi*yz));')
    pari('fq=lindep([tz^2,tz,1],40); if(fq[1]<0,fq=-fq); Dt=fq[2]^2-4*fq[1]*fq[3]; fp=lindep([(tz+1/2)^2,tz+1/2,1],40); if(fp[1]<0,fp=-fp); Dp=fp[2]^2-4*fp[1]*fp[3];')
    pari(f'r_kz_{k}=kz; r_Uz_{k}=Uz; r_yz_{k}=yz; r_Q_{k}=abs(Qz); r_tz_{k}=tz; r_Pz_{k}=Pz; r_Dt_{k}=Dt; r_fq_{k}=fq; r_Dp_{k}=Dp; r_fp_{k}=fp;')
    if e['i'] in RAT:
        W = '+'.join(f'({v})*log({kk[1:]})' for kk, v in RAT[e['i']]['W'].items())
        rows.append(dict(z=z, B=B, kind='rational', logW=W, m=1))
    else:
        q = QUAD[z]; tot = []; m = None
        for key, co in q['terms'].items():
            m = int(re.search(r'\[(-?\d+)\]', key).group(1)); ex = key.split('=', 1)[1]
            tot.append(f'({co})*(log(abs(subst({ex},x,sqrt({m}))))-log(abs(subst({ex},x,-sqrt({m})))))/(2*sqrt({m}))')
        K = pari(f'bnfinit(x^2-{m},1)'); um = pari.lift(pari(f'{K}.fu[1]'))
        rows.append(dict(z=z, B=B, kind='quadratic', logW='+'.join(tot), m=m, um=str(um),
                         unit=f'(log(abs(subst({um},x,sqrt({m}))))-log(abs(subst({um},x,-sqrt({m})))))/(2*sqrt({m}))'))
say(f'digits {D}, q-terms {NT}')
for k, r in enumerate(rows, 1):
    m = r['m']
    rho2 = pari(f'12*{r["B"]}^2*({r["z"]})^2*{m}/((1-68*({r["z"]})+1152*({r["z"]})^2)*abs(r_Dp_{k}))')
    r['rho2'] = str(rho2); r['Dt'] = int(pari(f'r_Dt_{k}')); r['Dp'] = int(pari(f'r_Dp_{k}')); r['form_tau_prime'] = str(pari(f'r_fp_{k}'))
    say(f'  {r["z"]:>11} {r["kind"]:9} m={m:3d} |q_z|={nn(f"r_Q_{k}",6)} tau_z={nn(f"r_tz_{k}",4)}+{nn(f"imag(r_tz_{k})",12)}i form={pari(f"r_fq_{k}")}'
        f' D_tau={r["Dt"]}; tau\'_z = tau_z+1/2: form {pari(f"r_fp_{k}")}, D\'={r["Dp"]}; rho_z^2 = 12B^2z^2m/(P(z)|D\'|) = {rho2}')
# (i) C = 1, p0 = 5/8 L(chi_-3,2)
pari('p0A=5/8*lfun(-3,2);')
say('With C = 1 and p0 = 5/8 L(chi_-3,2) (= p0* of thm:f72green):')
for k, r in enumerate(rows, 1):
    X = f'(r_kz_{k}*(r_Uz_{k}-p0A/(2*Pi*r_yz_{k})))'
    if r['kind'] == 'rational':
        r['devA'] = pari(f'{X}-({r["logW"]})')
        say(f'  {r["z"]:>11} rational : X_inf - log W_z = {nn("l10(" + X + "-(" + r["logW"] + "))",4)} (log10 of |diff|)')
    else:
        r['yA'] = pari(f'({X}-({r["logW"]}))/({r["unit"]})')
        say(f'  {r["z"]:>11} quadratic: y = (X_inf - b_inf(W_z))/b_inf(u_m) = {nn("(" + X + "-(" + r["logW"] + "))/(" + r["unit"] + ")*1.",6)}, '
            f'u_m = {r["um"]} at sqrt{r["m"]}, X_inf = {nn(X,30)}')
# (ii) C and p0 fitted from 1/81 and -1/64
rat = [k for k, r in enumerate(rows, 1) if r['kind'] == 'rational']
i1 = [k for k in rat if rows[k-1]['z'] == '1/81'][0]; i2 = [k for k in rat if rows[k-1]['z'] == '-1/64'][0]
pari(f'M=[r_kz_{i1}*r_Uz_{i1}, -r_kz_{i1}/(2*Pi*r_yz_{i1}); r_kz_{i2}*r_Uz_{i2}, -r_kz_{i2}/(2*Pi*r_yz_{i2})];'
     f' rhs=[{rows[i1-1]["logW"]};{rows[i2-1]["logW"]}]; S=matsolve(M,rhs); C=S[1,1]; p0=S[2,1]/S[1,1];')
say(f'Fit of (C, p0) from 1/81 and -1/64:  log10|C-1| = {nn("l10(C-1)",4)},'
    f'  log10|p0 - 5/8 L(chi_-3,2)| = {nn("l10(p0-p0A)",4)}')
for k, r in enumerate(rows, 1):
    X = f'(C*r_kz_{k}*(r_Uz_{k}-p0/(2*Pi*r_yz_{k})))'
    if r['kind'] == 'rational':
        say(f'  {r["z"]:>11} rational : log10|C X_inf - log W_z| = {nn("l10(" + X + "-(" + r["logW"] + "))",4)}')
    else:
        say(f'  {r["z"]:>11} quadratic: log10|y| = {nn("l10((" + X + "-(" + r["logW"] + "))/(" + r["unit"] + "))",4)}')
i0 = [k for k in rat if rows[k-1]['z'] == '-1/64'][0]
pari(f'p0B=2*Pi*r_yz_{i0}*(r_Uz_{i0}-({rows[i0-1]["logW"]})/r_kz_{i0});')
say(f'With C = 1 and p0 fixed by -1/64 alone:  log10|p0 - 5/8 L(chi_-3,2)| = {nn("l10(p0B-p0A)",4)}')
for k, r in enumerate(rows, 1):
    X = f'(r_kz_{k}*(r_Uz_{k}-p0B/(2*Pi*r_yz_{k})))'
    if r['kind'] == 'rational':
        say(f'  {r["z"]:>11} rational : log10|X_inf - log W_z| = {nn("l10(" + X + "-(" + r["logW"] + "))",4)}')
    else:
        say(f'  {r["z"]:>11} quadratic: log10|y| = {nn("l10((" + X + "-(" + r["logW"] + "))/(" + r["unit"] + "))",4)}')
tr = max(float(pari(f'l10(Gv[#Gv]*r_Q_{k}^#Gv)')) for k in range(1, len(rows)+1))
say(f'Truncation: the largest last q-term |g_NT q_z^NT| over the eleven series is 10^{tr:.1f}; the tail is geometric with ratio below 0.25.')
open(os.path.join(ROOT, 'data', 'anomalous', 'families', 'f17672_y0', 'arch_constants.txt'), 'w').write('\n'.join(out)+'\n')
json.dump([{kk: v for kk, v in r.items() if kk in ('z', 'B', 'kind', 'm', 'um', 'Dt', 'Dp', 'form_tau_prime', 'rho2')} for r in rows],
          open(os.path.join(ROOT, 'data', 'anomalous', 'families', 'f17672_y0', 'series.json'), 'w'), indent=1)
