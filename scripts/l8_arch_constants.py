"""The real place for L8 (Proposition prop:L8arch): fix the two family constants (c, p0) of the L8 version of
Proposition prop:archprime from two series with rational W_z, check the other three rational series, and bound the unit
exponent y of the five series with real quadratic W_z (Theorem thm:L8mot) at high precision.

X_inf(z; p0) = k_z (U_z - p0/(2 pi y_z)),  k_z = 2cBz/sqrt(P(z)) (c = 32), U_z = Re(E2(tau_z) + E3(tau_z)/(2 pi y_z)),
E_j = sum g_n q^n / n^j, g = 2 F theta_q x (the L8 data of Lemma lem:famgeom).  The prediction of (Arch'), given (Mot_z):
  rational W_z:   log W_z                     = C * X_inf(z; p0)
  quadratic W_z:  b_inf(W_z) + y b_inf(u_m)   = C * X_inf(z; p0),  b_inf(a) = (log|a| - log|a'|)/(2 sqrt m),
with (C, C p0) the same for all series.  Usage: python3 scripts/l8_arch_constants.py [digits]
  -> data/anomalous/families/motz/l8_arch_constants.txt
"""
import os, sys, json
import cypari2
D = int(sys.argv[1]) if len(sys.argv) > 1 else 200
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9); pari.set_real_precision(D + 40)
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..')
NT = int(4.6 * D) + 400
pari(f'NT={NT}; P=prod(n=1,NT,(1-q^n+O(q^(NT+1)))^(4*(n%1==0)-10*(n%2==0)+2*(n%4==0)+4*(n%8==0)));')
pari('t=q*P; u=1-32*t^2; cub=1-12*t+32*t^2; xq=t*cub/u^2;')
pari('th(s)=q*deriv(s,q)')
pari('F=u*th(t)/(t*cub); g=2*F*th(xq); Gv=Vec(g); Xv=Vec(xq);')   # Gv[n] = g_n (n >= 1), x starts at q
pari('xs(Q)=sum(n=1,#Xv,Xv[n]*Q^n)')
pari('dxs(Q)=sum(n=1,#Xv,n*Xv[n]*Q^(n-1))')
pari('E(Q,j)=sum(n=1,#Gv,Gv[n]*Q^n/n^j)')
fits = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_cm.json')))
quad = {e['z']: e for e in json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_quadsub_all.json')))}
rows = []
for e in fits:
    if not e['fam'].startswith('L8'): continue
    z = e['z']; B = e['B']
    pari(f'zz={z}; Qz=zz*1.; for(it=1,60, Qz=Qz-(xs(Qz)-zz)/dxs(Qz)); tz=log(Qz+0.*I)/(2*Pi*I); if(imag(tz)<0,tz=conj(tz)); yz=imag(tz);')
    pari(f'Pz=1-48*zz+512*zz^2; kz=2*32*{B}*zz/sqrt(Pz); Uz=real(E(Qz,2)+E(Qz,3)/(2*Pi*yz));')
    st = e['status'].split('/')
    if st[0] == st[1]:
        W = '+'.join(f'({v})*log({k[1:]})' for k, v in e['coef'].items())
        rows.append(dict(z=z, kind='rational', logW=W, unit=None))
    else:
        q = quad[z]; tot = []; m = None
        for key, co in q['terms'].items():
            m = int(key.split('[')[1].split(']')[0]); ex = key.split('=', 1)[1]
            tot.append(f'({co})*(log(abs(subst({ex},x,sqrt({m}))))-log(abs(subst({ex},x,-sqrt({m})))))/(2*sqrt({m}))')
        K = pari(f'bnfinit(x^2-{m},1)'); um = pari.lift(pari(f'{K}.fu[1]'))
        rows.append(dict(z=z, kind='quadratic', logW='+'.join(tot), unit=f'(log(abs(subst({um},x,sqrt({m}))))-log(abs(subst({um},x,-sqrt({m})))))/(2*sqrt({m}))', m=m))
    pari(f'r_kz_{len(rows)}=kz; r_Uz_{len(rows)}=Uz; r_yz_{len(rows)}=yz; r_Q_{len(rows)}=abs(Qz);')
out = []
rat = [i for i, r in enumerate(rows) if r['kind'] == 'rational']
i1, i2 = rat[0] + 1, rat[1] + 1
# C*kz*Uz - (C p0)*kz/(2 pi yz) = logW : two unknowns C, Cp0
pari(f'M=[r_kz_{i1}*r_Uz_{i1}, -r_kz_{i1}/(2*Pi*r_yz_{i1}); r_kz_{i2}*r_Uz_{i2}, -r_kz_{i2}/(2*Pi*r_yz_{i2})]; rhs=[{rows[i1-1]["logW"]};{rows[i2-1]["logW"]}]; S=matsolve(M,rhs); C=S[1,1]; p0=S[2,1]/S[1,1];')
out.append(f'digits {D}, terms {NT}; constants from {rows[i1-1]["z"]} and {rows[i2-1]["z"]}')
out.append(f'  C - 1 = {pari("C-1")}')
out.append(f'  p0 - L(chi_-4,2)/2 = {pari("p0-lfun(-4,2)/2")}   (p0 = {pari("p0")})')
for i, r in enumerate(rows, 1):
    X = f'(C*r_kz_{i}*(r_Uz_{i}-p0/(2*Pi*r_yz_{i})))'
    if r['kind'] == 'rational':
        out.append(f'  {r["z"]:>12} rational:  C X_inf - log W_z = {pari(f"{X}-({r[chr(108)+chr(111)+chr(103)+chr(87)]})")}   |q_z| = {pari(f"r_Q_{i}*1.0")}')
    else:
        out.append(f'  {r["z"]:>12} quadratic (m={r["m"]}): y = (C X_inf - b_inf(W_z))/b_inf(u_m) = {pari(f"({X}-({r[chr(108)+chr(111)+chr(103)+chr(87)]}))/({r[chr(117)+chr(110)+chr(105)+chr(116)]})")}   |q_z| = {pari(f"r_Q_{i}*1.0")}')
txt = '\n'.join(out); print(txt)
d = os.path.join(ROOT, 'data', 'anomalous', 'families', 'motz'); os.makedirs(d, exist_ok=True)
open(os.path.join(d, 'l8_arch_constants.txt'), 'w').write(txt + '\n')
