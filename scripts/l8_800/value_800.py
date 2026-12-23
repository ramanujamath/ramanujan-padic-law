#!/usr/bin/env python3
"""L8 at z = 1/800 (prop:L8m800, obs:L8m800): the value G^eps(tau_z, u_-) = -2 sqrt2 V(tau_z) from the closed form of
Theorem thm:L8green (V = Re(E2 + (E3 - p0)/(2 pi y)), p0 = L(chi_-4,2)/2 as in Proposition prop:L8arch), compared with
  (i)  -log|W_z/W_z'|, W_z^3 = (s+1)/((s+2)(s-1)), s = sqrt6 (the fit of W_z, data/anomalous/fit_quadsub_all.json),
  (ii) (1/3)(log(5+2s) - 2 log((s+1)/(s-1))),
and the paired rational series z0 = -1/768 (W = 3/2): G^eps(tau_z0, u_-) = (1/2) log(3/2).
tau_{1/800} and tau_{-1/768} have the same imaginary part, so the difference of the two checks does not depend on p0.
Usage: python3 value_800.py [digits=300] -> data/anomalous/families/motz/l8_800_value.txt"""
import cypari2, sys, os
D = int(sys.argv[1]) if len(sys.argv) > 1 else 300
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9); pari.set_real_precision(D + 30)
NT = int(4.6 * D) + 300
pari(f'NT={NT}; P=prod(n=1,NT,(1-q^n+O(q^(NT+1)))^(4*(n%1==0)-10*(n%2==0)+2*(n%4==0)+4*(n%8==0)));')
pari('t=q*P; u=1-32*t^2; cub=1-12*t+32*t^2; xq=t*cub/u^2;')
pari('th(s)=q*deriv(s,q)')
pari('F=u*th(t)/(t*cub); g=2*F*th(xq); Gv=Vec(g); Xv=Vec(xq);')
pari('xs(Q)=sum(n=1,#Xv,Xv[n]*Q^n)')
pari('dxs(Q)=sum(n=1,#Xv,n*Xv[n]*Q^(n-1))')
pari('E(Q,j)=sum(n=1,#Gv,Gv[n]*Q^n/n^j)')
pari('p0=lfun(-4,2)/2;')
pari('V(tau)=my(Q=exp(2*Pi*I*tau),y=imag(tau)); real(E(Q,2)+(E(Q,3)-p0)/(2*Pi*y))')
pari('Geps(tau)=-2*sqrt(2)*V(tau)')
pari('tauof(zz)=my(Qz=zz*1.,tz); for(it=1,80,Qz=Qz-(xs(Qz)-zz)/dxs(Qz)); tz=log(Qz+0.*I)/(2*Pi*I); if(imag(tz)<0,tz=conj(tz)); tz')
pari('Wf(s)=((s+1)/((s+2)*(s-1)))')
out = [f'digits {D}, terms {NT}']
for z in ['1/800', '-1/768']:
    pari(f'tz=tauof({z})')
    out.append(f'{z}: tau_z - (algebraic) form {pari("algdep(tz,2)")}, |tau - expected| = '
               + str(pari('abs(tz-(' + ('3*sqrt(-2)/4' if z == '1/800' else '1/2+3*sqrt(-2)/4') + '))')))
pari('G1=Geps(tauof(1/800)); G0=Geps(tauof(-1/768));')
out.append('G^eps(tau_{1/800},u_-) = ' + str(pari('G1')))
out.append('  + log|W/W\'|                                   = ' + str(pari('G1+log(abs(Wf(sqrt(6))/Wf(-sqrt(6))))/3')))
out.append('  - (log(5+2s) - 2 log((s+1)/(s-1)))/3           = ' + str(pari('G1-(log(5+2*sqrt(6))-2*log((sqrt(6)+1)/(sqrt(6)-1)))/3')))
out.append('G^eps(tau_{-1/768},u_-) - log(3/2)/2              = ' + str(pari('G0-log(3/2)/2')))
out.append('difference of the two checks (p0-independent)      = ' + str(pari('(G1-(log(5+2*sqrt(6))-2*log((sqrt(6)+1)/(sqrt(6)-1)))/3)-(G0-log(3/2)/2)')))
txt = '\n'.join(out); print(txt)
d = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'anomalous', 'families', 'motz')
open(os.path.join(d, 'l8_800_value.txt'), 'w').write(txt + '\n')
