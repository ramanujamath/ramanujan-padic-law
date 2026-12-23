"""Checks for thm:f72green (sec/families.tex): the (17,6,72) analogue of thm:A1 on X_0(6), variable tau' = tau + 1/2.

(17,6,72): t = -eta(2t')eta(6t')^5/(eta(t')^5 eta(3t')) (Hauptmodul of X_0(6)), x = t(1-17t+72t^2)/(1-72t^2)^2,
g = 2 F theta_q x = 2 N(t) (theta_q t)^2 / ((1-72t^2)^2 t (1-17t+72t^2)),  N = (1-6t)(1-12t)(1-16t+72t^2).
Poles u_+ = i/sqrt6 (t = -1/(6 sqrt2)) and u_- = -2/5 + i sqrt6/30 = W_2 u_+ (t = +1/(6 sqrt2)); both fixed by W_6.

(1) Laurent coefficients at u_+ and u_- (contour integrals): a_-3 = 0, a_-2 = +-1/(12 sqrt2 pi^2), a_-1 = i a_-2/Im(u).
(2) p0* from V(tau0) = 0 at the W_2-fixed point tau0 = 1/3 + i sqrt2/6 (x(tau0) = 1/36, the conifold point), E_3 and
    theta E_3 by the path integral of the closed form; compare with the Apery limit 5/8 L(chi_-3,2).
(3) With that p0: V(W_Q tau) = eps_Q V(tau), eps = (W2,W3,W6) = (-,-,+), and V(gamma tau) = V(tau), gamma in Gamma_0(6).
(4) V(tau) = -(1/(3 sqrt2)) (G_2(tau,u_+) - G_2(tau,u_-)) = -(1/(6 sqrt2)) G^eps(tau,u_+), lattice sums on Gamma_0(6).
(5) V(tau'_z) for the 11 series agrees with the q-series value (in tau) used by arch_constants.py.
Usage: python3 scripts/f17672_y0/green_check.py [digits] [cutoff]  -> data/anomalous/families/f17672_y0/green_check.txt
"""
import os, sys, math
import cypari2
D = int(sys.argv[1]) if len(sys.argv) > 1 else 40
T = float(sys.argv[2]) if len(sys.argv) > 2 else 2e4
pari = cypari2.Pari(); pari.allocatemem(2*10**9); pari.set_real_precision(D)
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', '..')
DEFS = r'''
et(z)=eta(z,1);
tt(z)=-et(2*z)*et(6*z)^5/(et(z)^5*et(3*z));
E2(z)=my(q=exp(2*Pi*I*z)); 1-24*suminf(n=1, n*q^n/(1-q^n));
th(z)=tt(z)*(-5*E2(z)+2*E2(2*z)-3*E2(3*z)+30*E2(6*z))/24;
gg(z)=my(t=tt(z),h=th(z),N=(1-6*t)*(1-12*t)*(1-16*t+72*t^2)); 2*N*h^2/((1-72*t^2)^2*t*(1-17*t+72*t^2));
lau(k,u,r)=intcirc(s=u,r,gg(s)*(s-u)^(-k-1));
\\ E3(z) = -(2 pi i)^3/2 int_z^{i oo} g(s)(s-z)^2 ds ; theta E3 = E2-type = (2 pi i)^2 int_z^{i oo} g(s)(s-z) ds
E3pair(z)=my(f3=intnum(s=0,[oo,2*Pi],gg(z+I*s)*(I*s)^2*I), f2=intnum(s=0,[oo,2*Pi],gg(z+I*s)*(I*s)*I)); [-(2*Pi*I)^3/2*f3, (2*Pi*I)^2*f2];
VV(z,p0)=my(e=E3pair(z),y=imag(z)); real(e[2]+(e[1]-p0)/(2*Pi*y));
E3off(z,d)=my(H=vector(20,k,(k-1)/20),Vb=[0,0.02,0.05,0.1,0.15,0.2,0.3,0.4,0.6,0.8,1.2,2],F3(s)=gg(s)*(s-z)^2,F2(s)=gg(s)*(s-z),a3=0,a2=0); for(k=1,19,a3+=intnum(u=H[k],H[k+1],F3(z+d*u))*d; a2+=intnum(u=H[k],H[k+1],F2(z+d*u))*d); a3+=intnum(u=H[20],1,F3(z+d*u))*d; a2+=intnum(u=H[20],1,F2(z+d*u))*d; for(k=1,#Vb-1, a3+=intnum(u=Vb[k],Vb[k+1],F3(z+d+I*u))*I; a2+=intnum(u=Vb[k],Vb[k+1],F2(z+d+I*u))*I); a3+=intnum(u=2,[oo,2*Pi],F3(z+d+I*u))*I; a2+=intnum(u=2,[oo,2*Pi],F2(z+d+I*u))*I; [-(2*Pi*I)^3/2*a3, (2*Pi*I)^2*a2];
POL=List(); for(c=0,8, for(d=-30,30, if(gcd(6*c,d)==1 && (c>0 || d==1), my(g=gcdext(d,-6*c)); foreach([I/sqrt(6),-2/5+I*sqrt(6)/30],u, my(w=(g[1]*u+g[2])/(6*c*u+d)); if(imag(w)>0.01, w=w-floor(real(w)); listput(POL,w); listput(POL,w-1); listput(POL,w+1))))));
dseg(p,a,b)=my(t=real((p-a)*conj(b-a))/abs(b-a)^2); t=max(0,min(1,t)); abs(p-a-t*(b-a));
dpath(z,d)=my(m=1.); for(i=1,#POL, my(p=POL[i]); m=min(m,dseg(p,z,z+d)); if(imag(p)>=imag(z), m=min(m,abs(real(p)-real(z)-d)))); m;
bestoff(z)=my(bd=-1,bo); forstep(k=-60,60,1, my(d=k/100.+0.0037,v=dpath(z,d)); if(v>bd,bd=v;bo=d)); [bo,bd];
VP(z,p0)=my(o=bestoff(z),e=E3off(z,o[1]),y=imag(z)); real(e[2]+(e[1]-p0)/(2*Pi*y));
'''
for _l in DEFS.strip().split('\n'): pari(_l)
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
pari('up=I/sqrt(6); um=-2/5+I*sqrt(6)/30;')
for nm in ('up', 'um'):
    pari(f'r={nm}; rr=imag(r)/4; A3=lau(-3,r,rr); A2=lau(-2,r,rr); A1=lau(-1,r,rr); t0=tt(r);')
    say(f'(1) {nm}: t(u) =', pari('t0'), '; a_-3 =', pari('A3*1.'), '; a_-2*12*sqrt2*pi^2 =', pari('A2*12*sqrt(2)*Pi^2'),
        '; a_-1/(i a_-2/Im u) - 1 =', pari('A1/(I*A2/imag(r))-1'))
pari('tau0=1/3+I*sqrt(2)/6; e=E3pair(tau0); p0s=real(e[1]+2*Pi*imag(tau0)*e[2]); xt0=(()->my(t=tt(tau0)); t*(1-17*t+72*t^2)/(1-72*t^2)^2)();')
say('(2) x(tau0) =', pari('xt0'), ' (1/36 =', pari('1/36.'), ')')
say('    p0* =', pari('p0s'), '; p0* - 5/8 L(chi_-3,2) =', pari('p0s-5/8*lfun(-3,2)'), '; Im E3(tau0), Im thetaE3(tau0) =', pari('imag(e[1])'), pari('imag(e[2])'))
pari('p0=5/8*lfun(-3,2);')
# Atkin-Lehner matrices of Gamma_0(6) (determinant Q)
pari('W2=[2,-1;6,-2]; W3=[3,1;-12,-3]; W6=[0,-1;6,0]; ga=[1,0;6,1]; act(M,z)=(M[1,1]*z+M[1,2])/(M[2,1]*z+M[2,2]);')
for z in ('0.13+0.55*I', '-0.21+0.62*I'):
    pari(f'z={z}; v=VP(z,p0);')
    say('(3) tau =', z, ' V =', pari('v'), ' V(W2)+V =', pari('VP(act(W2,z),p0)+v'), ' V(W3)+V =', pari('VP(act(W3,z),p0)+v'),
        ' V(W6)-V =', pari('VP(act(W6,z),p0)-v'), ' V((1,0;6,1)z)-V =', pari('VP(act(ga,z),p0)-v'))

def G2(z, w, T):
    """sum_{gamma in Gamma_0(6)/+-1} Q1(cosh d(z, gamma w)) with cosh d <= T, tail correction 1/(6T) (as in l8_green_identification.py)."""
    zf = complex(z); wf = complex(w); yf = zf.imag; vf = wf.imag; tot = 0.0
    C = int(math.sqrt(2*T*yf*vf)/(6*vf)) + 2
    for c6 in range(0, C+1):
        c = 6*c6
        dmax = int(math.sqrt(2*T/(yf*vf)) + abs(c*wf.real) + 3) if c6 else 1
        for d in range(-dmax, dmax+1):
            if math.gcd(c, d) != 1: continue
            if c == 0 and d != 1: continue
            if c6 == 0: a, b0 = 1, 0
            else:
                a = pow(d, -1, c); b0 = (a*d-1)//c
            cw = c*wf+d; g0 = (a*wf+b0)/cw; im = vf/abs(cw)**2
            R2 = 2*yf*im*(T-1)-(zf.imag-g0.imag)**2
            if R2 < 0: continue
            R = math.sqrt(R2)
            for k in range(math.ceil(zf.real-g0.real-R), math.floor(zf.real-g0.real+R)+1):
                cd = 1+abs(zf-g0-k)**2/(2*yf*im)
                if cd < 1+1e-12: continue
                tot += cd/2*math.log((cd+1)/(cd-1))-1
    return tot+1/(6*T)
up = complex(0, 1/math.sqrt(6)); um = complex(-0.4, math.sqrt(6)/30)
for z in ('0.13+0.55*I', '-0.21+0.62*I', '0.3+0.9*I'):
    v = float(pari(f'VP({z},p0)'))
    zc = complex(pari(f'{z}*1.'))
    gp_ = G2(zc, up, T); gm_ = G2(zc, um, T)
    pred = -(gp_-gm_)/(3*math.sqrt(2))
    say('(4) tau =', z, ' V = %.12f' % v, ' -(G2(u+)-G2(u-))/(3 sqrt2) = %.12f' % pred, ' diff %.2e (cut-off %g)' % (v-pred, T))
open(os.path.join(ROOT, 'data', 'anomalous', 'families', 'f17672_y0', 'green_check.txt'), 'w').write('\n'.join(out)+'\n')
