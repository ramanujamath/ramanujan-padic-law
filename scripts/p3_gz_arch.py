"""Round 7 of the conj:P3 thread: the archimedean side of conj:P3GZ at new primes.

For z = -1/12, 1/100 and a prime p >= 7 prime to den(z), compute at the real place
    p log Y_{z,p} = p * kappa * sum_{zeta of conductor p in T_p(tau_z)} V(zeta)
exactly as in p3_kummer_support.py (each translate moved to maximal height, V summed as a q-series), and compare it
with the closed form of conj:P3GZ, p log Y = sum_l (Phi_l(D p^2) - chi_D(p) eps_p p ord_l W) log l.  For p split in
Q(sqrt D) (the admissible primes, chi_D(p) = 1) this is p3_gz_closed.predict; for p inert all p+1 translates have
conductor p and the same formula is tested with chi_D(p) = -1 (there is no p-adic statement at inert p).
No lindep: the closed form is the prediction, and the output is the difference and the number of digits to which
the q-series sums have converged.  A translate that cannot be moved above the pole height 1/(2 sqrt 3), where the
q-series of V diverges, is handled by Taylor transport: with F = theta^{-3} g, F1 = theta^{-2} g, F2 = theta^{-1} g summed
at tau0 = Re(tau) + dl + 0.6 i and D = (1/2 pi i) d/dtau,
    F(tau)  = F(tau0) + 2 pi i F1(tau0) h + (2 pi i)^2 F2(tau0) h^2/2 + (2 pi i)^3 int_{tau0}^{tau} g(s) (tau-s)^2/2 ds,
    F1(tau) = F1(tau0) + 2 pi i F2(tau0) h + (2 pi i)^2 int_{tau0}^{tau} g(s) (tau-s) ds,      h = tau - tau0,
with g = 2 F theta_q x from the eta quotients (theta_q t through E_2), and V = Re(F1 + (F - p0)/(2 pi Im tau)).  The
monodromy of F around the poles lies in i R[tau]_{<=2} (proof of thm:A1), which Re R_{-2} kills, so V does not depend on
the path; the segment is chosen (dl in {0, +-0.1, +-0.2}) to stay away from the poles.
Usage: python3 p3_gz_arch.py z p [PREC] [NT]       (one json line)
       python3 p3_gz_arch.py f z f [PREC] [NT]     (GKZ_6) at a general f prime to 6 den(z): compare
           f kappa V(Z_{z,f}) with sum_l Phi_l(D f^2) log l, Z_{z,f} = sum_{g|f} mu(g) chi_{-3D}(g) T_{f/g}(tau_z),
           chi_{-3D} = (P(z)/.) the character of Q(sqrt(3|D|)),
           T_n(tau) = sum over (aτ+b)/d, ad = n, 0 <= b < d (all, not only primitive).
"""
import sys, os, math, json
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import runpy
KS = runpy.run_path(os.path.join(HERE, 'p3_kummer_support.py'))
GC = runpy.run_path(os.path.join(HERE, 'p3_gz_closed.py'))
pari = KS['pari']; import anomalous_catalogue as AC

def setup_low():
    pari('c1=vector(#Gv-1,n,Gv[n+1]/n)')
    pari('E2s(tt)=my(qq=exp(2*Pi*I*tt),s=0.,qn=1.,n=0); while(1, n++; qn*=qq; my(tm=sigma(n)*qn); s+=tm; if(abs(tm)<10^(-default(realprecision)-5)&&n>5,break)); 1-24*s')
    pari('gf(tt)=my(t=tf(tt),th=t*(4*E2s(tt)-16*E2s(2*tt)-12*E2s(3*tt)+48*E2s(6*tt))/24,f0=eta(2*tt,1)^6*eta(3*tt,1)/(eta(tt,1)^3*eta(6*tt,1)^2),xp=((1-20*t+27*t^2)*(1-9*t^2)+36*t^2*(1-10*t+9*t^2))/(1-9*t^2)^3); 2*(1-9*t^2)*f0^2*xp*th')
    pari('qs(cv,tt)=my(qq=exp(2*Pi*I*tt),s=0.,qn=1.); for(n=1,#cv, qn*=qq; s+=cv[n]*qn); s')
    pari('Vlow(tt,dl)=my(t0=real(tt)+dl+I*0.6,h=tt-t0,F=qs(c3,t0),F1=qs(c2,t0),F2=qs(c1,t0),J=intnum(s=0,1,my(u=t0+s*h,gu=gf(u));[gu*(tt-u)^2/2,gu*(tt-u)])*h, FF=F+2*Pi*I*F1*h+(2*Pi*I)^2*F2*h^2/2+(2*Pi*I)^3*J[1], FF1=F1+2*Pi*I*F2*h+(2*Pi*I)^2*J[2]); real(FF1+(FF-lfun(-3,2)/2)/(2*Pi*imag(tt)))')
    pari('mind(tt,dl)=my(t0=real(tt)+dl+I*0.6,m=1e9); for(k=0,60, my(u=tt+(t0-tt)*k/60); m=min(m,abs(1+9*tf(u)))); m')


def arch(z, p, prec=120, NT=2500):
    zf = Fraction(z); KS['setup'](prec, NT); setup_low()
    i = [k for k, s in enumerate(AC.SERIES) if s[0] == '(10,3,9)' and s[1] == zf][0]
    B = AC.SERIES[i][3]
    tz = KS['tau_of'](zf)
    Pz = 1 - 40 * zf + 144 * zf * zf
    pari(f'nrm=2*9*{B}*({zf})/sqrt({Pz})'); pari('S=0.')
    cond1, hmin, nlow, mdist = 0, 9, 0, 9
    for j in [None] + list(range(p)):
        tt = p * tz if j is None else (tz + j) / p
        h, g, Q, n = KS['best_move'](tt)
        expr = f'{p}*T' if j is None else f'(T+{j})/{p}'
        pari(f'w=({g[0]}*({expr})+{g[1]})/({g[2]}*({expr})+{g[3]})+{n}')
        if Q != 1:
            M = KS['W'][Q]; pari(f'w=({M[0]}*w+{M[1]})/({M[2]}*w+{M[3]})')
        if abs(complex(pari('xf(w)')) - float(zf)) < 1e-30: cond1 += 1
        elif h > 0.31:
            hmin = min(hmin, h); pari(f'S=S+({KS["EPS"][Q]})*Vf(w)')
        else:
            nlow += 1
            dl = max((0, 0.1, -0.1, 0.2, -0.2), key=lambda d: float(pari(f'mind(w,{d})')))
            mdist = min(mdist, float(pari(f'mind(w,{dl})')))
            pari(f'S=S+({KS["EPS"][Q]})*Vlow(w,{dl})')
    chiD = GC['kron'](GC['SER'][z]['D'], p)
    assert cond1 == 1 + chiD, (cond1, chiD)
    ph = GC['Phi'](z, GC['SER'][z]['D'] * p * p); Wz = GC['SER'][z]['W']; e = GC['eps_p'](z, p)
    pred = {l: v - chiD * e * p * Wz.get(l, 0) for l, v in ph.items()}
    for l in Wz: pred.setdefault(l, -chiD * e * p * Wz[l])
    pred = {l: int(v) for l, v in sorted(pred.items()) if v != 0}
    if chiD == 1: assert pred == GC['predict'](z, p)
    pari('lhs=%d*nrm*S' % p)
    pari('rhs=' + ('+'.join(f'({c})*log({l})' for l, c in pred.items()) or '0'))
    acc = int(min(prec, 2 * math.pi * (hmin - 1 / (2 * math.sqrt(3))) * NT / math.log(10)) * 0.9)
    diff = float(pari('abs(lhs-rhs)'))
    return {'z': z, 'p': p, 'chi_D': chiD, 'eps_p': GC['eps_p'](z, p), 'prec': prec, 'NT': NT, 'min_height': round(hmin, 4),
            'digits_expected': acc, 'n_low': nlow, 'min_pole_dist_low': round(mdist, 4), 'p_logY_arch': str(pari('lhs'))[:40],
            'p_logY_closed': {str(l): c for l, c in pred.items()},
            'abs_diff': diff, 'agree_digits': (99 if diff == 0 else int(-math.log10(diff)))}

def Vat(expr):
    pari(f'tt={expr}'); tt = complex(pari('tt'))
    h, g, Q, m = KS['best_move'](tt)
    pari(f'w=({g[0]}*tt+{g[1]})/({g[2]}*tt+{g[3]})+{m}')
    if Q != 1:
        M = KS['W'][Q]; pari(f'w=({M[0]}*w+{M[1]})/({M[2]}*w+{M[3]})')
    if h > 0.31: return f'({KS["EPS"][Q]})*Vf(w)'
    dl = max((0, 0.1, -0.1, 0.2, -0.2), key=lambda d_: float(pari(f'mind(w,{d_})')))
    return f'({KS["EPS"][Q]})*Vlow(w,{dl})'

def Vhecke(n):
    pari('S=0.')
    for a in range(1, n + 1):
        if n % a: continue
        d = n // a
        for b in range(d):
            pari('S=S+' + Vat(f'({a}*T+{b})/{d}'))
    return str(pari('nrm*S'))

def general(z, f, prec=60, NT=2000):
    from sympy import factorint, divisors
    zf = Fraction(z); KS['setup'](prec, NT); setup_low()
    B = [s for s in AC.SERIES if s[0] == '(10,3,9)' and s[1] == zf][0][3]
    KS['tau_of'](zf); Pz = 1 - 40 * zf + 144 * zf * zf
    pari(f'nrm=2*9*{B}*({zf})/sqrt({Pz})')
    mu = lambda g: 0 if any(e > 1 for e in factorint(g).values()) else (-1) ** len(factorint(g))
    terms = []
    for g in divisors(f):
        c = mu(g)
        for q in factorint(g): c *= GC['eps_p'](z, q)       # chi_{-3 D_z}(g) = (P(z)/g)
        if c: terms.append(f'({c})*({Vhecke(f // g)})')
    ph = GC['Phi'](z, GC['SER'][z]['D'] * f * f)
    pari(f'lhs={f}*(' + '+'.join(terms) + ')')
    pari('rhs=' + '+'.join(f'({c})*log({l})' for l, c in ph.items()))
    diff = float(pari('abs(lhs-rhs)'))
    return {'z': z, 'f': f, 'prec': prec, 'f_kappa_V_Z': str(pari('lhs'))[:40], 'abs_diff': diff,
            'agree_digits': (99 if diff == 0 else int(-math.log10(diff)))}

if __name__ == '__main__':
    if sys.argv[1] == 'f':
        print(json.dumps(general(sys.argv[2], int(sys.argv[3]), *[int(a) for a in sys.argv[4:6]]))); sys.exit()
    z, p = sys.argv[1], int(sys.argv[2])
    prec = int(sys.argv[3]) if len(sys.argv) > 3 else 120
    NT = int(sys.argv[4]) if len(sys.argv) > 4 else 2500
    print(json.dumps(arch(z, p, prec, NT)))
