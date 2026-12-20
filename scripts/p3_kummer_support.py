"""Round 1 of the conj:P3 thread: the prime support of the Gross-Zagier numbers Y of the conductor-p translates.

For a series z of (10,3,9) and an ordinary prime p (split in Q(sqrt D_z) and in Q(sqrt -3)), let T_p(tau_z) be the p+1
Hecke translates of the CM point tau_z.  Two of them lie over x = z (conductor one); the other p-1 have conductor p.
This script computes, at the real place and to PREC digits:
  * Phi(X) = prod_{zeta cond p} (X - x(zeta)), which lies in Q[X] (the conductor-p part of T_p(Z_z) is a Q-rational
    divisor and x is Atkin-Lehner invariant); its coefficients are recognized with bestappr and the recognition is checked;
  * S_p = primes l with v_l(x(zeta)) < 0 for some zeta, i.e. the primes dividing the denominators of the monic Phi
    (the primes at which a conductor-p translate meets the pole x = infinity), together with 2, 3 and the primes of den(z);
  * log Y = kappa * sum_{zeta cond p} V(zeta)  (the archimedean Gross-Zagier number of conj:P3, V the signed regularized
    Green value of Observation obs:arch), and lindep of p log Y against log l, l in S_p.
Prediction of prop:P3kummer (sec/cycles.tex): the support of Y is contained in S_p.  Every point is first moved by
Gamma_0(6) and the Atkin-Lehner group to maximal height; V is summed as a q-series, which converges above the pole height
1/(2 sqrt 3), so pairs with a translate too close to that height are slow.
Usage: python3 p3_kummer_support.py z p [PREC] [NT]      e.g.  python3 p3_kummer_support.py 1/100 19 260 3200
"""
import sys, os, math, runpy, json
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
GL = runpy.run_path(os.path.join(HERE, 'g3_green_lattice.py'))
import anomalous_catalogue as AC
import cypari2
pari = cypari2.Pari(); pari.allocatemem(6 * 10**9)

W = {Q: GL['wmat'](6, Q) for Q in (2, 3, 6)}; W[1] = (1, 0, 0, 1)
EPS = {1: 1, 2: -1, 3: 1, 6: -1}
REPS = GL['coset_reps'](6, 80)
act = lambda M, t: (M[0] * t + M[1]) / (M[2] * t + M[3])

def best_move(t):
    best = (t.imag, (1, 0, 0, 1), 1, 0)
    for g in REPS:
        w = act(g, t)
        for Q, M in W.items():
            n = -round(w.real) if M[2] == 0 else -round(w.real + M[3] / M[2])
            for dn in (-1, 0, 1):
                u = act(M, w + n + dn)
                if u.imag > best[0] + 1e-12: best = (u.imag, g, Q, n + dn)
    return best

def setup(prec, NT):
    pari.set_real_precision(prec)
    pari('tf(tt)=eta(tt,1)^4*eta(6*tt,1)^8/(eta(2*tt,1)^8*eta(3*tt,1)^4)')
    pari('xf(tt)=my(t=tf(tt)); t*(1-10*t+9*t^2)/(1-9*t^2)^2')
    pari(f'LL={NT}'); pari('Etaq(d,L)=subst(eta(q+O(q^(ceil(L/d)+1))),q,q^d)+O(q^L)')
    pari('E1=Etaq(1,LL);E2_=Etaq(2,LL);E3_=Etaq(3,LL);E6=Etaq(6,LL)')
    pari('tq=q*E1^4*E6^8/(E2_^8*E3_^4); f0q=E2_^6*E3_/(E1^3*E6^2); xq=tq*(1-10*tq+9*tq^2)/(1-9*tq^2)^2;'
         'Fq=(1-9*tq^2)*f0q^2; gq=2*Fq*q*deriv(xq); Gv=concat([0],Vec(gq))')
    pari('c2=vector(#Gv-1,n,Gv[n+1]/n^2); c3=vector(#Gv-1,n,Gv[n+1]/n^3)')
    pari('Vf(tt)=my(qq=exp(2*Pi*I*tt),y=imag(tt),s2=0.,s3=0.,qn=1.); for(n=1,#c2, qn*=qq; s2+=c2[n]*qn; s3+=c3[n]*qn); real(s2+(s3-lfun(-3,2)/2)/(2*Pi*y))')
    pari('Wm2=[2,-1;6,-2]; Wm3=[3,1;6,3]; Wm6=[0,-1;6,0]')

def tau_of(z):
    # the branch of arch_logY in p3_gz_test.py: real (or negative) q solving x(q) = z, tau = log(q)/(2 pi i), then
    # Newton on the eta-quotient x(tau)
    pari('XT=subst(truncate(xq),q,X)')
    pari(f'zz={z}; qz=(()->my(q=1.*zz); for(it=1,400, q=q-(subst(XT,X,q)-zz)/subst(deriv(XT),X,q)); q)();'
         'T=log(qz+0.*I)/(2*Pi*I); if(imag(T)<0,T=conj(T))')
    pari(f'for(i=1,30, my(d=derivnum(u=T,xf(u))); T=T-(xf(T)-({z}))/d)')
    return complex(pari('T'))

def run(z, p, prec=200, NT=2500):
    z = Fraction(z); setup(prec, NT)
    i = [k for k, s in enumerate(AC.SERIES) if s[0] == '(10,3,9)' and s[1] == z][0]
    B = AC.SERIES[i][3]
    tz = tau_of(z)
    Pz = 1 - 40 * z + 144 * z * z
    pari(f'nrm=2*9*{B}*({z})/sqrt({Pz})')
    xs, S, cond1, hmin = [], [], 0, 9
    pari('XS=List(); S=0.')
    for j in [None] + list(range(p)):
        tt = p * tz if j is None else (tz + j) / p
        h, g, Q, n = best_move(tt); hmin = min(hmin, h)
        expr = f'{p}*T' if j is None else f'(T+{j})/{p}'
        pari(f'w=({g[0]}*({expr})+{g[1]})/({g[2]}*({expr})+{g[3]})+{n}')
        if Q != 1:
            M = W[Q]; pari(f'w=({M[0]}*w+{M[1]})/({M[2]}*w+{M[3]})')
        pari('xw=xf(w)')
        if abs(complex(pari('xw')) - float(z)) < 1e-30: cond1 += 1
        else: pari(f'listput(XS,xw); S=S+({EPS[Q]})*Vf(w)')
    assert cond1 == 2, cond1
    pari('Phi=prod(k=1,#XS,X-XS[k]); cf=Vec(Phi)')
    coeffs = []
    for k in range(p):
        assert int(pari(f'abs(imag(cf[{k+1}]))<10^(-{prec}\\3)')), ('imag part', k)
        r = pari(f'bestappr(real(cf[{k+1}]),10^(4*{prec}\\10))')
        assert int(pari(f'abs({r}-real(cf[{k+1}]))<10^(-(9*{prec})\\10)*max(1,abs(real(cf[{k+1}])))')), ('bestappr', k)
        coeffs.append(Fraction(str(r)))
    den = 1
    for c in coeffs: den = math.lcm(den, c.denominator)
    primes = sorted(set(int(l) for l in pari(f'factor({den})[,1]')) | {2, 3} | set(int(l) for l in pari(f'factor({z.denominator})[,1]')))
    primes = [l for l in primes if l != p]
    pari('lamY=nrm*S')
    vec = '[' + ','.join([f'{p}*lamY'] + [f'log({l})' for l in primes]) + ']'
    # accuracy of the q-series sums: terms decay like exp(-2 pi n (h - 1/(2 sqrt 3))) at the lowest reduced height h
    acc = int(min(prec, 2 * math.pi * (hmin - 1 / (2 * math.sqrt(3))) * NT / math.log(10)) * 0.85)
    rel = [int(a) for a in pari(f'lindep({vec},{acc})')]
    resid = float(pari(f'abs({vec}*{rel}~)'))
    out = {'z': str(z), 'p': p, 'prec': prec, 'NT': NT, 'min_height': round(hmin, 4),
           'den_Phi_primes': [int(l) for l in pari(f'factor({den})[,1]')], 'basis_primes': primes,
           'relation': rel, 'residual': resid, 'lindep_digits': acc, 'logY': str(pari('lamY'))[:60],
           'prod_x_zeta': str(coeffs[-1] * (-1) ** (p - 1))}
    if rel[0] != 0:
        out['p_logY'] = {f'l{l}': str(Fraction(-rel[k + 1], rel[0])) for k, l in enumerate(primes) if rel[k + 1] != 0}
    return out

if __name__ == '__main__':
    z, p = sys.argv[1], int(sys.argv[2])
    prec = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    NT = int(sys.argv[4]) if len(sys.argv) > 4 else 2500
    print(json.dumps(run(z, p, prec, NT)))
