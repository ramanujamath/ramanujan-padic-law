import sys, json
sys.path.insert(0, '/home/claude/ramanujan-padic-law/scripts')
from fractions import Fraction as Fr
import outside_g1z_elliptic as M
pari, mp = M.pari, M.mp
M.FAM['AZ'] = dict(eta={1: 1, 2: 1, 3: -6, 6: 2, 9: 1, 18: 1}, mob=(1, 0, 0, 1),
    P2='t*(1-3*t)^2*(1-4*t)^2*(1-12*t^2)^2', P0='1/2+23/4*t-132*t^2+735*t^3-1584*t^4+828*t^5+864*t^6',
    xnum='t*(1-7*t+12*t^2)', xden='(1-12*t^2)^2', snum='(1-2*t)*(1-6*t)*(1-6*t+12*t^2)', poles='12*t^2-1', e=2, lam=18, m=4)
M.FAM['W'] = dict(eta={3: 1, 18: 3, 6: -1, 9: -3}, mob=(1, 0, 0, 1))
def lam_h(tau):
    T, tT, ttT = M.tdata('AZ', tau); w, tw, ttw = M.tdata('W', tau)
    phi = 2*w*w - 2*w - 1; dphi = 4*w - 2
    thh = (ttT/tT - tT/T)/2 - dphi*tw/(2*phi)          # theta h / h
    return w, (thh/tw) + 1/(2j*mp.pi*tw*2j*mp.im(tau))
out = {}
# pole
tau_u = mp.mpc(-1, mp.mpf(1)/3)/10
T, _, _ = M.tdata('AZ', tau_u); print('pole T^2*12 =', mp.nstr(12*T*T, 20))
# at the pole phi=0: use H = h^2 = (theta T/T)/phi ; compute theta log H by limit-free formula is singular; use q-series of H instead
q = mp.exp(2j*mp.pi*tau_u)
def ser_eval(expr_coeffs, q):  # not used
    pass
pari('Q=q+O(q^4200)')
pari('E(d)=eta(subst(Q,q,q^d))')
pari('eq(v)=my(D=[1,2,3,6,9,18],s=sum(i=1,6,D[i]*v[i])/24); q^s*prod(i=1,6,E(D[i])^v[i])')
pari('Ts=eq([1,1,-6,2,1,1]); Ws=eq([0,0,1,-1,-3,3]); Hs=q*deriv(Ts,q)/Ts/(2*Ws^2-2*Ws-1)')
print('H series start', pari('Hs+O(q^6)'))
H = pari('Hs')
qn = pari(f'{mp.nstr(mp.re(q),330)}+I*({mp.nstr(mp.im(q),330)})')
pari.set_real_precision(340)
Hv = pari.subst(pari.truncate(H), 'q', qn); dH = pari.subst(pari.truncate(pari(f'q*deriv(Hs,q)')), 'q', qn)
Wv = pari.subst(pari.truncate(pari('Ws')), 'q', qn); dW = pari.subst(pari.truncate(pari('q*deriv(Ws,q)')), 'q', qn)
c = lambda z: mp.mpc(str(pari.real(z)).replace(' E','e'), str(pari.imag(z)).replace(' E','e'))
Hv, dH, Wv, dW = c(Hv), c(dH), c(Wv), c(dW)
lu = (dH/(2*Hv))/dW + 1/(2j*mp.pi*dW*2j*mp.im(tau_u))
print('w_u =', mp.nstr(Wv, 30), ' check 2w^2-2w-1 =', mp.nstr(abs(2*Wv**2-2*Wv-1), 5))
R = M.recog(lu, [mp.mpf(1), Wv], tol_digits=250)
print('lambda_u^h in Q(w_u):', [str(x) for x in R])
out['pole'] = dict(w=mp.nstr(mp.re(Wv), 50), lam=[str(x) for x in R])
SER = [(Fr(1,36),20), (Fr(1,144),88), (Fr(1,2916),6380)]
f = M.FAM['AZ']
out['pts'] = []
for z, B in SER:
    pol = pari(f'{z.denominator}*({f["xnum"]})-({z.numerator})*({f["xden"]})')
    for Fp in pari.factor(pol)[0]:
        deg = int(pari.poldegree(Fp)); co = [int(pari.polcoef(Fp, k)) for k in range(deg, -1, -1)]
        roots = mp.polyroots(co, maxsteps=800, extraprec=1000)
        r = [x for x in roots if mp.im(x) > -1e-30][0] if deg > 1 else roots[0]
        tau = M.solve_tau('AZ', r)
        w, lh = lam_h(tau)
        Rw = pari(f'polresultant(subst({Fp},t,x), w*(1+w)-x*(1+2*w+4*w^2), x)')
        fac = pari.factor(Rw)[0]
        # pick factor vanishing at w
        best = None
        for g in fac:
            gv = pari.subst(g, 'w', pari(f'{mp.nstr(mp.re(w),320)}+I*({mp.nstr(mp.im(w),320)})'))
            a = abs(complex(gv)) / max(1.0, abs(complex(pari.subst(g,'w',0))))
            if best is None or a < best[0]: best = (a, g)
        g = best[1]; dg = int(pari.poldegree(g))
        Rl = M.recog(lh, [w ** k for k in range(dg)], tol_digits=250)
        D = M.disc_of(tau)
        print(z, 'factor', Fp, 'w-poly', g, 'D', D, 'lam_h', [str(x) for x in Rl], flush=True)
        out['pts'].append(dict(z=str(z), B=B, Tpol=str(Fp), wpol=str(g), D=D, lam=[str(x) for x in Rl]))
json.dump(out, open('lam.json', 'w'), indent=1)
