import sys, json
sys.path.insert(0, '/home/claude/ramanujan-padic-law/scripts')
from fractions import Fraction as Fr
import outside_g1z_elliptic as M
pari, mp = M.pari, M.mp
fam = 'franel4'; f = M.FAM[fam]
# q-series of s = sqrt(4t^2+1) (low precision, for the branch)
pari('Q=q+O(q^3000)'); pari('E(d)=eta(subst(Q,q,q^d))')
pari('Hs=q*E(2)*E(10)^3/E(1)^3/E(5)^(-1)'.replace('/E(5)^(-1)','/E(5)'))
pari('Ts=Hs/(1+4*Hs); Ss=sqrt(4*Ts^2+1); Vs=2*Ts+Ss')
print('check t series', pari('Ts+O(q^5)'), ' v', pari('Vs+O(q^6)'))
def sval(tau):
    q = mp.exp(2j*mp.pi*tau)
    qn = pari(f'{mp.nstr(mp.re(q),40)}+I*({mp.nstr(mp.im(q),40)})')
    z = pari.subst(pari.truncate(pari('Ss')), 'q', qn)
    return complex(z)
def lam_h(tau):
    t, tt, ttt = M.tdata(fam, tau)
    s = mp.sqrt(4*t*t+1)
    sv = sval(tau)
    if abs(complex(s) - sv) > abs(complex(-s) - sv): s = -s
    assert min(abs(complex(s) - sv), abs(complex(-s)-sv)) < 1e-6 * max(1, abs(sv)), (s, sv)
    v = 2*t + s; tv = 2*tt + 4*t*tt/s
    thh = (ttt/tt - tt/t)/2 - v*tv/(1+v*v)
    return v, thh/tv + 1/(2j*mp.pi*tv*2j*mp.im(tau))
out = {}
# poles: elliptic points tau=(a+i)/10
pari('H2s=q*deriv(Ts,q)/Ts/((1+Vs^2)/2)')
for a in (3, -3):
    tau_u = mp.mpc(a, 1)/10
    t, _, _ = M.tdata(fam, tau_u); print('tau_u', a, 't_u =', mp.nstr(t, 15))
    q = mp.exp(2j*mp.pi*tau_u)
    # use high precision series for H and V at q (|q| = e^{-pi/5}, need ~ 1200 terms)
    pari('Q=q+O(q^3000)'); pari.set_real_precision(340)
    qn = pari(f'{mp.nstr(mp.re(q),330)}+I*({mp.nstr(mp.im(q),330)})')
    c = lambda z: mp.mpc(str(pari.real(z)).replace(' E','e'), str(pari.imag(z)).replace(' E','e'))
    Hv = c(pari.subst(pari.truncate(pari('H2s')), 'q', qn)); dH = c(pari.subst(pari.truncate(pari('q*deriv(H2s,q)')), 'q', qn))
    Vv = c(pari.subst(pari.truncate(pari('Vs')), 'q', qn)); dV = c(pari.subst(pari.truncate(pari('q*deriv(Vs,q)')), 'q', qn))
    lu = (dH/(2*Hv))/dV + 1/(2j*mp.pi*dV*2j*mp.im(tau_u))
    print(' v_u =', mp.nstr(Vv, 20), ' |1+v^2| =', mp.nstr(abs(1+Vv**2), 5))
    R = M.recog(lu, [mp.mpf(1), Vv], tol_digits=250)
    print(' lambda_u^h in Q(v_u):', [str(x) for x in R])
    out.setdefault('pole', []).append(dict(v=mp.nstr(Vv, 40), lam=[str(x) for x in R]))
SER = [(Fr(1,36),4), (Fr(1,196),60), (Fr(1,5776),408)]
out['pts'] = []
for z, B in SER:
    pol = pari(f'{z.denominator}*({f["xnum"]})-({z.numerator})*({f["xden"]})')
    for Fp in pari.factor(pol)[0]:
        deg = int(pari.poldegree(Fp)); co = [int(pari.polcoef(Fp, k)) for k in range(deg, -1, -1)]
        roots = mp.polyroots(co, maxsteps=800, extraprec=1000)
        r = [x for x in roots if mp.im(x) > -1e-30][0] if deg > 1 else roots[0]
        tau = M.solve_tau(fam, r)
        v, lh = lam_h(tau)
        Rv = pari(f'polresultant(subst({Fp},t,x), x*4*w-(w^2-1), x)')
        fac = pari.factor(Rv)[0]; best = None
        for g in fac:
            gv = pari.subst(g, 'w', pari(f'{mp.nstr(mp.re(v),320)}+I*({mp.nstr(mp.im(v),320)})'))
            a = abs(complex(gv)) / max(1.0, abs(complex(pari.subst(g,'w',0))))
            if best is None or a < best[0]: best = (a, g)
        g = best[1]; dg = int(pari.poldegree(g))
        Rl = M.recog(lh, [v ** k for k in range(dg)], tol_digits=250)
        D = M.disc_of(tau)
        print(z, 'factor', Fp, 'v-poly', g, '(of', [int(pari.poldegree(x)) for x in fac], ') D', D, 'Im tau', mp.nstr(mp.im(tau), 5), 'lam_h', [str(x) for x in Rl], flush=True)
        out['pts'].append(dict(z=str(z), B=B, Tpol=str(Fp), vpol=str(g), D=D, lam=[str(x) for x in Rl]))
json.dump(out, open('lam.json', 'w'), indent=1)
