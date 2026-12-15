"""Probe of the (G1_z) local terms for AZ(14,6,192,-12) at the level primes l = 2, 3 (negative result, round 5).

The AZ period on the T-line, f0^2 = theta_q T / T (T = eta1 eta2 eta6^2 eta9 eta18 / eta3^6), satisfies
    P2 f'' + (P2/T) f' + P0 f = 0,  P2 = T(1-3T)^2(1-4T)^2(1-12T^2)^2,
    P0 = 1/2 + 23/4 T - 132 T^2 + 735 T^3 - 1584 T^4 + 828 T^5 + 864 T^6     (checked to O(q^150)).
At the poles T_u = +-1/sqrt(12) the exponents are 1/4, 3/4, so T - T_u vanishes to order 2 in tau there (an
orbifold point of order 2 of the T-line), and the transport uses the e = 2 trace formula of outside_g1z_elliptic.py.
Positions: at 3 every point has ord_3 T = -1/2 = ord_3 T_u, with rel = ord_3(T/T_u - 1) = 1/2 or 0 (1/36, 1/144) and
up to 5/2 (1/2916); at 2 every point has ord_2 T = -1 = ord_2 T_u and, for 1/36 and 1/2916, ord_2(1-12T^2) = 0, i.e. the
points lie in neither pole disc.  At 3 the disc transport along T at rel = 1/2 converges (500 terms) but tr(J_u J_tau)
is not constant over the conjugates (not rational), so the residue-disc method does not apply at 3; the place rel = 0
is outside the disc of convergence.  Usage: python3 scripts/outside_az_level_probe.py l N prec
"""
import sys, os
sys.path.insert(0, '/home/claude/ramanujan-padic-law/scripts')
from fractions import Fraction as Fr
import outside_g1z_elliptic as M
pari, mp = M.pari, M.mp
M.FAM['AZ'] = dict(eta={1: 1, 2: 1, 3: -6, 6: 2, 9: 1, 18: 1}, mob=(1, 0, 0, 1),
    P2='t*(1-3*t)^2*(1-4*t)^2*(1-12*t^2)^2', P0='1/2+23/4*t-132*t^2+735*t^3-1584*t^4+828*t^5+864*t^6',
    xnum='t*(1-7*t+12*t^2)', xden='(1-12*t^2)^2', snum='(1-2*t)*(1-6*t)*(1-6*t+12*t^2)', poles='12*t^2-1', e=2, lam=18, m=4)
print('PF', M.check_pf('AZ'))
l = int(sys.argv[1]); N = int(sys.argv[2]); prec = int(sys.argv[3])
SER = [(Fr(1,36),20,{2:6,3:-6}), (Fr(1,144),88,{2:-12,3:6}), (Fr(1,2916),6380,{2:42,3:-30})]
f = M.FAM['AZ']
pari('y0=varlower("y0")')
A, Bs = M.local_solutions('AZ', "Mod(y0,12*y0^2-1)", N)
# radius: ord of coefficients
for name, S in (('A', A), ('B', Bs)):
    vs = []
    for n in (N//4, N//2, N-1):
        c = pari.lift(S[n]); v = min(int(pari.valuation(pari.polcoef(c, j, 'y0'), l)) if pari.polcoef(c, j, 'y0') != 0 else 10**6 for j in (0, 1))
        vs.append((n, v, v / n))
    print(name, 'ord coef (n, ord, ord/n):', vs)
for z, Bser, tgt in SER:
    num, den = z.numerator, z.denominator
    pol = pari(f'{den}*({f["xnum"]})-({num})*({f["xden"]})')
    for Fp in pari.factor(pol)[0]:
        deg = int(pari.poldegree(Fp)); co = [int(pari.polcoef(Fp, k)) for k in range(deg, -1, -1)]
        roots = mp.polyroots(co, maxsteps=800, extraprec=1000)
        r = [x for x in roots if mp.im(x) > -1e-30][0]
        tau = M.solve_tau('AZ', r); r = M.tdata('AZ', tau)[0]; lt = M.lam_at('AZ', tau); Dt = M.disc_of(tau)
        Rl = M.recog(lt, [r ** k for k in range(deg)])
        print('z', z, 'D_tau', Dt, 'lambda', [str(x) for x in Rl], flush=True)
        cp = pari.polcompositum(pari.subst(Fp, 't', 'w'), pari.subst(pari(f['poles']), 't', 'w'), 1)[0]
        Rc, at, bt = cp[0], cp[1], cp[2]
        pr = pari.polredbest(Rc, 1); Rn = pari.subst(pr[0], 'x', 'w'); ch = pari.subst(pari.lift(pr[1]), 'x', 'w')
        at = pari(f'Mod(subst(lift({at}),w,{ch}),{Rn})'); bt = pari(f'Mod(subst(lift({bt}),w,{ch}),{Rn})'); Rc = Rn
        tot = pari(0)
        for h in pari.factorpadic(Rc, l, prec)[0]:
            k = int(pari.poldegree(h)); h = pari(h) / pari.pollead(h); hy = pari(f'subst({h},w,y)')
            emb = lambda E: pari.subst(pari.lift(E), 'w', pari(f'Mod(y,{hy})'))
            T = emb(at); TU = emb(bt); sv = T - TU
            rel = Fr(int(pari(f'valuation(norm({T}/{TU}-1),{l})')), k)
            def ev(c):
                L = pari.lift(pari(f'Mod(lift({c}),12*y0^2-1)'))
                return pari.subst(L, 'y0', TU)
            Av = Ad = Bv = Bd = pari(0); sp = pari(1); last = None
            for n in range(N - 1):
                Av += ev(A[n]) * sp; Bv += ev(Bs[n]) * sp
                Ad += ev(A[n + 1]) * (n + 1) * sp; Bd += ev(Bs[n + 1]) * (n + 1) * sp
                sp *= sv
            termv = Fr(int(pari(f'valuation(norm({ev(A[N-2])}*{sp}/{sv}),{l})')), k)
            V=lambda E: pari(f'valuation(norm({E}),{l})')
            lam_t = sum(pari(str(x)) * T ** kk for kk, x in enumerate(Rl))
            AB = Av * Bv; ABd = Ad * Bv + Av * Bd
            tr = 4 * (AB + sv * ABd - 2 * sv * lam_t * AB) / (AB + 2 * sv * (Av * Bd - Ad * Bv))
            sval = pari.subst(pari(f['snum']), 't', T) / pari.subst(pari(f['xden']), 't', T)
            ru = pari.subst(pari(f['snum']), 't', TU) / pari.subst(pari(f['xnum']), 't', TU)
            Xu = -(18 * pari(Bser) * pari(f'{num}/{den}') / sval) * (16 / ru) * tr / 2
            Xl = pari.lift(Xu); x0 = pari.polcoef(Xl, 0, 'y') + pari(f'O({l}^{prec-10})')
            hi = [pari.valuation(pari.polcoef(Xl, j, 'y'), l) for j in range(1, k)]
            print('  place deg', k, 'rel', rel, 'last-term ord', termv, 'X_u', pari.bestappr(x0), 'hi-ords', hi, 'tr^2', pari.bestappr(pari.polcoef(pari.lift(tr**2),0,'y')+pari(f'O({l}^{prec-10})')), 'target', tgt[l], flush=True)
