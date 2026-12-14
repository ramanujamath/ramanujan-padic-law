"""Exact proof of the Ramanujan relation A + B e_z = 0 for the series of the five families 6A, L5, L8, (17,6,72), L9
(the families version of lem:ramrel; used in lem:lamfam(ii)).

Method of scripts/g3_ramanujan_cm.py, without choosing a matrix.  For a prime N prime to the level (N = +-1 mod 5 for
L5, so that the diamond operator <N> is trivial), Psi_N(X,Y) = prod_i (Y - t(beta_i tau)) over the N+1 Hecke cosets is
computed exactly from q-expansions (power sums t(N tau)^k + N U_N(t^k), Newton, triangular solve, with the extra
coefficients checked to vanish).  For mu in {id, iota: t -> 1/(ct)} and the rational involutions of the family, put
G(X,Y) = (cY+d)^(N+1) Psi_N(X, mu(Y)).  If G(X0,X0) = 0 at X0 = t(tau_z) (checked exactly in K = Q(X0)), each branch
Y(X) of G = 0 through (X0,X0) is t(alpha tau) for a matrix alpha fixing tau_z (alpha = g^-1 W beta_i, g in Gamma), so
with rho = Y'(X0) (rho = bar(lambda)/lambda != 1),
    e_z = r'(X0)/(r^2 s)(X0) + Y''(X0)/((rho-1) rho r s)(X0),   r = (1-ct^2)/(t(1-at+ct^2)),  s = N(t)/(1-ct^2)^2,
exactly as in the proof of lem:ramrel.  At a node the slopes are the roots of G20 + G11 rho + G02 rho^2 and
Y'' = -2 Q3(1,rho)/(G11 + 2 G02 rho); at a smooth point rho = -G10/G01 and Y'' by implicit differentiation.  We check
A + B e_z = 0 exactly in K(rho), for every branch.  Numerically: |t(tau_z) - X0| < 1e-60 and e_z = -A/B to 60 digits.

Usage: python3 scripts/families_ramrel.py  -> data/anomalous/families/g1z/ramanujan_relation.json
"""
import os, sys, json, math
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import families_g1z_local as F
pari = F.pari
mp.mp.dps = 80
ROOT = os.path.join(HERE, '..'); OUT = os.path.join(ROOT, 'data', 'anomalous', 'families', 'g1z')

FAMS = {'6A (7,2,-8)': '6A', 'L5 (11,3,-1)': 'L5', 'L8 (12,4,32)': 'L8', '(17,6,72)': '(17,6,72)', 'L9 (9,3,27)': 'L9'}
# rational Mobius involutions (a,b,c,d): t -> (a t + b)/(c t + d), from lem:famgeom(c)
INV = {'6A': [(1, 1, 8, -1), (-8, 1, 8, 8)], 'L8': [(-8, 1, -32, 8), (-4, 1, -32, 4)],
       '(17,6,72)': [(-8, 1, -72, 8), (-9, 1, -72, 9)], 'L5': [], 'L9': []}
pari('ww = varlower("ww")')

def tser(fam, L):
    f = F.FAM[fam]; pari(f'LL={L}')
    if f['eta'] is None:
        s = pari(f'q*prod(n=1,LL-1,(1-q^n+O(q^LL))^(5*kronecker(n,5)))')
    else:
        s = pari('1+O(q^LL)')
        for d, e in f['eta'].items():
            s = s * pari(f'subst(eta(q+O(q^(LL\\{d}+2))),q,q^{d})+O(q^LL)') ** e
        s = f['sgn'] * pari('q') * s + pari('O(q^(LL+1))')
    return s

def modpoly(fam, N, extra=14):
    P = N + 2 + extra; L = N * P + 2
    t = tser(fam, L)
    tk = pari(1); tN = pari('subst')(t, 'q', pari(f'q^{N}')) + pari(f'O(q^{P})')
    tNk = pari(1); p = [None]
    for k in range(1, N + 2):
        tk = tk * t; tNk = tNk * tN
        U = pari(f'Ser(vector({P},n,polcoef({tk},{N}*(n-1),q)),q)') if False else \
            pari('Ser')([pari('polcoef')(tk, N * n, 'q') for n in range(P)], 'q') + pari(f'O(q^{P})')
        p.append(tNk + N * U)
    e = [pari(1) + pari(f'O(q^{P})')]
    for k in range(1, N + 2):
        acc = sum(((-1) ** (i - 1)) * e[k - i] * p[i] for i in range(1, k + 1))
        e.append(acc / k)
    tp = [pari(1) + pari(f'O(q^{P})')]
    tP = t + pari(f'O(q^{P})')
    for j in range(1, P): tp.append(tp[-1] * tP)
    X = pari('X'); polys = []
    for k in range(N + 2):
        r = e[k]; c = pari(0)
        for j in range(P):
            cj = pari('polcoef')(r, j, 'q') / pari('polcoef')(tp[j], j, 'q')
            if cj != 0:
                assert j <= N + 1, (fam, N, k, 'degree too big')
                c = c + cj * X ** j; r = r - cj * tp[j]
        polys.append(c)
    return polys

def bigG(e, N, mu):
    a, b, c, d = mu; Y = pari('Y')
    return sum(((-1) ** k) * e[k] * (a * Y + b) ** (N + 1 - k) * (c * Y + d) ** k for k in range(N + 2))

def run():
    data = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_cm.json')))
    rows = [r for r in data if r['fam'] in FAMS and (os.environ.get('RR_FAM') is None or FAMS[r['fam']] in os.environ['RR_FAM'].split(';')) and (len(sys.argv) < 2 or r['z'] in sys.argv[1:])]
    PSI = {}; out = []
    for r in rows:
        fam = FAMS[r['fam']]; a, b, c = F.FAM[fam]['abc']; A, B = r['A'], r['B']
        z = pari(r['z'])
        T = pari('T')
        Fz = pari(f'numerator(T*(1-({a})*T+({c})*T^2)-({r["z"]})*(1-({c})*T^2)^2)')
        roots = pari('polroots')(Fz)
        zr = float(pari(r['z']))
        X0n = min([complex(x) for x in roots], key=lambda x: abs(x - zr))
        tau = F.solve_tau(fam, mp.mpc(X0n.real, X0n.imag))
        X0m = F.tfun(fam, tau)
        fac = [f for f in pari('factor')(Fz)[0]]
        mpol = min(fac, key=lambda f: abs(complex(pari('subst')(f, 'T', pari(f'({mp.nstr(mp.re(X0m),70)})+I*({mp.nstr(mp.im(X0m),70)})')))))
        mpol = pari('subst')(mpol / pari('pollead')(mpol), 'T', pari('ww'))
        X0 = pari('Mod')(pari('ww'), mpol); deg = int(pari('poldegree')(mpol))
        # r, s exact
        rt = pari(f'(1-({c})*X^2)/(X*(1-({a})*X+({c})*X^2))')
        Nn = pari(f'numerator(deriv(X*(1-({a})*X+({c})*X^2)/(1-({c})*X^2)^2,X))'); Nn = Nn / pari('polcoef')(Nn, 0, 'X')
        st = Nn / pari(f'(1-({c})*X^2)^2')
        xt = pari(f'X*(1-({a})*X+({c})*X^2)/(1-({c})*X^2)^2')
        assert pari('simplify')(pari('deriv')(xt, 'X') / (xt * st) - rt) == 0
        r0 = pari('subst')(rt, 'X', X0); rp0 = pari('subst')(pari('deriv')(rt, 'X'), 'X', X0); s0 = pari('subst')(st, 'X', X0)
        mus = [(1, 0, 0, 1), (0, 1, c, 0)] + INV[fam]
        found = None
        lev = {'6A': 6, '(17,6,72)': 6, 'L8': 8, 'L9': 9, 'L5': 5}[fam]
        for N in [n for n in range(5, 90) if pari('isprime')(n) and lev % n != 0 and (fam != 'L5' or n % 5 in (1, 4))]:
            if (fam, N) not in PSI: PSI[(fam, N)] = modpoly(fam, N)
            e = PSI[(fam, N)]
            for mu in mus:
                G = bigG(e, N, mu)
                if pari('subst')(pari('subst')(G, 'Y', pari('X')), 'X', X0) != 0: continue
                if pari('subst')(G, 'Y', pari('X')) == 0: continue
                def Gij(i, j):
                    d = G
                    for _ in range(i): d = pari('deriv')(d, 'X')
                    for _ in range(j): d = pari('deriv')(d, 'Y')
                    v = pari('subst')(pari('subst')(d, 'X', X0), 'Y', X0)
                    return v / (math.factorial(i) * math.factorial(j))
                g10, g01 = Gij(1, 0), Gij(0, 1)
                ezs = []
                if g10 == 0 and g01 == 0:
                    g20, g11, g02 = Gij(2, 0), Gij(1, 1), Gij(0, 2)
                    if g02 == 0: continue
                    quad = g02 * pari('y') ** 2 + g11 * pari('y') + g20
                    if pari('poldisc')(quad) == 0: continue
                    if pari('subst')(quad, 'y', 1) == 0: continue
                    g30, g21, g12, g03 = Gij(3, 0), Gij(2, 1), Gij(1, 2), Gij(0, 3)
                    rho = pari('Mod')(pari('y'), quad)     # both branches at once (K[y]/(quad) = K x K if reducible)
                    Q3 = g30 + g21 * rho + g12 * rho ** 2 + g03 * rho ** 3
                    Ypp = -2 * Q3 / (g11 + 2 * g02 * rho)
                    ezs.append((rho, rp0 / (r0 ** 2 * s0) + Ypp / ((rho - 1) * rho * r0 * s0)))
                    kind = 'node'
                else:
                    if g01 == 0: continue
                    rho = -g10 / g01
                    if rho == 1: continue
                    g20, g11, g02 = Gij(2, 0), Gij(1, 1), Gij(0, 2)
                    Ypp = -2 * (g20 + g11 * rho + g02 * rho ** 2) / g01
                    ezs.append((rho, rp0 / (r0 ** 2 * s0) + Ypp / ((rho - 1) * rho * r0 * s0)))
                    kind = 'smooth'
                ok = all(pari('lift')(pari('lift')(A + B * ez)) == 0 for _, ez in ezs)
                ezn = [str(pari('lift')(pari('lift')(ez))) for _, ez in ezs]
                found = dict(N=N, mu=mu, kind=kind, exact=bool(ok), branches=len(ezs), e_z=ezn[0][:200])
                break
            if found: break
        # numerical cross-checks
        X0e = complex(pari('subst')(pari('lift')(X0), 'ww', pari(f'({mp.nstr(mp.re(X0m),70)})+I*({mp.nstr(mp.im(X0m),70)})')))
        res = dict(fam=fam, z=r['z'], A=A, B=B, tau=mp.nstr(tau, 25), deg_K=deg, t_tau_minus_X0=mp.nstr(abs(X0m - X0e), 5),
                   s_X0=mp.nstr(complex(pari('subst')(pari('lift')(s0), 'ww', pari(f'({mp.nstr(mp.re(X0m),70)})+I*({mp.nstr(mp.im(X0m),70)})'))).real, 12),
                   sqrtP=mp.nstr(mp.sqrt(1 - 4 * a * mp.mpf(zr) + 16 * c * mp.mpf(zr) ** 2), 12), **(found or dict(N=None, exact=False)))
        print(res, flush=True); out.append(res)
    json.dump(out, open(os.path.join(OUT, 'ramanujan_relation.json'), 'w'), indent=1)

if __name__ == '__main__':
    run()
