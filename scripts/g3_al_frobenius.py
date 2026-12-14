"""(G3) at every ordinary prime: the Frobenius moves the CM point by an Atkin-Lehner map (Lemma lem:ALfrob).

For a C-family (a,b,c) with P(x) = 1-4ax+16cx^2, the function s = 2(theta_q x)^2/(x g) = sqrt(P(x)) is a modular
function on Gamma_0(N) with the Atkin-Lehner signs of g.  Hence, at a CM point z with x(z) rational and p ordinary,
    eps_p := (AL sign of g at the AL element realising Frob_p on the fibre x = z) = (P(z)/p),
and the twist that enters the unfolding is eta_p = chi_fam(p) * eps_p, chi_fam = character of the two-term ASD
congruence (Observation obs:asdall).  (G3) needs eta_p = 1 at every ordinary p.  This script checks:
 (a) every series z of the six C-families: the primes with H(z) == 0 mod p (supersingular, H = Hasse invariant)
     are exactly the primes inert in Q(sqrt(D_fam P(z))), 7 <= p < PMAX.  So eta_p = 1 <=> p ordinary, and
     K_z = Q(sqrt(D_fam P(z))).
 (b) (10,3,9): the AL element W with t^p = W(t) on a root t of x(t) = z (mod p) has g-sign (P(z)/p).
 (c) every series with rational W: C/T0 == +1 (mod p) at every ordinary p < PMAX2, split by eps_p = +-1.
 (d) evenness of 1/x at a pole of x (the residue of g lies in the Tate line): ratio c3/c2 of the Taylor
     coefficients of 1/x in the disc coordinate at the pole.
Usage: python3 g3_al_frobenius.py [PMAX] [PMAX2]   (cypari2; writes data/anomalous/g3_al_frobenius.json)"""
import json, os, sys
from math import gcd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p3_modp_xsweep as X
from fractions import Fraction as Fr
pk = X.pk
DFAM = {'6A': 1, '(10,3,9)': -3, 'L5': 1, 'L8': -4, '(17,6,72)': -3, 'L9': -3}

def core(n):
    n = Fr(n); m = n.numerator * n.denominator
    return int(pk(f'core({m})'))

def fund(d):
    return d if d % 4 == 1 else 4 * d

def all_series():
    out = []
    for r in json.load(open(os.path.join(HERE, '..', 'data', 'anomalous', 'fit_cm.json'))):
        fam = next((k for k in X.FAMS if r['fam'].startswith(k) or r['fam'] == k), None)
        if fam: out.append((fam, r['z']))
    return out

def hasse_zero(fam, p, z):
    a, b, c = X.FAMS[fam]; zz = Fr(z)
    if zz.denominator % p == 0: return None
    zp = zz.numerator * pow(zz.denominator, -1, p) % p
    u = [1, b % p]
    for n in range(1, p - 1):
        u.append(((a * n * n + a * n + b) * u[n] - c * n * n * u[n - 1]) * pow((n + 1) ** 2, -1, p) % p)
    H, bn = 0, 1
    for n in range(p):
        H = (H + bn * u[n] * pow(zp, n, p)) % p
        bn = bn * 2 * (2 * n + 1) * pow(n + 1, -1, p) % p if n + 1 < p else 0
    return H == 0

def part_a(pmax):
    res = {}
    for fam, z in all_series():
        a, b, c = X.FAMS[fam]; zz = Fr(z); Pz = 1 - 4 * a * zz + 16 * c * zz * zz
        d = core(DFAM[fam] * Pz); D = fund(d) if d != 1 else 1
        bad, nss, nord = [], 0, 0
        for p in [int(x) for x in pk(f'primes([7,{pmax}])')]:
            if (c * Pz.numerator * Pz.denominator * zz.numerator * zz.denominator * D) % p == 0: continue
            hz = hasse_zero(fam, p, z)
            if hz is None: continue
            inert = int(pk(f'kronecker({D},{p})')) == -1
            nss += hz; nord += (not hz)
            if hz != inert: bad.append(p)
        res[f'{fam} {z}'] = {'D_K': D, 'ss': nss, 'ord': nord, 'mismatch': bad}
        print('(a)', fam, z, 'K_z = Q(sqrt', D, ')  ss', nss, 'ord', nord, 'mismatches', bad, flush=True)
    return res

W = {'W2': '(1-T)/(1-9*T)', 'W3': '1/(9*T)', 'W6': '(1-9*T)/(9*(1-T))'}
SIGN = {'id': 1, 'W2': -1, 'W3': 1, 'W6': -1}
def part_b(pmax):
    out = {}
    for fam, z in all_series():
        if fam != '(10,3,9)': continue
        zz = Fr(z); Pz = 1 - 40 * zz + 144 * zz * zz; tally = {}
        pk(f'num=numerator(T*(1-T)*(1-9*T)-({z})*(1-9*T^2)^2)')
        for p in [int(x) for x in pk(f'primes([7,{pmax}])')]:
            if (Pz.numerator * Pz.denominator * zz.numerator * zz.denominator) % p == 0: continue
            pk(f'fa=factormod(num,{p})[,1]; f1=fa[1]; d=poldegree(f1); ff=ffgen(f1,\'a); r=ff;')
            got = None
            if int(pk('d')) == 1: got = 'id'
            else:
                for nm, e in W.items():
                    if pk(f'r^{p}==subst({e},T,r)'): got = nm; break
            leg = int(pk(f'kronecker({Pz.numerator*Pz.denominator},{p})'))
            ok = got is not None and SIGN[got] == leg
            tally.setdefault('ok' if ok else 'bad', []).append(p)
        out[z] = {k: len(v) if k == 'ok' else v for k, v in tally.items()}
        print('(b)', z, out[z], flush=True)
    return out

def part_c(pmax):
    out = {}
    S = X.series_list()
    for p in [int(x) for x in pk(f'primes([7,{pmax}])')]:
        for fam in X.FAMS:
            ss = [s for s in S if s[0] == fam]
            if not ss or X.FAMS[fam][2] % p == 0: continue
            X.build(fam, p, p + 40)
            a, b, c = X.FAMS[fam]
            for _, z, B, Wd in ss:
                r = X.ratio(fam, p, z, B, Wd)
                if not isinstance(r, int): continue
                zz = Fr(z); Pz = 1 - 4 * a * zz + 16 * c * zz * zz
                e = int(pk(f'kronecker({Pz.numerator*Pz.denominator},{p})'))
                k = f'{fam} {z}'; o = out.setdefault(k, {'+1 eps=+1': 0, '+1 eps=-1': 0, 'other': []})
                if r == 1: o['+1 eps=+1' if e == 1 else '+1 eps=-1'] += 1
                else: o['other'].append((p, r))
    for k, v in out.items(): print('(c)', k, v)
    return out

# (d) Hauptmodul evenness at the pole of x: find tau_u, expand 1/x in zeta = (tau-w)/(tau-wbar).
POLE = {'6A': (6, -8), '(10,3,9)': (6, -3), 'L5': (5, -4), 'L8': (8, -32), '(17,6,72)': (12, -96), 'L9': (36, -144)}
def part_d():
    pk.set_real_precision(60); out = {}
    for fam, (N, D) in POLE.items():
        a, b, c = X.FAMS[fam]
        pk(f'[F0,F1]=mirror({a},{b},{c},400); ix=1/subst(serreverse(X*exp(F1/F0)),X,q); ixs=truncate(ix*q)')
        best = None
        for A in range(1, 4 * N + 1):
            if (abs(D) ** 0.5) / (2 * A) < 0.15: continue
            for B in range(-A, A + 1):
                if (B * B - D) % (4 * A): continue
                tau = f'(-({B})+sqrt({D}))/(2*{A})'
                v = float(pk(f'my(Q=exp(2*Pi*I*{tau})); abs(subst(ixs,q,Q)/Q)'))
                if best is None or v < best[0]: best = (v, tau)
        v, tau = best
        pk(f'w={tau}; K=32; rr=0.02; cf=vector(6,n,sum(k=0,K-1,my(e=exp(2*Pi*I*k/K),zt=rr*e,t=(w-conj(w)*zt)/(1-zt)); my(Q=exp(2*Pi*I*t)); subst(ixs,q,Q)/Q*e^(-(n-1)))/K/rr^(n-1))')
        cf = [complex(pk(f'cf[{n}]')) for n in range(1, 6)]
        out[fam] = {'tau_u': str(pk('w')), '|1/x(tau_u)|': v, '|c0|,|c1|': [abs(cf[0]), abs(cf[1])], '|c3/c2|': abs(cf[3] / cf[2])}
        print('(d)', fam, out[fam], flush=True)
    return out

if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    pmax2 = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    R = {'d': part_d(), 'b': part_b(pmax), 'a': part_a(pmax), 'c': part_c(pmax2)}
    json.dump(R, open(os.path.join(HERE, '..', 'data', 'anomalous', 'g3_al_frobenius.json'), 'w'), indent=1, default=str)
