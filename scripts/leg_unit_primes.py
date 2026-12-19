"""The unit exponent of the six real-quadratic Legendre-type series, prime by prime (thread 2026-12-19, prop:legprimes).

Same congruence as scripts/leg_twisted_fits.py,
    chi_D(p) X_p == sum_l e_l beta_p(pi_l) + y beta_p(u_m)   (mod p),
with the exponents e_l, y of data/anomalous/outside/leg_twisted_fits.json (cor:legremain) fixed, but with the good-side sum
Sigma_p computed directly modulo p (p-adic numbers with their valuation, to precision p^3), so that it runs to large p.
For each prime it records whether the congruence holds and whether beta_p(u_m) != 0 (mod p); at those primes,
under (Mot_z), p divides the numerator of y - y_table (prop:legprimes); split primes (ordinary, no extra input) are counted apart.
Usage: python3 scripts/leg_unit_primes.py [PMAX] [comma-separated series keys]  -> data/anomalous/outside/leg_unit_primes.json"""
import sys, os, json, math
from fractions import Fraction as Fr
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import leg_goodside_classical as G
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
class Pad:
    """x = p^v * u, u a unit modulo p^PREC (or x = 0)"""
    __slots__ = ('v', 'u')
    def __init__(s, v, u): s.v, s.u = v, u
def mk(n, p, M):
    if n == 0: return Pad(10**9, 0)
    v = 0
    while n % p == 0: n //= p; v += 1
    return Pad(v, n % M)
def pmul(a, b, M): return Pad(a.v + b.v, a.u*b.u % M)
def pinv(a, M): return Pad(-a.v, pow(a.u, -1, M))
def padd(a, b, p, M):
    if a.v > b.v: a, b = b, a
    if b.v >= 10**8: return a
    d = b.v - a.v
    s = (a.u + b.u*pow(p, d, M)) % M
    if s == 0: return Pad(10**9, 0)
    v = a.v
    while s % p == 0: s //= p; v += 1
    return Pad(v, s % M)
def frpad(x, p, M):
    x = Fr(x); return pmul(mk(x.numerator, p, M), pinv(mk(x.denominator, p, M), M), M)
def sigma_mod_p(i, p):
    f, z, A, B, D, c, lam, w0, al, be, a0, b0, mu = G.setup(i)
    M = p**3; K = 16 if f == 'L32' else 27
    W = frpad(w0, p, M); Kp = mk(K, p, M)
    g = Pad(0, 1); h = Pad(0, 1); E = Pad(10**9, 0); tot = Pad(10**9, 0); wk = Pad(0, 1); Kj = Pad(0, 1)
    for k in range((p - 1)//2 + 1):
        if k:
            if f == 'L32':
                r = frpad(Fr(2*(2*k - 1), k), p, M); g = pmul(g, pmul(r, pmul(r, r, M), M), M); h = pmul(h, pmul(r, r, M), M)
            else:
                r2 = frpad(Fr(2*(2*k - 1), k), p, M); r3 = pmul(mk(3*(3*k - 1)*(3*k - 2), p, M), pinv(mk(k*k, p, M), M), M)
                g = pmul(g, pmul(r2, r3, M), M); h = pmul(h, r3, M)
            Kj = pmul(Kj, Kp, M); wk = pmul(wk, W, M)
            e = pmul(Kj, pinv(pmul(mk(k*k, p, M), h, M), M), M); E = padd(E, e, p, M)
        term = pmul(pmul(mk(a0 + b0*k, p, M) if a0 + b0*k else Pad(10**9, 0), g, M), pmul(wk, E, M), M) if k else Pad(10**9, 0)
        if k and a0 + b0*k != 0: tot = padd(tot, term, p, M)
    if tot.v >= 10**8: return 0
    if tot.v < 0: raise ValueError('not p-integral')
    return 0 if tot.v > 0 else tot.u % p
def Xp(i, p):
    f, z, A, B, D, c, lam, w0, al, be, a0, b0, mu = G.setup(i)
    eps = sp.kronecker_symbol(-4 if f == 'L32' else -3, p)
    leg = sp.jacobi_symbol(G.md(1 - lam*z, p), p)
    K = G.md(Fr(-lam)/(8*c*z*mu), p)
    return sigma_mod_p(i, p)*pow(K*eps*leg, -1, p) % p, D
def parse(s):
    a, b = s.split('+'); return (Fr(a), Fr(b.split('*')[0]))
def main():
    fits = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'leg_twisted_fits.json')))
    out = {}
    keys = sys.argv[2].split(',') if len(sys.argv) > 2 else ['55', '56', '59', '60', '62', '64']
    for key in keys:
        d = fits[key]; i = int(key); m = d['m']; U = parse(d['unit']); y = Fr(d['unit_exponent_y'])
        pis = {int(l): (parse(v['generator']), Fr(v['exponent'])) for l, v in d['primes'].items()}
        f, z, *_ = G.setup(i)
        ok = bad = 0; nondeg = []; skipped = 0; logprod = 0.0; logsplit = 0.0; nsplit = 0
        for p in sp.primerange(23, PMAX):
            if any(x % p == 0 for x in (z.numerator, z.denominator, m)) or p in pis: skipped += 1; continue
            try: X, D = Xp(i, p)
            except (ValueError, ZeroDivisionError): skipped += 1; continue
            r = X*sp.kronecker_symbol(D, p) % p
            bu = G.qlog(m, U, p); bpi = {l: G.qlog(m, e, p) for l, (e, _) in pis.items()}
            if bu is None or None in bpi.values() or any(Fr(e).denominator % p == 0 for _, e in pis.values()) or y.denominator % p == 0:
                skipped += 1; continue
            rhs = (G.md(y, p)*bu + sum(G.md(e, p)*bpi[l] for l, (_, e) in pis.items())) % p
            if rhs == r:
                ok += 1
                if bu % p:
                    nondeg.append(p); logprod += math.log10(p)
                    if sp.kronecker_symbol(D, p) == 1: nsplit += 1; logsplit += math.log10(p)
            else: bad += 1
        out[key] = {'z': str(z), 'PMAX': PMAX, 'congruence_holds': ok, 'fails': bad, 'skipped': skipped,
                    'primes_with_beta_u_nonzero': len(nondeg), 'log10_product_of_those': round(logprod, 1),
                    'split_in_K_z_among_those': nsplit, 'log10_product_split': round(logsplit, 1)}
        print(key, out[key], flush=True)
    fn = os.environ.get('LEG_UNIT_PRIMES_OUT', os.path.join(ROOT, 'data', 'anomalous', 'outside', 'leg_unit_primes.json'))
    old = json.load(open(fn)) if os.path.exists(fn) else {}
    old.update(out)
    with open(fn, 'w') as fh: json.dump(old, fh, indent=1)
if __name__ == '__main__': main()
