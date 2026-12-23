"""Fit the hat-Y laws hat Y == Q_z + ((4c_z/b+B)/4) chi L (mod p) for the eleven series by lattice reduction."""
import sys, itertools
from common import *
from series import SER, data, admissible
from fpylll import IntegerMatrix, LLL


def sunit_orbits(S, emax):
    """Rational t with t and 1-t S-units (|exponents| <= emax), one per orbit of t->1-t, 1/t."""
    gens = [-1] + S
    cand = set()
    for ex in itertools.product(range(-emax, emax + 1), repeat=len(S)):
        for sg in (1, -1):
            t = Fr(sg)
            for l, e in zip(S, ex): t *= Fr(l) ** e
            if t in (0, 1): continue
            r = 1 - t
            n, d = abs(r.numerator), r.denominator
            for l in S:
                while n % l == 0: n //= l
                while d % l == 0: d //= l
            if n == 1 and d == 1: cand.add(t)
    orbs = []; seen = set()
    for t in sorted(cand, key=lambda x: (abs(x.numerator) + x.denominator, x)):
        if t in seen: continue
        o = {t, 1 - t, 1 / t, 1 / (1 - t), (t - 1) / t, t / (t - 1)}
        seen |= o; orbs.append(t)
    return orbs


def features(S, orbs, p):
    q = {l: fq(l, p, p) for l in S}
    f = {}
    for l1, l2 in itertools.combinations_with_replacement(S, 2):
        f[('q', l1, l2)] = q[l1] * q[l2] % p
    for t in orbs:
        f[('Li', t)] = Li2(t, p)
    return f


def fit(ser, S, emax=3, nfit=int(__import__("os").environ.get("NFIT","60")), PMAX=int(__import__("os").environ.get("PMAXF","500")), W=10 ** 12):
    fam, z, A, B, cz, Wd = ser
    a, b, c = FAM[fam]
    orbs = sunit_orbits(S, emax)
    pr = [p for p in primes(29, PMAX) if admissible(ser, p) and all(l % p for l in S)]
    rows = []
    for p in pr:
        D = data(ser, p)
        y = (D['Yh'] - md((4 * cz / b + B) / 4, p) * D['chi'] * D['L']) % p
        rows.append((p, features(S, orbs, p), y))
    keys = list(rows[0][1].keys())
    fitr, test = rows[:nfit], rows[nfit:]
    Mod = 1
    for p, _, _ in fitr: Mod *= p
    def crt(vals):
        x = 0
        for (p, _, _), v in zip(fitr, vals):
            Mi = Mod // p
            x = (x + v * Mi * pow(Mi, -1, p)) % Mod
        return x
    colsF = [crt([r[1][k] for r in fitr]) for k in keys]
    colY = crt([r[2] for r in fitr])
    n = len(keys) + 1
    B_ = []
    allc = colsF + [colY]
    for i in range(n):
        row = [0] * n + [W * allc[i]]
        row[i] = 1
        B_.append(row)
    B_.append([0] * n + [W * Mod])
    Mx = IntegerMatrix.from_matrix(B_)
    LLL.reduction(Mx)
    best = None
    for r in [list(Mx[i]) for i in range(Mx.nrows)]:
        if r[-1] != 0 or r[n - 1] == 0: continue
        cand = {k: Fr(-r[i], r[n - 1]) for i, k in enumerate(keys) if r[i]}
        if any(p in [l for l in primes(2, 1000) if x.denominator % l == 0] for x in cand.values() for p, _, _ in rows[:0]): continue
        try:
            good = all((sum(md(v, p) * f[k] for k, v in cand.items()) - y) % p == 0 for p, f, y in rows)
        except ValueError:
            good = False
        if good and (best is None or sum(abs(x.numerator) + x.denominator for x in cand.values()) < sum(abs(x.numerator) + x.denominator for x in best.values())):
            best = cand
    return best, len(rows), len(keys)


if __name__ == '__main__':
    idx = [int(x) for x in sys.argv[1].split(',')]
    S = [int(x) for x in sys.argv[2].split(',')]
    emax = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    for i in idx:
        best, nr, nk = fit(SER[i], S, emax)
        print(SER[i][0], SER[i][1], f'{nk} features, {nr} primes:', best)
