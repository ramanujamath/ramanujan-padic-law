"""(17,6,72), rem:f72Elimit(2): the cubic alpha_p of (DL_p) factors as (w+1)(2w+1)(a_p + kappa_p w) mod p^4 with
kappa_p in p^3 Z_p.  This script recomputes a_p, kappa_p from the case m = 1 (h_p from m = 2) with f72_DL_fast.py at
11 <= p < 400, checks the factorization and a_p/p^2 == 20 H^(2)_{floor(p/3)} mod p, and runs an LLL search (fpylll) for a
relation  n_0 kappa_p/p^3 == sum n_i b_i (mod p)  with small integers over the primes 17 <= p (first 45 of them), where
b_i runs over B_{p-3}, a_p/p^2, the next digit of a_p/p^2, q_p(2) a_p/p^2, q_p(3) a_p/p^2 and the cubic monomials in
q_p(2), q_p(3).  Result (2026-12-23): factorization at all 74 primes; no small relation (the reduced basis has
8-9 digit entries and its short vectors do not satisfy the congruences).  Output: data/anomalous/outside/f72_kappa_fit.txt.  Needs fpylll (pip install fpylll cysignals)."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f72_DL_fast import seq, mul, shift, vp, bmod, primes, K
from math import prod

a, b, c = 17, 6, 72


def alpha_h(p, M=2):
    E = 3 * M + 12
    mod = p ** E
    prec = E - 3 * M
    rp = seq(a, b, c, M * p + 1, p, p, E)
    r = seq(a, b, c, M + 1, 1, p, E)

    def cubic(m, h):
        C = shift([0, 0, 0, 1], m, mod)
        return [((1 if i == 0 else 0) + h * t) % mod for i, t in enumerate(C)]

    def resid(m, h):
        g = [1, 0, 0, h % mod]
        al = [(x - y) % mod for x, y in zip(mul(rp[p], g, mod), mul(cubic(1, h), r[1], mod))]
        res = [(x - y - z) % mod for x, y, z in
               zip(mul(rp[m * p], g, mod), mul(cubic(m, h), r[m], mod), mul(shift(al, m - 1, mod), r[m - 1], mod))]
        return res, al
    R0, _ = resid(2, 0)
    R1 = [(x - y) % mod for x, y in zip(resid(2, 1)[0], R0)]
    i = min(range(K), key=lambda i: vp(R1[i] % p ** prec, p, prec))
    v1 = vp(R1[i] % p ** prec, p, prec)
    hp = prec - v1
    h = (-(R0[i] // p ** v1) * pow(R1[i] // p ** v1, -1, p ** hp)) % p ** hp
    return h, [x % p ** 4 for x in resid(1, h)[1]]


def main():
    out = []
    lines = []
    for p in primes(11, 400):
        h, al = alpha_h(p)
        P4 = p ** 4
        a0 = al[0]
        kap = (al[1] - 3 * a0) % P4
        ok = (al[2] - 2 * a0 - 3 * kap) % P4 == 0 and (al[3] - 2 * kap) % P4 == 0 and kap % p ** 3 == 0
        H2 = sum(pow(k * k, -1, p) for k in range(1, p // 3 + 1)) % p
        lam = (a0 // p ** 2) % p
        d = dict(p=p, shape=ok, a_law=(lam - 20 * H2) % p == 0, kap=(kap // p ** 3) % p, lam=lam,
                 lam2=((a0 // p ** 2) % (p * p) - lam) // p % p, B=bmod(p),
                 q2=(pow(2, p - 1, p * p) - 1) // p % p, q3=(pow(3, p - 1, p * p) - 1) // p % p)
        out.append(d)
        lines.append('p=%d shape=%s a_p/p^2==20H2=%s kappa/p^3=%d a_p/p^2=%d' % (p, d['shape'], d['a_law'], d['kap'], lam))
    lines.append('factorization at all %d primes: %s' % (len(out), all(d['shape'] and d['a_law'] for d in out)))
    try:
        from fpylll import IntegerMatrix, LLL
        from sympy.ntheory.modular import crt
    except ImportError:
        lines.append('fpylll/sympy missing: lattice search skipped')
        print('\n'.join(lines))
        return
    use = [d for d in out if d['p'] >= 17][:45]
    ps = [d['p'] for d in use]
    Mod = prod(ps)
    basis = [('B', lambda d: d['B']), ('a/p^2', lambda d: d['lam']), ('next digit of a/p^2', lambda d: d['lam2']),
             ('q2 a/p^2', lambda d: d['q2'] * d['lam']), ('q3 a/p^2', lambda d: d['q3'] * d['lam']),
             ('q2^3', lambda d: d['q2'] ** 3), ('q3^3', lambda d: d['q3'] ** 3),
             ('q2^2 q3', lambda d: d['q2'] ** 2 * d['q3']), ('q2 q3^2', lambda d: d['q2'] * d['q3'] ** 2),
             ('-kappa/p^3', lambda d: -d['kap'])]
    cols = [int(crt(ps, [f(d) % d['p'] for d in use])[0]) for _, f in basis]
    k = len(cols)
    S = 10 ** 6
    rows = []
    for i in range(k):
        rw = [0] * (k + 1)
        rw[i] = 1
        rw[k] = cols[i] * S
        rows.append(rw)
    rows.append([0] * k + [Mod * S])
    A = IntegerMatrix.from_matrix(rows)
    LLL.reduction(A)
    lines.append('lattice search over %d primes 17<=p<=%d, columns: %s' % (len(ps), ps[-1], [n for n, _ in basis]))
    for i in range(3):
        lines.append('  short vector %d: %s' % (i, [A[i, j] for j in range(k + 1)]))
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
