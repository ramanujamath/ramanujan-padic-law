"""The p^2 law of the six real-quadratic Legendre-type series, with W_z found from the local terms (round 27).

For the series 55, 56, 59, 60, 62, 64 (and 53 as control) the Tate extension E_z of the Coleman chain is twisted by
chi_m with F = Q(sqrt m) real, and Lemma lem:kummertw gives
    kappa L(tau_z) = sum_l e_l b_p(pi_l) + y_p b_p(u_m),
with pi_l a generator of a prime of F above each split l in S, u_m the fundamental unit, and |e_l| = 2 |c_l sqrt m| fixed by
the local terms of scripts/leg_g1z_local.py and scripts/leg54_g1z_at2.py (data/anomalous/outside/leg_g1z_local.json,
leg54_g1z_at2.json).  Before this round no fit of the p^2 coefficient was known for 55, 59, 60, 62, 64 (fit_p2.json has
status 149/526 to 150/526 for them: the fitted basis did not contain the right elements).

Here: X_p is computed exactly from the good-side sum Sigma_p (scripts/leg_goodside_classical.py; the identity
Sigma_p == (-lam/(8 c z mu)) eps_p ((1-lam z)/p) X_p is proved, prop:legtransport and cor:rholeg), and the unknown
exponents (e_l, y) are solved for by lattice reduction from the congruences
    chi_D(p) X_p == sum_l e_l b_p(pi_l) + y b_p(u_m)   (mod p)
at the first 30 primes, then checked at all primes 23 <= p < PMAX.  b_p(alpha) is the coefficient of sqrt m in
(alpha^{p^2-1} - 1)/p modulo p (qlog in leg_goodside_classical.py).

Usage: python3 scripts/leg_twisted_fits.py [PMAX]   -> data/anomalous/outside/leg_twisted_fits.json
"""
import sys, os, json
from fractions import Fraction as Fr
import sympy as sp
from sympy.ntheory.modular import crt
import cypari2

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import leg_goodside_classical as G

pari = cypari2.Pari()
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
# series -> (m, fundamental unit (u, v) = u + v sqrt m, {l: generator of norm +-l (u, v)}, |e_l| from (B))
CASES = {
    53: (3, (Fr(2), Fr(1)), {}, {}),
    55: (7, (Fr(8), Fr(3)), {3: (Fr(2), Fr(1))}, {3: Fr(1, 2)}),
    56: (2, (Fr(1), Fr(1)), {}, {}),
    59: (17, (Fr(4), Fr(1)), {2: (Fr(3, 2), Fr(1, 2))}, {2: Fr(36)}),
    60: (5, (Fr(1, 2), Fr(1, 2)), {11: (Fr(4), Fr(1))}, {11: Fr(36, 25)}),
    62: (41, (Fr(32), Fr(5)), {2: (Fr(7, 2), Fr(1, 2)), 5: (Fr(6), Fr(1))}, {2: Fr(36), 5: Fr(72)}),
    64: (89, (Fr(500), Fr(53)), {2: (Fr(19, 2), Fr(1, 2)), 53: (Fr(29, 2), Fr(1, 2))}, {2: Fr(108), 53: Fr(72)}),
}


def Xp(i, p):
    f, z, A, B, D, c, lam, w0, al, be, a0, b0, mu = G.setup(i)
    eps = sp.kronecker_symbol(-4 if f == 'L32' else -3, p)
    leg = sp.jacobi_symbol(G.md(1 - lam * z, p), p)
    K = G.md(Fr(-lam) / (8 * c * z * mu), p)
    return G.Sigma(i, p) * pow(K * eps * leg, -1, p) % p, D


def norm(m, e): return e[0] ** 2 - m * e[1] ** 2


def elem(m, l):
    """the first u + v sqrt m (v >= 1 minimal, then u >= 0 minimal; half-integers allowed for m = 1 mod 4) of norm +-l"""
    for v in range(1, 400):
        for u in range(0, 4000):
            if u * u - m * v * v in (l, -l): return (Fr(u), Fr(v))
            if m % 4 == 1 and u % 2 == v % 2 == 1 and u * u - m * v * v in (4 * l, -4 * l): return (Fr(u, 2), Fr(v, 2))


def main(PMAX=int(sys.argv[1]) if len(sys.argv) > 1 else 700):
    out = {}
    for i, (m, U, pis, eabs) in CASES.items():
        f, z, *_ = G.setup(i)
        assert norm(m, U) in (1, -1), (i, U)
        pis = {l: elem(m, l) for l in pis}
        for l, e in pis.items(): assert norm(m, e) in (l, -l), (i, l, e)
        basis = [U] + [pis[l] for l in sorted(pis)]
        rows = []
        for p in sp.primerange(23, PMAX):
            if any(x % p == 0 for x in (z.numerator, z.denominator, m)) or p in pis: continue
            try:
                X, D = Xp(i, p)
            except (ValueError, AssertionError, ZeroDivisionError):
                continue
            r = X * sp.kronecker_symbol(D, p) % p
            bs = [G.qlog(m, e, p) for e in basis]
            if None in bs: continue
            rows.append((p, r, bs))
        k = len(basis); use = rows[:30]; M = 1
        for p, _, _ in use: M *= p
        cvec = []
        for j in range(k + 1):
            a, _ = crt([p for p, _, _ in use], [(bs[j] if j < k else -r) % p for p, r, bs in use]); cvec.append(int(a))
        Wt = 10 ** 60
        rowsL = [[1 if a == b else 0 for b in range(k + 1)] + [cvec[a] * Wt] for a in range(k + 1)] + [[0] * (k + 1) + [M * Wt]]
        Bm = pari.matrix(k + 2, k + 2, [x for row in rowsL for x in row])
        R = pari.mattranspose(Bm) * pari.qflll(pari.mattranspose(Bm))
        sol = None
        for col in range(k + 2):
            v = [int(R[a, col]) for a in range(k + 2)]
            if v[-1] == 0 and v[k] != 0: sol = [Fr(v[j], v[k]) for j in range(k)]; break
        ok = tot = 0
        for p, r, bs in rows:
            if any(s.denominator % p == 0 for s in sol): continue
            tot += 1; ok += (sum(G.md(s, p) * bs[j] for j, s in enumerate(sol)) - r) % p == 0
        y = sol[0]; exps = {l: sol[1 + j] for j, l in enumerate(sorted(pis))}
        bmatch = all(abs(exps[l]) == eabs[l] for l in pis)
        out[i] = {'z': str(z), 'm': m, 'unit': f'{U[0]}+{U[1]}*sqrt({m})', 'unit_exponent_y': str(y),
                  'primes': {str(l): {'generator': f'{pis[l][0]}+{pis[l][1]}*sqrt({m})', 'exponent': str(exps[l]),
                                      'abs_exponent_from_local_term': str(eabs[l])} for l in pis},
                  'checked': f'{ok}/{tot}', 'prime_exponents_match_local_terms': bmatch}
        print(i, out[i], flush=True)
    with open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'leg_twisted_fits.json'), 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
