#!/usr/bin/env python3
"""L8 at 1/800 (lem:L8m800cusp): the cusp form C = theta_{N(-1)} - sigma^* theta_{N(-1)} of the see-saw, its splitting
C = C_6 + C_2 by the isometries u in U_1 (multiplication by units of O_c = Z[sqrt-8] with N(u) = 1 mod 96), and the
intertwiners A_6, A_2 with C_6 = A_6 vartheta(tau, +-L_6), C_2 = A_2 vartheta(tau, +-L_2), where L_6 = (8 O_F, Nm/8),
F = Q(sqrt6), and L_2 = (12 O_F, Nm/12), F = Q(sqrt2), and vartheta is Hecke's theta function as in Charollois-Li (2.4.3).
N(-1) = 3<1,8> with A_N = Z/6 x Z/48, (a,b) <-> beta = -b + a sqrt-8 in O_c / 12 sqrt-2 O_c; sigma from seesaw_gluing_800.py.
Checks: (1) C = C_6 + C_2 and C has no constant term, to q^E; (2) A Weil-equivariant: A rho_L(S) = rho_{N(-1)}(S) A in exact
arithmetic in Q(zeta_96) (A rho_L(T) = rho_{N(-1)}(T) A holds since A only joins components with Q(alpha) = Q(h) mod 1);
(3) C_6 - A_6 vartheta and C_2 - A_2 vartheta vanish to q^E; with (2) and the bound 1/12 for vector-valued forms this is an
identity. Also prints the restriction to U_1 of the ray class characters of Q(sqrt-2) that occur (modulus 24 sqrt-2).
Usage: python3 seesaw_cusp_800.py  -> data/anomalous/families/motz/l8_800_seesaw_cusp.txt, l8_800_seesaw_A.json"""
import math, collections, json, os, itertools
from fractions import Fraction as Fr
import sympy as sp

E96 = 96 * 40      # q-expansions to q^40
# ---------- definite side
def thetaN(E):
    th = collections.defaultdict(collections.Counter)
    for X in range(-int(math.isqrt(E // 8)) - 1, int(math.isqrt(E // 8)) + 2):
        for Y in range(-int(math.isqrt(E)) - 1, int(math.isqrt(E)) + 2):
            e = 8 * X * X + Y * Y
            if e <= E: th[(X % 6, Y % 48)][e] += 1
    return th
def mulu(u, al):
    x, y = u; a, b = al
    return ((x * a - y * b) % 6, (x * b + 8 * y * a) % 48)
def sigma(al): a, b = al; return ((5 * a + 3 * b) % 6, (24 * a + 43 * b) % 48)
U1 = [(1, 0), (5, 3), (11, 3), (17, 0), (31, 0), (37, 3), (43, 3), (47, 0)]     # x + y sqrt-8, x^2 + 8y^2 = 1 mod 96
OM6 = [1, -1, 1, -1, -1, 1, -1, 1]; OM2 = [1, -1, -1, 1, 1, -1, -1, 1]
ALL = [(a, b) for a in range(6) for b in range(48)]
def sub(X, Y, cx=1, cy=1):
    out = {}
    for k in set(X) | set(Y):
        c = collections.Counter()
        for e, v in X.get(k, {}).items(): c[e] += cx * v
        for e, v in Y.get(k, {}).items(): c[e] -= cy * v
        c = collections.Counter({e: v for e, v in c.items() if v})
        if c: out[k] = c
    return out
def proj(X, om):   # 8 P_om X
    out = {}
    for al in ALL:
        c = collections.Counter()
        for u, w in zip(U1, om):
            for e, v in X.get(mulu(u, al), {}).items(): c[e] += w * v
        c = collections.Counter({e: v for e, v in c.items() if v})
        if c: out[al] = c
    return out
# ---------- Hecke theta functions of L = (M O_F, Nm/M), F = Q(sqrt d), lambda = mu/(2 sqrt d), class of mu mod 2 sqrt d M O_F
class CL20:
    EPS = {2: (3, 2), 6: (5, 2)}
    def __init__(self, d, M):
        self.d, self.M = d, M; self.mod = (2 * d * M, 2 * M); self.eps = self.EPS[d]
        self.ef = self.eps[0] + self.eps[1] * math.sqrt(d)
        k, e = 1, self.eps
        while self.red(e) != (1, 0): e = self.mul(e, self.eps); k += 1
        self.k = k
    def mul(self, a, b): return (a[0] * b[0] + self.d * a[1] * b[1], a[0] * b[1] + a[1] * b[0])
    def red(self, m): return (m[0] % self.mod[0], m[1] % self.mod[1])
    def orbit(self, h):
        o = [h]; x = self.red(self.mul(h, self.eps))
        while x != h: o.append(x); x = self.red(self.mul(x, self.eps))
        return o
    def canon(self, h):
        o = self.orbit(h); mo = self.orbit(self.red((-h[0], -h[1])))
        if set(o) == set(mo): return min(o), 0
        return (min(o), 1) if min(o) < min(mo) else (min(mo), -1)
    def thetas(self, E):
        d, M = self.d, self.M; sd = math.sqrt(d); NB = E * d * M // 24
        res = {1: collections.defaultdict(collections.Counter), -1: collections.defaultdict(collections.Counter)}
        U = int((self.ef + 1) * math.sqrt(NB) / 2) + 2; V = int((self.ef + 1) * math.sqrt(NB) / (2 * sd)) + 2
        cache = {}
        for u in range(-U, U + 1):
            for v in range(-V, V + 1):
                n = u * u - d * v * v
                if n == 0 or abs(n) > NB or (24 * n) % (d * M): continue
                a, b = abs(u + v * sd), abs(u - v * sd)
                if not (1 - 1e-12 <= a / b < self.ef ** 2 * (1 - 1e-12)): continue
                sg = 1 if u + v * sd > 0 else -1
                h = self.red((u, v))
                if h not in cache: cache[h] = self.canon(h)
                rep, s = cache[h]
                if s == 0: continue
                e = -24 * n // (d * M)
                if n < 0: res[1][rep][e] += s * sg          # vartheta(tau, L): Q(lambda) = -N(mu)/(4dM) > 0
                else: res[-1][rep][-e] += s * sg            # vartheta(tau, -L)
        return res      # res[s][rep] = 2 * sum over mu in the eps-fundamental domain with class in the eps-orbit of rep
def solve_A(L, Cp):
    T = L.thetas(E96)
    cols_by_class = collections.defaultdict(list)
    for sg in (1, -1):
        for rep, c in T[sg].items():
            if c: cols_by_class[next(iter(c)) % 96].append((sg, rep))
    A = {}
    for al, c in sorted(Cp.items()):
        e0 = next(iter(c)) % 96; cols = cols_by_class[e0]; exps = list(range(e0, E96 + 1, 96))
        Mx = sp.Matrix([[L.k * T[sg][rep].get(e, 0) for (sg, rep) in cols] for e in exps])
        y = sp.Matrix([sp.Rational(c.get(e, 0), 8) for e in exps])
        sol, params = Mx.gauss_jordan_solve(y); xp = sol.subs({p: 0 for p in params}); Nsp = Mx.nullspace()
        W = sp.diag(*[2 * len(L.orbit(rep)) for (sg, rep) in cols])
        if Nsp:
            Nm = sp.Matrix.hstack(*Nsp); xp = xp - Nm * (Nm.T * W * Nm).inv() * Nm.T * W * xp   # minimal norm
        assert (Mx * xp - y).is_zero_matrix
        row = {}
        for i, (sg, rep) in enumerate(cols):
            x = Fr(int(xp[i].p), int(xp[i].q))
            if x == 0: continue
            for h in L.orbit(rep): row[(sg, h)] = row.get((sg, h), 0) + x
            for h in L.orbit(L.red((-rep[0], -rep[1]))): row[(sg, h)] = row.get((sg, h), 0) - x
        A[al] = {k: v for k, v in row.items() if v}
    return A, T
# exact arithmetic in Q(zeta_96): Phi_96 = x^32 - x^16 + 1, x^48 = -1
def red96(poly):
    out = [Fr(0)] * 32
    for e, c in poly.items():
        e %= 96; s = 1
        if e >= 48: e -= 48; s = -1
        if e < 32: out[e] += s * c
        else: out[e - 16] += s * c; out[e - 32] -= s * c     # x^e = x^(e-16) - x^(e-32)
    return out
def check_S(L, A):
    """exact: A rho_{sL}(S) = rho_{N(-1)}(S) A, multiplied by sqrt|L*/L| = 2M sqrt d."""
    d, M = L.d, L.M; f = 96 // (2 * d * M)
    hs = [(u, v) for u in range(L.mod[0]) for v in range(L.mod[1])]
    cols = collections.defaultdict(dict)
    for al, r in A.items():
        for (s, h), x in r.items(): cols[(s, h)][al] = x
    # factor -i (M/6) sqrt(d/2): d=6: (4/3) sqrt3, sqrt3 = z^8 + z^88 ; d=2: 2.  -i = z^72
    if d == 6: fac = {72 + 8: Fr(4, 3), 72 + 88: Fr(4, 3)}
    else: fac = {72: Fr(M, 6)}
    bad = 0; maxchk = 0
    for al in ALL:
        row = A.get(al, {})
        for s in (1, -1):
            for dl in hs:
                lhs = collections.Counter()
                for (s2, h), x in row.items():
                    if s2 != s: continue
                    lhs[s * f * (h[0] * dl[0] - d * h[1] * dl[1])] += x       # e(-B_{sL}(h, delta)), B_L = -(uu'-d vv')/(2dM)
                rhs0 = collections.Counter()
                for be, x in cols.get((s, dl), {}).items():
                    rhs0[-2 * (8 * al[0] * be[0] + al[1] * be[1])] += x          # e(-(alpha,beta)), (alpha,beta) = (8aa'+bb')/48
                rhs = collections.Counter()
                for e1, c1 in rhs0.items():
                    for e2, c2 in fac.items(): rhs[e1 + e2] += c1 * c2
                if not lhs and not rhs: continue
                maxchk += 1
                diff = red96(lhs); r2 = red96(rhs)
                if any(a != b for a, b in zip(diff, r2)): bad += 1
    return bad, maxchk
def check_T(L, A):
    bad = 0
    for al, r in A.items():
        qa = Fr(al[0] ** 2, 12) + Fr(al[1] ** 2, 96)
        for (s, h), x in r.items():
            qh = Fr(-(h[0] ** 2 - L.d * h[1] ** 2), 4 * L.d * L.M)
            if (qa - s * qh) % 1 != 0: bad += 1
    return bad
def apply_A(L, A, T):
    out = {}
    for al, r in A.items():
        c = collections.Counter()
        for (s, h), x in r.items():
            rep, sg = L.canon(h)
            if sg == 0: continue
            for e, v in T[s].get(rep, {}).items(): c[e] += x * sg * Fr(L.k, 2 * len(L.orbit(rep))) * v   # vartheta_h = (k/|O_h|) S_h
        out[al] = collections.Counter({e: v for e, v in c.items() if v})
    return out

if __name__ == '__main__':
    out = []
    th = thetaN(E96)
    C = sub(th, {al: th[sigma(al)] for al in ALL})
    out.append(f'C = theta_N(-1) - sigma^* theta_N(-1): {len(C)} nonzero components; constant terms: {sum(c.get(0, 0) != 0 for c in C.values())}')
    C6, C2 = proj(C, OM6), proj(C, OM2)
    R = sub(sub({k: collections.Counter({e: 8 * v for e, v in c.items()}) for k, c in C.items()}, C6), C2)
    out.append(f'8C - 8P_6 C - 8P_2 C: {len(R)} nonzero components up to q^{E96 // 96}')
    out.append(f'U_1 = {U1} (x + y sqrt-8); omega_6 = {OM6}, omega_2 = {OM2}')
    res = {}
    for d, M, Cp in ((6, 8, C6), (2, 12, C2)):
        L = CL20(d, M); A, T = solve_A(L, Cp)
        dens = sorted({x.denominator for r in A.values() for x in r.values()})
        bS, nS = check_S(L, A); bT = check_T(L, A)
        Av = apply_A(L, A, T)
        diff = sum(1 for al in ALL if collections.Counter({e: Fr(v, 8) for e, v in Cp.get(al, {}).items()}) != Av.get(al, collections.Counter()))
        signs = sorted({s for r in A.values() for (s, h) in r})
        out.append(f'F = Q(sqrt{d}), L = ({M} O_F, Nm/{M}): |L*/L| = {4 * d * M * M}, eps_L = eps^{L.k}; A has {sum(len(r) for r in A.values())} nonzero entries, '
                   f'denominators {dens}, uses vartheta(tau, sL) for s in {signs}')
        out.append(f'  exact check A rho(S) = rho_N(-1)(S) A in Q(zeta_96): {("agrees at all %d positions with a nonzero term" % nS) if bS == 0 else ("%d FAILURES" % bS)}; T-compatibility failures: {bT}')
        out.append(f'  components where P C - A vartheta != 0 up to q^{E96 // 96}: {diff}')
        res[f'd{d}'] = {str(al): {f'{s}|{h[0]}|{h[1]}': str(x) for (s, h), x in r.items()} for al, r in A.items()}
    base = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../data/anomalous/families/motz/')
    json.dump(res, open(base + 'l8_800_seesaw_A.json', 'w'))
    open(base + 'l8_800_seesaw_cusp.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
