"""
k2_lattice.py -- second elimination stage for K_2 O_F, F = Q(sqrt(-d)), d = 1,2 mod 4
(O_F = Z[w], w^2 = -d).

Given a set S of prime ideals with K_2 O_F inside K_2^S F (output of k2_tate.c), try
to remove an ideal v from S by the criterion

    U_1 = ker(beta),   U = U_{S'} (S' = S minus v),  beta: U -> k(v)^*, u -> u mod v,
    U_1 = < (1 + pi U) n U >,

which (Tate) makes  d_v : K_2^S / K_2^{S'} -> k(v)^*  bijective, so K_2 O_F lies in
K_2^{S'}.

Certificate: quotients a/(s b) with a, b in U n O_F, s = +-1, a = s b mod v,
v || (a - s b) and (a - s b) v^{-1} supported on S'.  Each lies in U_1.  Their valuation
vectors span V' inside the lattice L of valuation vectors of S'-units
(L = ker(Z^{S'} -> Cl), of index #Cl when S' generates Cl).  If
    [Z^{S'} : V'] = #Cl * (Nv - 1)/2      and beta is onto,
then val(U_1) = val(ker beta).  Since -1 is not in ker beta (Nv odd) the valuation
map is injective on ker beta, so U_1 = ker beta.
"""
import sys, math, json
import numpy as np
import flint

_P = None
def _pari():
    global _P
    if _P is None:
        import cypari2
        _P = cypari2.Pari()
        try: _P.allocatemem(2 * 10**9)
        except Exception: pass
    return _P


def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]


def tonelli(n, p):
    n %= p
    if p % 4 == 3: return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    M, c, t, R = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = tt * tt % p; i += 1
        b = pow(c, 1 << (M - i - 1), p)
        M, c, t, R = i, b * b % p, t * b * b % p, R * b % p
    assert R * R % p == n
    return R


class Field:
    def __init__(self, d, hcl, pmax, nsieve):
        self.d, self.hcl, self.pmax = d, hcl, pmax
        self.ideals = []            # (p, r, type, norm); type 1 split (w = r), 2 inert, 3 ramified
        self.idx = {}               # (p, r) -> index
        self.kind, self.root = {}, {}
        for p in primes_upto(pmax).tolist():
            md = (-d) % p
            if p == 2 or md == 0:
                self.kind[p] = 3; self._add(p, 0, 3, p)
            elif pow(md, (p - 1) // 2, p) == 1:
                self.kind[p] = 1
                r = tonelli(md, p); r = min(r, p - r)
                self.root[p] = r
                self._add(p, r, 1, p); self._add(p, p - r, 1, p)
            else:
                self.kind[p] = 2; self._add(p, 0, 2, p * p)
        spf = np.zeros(nsieve + 1, dtype=np.int32)
        for p in primes_upto(int(nsieve ** 0.5) + 1).tolist():
            m = spf[p * p::p]; m[m == 0] = p; spf[p * p::p] = m
        z = np.nonzero(spf == 0)[0]; spf[z] = z
        self.spf = spf

    def _add(self, p, r, t, n):
        self.idx[(p, r)] = len(self.ideals); self.ideals.append((p, r, t, n))

    def norm(self, a, b): return a * a + self.d * b * b

    def factorint(self, n):
        out = {}
        if n < len(self.spf):
            while n > 1:
                p = int(self.spf[n]); e = 0
                while n % p == 0: n //= p; e += 1
                out[p] = e
            return out
        p = 2
        while p * p <= n:
            if n % p == 0:
                e = 0
                while n % p == 0: n //= p; e += 1
                out[p] = e
            p += 1 if p == 2 else 2
        if n > 1: out[n] = out.get(n, 0) + 1
        return out

    def valuation(self, a, b):
        """dict ideal-index -> valuation of a + b w (nonzero); None if some prime > pmax divides."""
        out = {}
        for l, e in self.factorint(self.norm(a, b)).items():
            if l > self.pmax: return None
            k = self.kind[l]
            if k == 3: out[self.idx[(l, 0)]] = e
            elif k == 2: out[self.idx[(l, 0)]] = e // 2
            else:
                t = 0; aa, bb = a, b
                while aa % l == 0 and bb % l == 0: aa //= l; bb //= l; t += 1
                r = self.root[l]; vA = vB = t; rest = e - 2 * t
                if rest > 0:
                    if (aa + bb * r) % l == 0: vA += rest
                    else: vB += rest
                if vA: out[self.idx[(l, r)]] = vA
                if vB: out[self.idx[(l, l - r)]] = vB
        return out

    # residue maps
    def residue(self, iv, a, b):
        p, r, t, n = self.ideals[iv]
        if t == 1: return (a + b * r) % p
        if t == 2: return ((a % p), (b % p))
        raise ValueError

    def kmul(self, iv, x, y):
        p, r, t, n = self.ideals[iv]
        if t == 1: return x * y % p
        return ((x[0] * y[0] - self.d * x[1] * y[1]) % p, (x[0] * y[1] + x[1] * y[0]) % p)

    def kneg(self, iv, x):
        p, r, t, n = self.ideals[iv]
        if t == 1: return (-x) % p
        return ((-x[0]) % p, (-x[1]) % p)


def element_list(F, B):
    """all a + b w with norm <= B, up to sign (b > 0, or b == 0 and a > 0), with valuations"""
    els = []
    bmax = int(math.isqrt(B // F.d)) + 1
    for b in range(0, bmax + 1):
        rem = B - F.d * b * b
        if rem < 0: break
        A = math.isqrt(rem)
        for a in range(-A, A + 1):
            if b == 0 and a <= 0: continue
            v = F.valuation(a, b)
            if v is None: continue
            els.append((F.norm(a, b), a, b, v))
    els.sort()
    return els


def subgroup_order(F, iv, gens):
    """order of subgroup of k(v)^* generated by gens (lcm of element orders; k^* cyclic)"""
    p, r, t, n = F.ideals[iv]
    q = n; order = q - 1
    fac = F.factorint(order)
    one = 1 if t == 1 else (1, 0)
    def kpow(x, e):
        res = one
        while e:
            if e & 1: res = F.kmul(iv, res, x)
            x = F.kmul(iv, x, x); e >>= 1
        return res
    reach = {l: 0 for l in fac}
    for g in gens:
        for l, e in fac.items():
            m = order // l ** e
            y = kpow(g, m); k = 0
            while y != one: y = kpow(y, l); k += 1
            reach[l] = max(reach[l], k)
    o = 1
    for l, k in reach.items(): o *= l ** k
    return o


def try_remove(F, iv, Scur, els, B, maxpairs=None, verbose=False):
    """Scur: set of ideal indices (not containing iv). Returns (ok, info)."""
    p, r, t, q = F.ideals[iv]
    cols = sorted(Scur); colpos = {c: i for i, c in enumerate(cols)}
    rS = len(cols)
    usable = []
    for (N, a, b, v) in els:
        if N > B: break
        if iv in v: continue
        if any(k not in Scur for k in v): continue
        usable.append((a, b, v))
    # beta onto?  (include -1)
    gens = [F.kneg(iv, F.residue(iv, 1, 0))] + [F.residue(iv, a, b) for (a, b, v) in usable[:400]]
    if subgroup_order(F, iv, gens) != q - 1:
        return False, "beta not onto (small sample)"
    # bucket by residue up to sign
    buckets = {}
    for (a, b, v) in usable:
        x = F.residue(iv, a, b); xn = F.kneg(iv, x)
        key, s = (x, 1) if x <= xn else (xn, -1)
        buckets.setdefault(key, []).append((a, b, v, s))
    rows = []
    colcount = [0] * rS
    for key, lst in buckets.items():
        if len(lst) < 2: continue
        lst = lst[:60]
        for i0 in range(len(lst)):
            a0, b0, v0, s0 = lst[i0]
            for (a1, b1, v1, s1) in lst[i0 + 1:]:
                s = s0 * s1                    # a0 = s * a1 (mod v)
                za, zb = a0 - s * a1, b0 - s * b1
                vz = F.valuation(za, zb)
                if vz is None or vz.get(iv, 0) != 1: continue
                if any(k != iv and k not in Scur for k in vz): continue
                row = {}
                for k, e in v0.items(): row[colpos[k]] = row.get(colpos[k], 0) + e
                for k, e in v1.items(): row[colpos[k]] = row.get(colpos[k], 0) - e
                row = {k: e for k, e in row.items() if e}
                if row and (len(rows) < 4 * rS or any(colcount[k] < 40 for k in row)):
                    rows.append(row)
                    for k in row: colcount[k] += 1
    rows = [[rw.get(i, 0) for i in range(rS)] for rw in rows]
    if len(rows) < rS:
        return False, f"too few relations {len(rows)} < {rS}"
    target = F.hcl * (q - 1) // 2
    # Exact index: D = |det| of one nonsingular r x r minor is a multiple of
    # [Z^r : V']; then [Z^r : V'] = |det mathnfmod(V', D)| (PARI, modular HNF).
    import random
    rng = random.Random(12345 + iv)
    P = 2147483647
    perm = list(range(len(rows))); rng.shuffle(perm)
    MT = flint.nmod_mat([[rows[j][i] % P for j in perm] for i in range(rS)], P)
    R, rk = MT.rref()
    if rk < rS:
        return False, f"rank {rk} < {rS} mod P ({len(rows)} rows)"
    Rl = R.tolist(); piv = []
    for i in range(rS):
        row = Rl[i]
        j = next(jj for jj, x in enumerate(row) if int(x) != 0)
        piv.append(perm[j])
    Dm = abs(int(flint.fmpz_mat([rows[j] for j in piv]).det()))
    assert Dm != 0
    pari = _pari()
    cols = pari.matrix(rS, len(rows), [rows[j][i] for i in range(rS) for j in range(len(rows))])
    H = pari.mathnfmod(cols, Dm)
    g = abs(int(pari.matdet(H)))
    return g == target, f"index {g} target {target} rows {len(rows)} rank {rS}"
