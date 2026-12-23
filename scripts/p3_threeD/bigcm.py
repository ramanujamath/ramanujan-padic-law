"""conj:P3 for the five (10,3,9) series with 3 | D_z and h(D_z) = 4 (sec/cycles.tex, end): the big-CM coefficient sum,
with the local factors at 2, 3 and q_F COUNTED (the closed form of the same sum is closed_big.py).

z = -1/108, 1/324, -1/2700, -1/24300, 1/39204; tau_z a root of (6,-6,5), (6,0,5), (6,-6,11), (6,-6,17), (6,0,17);
u_+ = 1/2 + i/(2 sqrt3).  On X_0(6)^2, V = M_2(Q), Q = det, L = [[a,b],[6c,d]], J x = S1 x S2 / CC with CC = 6, so
J^2 = d_F = 7, 10, 19, 31, 34 and F = Q(sqrt d_F).  Q_alpha(x) = Q(x)/2 + B(Jx,x)/(4 d_F) sqrt d_F.
For lambda = m/2 + b sqrt d_F >> 0, b in (1/(2 d_F)) Z (lambda in the inverse different), the coefficient of
[BLY, (2.62)] for phi = Char(hat L) is a product of local factors:
  * p = 2 (ramified in F): counted, I_k = 2^k #{y in L_2 mod 2^6 : Q_alpha(y) - lambda in P^k d^{-1}} / 2^24, from a
    histogram of (Q(y), CC B(Jy,y)) modulo a power of 2;
  * p = 3 (split in F; J is 3-integral, so L_3 = (L_3 cap W_+) + (L_3 cap W_-)): the factor of Lemma lem:P3bigloc(a),
    prod_v (1 + eps_v X^{a_v+1}); with CHECK3 it is compared with the direct count (splitlocal.py) for every lambda
    with m <= 11/2 and a_v <= 3 (the count of 'rule3_checked' in the output);
  * p = q_F (ramified in F): the factor sum_{j <= k} (chi X)^j, k = ord_q N(lambda) + 1 (Lemma lem:P3bigloc(b); the
    constant 1 - chi/q is dropped; the full polynomial is checked against counts in check_qF.py);
  * other l: the standard factors (p3_gz_eisenstein.py).
Diff(W_alpha, lambda) from the Hilbert symbols (lambda/alpha, -3)_v.  S_z(n) = sum_lambda b tildeW_lambda log N(p_lambda),
returned as {prime of the place in Diff: coefficient}.  Also runs for z = -1/12, 1/100 (3 ramified in F; counted at 3),
where it reproduces 6 times the sums of scripts/p3_gz_eisenstein.py.
Usage: python3 bigcm.py z n1 n2 ...       (json per n: {l: coefficient}); output kept in data/anomalous/p3_threeD/eis_*.jsonl
"""
import sys, json, math, cmath
from fractions import Fraction as Fr
import numpy as np
from sympy import factorint, sqrt_mod, legendre_symbol

CHECK3 = True
CHECKED = []
SER = {'-1/108': (6, -6, 5), '1/324': (6, 0, 5), '-1/2700': (6, -6, 11), '-1/24300': (6, -6, 17), '1/39204': (6, 0, 17),
       '-1/12': (2, -2, 1), '1/100': (2, 0, 1)}

def ordp(x, p):
    x = Fr(x)
    if x == 0: return 10**9
    n, d, v = x.numerator, x.denominator, 0
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v

def hil(a, b, p):
    def sp_(x):
        x = Fr(x); v = ordp(x, p); u = x / Fr(p)**v
        return v, u.numerator * u.denominator
    va, ua = sp_(a); vb, ub = sp_(b)
    if p == 2:
        ua %= 8; ub %= 8
        e = lambda u: ((u - 1) // 2) % 2; w = lambda u: ((u * u - 1) // 8) % 2
        return -1 if (e(ua) * e(ub) + va * w(ub) + vb * w(ua)) % 2 else 1
    s = (-1) ** ((va * vb * ((p - 1) // 2)) % 2)
    if vb % 2: s *= legendre_symbol(ua % p, p)
    if va % 2: s *= legendre_symbol(ub % p, p)
    return s

def mm(A, B): return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]

class Book:
    def __init__(self, z, e2=6, e3=6, orient=1):
        A, B, C = SER[z]; self.z = z
        D = B * B - 4 * A * C; self.D = D
        S1 = [[B, 2 * C], [-2 * A, -B]]; S2 = [[-3, 2], [-6, 3]]
        self.S1, self.S2 = S1, S2
        tau = (-B + cmath.sqrt(D)) / (2 * A); l1 = -(2 * A * tau + B); l2 = 1j * 3**0.5
        # d_F squarefree part of 3|D|, CC^2 = 3|D|/d_F
        n3 = 3 * abs(D); dF = 1
        for q, e in factorint(n3).items():
            if e % 2: dF *= q
        self.dF = dF; CC = int(round(math.sqrt(n3 // dF)))
        CC *= int(round((l1 * l2 / math.sqrt(dF)).real / CC)) * orient
        self.CC = CC
        # alpha = Q_alpha(identity) = 1/2 + B(J1,1)/(4 dF) sqrt dF ; J1 = S1 S2 / CC, B(X,1) = tr(X) for det
        JI = mm(S1, S2); self.a0 = Fr(1, 2); self.a1 = Fr(JI[0][0] + JI[1][1], CC) / (4 * dF)
        self.Nalpha = self.a0**2 - dF * self.a1**2
        disc = dF if dF % 4 == 1 else 4 * dF
        self.discF = disc
        self.qF = [q for q in factorint(dF) if q not in (2, 3)]
        self.loc = {}
        self.e = {2: e2, 3: (3 if disc % 3 == 0 else e3)}
        # J on coordinates (a,b,c,d) of [[a,b],[6c,d]]
        def coords(Mx): return [Fr(Mx[0][0]), Fr(Mx[0][1]), Fr(Mx[1][0], 6), Fr(Mx[1][1])]
        Es = [[[1, 0], [0, 0]], [[0, 1], [0, 0]], [[0, 0], [6, 0]], [[0, 0], [0, 1]]]
        cols = [coords([[Fr(x, CC) for x in row] for row in mm(mm(S1, Ei), S2)]) for Ei in Es]
        self.Jm = [[cols[j][i] for j in range(4)] for i in range(4)]
        self.Bm = [[0, 0, 0, 1], [0, 0, -6, 0], [0, -6, 0, 0], [1, 0, 0, 0]]
        self.split = {}

    # ---------- counting -----------
    def local(self, p):
        if p in self.loc: return self.loc[p]
        e = self.e.get(p, 2)
        S1, S2, CC = self.S1, self.S2, self.CC
        modexp = e + 1 + ordp(4 * self.dF * self.CC, p)
        mod = p**modexp
        hist = np.zeros(mod * mod, dtype=np.int64)
        R = np.arange(p**e, dtype=np.int64)
        y, u, v = [t.ravel() for t in np.meshgrid(R, R, R, indexing='ij')]
        for x in range(p**e):
            a, b, c, d = x, y, 6 * u, v
            det = a * d - b * c
            Jz = [[S1[i][0] * (a * S2[0][j] + b * S2[1][j]) + S1[i][1] * (c * S2[0][j] + d * S2[1][j])
                   for j in range(2)] for i in range(2)]
            BJ = Jz[0][0] * d + Jz[1][1] * a - Jz[0][1] * c - Jz[1][0] * b      # = CC * B(Jz, z)
            key = (det % mod) * mod + (BJ % mod)
            hist += np.bincount(key, minlength=mod * mod)
        nz = np.nonzero(hist)[0]
        self.loc[p] = dict(U=nz // mod, Wn=nz % mod, cnt=hist[nz], tot=p**(4 * e), e=e, mod=mod, modexp=modexp)
        return self.loc[p]

    def place_vals(self, p, u, w):
        """valuations at the places of F above p of the elements u + w sqrt dF (u, w arrays of rationals as (num, den) pair)"""
        raise NotImplementedError

    def W_counted(self, p, lam):
        """c-coefficients of the local polynomial at p (single variable X), for lambda = (m/2, b)"""
        dF = self.dF; CC = self.CC
        m2, b = lam
        if self.discF % p and pow(dF % p, (p - 1) // 2, p) == 1:
            return self.W_split(p, lam)
        Lc = self.local(p); e = Lc['e']
        # Q_alpha(y) - lambda = ((U - m)/2, Wn/(4 dF CC) - b) ; scale to integers: multiply by M = 4 dF CC * den(b) * 2
        M = 2 * 4 * dF * abs(CC) * b.denominator * m2.denominator
        sgn = 1 if CC > 0 else -1
        vM = ordp(M, p)
        reliable = e - ordp(4 * dF * CC, p)      # Q_p-precision of the two coordinates of Q_alpha(y) - lambda
        dv = (2 + (1 if dF % 2 == 0 else 0)) if p == 2 else 1        # ord_v(different) at the ramified place
        K = 2 * reliable + dv - 1
        Rc = K + dv + 2 * vM + 4; Mc = p**Rc
        dt = np.int64 if Mc < 2**31 else object
        A_ = (Lc['U'].astype(dt) % Mc * ((M // 2) % Mc) - (int(m2 * M) % Mc)) % Mc
        B_ = (Lc['Wn'].astype(dt) % Mc * ((M // (4 * dF * abs(CC))) % Mc) * sgn - (int(b * M) % Mc)) % Mc
        Nn = (A_ * A_ - (dF % Mc) * (B_ * B_ % Mc)) % Mc
        o = np.zeros(Nn.shape, dtype=np.int64); cur = Nn.copy(); alive = np.array(cur != 0, dtype=bool); o[~alive] = Rc + 5
        for _ in range(Rc):
            dvv = alive & np.array(cur % p == 0, dtype=bool); o[dvv] += 1; cur[dvv] //= p; alive = dvv
        vals = o - 2 * vM
        I = []
        for k in range(K + 1):
            I.append(Fr(p)**k * Fr(int(np.sum(Lc['cnt'][vals >= k - dv])), Lc['tot']))
        c = [I[0]] + [I[k] - I[k - 1] for k in range(1, K + 1)]
        stable = c[-1] == 0 and c[-2] == 0
        return sum(c), -sum(i * v for i, v in enumerate(c)), stable, c
        raise RuntimeError('inert prime counted')

    def W_split(self, p, lam):
        m2, b = lam; dF = self.dF
        if True:
            from splitlocal import SplitLocal, _v
            if p not in self.split: self.split[p] = SplitLocal(p, self.Jm, dF, self.Bm, self.e.get(p, 6))
            SL = self.split[p]; t = SL.t; Mbig = SL.M
            from sympy import sqrt_mod as _sq
            # valuations of the two embeddings of lambda (as p-adic numbers mod p^30)
            md = p**30; sq = SL.s % md
            def vemb(sg):
                x = 2 * Fr(p)**(2 * t) * m2; y = 2 * Fr(p)**(2 * t) * b
                if _v(x, p) < 0 or _v(y, p) < 0: return 0
                val = (x.numerator * pow(x.denominator, -1, md) + sg * sq * y.numerator * pow(y.denominator, -1, md)) % md
                return (_v(val, p) if val else 30) - 2 * t
            if _v(2 * Fr(p)**(2 * t) * m2, p) < 0 or _v(2 * Fr(p)**(2 * t) * b, p) < 0:
                return Fr(0), Fr(0), True, {}       # lambda not in the lattice of values: I_0 = 0
            def emb(sg):
                x = 2 * Fr(p)**(2 * t) * m2
                y = 2 * Fr(p)**(2 * t) * b
                fm = lambda r: r.numerator * pow(r.denominator, -1, Mbig) % Mbig
                return (fm(x) + sg * fm(y) * SL.s) % Mbig
            if t == 0:
                # orthogonal splitting: W_3 = W_A(X) W_B(X), one binary factor per place above p.
                # Rule (Lemma lem:P3loc3split): W_v(X) = 1 + eps_v X^{a_v + 1}, a_v = ord_v(lambda) >= 0,
                # eps_v = (lambda_v / alpha_v, -3)_p; checked against the counts whenever a_v <= 3 (mode CHECK3).
                def epsv(sg):
                    lam3 = (m2.numerator * pow(m2.denominator, -1, md) + sg * sq * b.numerator * pow(b.denominator, -1, md)) % md
                    al3 = (self.a0.numerator * pow(self.a0.denominator, -1, md) + sg * sq * self.a1.numerator * pow(self.a1.denominator, -1, md)) % md
                    v1 = _v(lam3, p); v2 = _v(al3, p)
                    uu = ((lam3 // p**v1) * pow(al3 // p**v2, -1, p)) % p
                    return hil(Fr(p**((v1 - v2) % 2) * uu), -3, p)
                facs = []
                for sg in (1, -1):
                    a = vemb(sg)
                    if a < 0: return Fr(0), Fr(0), True, {}
                    eps = epsv(sg)
                    facs.append([Fr(1)] + [Fr(0)] * a + [Fr(eps)])
                if CHECK3 and max(vemb(1), vemb(-1)) <= 3 and m2 <= Fr(11, 2):
                    eA = max(4, vemb(1) + 3); eB = max(4, vemb(-1) + 3)
                    cA, cB = SL.counts_factored(emb(1), emb(-1), eA, eB)
                    strip = lambda c: c[:max(i for i, x in enumerate(c) if x != 0) + 1]
                    assert strip(cA) == facs[0] and strip(cB) == facs[1], ('3-adic rule fails', m2, b, cA, cB, facs)
                    CHECKED.append((str(m2), str(b)))
                cA, cB = facs
                WA, WB = sum(cA), sum(cB)
                dA = -sum(i * v for i, v in enumerate(cA)); dB = -sum(i * v for i, v in enumerate(cB))
                return WA * WB, dA * WB + WA * dB, True, (cA, cB)
            vmax = max(vemb(1), vemb(-1))
            e = max(SL.e, vmax + 2 * t + 4)
            K = e - 2 * t - 1
            c = SL.counts(emb(1), emb(-1), K, e)
            stable = all(v == 0 for (k1, k2), v in c.items() if max(k1, k2) >= K - 1)
            return sum(c.values()), -sum((k1 + k2) * v for (k1, k2), v in c.items()), stable, c

    def S(self, n, bden=None, verbose=False):
        dF = self.dF; t0 = Fr(n, 2); out = {}; terms = []
        if bden is None: bden = 2 * dF      # lambda in d^{-1} = (2 sqrt d_F)^{-1} O_F forces b in (1/(2 d_F)) Z
        Kb = int(n / (2 * math.sqrt(dF)) * bden) + 1
        for kb in range(-Kb, Kb + 1):
            b = Fr(kb, bden)
            if dF * b * b >= t0 * t0: continue
            lam = (t0, b)
            Nl = t0 * t0 - dF * b * b
            # counted factors
            W2, d2, st2, _ = self.W_counted(2, lam)
            if W2 == 0 and d2 == 0: continue
            W3, d3, st3, _ = self.W_counted(3, lam)
            if W3 == 0 and d3 == 0: continue
            assert st2 and st3, ('local counts not stable', n, b, st2, st3)
            # Diff
            diff = []
            x = Nl / self.Nalpha
            if hil(x, -3, 2) == -1: diff.append(('2', 2, None))
            if self.discF % 3 == 0:
                if hil(x, -3, 3) == -1: diff.append(('3', 3, None))
            else:
                s3 = int(sqrt_mod(dF, 3**30)); m3 = 3**30
                for sg in (1, -1):
                    lam3 = (t0.numerator * pow(t0.denominator, -1, m3) + sg * s3 * b.numerator * pow(b.denominator, -1, m3)) % m3
                    al3 = (self.a0.numerator * pow(self.a0.denominator, -1, m3) + sg * s3 * self.a1.numerator * pow(self.a1.denominator, -1, m3)) % m3
                    v1 = ordp(lam3, 3); v2 = ordp(al3, 3)
                    vv = v1 - v2; uu = ((lam3 // 3**v1) * pow(al3 // 3**v2, -1, 3)) % 3
                    if hil(Fr(3**(vv % 2) * uu), -3, 3) == -1: diff.append(('3' + ('+' if sg > 0 else '-'), 3, None))
            for q in self.qF:
                if hil(x, -3, q) == -1: diff.append((str(q), q, None))
            # standard places
            rho = Fr(1)
            ls = (set(factorint(abs(Nl.numerator))) | set(factorint(abs(self.Nalpha.numerator))) | set(factorint(abs(self.Nalpha.denominator)))) - {2, 3} - set(self.qF)
            for l in sorted(ls):
                if legendre_symbol(dF % l, l) == 1:
                    sq = int(sqrt_mod(dF, l**40)); md = l**40
                    for sg in (1, -1):
                        kl = ordp((t0.numerator * pow(t0.denominator, -1, md) + sg * sq * b.numerator * pow(b.denominator, -1, md)) % md or md, l)
                        ka = ordp((self.a0.numerator * pow(self.a0.denominator, -1, md) + sg * sq * self.a1.numerator * pow(self.a1.denominator, -1, md)) % md or md, l)
                        if legendre_symbol((-3) % l, l) == 1: rho *= kl + 1
                        else:
                            if (kl - ka) % 2: diff.append((f'{l}{"+" if sg > 0 else "-"}', l, kl))
                            elif kl % 2: rho *= 0
                else:
                    rho *= ordp(Nl, l) // 2 + 1
            # q_F: standard in ord_v(delta lambda), delta = sqrt dF
            qfac = Fr(1)
            for q in self.qF:
                kd = ordp(Nl, q) + 1
                chi = legendre_symbol((-3) % q, q)
                if any(dd[1] == q for dd in diff):
                    qfac *= Fr(kd + 1, 2) if kd % 2 == 1 else 0
                else:
                    qfac *= (kd + 1) if chi == 1 else (1 if kd % 2 == 0 else 0)
            if len(diff) != 1 or rho == 0 or qfac == 0: continue
            name, p0, k0 = diff[0]
            f2 = d2 if p0 == 2 else W2; f3 = d3 if p0 == 3 else W3
            other = Fr(k0 + 1, 2) if p0 not in (2, 3) + tuple(self.qF) else 1
            tW = f2 * f3 * other * rho * qfac
            if tW == 0: continue
            lN = p0  # log N(p): split / ramified places have norm p
            out[p0] = out.get(p0, 0) + b * tW
            terms.append(dict(b=str(b), diff=name, tW=str(tW)))
            if verbose: print(n, b, name, tW, flush=True)
        return {l: v for l, v in sorted(out.items()) if v}, terms

if __name__ == '__main__':
    z = sys.argv[1]
    bk = Book(z)
    print(json.dumps({'z': z, 'dF': bk.dF, 'CC': bk.CC, 'alpha': [str(bk.a0), str(bk.a1)], 'N_alpha': str(bk.Nalpha)}), flush=True)
    for n in [int(a) for a in sys.argv[2:]]:
        S, terms = bk.S(n)
        print(json.dumps({'z': z, 'n': n, 'S': {str(l): str(v) for l, v in S.items()}, 'nterms': len(terms), 'rule3_checked': len(CHECKED)}), flush=True)
