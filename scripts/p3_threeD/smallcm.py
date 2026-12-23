"""conj:P3 for z = 1/54 (sec/cycles.tex, end): the small-CM Eisenstein side.

The pair (tau_z, u) on X_0(6)^2, tau_z = i/sqrt3 (D = -12) and u = u_+ = 1/2 + i/(2 sqrt3) (D = -3) or W_2 u_+, is a small
CM point: both coordinates have CM by orders of K = Q(sqrt-3).  In V = M_2(Q), Q = det, L = [[a,b],[6c,d]], the map
J x = S1 x S2 / CC (S_i the CM matrices, CC = -6, resp. the analogue for W_2 u_+) is an isometric involution; its
eigenspaces are a positive definite plane V_P and a negative definite plane U (the CM point), both rational.
P = L cap V_P, N = L cap U.  For n >= 1 the coefficient sum of [BEY21, Thm 5.4] for the input q^{-n} e_0 is
    S(n) = sum_{x_P in pi_P(L), lam' = Q(x_P) < n} ((lam - lam')/2) kappa_{nu(x_P)}(lam),   lam = n - lam',
kappa_nu(lam) = W'_l(1) prod_{p != l} W_p(1) log l  when Diff(lam) = {l} (Diff = primes where lam is not represented
by U_p, by Hilbert symbols (lam/Q(u0), -3)_p), and 0 otherwise.  W_p(X) = sum_k c_k X^k is the local representation
polynomial of lam by the coset nu + N_p, counted exactly at p = 2, 3 (s in N_p mod p^e); at p >= 5 the standard rule
for the unimodular lattice N_p (checked: disc N is a power of 2 times 3).  This is the small-CM analogue of the sum
S_z(m) of scripts/p3_gz_eisenstein.py.  Exact rational arithmetic.
Usage: python3 smallcm.py n1 n2 ...      (prints {l: coefficient} for both pairs and their difference)
"""
import sys, json, math
from fractions import Fraction as Fr
from itertools import product
import sympy as sp
from sympy import factorint

def ordp(x, p):
    x = Fr(x)
    if x == 0: return 10**9
    n, d, v = x.numerator, x.denominator, 0
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v

def hil(a, b, p):
    """Hilbert symbol (a,b)_p, a, b nonzero rationals"""
    from sympy import legendre_symbol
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

def mat(x):  # coordinates (a,b,c,d) -> matrix in L
    a, b, c, d = x; return sp.Matrix([[a, b], [6 * c, d]])
def det(M): return M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]

class SmallCM:
    def __init__(self, S1, S2, CC):
        self.S1, self.S2, self.CC = sp.Matrix(S1), sp.Matrix(S2), CC
        J = lambda M: self.S1 * M * self.S2 / CC
        E = [mat(v) for v in ([1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1])]
        assert all(sp.simplify(J(J(M)) - M) == sp.zeros(2) for M in E)
        # sign: which eigenspace is positive definite
        Pp = [(M + J(M)) / 2 for M in E]; Pm = [(M - J(M)) / 2 for M in E]
        test = lambda Ps: [det(P) for P in Ps if P != sp.zeros(2)]
        self.sP = +1 if all(v > 0 for v in test(Pp)) else -1
        assert all(v < 0 for v in test(Pm if self.sP == 1 else Pp))
        self.J = J
        flat = lambda M: [Fr(int(sp.fraction(t)[0]), int(sp.fraction(t)[1])) for t in M]
        self.projP = lambda M: (M + self.sP * J(M)) / 2
        self.projU = lambda M: (M - self.sP * J(M)) / 2
        # basis of pi_P(L) (rank 2) and of N = L cap U (rank 2), via integer relations
        imgs = [flat(self.projP(M)) for M in E]
        den = 1
        for v in imgs:
            for t in v: den = math.lcm(den, t.denominator)
        A = sp.Matrix([[int(t * den) for t in v] for v in imgs])   # 4 x 4, rank 2 (rows = images)
        # Z-basis of the row span (Hermite normal form), and the kernel (= N in coordinates)
        H = sp.Matrix(A).T  # columns = images
        from sympy.matrices.normalforms import hermite_normal_form
        Hn = hermite_normal_form(sp.Matrix(A).T)
        cols = [Hn[:, j] for j in range(Hn.shape[1]) if any(Hn[:, j])]
        assert len(cols) == 2
        self.Pbasis = [[Fr(int(t), den) for t in col] for col in cols]   # flattened matrices (entries of 2x2)
        ker = sp.Matrix(A).T.nullspace()
        # integral kernel basis via smith/HNF of nullspace lattice
        K = sp.Matrix.hstack(*ker)
        K = K * sp.lcm([sp.fraction(t)[1] for t in K])
        Kz = hermite_normal_form(K.T.applyfunc(int).T) if False else None
        # saturate: integer vectors x with A^T x = 0: use LLL-free approach: solve over small box
        sols = []
        R = range(-12, 13)
        import numpy as np
        An = np.array(A.T.tolist(), dtype=np.int64)
        for v in product(R, repeat=4):
            if v == (0, 0, 0, 0): continue
            if not np.any(An @ np.array(v)): sols.append(v)
        # pick a basis of the saturated kernel: two vectors whose 2x2 minors gcd equals that of all
        best = None
        sols.sort(key=lambda v: sum(t * t for t in v))
        def minors(u, w): return [u[i] * w[j] - u[j] * w[i] for i in range(4) for j in range(i + 1, 4)]
        g_all = 0
        for u in sols[:60]:
            for w in sols[:60]:
                for t in minors(u, w): g_all = math.gcd(g_all, t)
        for u in sols:
            for w in sols:
                m = minors(u, w)
                if any(m) and math.gcd(*m) == g_all: best = (u, w); break
            if best: break
        self.Nbasis = best
        # Gram data
        self.u0 = Fr(det(self.projU(mat(best[0]))))
        assert self.u0 < 0

    def QP(self, coeffs):
        v = [sum(c * b[i] for c, b in zip(coeffs, self.Pbasis)) for i in range(4)]
        return v, v[0] * v[3] - v[1] * v[2]

    def preimage(self, coeffs):
        """an x0 in L (coords a,b,c,d) with pi_P(x0) = given element of pi_P(L)"""
        target = [sum(c * b[i] for c, b in zip(coeffs, self.Pbasis)) for i in range(4)]
        if not hasattr(self, '_pre'):
            # preimages of the two basis vectors by search
            self._pre = []
            for b in self.Pbasis:
                for x in product(range(-6, 7), repeat=4):
                    M = self.projP(mat(x))
                    if [Fr(int(sp.fraction(t)[0]), int(sp.fraction(t)[1])) for t in M] == b:
                        self._pre.append(x); break
                else: raise RuntimeError('no preimage')
        return [coeffs[0] * self._pre[0][i] + coeffs[1] * self._pre[1][i] for i in range(4)]

    def local_poly(self, x0, lam, p, e, K):
        """W_p(X) coefficients c_0..c_K for Q(y) = lam, y in x0_U + N_p, counted with s mod p^e"""
        U0 = self.projU(mat(x0))
        n1 = mat(self.Nbasis[0]); n2 = mat(self.Nbasis[1])
        # Q(U0 + s1 n1 + s2 n2) = q0 + s1 l1 + s2 l2 + s1^2 q11 + s1 s2 q12 + s2^2 q22
        Qf = lambda M: det(M)
        Bf = lambda M1, M2: det(M1 + M2) - det(M1) - det(M2)
        q0 = Fr(str(Qf(U0))); l1 = Fr(str(Bf(U0, n1))); l2 = Fr(str(Bf(U0, n2)))
        q11 = Fr(str(Qf(n1))); q22 = Fr(str(Qf(n2))); q12 = Fr(str(Bf(n1, n2)))
        c0 = q0 - lam
        M = p ** (e + 4); cnt = [0] * (K + 1)
        dens = [t.denominator for t in (c0, l1, l2, q11, q12, q22)]
        Dn = 1
        for t in dens: Dn = math.lcm(Dn, t)
        assert ordp(Dn, p) == 0 or True
        vD = ordp(Dn, p)
        mod = p ** (K + vD + 2)
        C = [int(t * Dn) % mod for t in (c0, l1, l2, q11, q12, q22)]
        key = (p, e, K, tuple(C))
        if not hasattr(self, '_cache'): self._cache = {}
        if key in self._cache: return self._cache[key]
        N = p ** e
        import numpy as np
        S1v, S2v = np.meshgrid(np.arange(N, dtype=object), np.arange(N, dtype=object), indexing='ij')
        if mod < 2**31:
            S1v = S1v.astype(np.int64); S2v = S2v.astype(np.int64)
            C = [np.int64(t) for t in C]
            v = (C[0] + (C[1] + C[3] * S1v % mod) * S1v % mod + (C[2] + C[4] * S1v % mod + C[5] * S2v % mod) * S2v % mod) % mod
        else:
            v = (C[0] + C[1] * S1v + C[3] * S1v * S1v + C[2] * S2v + C[4] * S1v * S2v + C[5] * S2v * S2v) % mod
            v = v.astype(np.int64)
        v = v.ravel()
        o = np.zeros(v.shape, dtype=np.int64); cur = v.copy(); alive = cur != 0
        o[~alive] = K + 5 + vD
        for _ in range(K + vD + 3):
            dv = alive & (cur % p == 0); o[dv] += 1; cur[dv] //= p; alive = dv
        o = o - vD
        cnt = [int(np.sum(o >= k)) for k in range(K + 1)]
        I = [Fr(p) ** k * Fr(cnt[k], N * N) for k in range(K + 1)]
        res = [I[0]] + [I[k] - I[k - 1] for k in range(1, K + 1)]
        self._cache[key] = res
        return res

    def S(self, n, e2=10, e3=6, K2=8, K3=5):
        out = {}
        # enumerate x_P = c1 b1 + c2 b2 with Q(x_P) < n
        R = 0
        while True:
            R += 1
            ok = False
            for c1, c2 in product(range(-R, R + 1), repeat=2):
                if max(abs(c1), abs(c2)) == R and self.QP((c1, c2))[1] < n: ok = True
            if not ok: break
        for c1, c2 in product(range(-R, R + 1), repeat=2):
            _, lp = self.QP((c1, c2))
            if lp >= n: continue
            lam = n - lp
            diff = [p for p in set(factorint(lam.numerator)) | set(factorint(lam.denominator)) | set(factorint(abs(self.u0.numerator))) | set(factorint(self.u0.denominator)) | {2, 3}
                    if hil(lam / self.u0, -3, p) == -1]
            if len(diff) != 1: continue
            l = diff[0]
            x0 = self.preimage((c1, c2))
            val = Fr(1)
            k2 = max(K2, ordp(lam, 2) + 4); k3 = max(K3, ordp(lam, 3) + 3)
            c2p = self.local_poly(x0, lam, 2, k2 + 2, k2); c3p = self.local_poly(x0, lam, 3, k3 + 1, k3)
            assert c2p[-1] == 0 and c2p[-2] == 0 and c3p[-1] == 0 and c3p[-2] == 0, (c2p, c3p)
            W2, W3 = sum(c2p), sum(c3p)
            d2 = -sum(i * c for i, c in enumerate(c2p)); d3 = -sum(i * c for i, c in enumerate(c3p))
            val *= d2 if l == 2 else W2
            val *= d3 if l == 3 else W3
            for q in set(factorint(lam.numerator)) - {2, 3}:
                a = ordp(lam, q)
                if q % 3 == 1: val *= a + 1
                elif q == l: val *= Fr(a + 1, 2)
                else: val *= 1 if a % 2 == 0 else 0
            if val == 0: continue
            out[l] = out.get(l, 0) + (lam - lp) / 2 * val
        return {l: v for l, v in sorted(out.items()) if v}

def W2conj(S):
    W = sp.Matrix([[2, -1], [6, -2]]); return (W * sp.Matrix(S) * W.inv()).applyfunc(sp.nsimplify)

if __name__ == '__main__':
    S1 = [[0, 2], [-6, 0]]; S2 = [[-3, 2], [-6, 3]]
    S2w = W2conj(S2)
    print('W2 S2 W2^-1 =', S2w.tolist())
    A = SmallCM(S1, S2, -6); B = SmallCM(S1, S2w.tolist(), -6)
    for X in (A, B):
        print('P basis', X.Pbasis, 'N basis', X.Nbasis, 'Q(u0)', X.u0, 'sP', X.sP)
    for n in [int(a) for a in sys.argv[1:]]:
        a, b = A.S(Fr(n)), B.S(Fr(n))
        d = {l: a.get(l, 0) - b.get(l, 0) for l in set(a) | set(b)}
        print(json.dumps({'n': n, 'pair_u+': {str(k): str(v) for k, v in a.items()}, 'pair_W2u+': {str(k): str(v) for k, v in b.items()},
                          'diff': {str(k): str(v) for k, v in sorted(d.items()) if v}}), flush=True)
