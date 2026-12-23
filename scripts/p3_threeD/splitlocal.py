"""Local Whittaker polynomial at a prime p that splits in F, for the lattice L = [[a,b],[6c,d]] of M_2(Q) (Q = det) with
the F-structure J (J^2 = d_F).  Used by bigcm.py at p = 3 for the five series with 3 | D_z.

With s = sqrt(d_F) in Z_p and pi_+- = (1 +- J/s)/2, the two embeddings of Q_alpha(y) are Q(pi_+ y) and Q(pi_- y).
A Smith basis V of the matrix p*pi_+ on L_p = Z_p^4 gives L_p = <f1,f2> + N_p with N_p = L_p cap W_- = <f3,f4>.
For y = x + n (x in <f1,f2>, n in N_p): Q(pi_+ y) = q_+(x), and Q(pi_- y) = Q(x) - q_+(x) + B(x,n) + Q(n) depends on
n and on the class of pi_-(x) modulo N_p only.  So
   #{y mod p^e : ord(Q(pi_+y) - l_+) >= k1, ord(Q(pi_-y) - l_-) >= k2}
      = sum over classes  #{x in class : ord(q_+(x) - l_+) >= k1} * #{n mod p^e : ord(Q(x_c) - q_+(x_c) + B(x_c,n) + Q(n) - l_-) >= k2}
with two-variable counts only.  I_{k1,k2} = p^{k1+k2} count / p^{4e}; c = 2D differences; W(X) = sum c_{k1,k2} X^{k1+k2}.
"""
from fractions import Fraction as Fr
import numpy as np

R = 60

def ordp_int(n, p):
    if n == 0: return 10**9
    k = 0
    while n % p == 0: n //= p; k += 1
    return k

def frac_mod(x, p, M):
    """rational x with denominator prime to p -> integer mod M"""
    x = Fr(x)
    return x.numerator * pow(x.denominator, -1, M) % M

def smith(A, p, M):
    """A: 4x4 list of ints mod M=p^R.  Returns (U, D, V) with U A V = D diagonal (mod M), U, V unimodular over Z_p."""
    n = 4
    A = [row[:] for row in A]
    U = [[int(i == j) for j in range(n)] for i in range(n)]
    V = [[int(i == j) for j in range(n)] for i in range(n)]
    for t in range(n):
        # pivot of minimal valuation in A[t:, t:]
        best = None
        for i in range(t, n):
            for j in range(t, n):
                if A[i][j] % M:
                    v = ordp_int(A[i][j] % M, p)
                    if best is None or v < best[0]: best = (v, i, j)
        if best is None: break
        _, i, j = best
        A[t], A[i] = A[i], A[t]; U[t], U[i] = U[i], U[t]
        for row in A: row[t], row[j] = row[j], row[t]
        for row in V: row[t], row[j] = row[j], row[t]
        piv = A[t][t] % M; v = ordp_int(piv, p); u = piv // p**v; ui = pow(u, -1, M)
        for i in range(t + 1, n):
            if A[i][t] % M:
                f = (A[i][t] // p**v) * ui % M
                A[i] = [(A[i][k] - f * A[t][k]) % M for k in range(n)]
                U[i] = [(U[i][k] - f * U[t][k]) % M for k in range(n)]
        for j in range(t + 1, n):
            if A[t][j] % M:
                f = (A[t][j] // p**v) * ui % M
                for row in A: row[j] = (row[j] - f * row[t]) % M
                for row in V: row[j] = (row[j] - f * row[t]) % M
    return U, A, V

class SplitLocal:
    def __init__(self, p, Jm, dF, Bm, e):
        """Jm: 4x4 Fractions (J on coordinates), Bm: 4x4 integer bilinear matrix with Q(x) = x^T Bm x / 2."""
        from sympy import sqrt_mod
        self.p, self.e = p, e
        M = p**R; self.M = M
        s = int(sqrt_mod(dF, M)); self.s = s
        # t = max p-denominator of Jm
        t = max(max(-min(0, _v(x, p)) for x in row) for row in Jm)
        self.t = t
        si = pow(s, -1, M)
        # P = p^t * pi_+ = p^t (I + Jm/s)/2   (integers mod M)
        i2 = pow(2, -1, M)
        def scaled(x): x = Fr(x) * p**t; return frac_mod(x, p, M)
        P = [[(scaled(int(i == j)) + scaled(Jm[i][j]) * si) * i2 % M for j in range(4)] for i in range(4)]
        U, D, V = smith(P, p, M)
        rk = sum(1 for i in range(4) if D[i][i] % M)
        assert rk == 2, rk
        self.V = V
        # columns f_k = V e_k; pi_+ f_k = P V e_k / p^t
        Vt = list(zip(*V))
        PV = [[sum(P[i][k] * V[k][j] for k in range(4)) % M for j in range(4)] for i in range(4)]
        for j in (2, 3): assert all(PV[i][j] % M == 0 for i in range(4))
        self.Bm = Bm
        Bf = lambda x, y: sum(x[i] * Bm[i][j] * y[j] for i in range(4) for j in range(4))
        f = [[V[i][k] for i in range(4)] for k in range(4)]
        g = [[PV[i][k] for i in range(4)] for k in range(2)]     # p^t pi_+ f1, p^t pi_+ f2
        self._g = g
        # q_+(x) for x = s1 f1 + s2 f2 : p^{2t} q_+ = (s g)^T Bm (s g)/2  -> store integer coeffs of 2 p^{2t} q_+
        self.qp = [Bf(g[0], g[0]) % M, 2 * Bf(g[0], g[1]) % M, Bf(g[1], g[1]) % M]   # 2 p^{2t} q_+ = a s1^2 + b s1 s2 + c s2^2
        self.Q12 = [Bf(f[0], f[0]), 2 * Bf(f[0], f[1]), Bf(f[1], f[1])]              # 2 Q(x)
        self.Q34 = [Bf(f[2], f[2]), 2 * Bf(f[2], f[3]), Bf(f[3], f[3])]              # 2 Q(n)
        self.Bx = [[Bf(f[i], f[j]) for j in (2, 3)] for i in (0, 1)]                 # B(f_i, f_j), i in 1,2; j in 3,4
        # class of pi_-(x) mod N_p: c = V^{-1} pi_- x ; pi_- x = x - pi_+ x ; coordinates 3,4 mod 1
        # V^{-1} mod M
        import sympy
        Vinv = sympy.Matrix(V).inv_mod(M)
        self.Vinv = [[int(Vinv[i, j]) for j in range(4)] for i in range(4)]
        self._cache = {}

    def count2(self, coeffs, L, K, e, scale):
        """1D Whittaker coefficients of a binary count: #{(s1,s2) mod p^e : ord(f(s) - L) - scale >= k},
        f(s) = c0 + c1 s1 + c2 s2 + a s1^2 + b s1 s2 + c s2^2 (integers), normalized I_k = p^k #/p^{2e}"""
        p = self.p; N = p**e
        Rc = K + scale + 3; Mc = p**Rc
        assert Mc < 2**31
        if not hasattr(self, '_grids'): self._grids = {}
        if e not in self._grids:
            s1, s2 = np.meshgrid(np.arange(N, dtype=np.int64), np.arange(N, dtype=np.int64), indexing='ij')
            self._grids[e] = (s1.ravel(), s2.ravel())
        s1, s2 = self._grids[e]
        c0, c1, c2, a, b, c = [x % Mc for x in coeffs]
        f = (c0 + c1 * s1 + c2 * s2 + a * s1 % Mc * s1 + b * s1 % Mc * s2 + c * s2 % Mc * s2 - L % Mc) % Mc
        o = np.zeros(f.shape, dtype=np.int64); cur = f.copy(); alive = cur != 0; o[~alive] = Rc + 5
        for _ in range(Rc):
            dv = alive & (cur % p == 0); o[dv] += 1; cur[dv] //= p; alive = dv
        o -= scale
        I = [Fr(p)**k * Fr(int(np.sum(o >= k)), N * N) for k in range(K + 1)]
        return [I[0]] + [I[k] - I[k - 1] for k in range(1, K + 1)]

    def counts_factored(self, Lp, Lm, eA, eB):
        """t = 0: L_p = <f1,f2> + N_p is an orthogonal sum of the two embeddings, and W = W_A W_B."""
        assert self.t == 0
        a, b, c = self.qp
        KA, KB = eA - 1, eB - 1
        cA = self.count2((0, 0, 0, a, b, c), Lp, KA, eA, 0)
        a3, b3, c3 = self.Q34
        cB = self.count2((0, 0, 0, a3, b3, c3), Lm, KB, eB, 0)
        return cA, cB

    def counts(self, Lp, Lm, K, e=None):
        """Lp, Lm: the integers 2 p^{2t} lambda_+, 2 p^{2t} lambda_- modulo M (the two embeddings of lambda)"""
        p, M, t = self.p, self.M, self.t
        e = e or self.e
        N = p**e
        Rc = K + 2 * t + 3; Mc = p**Rc
        assert Mc < 2**31
        key = (Lp % Mc, Lm % Mc, K, e)
        if key in self._cache: return self._cache[key]
        if not hasattr(self, '_grids'): self._grids = {}
        if e not in self._grids:
            s1, s2 = np.meshgrid(np.arange(N, dtype=np.int64), np.arange(N, dtype=np.int64), indexing='ij')
            self._grids[e] = (s1.ravel(), s2.ravel())
        s1, s2 = self._grids[e]
        def vval(arr):
            arr = arr % Mc; o = np.zeros(arr.shape, dtype=np.int64); cur = arr.copy(); alive = cur != 0
            o[~alive] = Rc + 5
            for _ in range(Rc):
                dv = alive & (cur % p == 0); o[dv] += 1; cur[dv] //= p; alive = dv
            return o
        a, b, c = [x % Mc for x in self.qp]
        A2 = (a * s1 % Mc * s1 + b * s1 % Mc * s2 + c * s2 % Mc * s2) % Mc
        vA = vval(A2 - Lp % Mc) - 2 * t
        gc = self._g
        PVcols = [[sum(self.Vinv[i][k] * x for k, x in enumerate(col)) % M for i in range(4)] for col in gc]
        pt = p**t
        c3 = (-(PVcols[0][2] % pt * s1 + PVcols[1][2] % pt * s2)) % pt
        c4 = (-(PVcols[0][3] % pt * s1 + PVcols[1][3] % pt * s2)) % pt
        clsid = c3 * pt + c4
        I = np.zeros((K + 1, K + 1), dtype=object)
        n3, n4 = self._grids[e]
        a3, b3, c3_ = [x % Mc for x in self.Q34]
        Qn = (a3 * n3 % Mc * n3 + b3 * n3 % Mc * n4 + c3_ * n4 % Mc * n4) % Mc
        for cl in np.unique(clsid):
            idxs = np.nonzero(clsid == cl)[0]
            i0 = idxs[0]; x1, x2 = int(s1[i0]), int(s2[i0])
            q12 = self.Q12[0] * x1 * x1 + self.Q12[1] * x1 * x2 + self.Q12[2] * x2 * x2
            cst = (p**(2 * t) * q12 - int(A2[i0])) % Mc
            lin3 = 2 * (self.Bx[0][0] * x1 + self.Bx[1][0] * x2) % Mc; lin4 = 2 * (self.Bx[0][1] * x1 + self.Bx[1][1] * x2) % Mc
            Bv = (cst + p**(2 * t) * ((lin3 * n3 + lin4 * n4) % Mc + Qn) - Lm % Mc) % Mc
            vB = vval(Bv) - 2 * t
            cB = [int(np.sum(vB >= k)) for k in range(K + 1)]
            vAc = vA[idxs]
            cA = [int(np.sum(vAc >= k)) for k in range(K + 1)]
            for k1 in range(K + 1):
                for k2 in range(K + 1):
                    I[k1, k2] += cA[k1] * cB[k2]
        tot = N**4
        Iq = {(k1, k2): Fr(p)**(k1 + k2) * Fr(int(I[k1, k2]), tot) for k1 in range(K + 1) for k2 in range(K + 1)}
        cc = {}
        for k1 in range(K + 1):
            for k2 in range(K + 1):
                cc[k1, k2] = Iq[k1, k2] - (Iq[k1 - 1, k2] if k1 else 0) - (Iq[k1, k2 - 1] if k2 else 0) + (Iq[k1 - 1, k2 - 1] if k1 and k2 else 0)
        self._cache[key] = cc
        return cc

    def _gcols(self):
        if not hasattr(self, '_gc'):
            # p^t pi_+ f_k for k = 0,1 as coordinate vectors
            M = self.M
            self._gc = self._g
        return self._gc

def _v(x, p):
    x = Fr(x)
    if x == 0: return 10**9
    n, d, k = x.numerator, x.denominator, 0
    while n % p == 0: n //= p; k += 1
    while d % p == 0: d //= p; k -= 1
    return k
