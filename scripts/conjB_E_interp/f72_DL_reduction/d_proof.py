"""Round 18 for (17,6,72) (E): lem:M1rep, lem:shstrehl, prop:Mkernel, thm:dproved in sec/digits.tex.
Exact over Q (power series in u, truncated):
 (a) y_k(u) == M_k(u) := sum_{j=0}^k C(k+u,j+u)^2 C(2j+2u,k+u) (Gamma binomials, normalized) mod u^3, k<=12;
 (b) shifted Strehl: sum_{k=j}^m W(m,k,u) C(k+u,j+u)^2 C(2j+2u,k+u) = W(m,j,u)^2, m<=7, mod u^6;
 (c) Gosper: sum_{j<=m<n}(2m+2u+1) W(m,j,u)^2 = [(1+2u)_{n+j}/((1+u)_j^2 (n-1-j)!)]^2/(2j+1+2u), n<=8, mod u^6.
Mod p, 11<=p<200 (and direct LHS for p<=31):
 (d) L_p(u) = sum_{j<p} [(1+2u)_{p+j}/((1+u)_j^2 (p-1-j)!)]^2/(2j+1+2u) == 2u + 12B u^4 mod u^5;
 (e) M_{p-1}(u) == A_n + sum_{j<n} u/(2j+1) (P_j - 2Q_j) mod u^4, and [u^3] M_{p-1} == q^3/6 + 51B/16;
 (f) W == -(37/6) q2^3 + (89/48) B, and W as the stated combination of alternating MHS;
 (g) lambda_2 = 6B - [u^3]M_{p-1} + B/2 == -q^3/6 + 53B/16."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
from fractions import Fraction as Fr
def ring(P=None, N=6):
    if P is None:
        red = lambda x: x; I = lambda z: 1 / Fr(z)
    else:
        red = lambda x: x % P; I = lambda z: pow(z % P, -1, P)
    def mul(A, B): return [red(sum(A[i] * B[n - i] for i in range(n + 1))) for n in range(N)]
    def inv(A):
        r = [I(A[0])]
        for n in range(1, N): r.append(red(-sum(A[i] * r[n - i] for i in range(1, n + 1)) * r[0]))
        return r
    def lin(a, b): return [red(Fr(a) if P is None else a), red(Fr(b) if P is None else b)] + [0] * (N - 2)
    def add(A, B, c=1): return [red(a + c * b) for a, b in zip(A, B)]
    one = [1] + [0] * (N - 1); Z = [0] * N
    def G(n, c):
        r = one
        for i in range(1, n + 1): r = mul(r, lin(i, c))
        return r
    def invG(n, c):
        if n >= 0: return inv(G(n, c))
        r = one
        for i in range(n + 1, 1): r = mul(r, lin(i, c))
        return r
    Cb = lambda a, al, b, be: mul(G(a, al), mul(invG(b, be), invG(a - b, al - be)))
    def W(m, k):
        f = 1
        for i in range(1, m - k + 1): f *= i
        return mul(G(m + k, 2), inv(mul(mul(G(k, 1), G(k, 1)), lin(f, 0))))
    def Mk(k):
        s = Z
        for j in range(k + 1):
            c = Cb(k, 1, j, 1); s = add(s, mul(mul(c, c), Cb(2 * j, 2, k, 1)))
        return s
    def yseq(K):
        y = [one]
        for r in range(1, K + 1):
            x = lin(r, 1); x1 = lin(r - 1, 1); t = add(mul(lin(7 * r, 7), x1), [2] + [0] * (N - 1))
            y.append(mul(add(mul(t, y[-1]), mul(mul(x1, x1), y[-2] if r >= 2 else Z), 8), inv(mul(x, x))))
        return y
    return dict(mul=mul, inv=inv, lin=lin, add=add, one=one, Z=Z, G=G, Cb=Cb, W=W, Mk=Mk, yseq=yseq, I=I)
R = ring(None, 6)
y = R['yseq'](12)
print('(a) M_k == y_k mod u^3, k<=12:', all(R['Mk'](k)[:3] == y[k][:3] for k in range(13)))
okm = True
for p in primes(11, 100):
    S = ring(p, 3); yy = S['yseq'](p - 1)
    okm &= all(S['Mk'](k) == yy[k] for k in range(p))
print('(a mod p) M_k == y_k mod (p,u^3) for all k<p, 11<=p<100:', okm)
okb = True
for m in range(8):
    for j in range(m + 1):
        L = R['Z']
        for k in range(j, m + 1):
            c = R['Cb'](k, 1, j, 1); L = R['add'](L, R['mul'](R['W'](m, k), R['mul'](R['mul'](c, c), R['Cb'](2 * j, 2, k, 1))))
        okb &= L == R['mul'](R['W'](m, j), R['W'](m, j))
print('(b) shifted Strehl exact mod u^6, m<=7:', okb)
okc = True
for n in range(1, 9):
    for j in range(n):
        L = R['Z']
        for m in range(j, n): L = R["add"](L, R["mul"](R["lin"](2 * m + 1, 2), R["mul"](R["W"](m, j), R["W"](m, j))))  # W(m,j)=0 for m<j
        f = 1
        for i in range(1, n - j): f *= i
        g = R['mul'](R['G'](n + j, 2), R['inv'](R['mul'](R['mul'](R['G'](j, 1), R['G'](j, 1)), R['lin'](f, 0))))
        okc &= L == R['mul'](R['mul'](g, g), R['inv'](R['lin'](2 * j + 1, 2)))
print('(c) Gosper sum exact mod u^6, n<=8:', okc)
sys.path.insert(0, '/tmp'); import importlib
ok = True
for p in primes(11, 200):
    S = ring(p, 5); mul, inv, lin, add, G, I = S['mul'], S['inv'], S['lin'], S['add'], S['G'], S['I']
    n = (p - 1) // 2; B = bmod(p) % p; q2 = (pow(2, p - 1, p * p) - 1) // p % p; q = 3 * q2 % p
    # (d) L_p with the j=n term computed after cancelling (p+2u)
    L = S['Z']
    for j in range(p):
        f = 1
        for i in range(1, p - j): f = f * i % p
        if j == n:
            num = S['one']
            for l in range(1, p + j + 1):
                if l != p: num = mul(num, lin(l, 2))
            g = mul(num, inv(mul(mul(G(j, 1), G(j, 1)), lin(f, 0))))
            L = add(L, mul(mul(g, g), lin(p, 2)))
        else:
            g = mul(G(p + j, 2), inv(mul(mul(G(j, 1), G(j, 1)), lin(f, 0))))
            L = add(L, mul(mul(g, g), inv(lin(2 * j + 1, 2))))
    ok &= L == [0, 2, 0, 0, 12 * B % p]
    if p <= 31:
        yk = S['Mk']
        LD = S['Z']
        Ms = [yk(k) for k in range(p)]
        for m in range(p):
            A = S['Z']
            for k in range(m + 1): A = add(A, mul(S['W'](m, k), Ms[k]))
            LD = add(LD, mul(lin(2 * m + 1, 2), A))
        ok &= LD == L
    Mp = S['Mk'](p - 1)
    ok &= (Mp[3] - (q ** 3 * I(6) + 51 * B * I(16))) % p == 0
    # (e) decomposition
    def prodser(terms):
        r = S['one']
        for a, b, e in terms:
            f = lin(1, a * I(b) % p)
            r = mul(r, f if e == 1 else inv(f))
        return r
    An = prodser([(1, i, -1) for i in range(1, n + 1)] * 2)
    dec = An
    for j in range(n):
        Pj = prodser([(2, i, 1) for i in range(1, 2 * j + 1)] + [(1, s, -1) for s in range(1, 2 * j + 2)] + [(1, i, -1) for i in range(1, j + 1)] * 2)
        Qj = prodser([(-1, s, 1) for s in range(1, 2 * j + 1)] + [(-1, s, 1) for s in range(1, j + 1)] * 2 + [(-2, s, -1) for s in range(1, 2 * j + 2)])
        dec = add(dec, mul([0, I(2 * j + 1)] + [0] * 3, add(Pj, Qj, -2)))
    ok &= dec[:4] == Mp[:4]
    Hh = [0] * p; H2 = [0] * p
    for k in range(1, p): Hh[k] = (Hh[k - 1] + I(k)) % p; H2[k] = (H2[k - 1] + I(k * k)) % p
    Wd = 0
    for j in range(n):
        t = I(2 * j + 1); gg = (Hh[2 * j] - 2 * Hh[j]) % p; ee = (3 * H2[2 * j] - 2 * H2[j]) % p
        Wd = (Wd + t * (-gg * gg * I(2) - 5 * gg * t - 7 * t * t - 3 * I(2) * ee)) % p
    ok &= (Wd - (-37 * I(6) * q2 ** 3 + 89 * I(48) * B)) % p == 0
    ok &= ((32 * I(3) * q2 ** 3 + 4 * I(3) * B + Wd) - Mp[3]) % p == 0
    ok &= ((6 * B - Mp[3] + B * I(2)) - (-q ** 3 * I(6) + 53 * B * I(16))) % p == 0
print('(d)-(g) at all primes 11<=p<200 (direct LHS for p<=31):', ok)
