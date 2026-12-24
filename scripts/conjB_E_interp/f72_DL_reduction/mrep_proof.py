"""Round 19 for (17,6,72) (E): proof of obs:Mrep (now prop:Mrep) in sec/digits.tex.
H(k,j) = C(k+w,j+w)^2 C(2j+2w,k+w) (Gamma binomials, normalized), M_k = sum_{j=0}^k H(k,j).
 (a) symbolic: with R(k,j) = (j+w)^2 (2j-3k-w)/(k+w), the deformed Franel operator
     F_k = (k+w)^2 - c(k) S_k^{-1} - 8(k-1+w)^2 S_k^{-2},  c(k) = 7(k+w)(k+w-1)+2,
     satisfies F_k H(k,j) = R(k,j+1)H(k,j+1) - R(k,j)H(k,j) (rational identity of term ratios);
 (b) exact over Q, mod w^8: F_k M_k = -R(k,0)H(k,0) for 1<=k<=12, and R(k,0)H(k,0) = O(w^3)
     with [w^3] = 3(-1)^k/k;
 (c) hence M_k == y_k mod w^3 (rechecked k<=12), and [w^3](M_k - y_k) solves the Franel
     recurrence with forcing 3(-1)^(k-1)/k."""
import sympy as sp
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
k, j, w = sp.symbols('k j w')
c = lambda kk: 7 * (kk + w) * (kk + w - 1) + 2
s1 = (k - j)**2 / ((k + w) * (2 * j + w - k + 1))
s2 = (k - j)**2 * (k - j - 1)**2 / ((k + w) * (k + w - 1) * (2 * j + w - k + 1) * (2 * j + w - k + 2))
r = (k + w)**2 - c(k) * s1 - 8 * (k - 1 + w)**2 * s2
rho = 2 * (2 * j + 2 * w + 1) * (k - j)**2 / ((j + w + 1) * (2 * j + w - k + 1) * (2 * j + w - k + 2))
Rs = lambda jj: (jj + w)**2 * (2 * jj - 3 * k - w) / (k + w)
print('(a) certificate identity:', sp.simplify(Rs(j + 1) * rho - Rs(j) - r) == 0)
N = 8
S = ring(None, N); mul, add, lin, Cb, Z = S['mul'], S['add'], S['lin'], S['Cb'], S['Z']
H = lambda kk, jj: mul(mul(Cb(kk, 1, jj, 1), Cb(kk, 1, jj, 1)), Cb(2 * jj, 2, kk, 1))
M = [S['Mk'](kk) for kk in range(13)]
y = S['yseq'](12)
ok = True; ok3 = True
for kk in range(1, 13):
    x = lin(kk, 1); x1 = lin(kk - 1, 1); ck = add(mul(lin(7 * kk, 7), x1), [2] + [0] * (N - 1))
    FM = add(add(mul(mul(x, x), M[kk]), mul(ck, M[kk - 1]), -1), mul(mul(x1, x1), M[kk - 2] if kk >= 2 else Z), -8)
    R0 = mul(mul([0, 0, 1] + [0] * (N - 3), add(lin(-3 * kk, 0), lin(0, -1))), S['inv'](x))
    G0 = mul(R0, H(kk, 0))
    ok &= add(FM, G0) == Z
    ok3 &= G0[:3] == [0, 0, 0] and G0[3] == Fr(3 * (-1)**kk, kk)
print('(b) F_k M_k = -R(k,0)H(k,0), k<=12, mod w^8:', ok, '; forcing O(w^3) with [w^3] = 3(-1)^k/k:', ok3)
print('(c) M_k == y_k mod w^3, k<=12:', all(M[kk][:3] == y[kk][:3] for kk in range(13)))
d3 = [M[kk][3] - y[kk][3] for kk in range(13)]
okd = all(kk**2 * d3[kk] - (7 * kk * (kk - 1) + 2) * d3[kk - 1] - 8 * (kk - 1)**2 * (d3[kk - 2] if kk >= 2 else 0) == Fr(3 * (-1)**(kk - 1), kk) for kk in range(1, 13))
print('    [w^3](M_k - y_k) solves Franel with forcing 3(-1)^(k-1)/k, k<=12:', okd)
