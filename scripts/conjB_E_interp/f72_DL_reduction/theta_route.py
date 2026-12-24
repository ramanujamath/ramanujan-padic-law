"""Round 16 for (17,6,72) (E): rem:thetaroute in sec/digits.tex (negative/structural checks, exact over Q).
(1) termwise Strehl for cubes with all indices shifted by u fails already at u=0: sum_k W(m,k,u) C(k+u,j+u)^3 != W(m,j,u)^2.
(2) half-shifted MacMahon sum M_k = sum_j C(k+u,j+u/2)^2 C(2j+u,k+u) equals y_k mod u^2; its u^2 discrepancy is 2 sigma_k - eps_k with eps_1=1/2, eps_2=3/8.
(4) the boundary-free deformation M0_k = sum_j C(k+u,j) C(k+u,j+u) C(2j+u,k+u) is not a solution: [u^2](M0-y)_2 = 23/2, not 2 sigma_2 = 8.
(3) the half-shifted Strehl identity sum_k W(m,k,u) C(k+u,j+u/2)^2 C(2j+u,k+u) = C(m+u,j+u/2)^2 C(m+j+3u/2,j+u/2)^2 holds mod u^2 and fails at u^2."""
from fractions import Fraction as Fr
N = 4
def mul(A, B): return [sum(A[i] * B[n - i] for i in range(n + 1)) for n in range(N)]
def inv(A):
    r = [1 / Fr(A[0])]
    for n in range(1, N): r.append(-sum(A[i] * r[n - i] for i in range(1, n + 1)) * r[0])
    return r
def lin(a, b): return [Fr(a), Fr(b)] + [Fr(0)] * (N - 2)
def add(A, B, c=1): return [a + c * b for a, b in zip(A, B)]
one = [Fr(1)] + [Fr(0)] * (N - 1); Z = [Fr(0)] * N
def poch(a, b, n):
    r = one
    for j in range(n): r = mul(r, lin(a + j, b))
    return r
fac = lambda n: 1 if n <= 1 else n * fac(n - 1)
h = Fr(1, 2)
W = lambda m, k: mul(poch(1, 2, m + k), inv(mul(mul(poch(1, 1, k), poch(1, 1, k)), lin(fac(m - k), 0))))
Cb = lambda a, ca, b, cb: mul(poch(1, ca, a), inv(mul(poch(1, cb, b), poch(1, ca - cb, a - b))))
cube = lambda c: mul(mul(c, c), c)
f1 = any(sum(W(m, k)[0] * cube(Cb(k, 1, j, 1))[0] for k in range(j, m + 1)) != mul(W(m, j), W(m, j))[0] for m in range(1, 5) for j in range(m + 1))
print('(1) cube Strehl fails at u=0:', f1)
y = [one]
for r in range(1, 9):
    x = lin(r, 1); x1 = lin(r - 1, 1); t = add(mul(lin(7 * r, 7), x1), [Fr(2)] + [Fr(0)] * (N - 1))
    y.append(mul(add(mul(t, y[-1]), mul(mul(x1, x1), y[-2] if r >= 2 else Z), 8), inv(mul(x, x))))
sig = [Fr(0), Fr(1)]
for n in range(2, 9): sig.append(((7 * n * n - 7 * n + 2) * sig[-1] + 8 * (n - 1) ** 2 * sig[-2]) / Fr(n * n))
summ = lambda k, j: mul(mul(Cb(k, 1, j, h), Cb(k, 1, j, h)), Cb(2 * j, 1, k, 1))
eps = []; ok2 = True
for k in range(9):
    M = Z
    for j in range((k + 1) // 2, k + 1): M = add(M, summ(k, j))
    d = add(M, y[k], -1); ok2 = ok2 and d[:2] == [0, 0]; eps.append(2 * sig[k] - d[2])
print('(2) M == y mod u^2:', ok2, ' eps_k =', [str(e) for e in eps[:4]])
ok3 = True; fail3 = False
for m in range(6):
    for j in range(m + 1):
        L = Z
        for k in range(j, min(m, 2 * j) + 1): L = add(L, mul(W(m, k), summ(k, j)))
        c1 = Cb(m, 1, j, h); c2 = Cb(m + j, Fr(3, 2), j, h)
        d = add(L, mul(mul(c1, c1), mul(c2, c2)), -1)
        ok3 = ok3 and d[:2] == [0, 0]; fail3 = fail3 or d[2] != 0
print('(3) half-shifted Strehl holds mod u^2:', ok3, ' fails at u^2:', fail3)

M0 = Z
for j in (1, 2): M0 = add(M0, mul(mul(Cb(2, 1, j, 0), Cb(2, 1, j, 1)), Cb(2 * j, 1, 2, 1)))
print('(4) [u^2](M0-y)_2 =', add(M0, y[2], -1)[2], ' 2*sigma_2 =', 2 * sig[2])
