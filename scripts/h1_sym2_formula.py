"""Check  Phi(x) = W(x) E(-delta) Delta W(x^p)^{-1}  (exact, as power series) for the symmetric-square x-families,
where W is lower triangular built from Y0 and s = theta log q, q the mirror map, delta = (1/p) log(q(x^p)/q(x)^p)."""
import sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H

def ser_ops(M):
    def mul(A, B): return [sum(A[i] * B[j - i] for i in range(j + 1)) for j in range(M)]
    def inv(A):
        R = [Fr(0)] * M; R[0] = 1 / A[0]
        for n in range(1, M): R[n] = -sum(A[i] * R[n - i] for i in range(1, n + 1)) / A[0]
        return R
    def th(A): return [n * A[n] for n in range(M)]
    def logser(A):   # log of A with A[0]=1: theta log A = theta A / A
        tA = mul(th(A), inv(A)); return [Fr(0)] + [tA[n] / n for n in range(1, M)]
    def sub_p(A, p):
        out = [Fr(0)] * M
        for n in range(0, (M - 1) // p + 1): out[n * p] = A[n]
        return out
    return mul, inv, th, logser, sub_p

def check(abc, p, M):
    mul, inv, th, logser, sub_p = ser_ops(M)
    r = H.r_coeffs(*abc, M, 2)
    Y0 = [r[n][0] for n in range(M)]; F1 = [r[n][1] for n in range(M)]
    ell = mul(F1, inv(Y0))                      # log(q/x)
    # delta = (1/p)(ell(x^p) - p ell(x))  since log q = log x + ell, log(x^p) = p log x
    delta = [(sub_p(ell, p)[n] - p * ell[n]) / p for n in range(M)]
    s = [Fr(1) + th(ell)[n] if n == 0 else th(ell)[n] for n in range(M)]   # theta log q = 1 + theta ell
    y, y1, y2 = Y0, th(Y0), th(th(Y0)); s1 = th(s)
    def at_T(A): return sub_p(A, p)
    yT, y1T, y2T, sT, s1T = map(at_T, (y, y1, y2, s, s1))
    iy = inv(yT); isT = inv(sT)
    L00 = iy
    L10 = [-x for x in mul(mul(y1T, mul(iy, iy)), isT)]
    # L20 = -( y''/y - (2 y' s + y s') y'/(y^2 s) ) / (y s^2)
    t1 = mul(y2T, iy)
    t2 = mul(mul([2 * a + b for a, b in zip(mul(y1T, sT), mul(yT, s1T))], y1T), mul(mul(iy, iy), isT))
    L20 = [-x for x in mul([a - b for a, b in zip(t1, t2)], mul(iy, mul(isT, isT)))]
    d2 = mul(delta, delta)
    row0 = mul(y, [L00[n] - p * mul(delta, L10)[n] + Fr(p * p, 2) * mul(d2, L20)[n] for n in range(M)])
    Phi, G, F = H.frob(*abc, p, M)
    diff = [row0[n] - Phi[0][0][n] for n in range(M)]
    return min(H.vp(x, p) for x in diff)

if __name__ == '__main__':
    for abc in [(7, 2, -8), (12, 4, 32), (2, 1, 1), (16, 4, 0)]:
        for p in (7, 11):
            print(abc, p, 'v_p(Phi_00 - formula) min over coefficients (99 = exact):', check(abc, p, 3 * p))
