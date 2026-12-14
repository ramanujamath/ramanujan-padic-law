"""G3: the truncated companion sum versus the p-depleted Eichler integral.
Psi(q) = theta_q^{-3}(g), g = 2 x h (h = F theta_q x / x weight-4 Eisenstein), so Psi = y/F with D y = 2x.
Psi^flat(q) = sum_{p nmid n} g_n q^n / n^3  (p-depleted).  Check, as power series in x mod p (degree < (J+1)p):
    Psi^flat(q(x)) - 2 s_p(x)/F(x)   is a power series in x^p        (nu(x^p)),
where s_p is the truncated second solution and F the full period series."""
import os, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H
import companion_eisenstein as CE
from anomaly_second_solution import second_solution
def red(x, p): x = Fr(x); return x.numerator * pow(x.denominator, -1, p) % p
def pinv(A, p):
    n = len(A); R = [0]*n; R[0] = pow(A[0], -1, p)
    for k in range(1, n): R[k] = -sum(A[i]*R[k-i] for i in range(1, k+1)) * R[0] % p
    return R
def pmul(A, B, p):
    n = len(A); C = [0]*n
    for i, x in enumerate(A):
        if x:
            for j in range(n-i): C[i+j] = (C[i+j] + x*B[j]) % p
    return C
def run(a, b, c, p, J=4):
    N = (J+1)*p; CE.N = N
    r = H.r_coeffs(a, b, c, N, 2)
    F0 = [r[n][0] for n in range(N)]; F1 = [r[n][1] for n in range(N)]
    qx = [Fr(0)] + CE.exp0(CE.mul(F1, CE.inv(F0)))[:N-1]
    xq = CE.revert(qx); Fq = CE.compose(F0, xq)
    xo = xq[1:] + [Fr(0)]; tx = [(k+1)*xq[k+1] for k in range(N-1)] + [Fr(0)]
    g = [2*v for v in CE.mul(xq, CE.mul(Fq, CE.mul(tx, CE.inv(xo))))]
    Pf = [g[n]/n**3 if n and n % p else Fr(0) for n in range(N)]
    R = [red(v, p) for v in CE.compose(Pf, qx)]
    s = second_solution(a, b, c, p) + [0]*(N-p)
    Fx = [red(v, p) for v in F0]
    base = pmul([2*v % p for v in s], pinv(Fx, p), p)
    nu = [(R[n] - base[n]) % p for n in range(N)]
    return all(nu[n] == 0 for n in range(N) if n % p), [nu[j*p] for j in range(J+1)]
if __name__ == '__main__':
    for nm, abc in [('toy', (2, 1, 1)), ('6A', (7, 2, -8)), ('(10,3,9)', (10, 3, 9)), ('L8', (12, 4, 32)), ('L5', (11, 3, -1))]:
        for p in (7, 11, 13):
            if abc[2] % p == 0: continue
            ok, nu = run(*abc, p)
            print(nm, p, 'Psi^flat(q(x)) - 2 s_p/F is a series in x^p:', ok, ' nu =', nu)
