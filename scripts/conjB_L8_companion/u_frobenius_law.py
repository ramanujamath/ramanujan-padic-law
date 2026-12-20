"""cor:L8Lucas and obs:L8Ulaw in sec/digits.tex (L8, chi = chi_{-4}(p), E = E_{p-3}, w = (x^p - Vx)/p).
 (1) Structure: x = T/(1+4T)^2 with T = eta(t)^8 eta(8t)^8/(eta(2t)^8 eta(4t)^8), and
     h = -E4/30 + 11 E4(2t)/30 - 22 E4(4t)/15 + 32 E4(8t)/15 in M_4(Gamma_0(8)), but x h is not in M_4(Gamma_0(8)).
 (2) The law U(h x^{pj}) == x^j h + 16 j(2j+1) chi p^2 E x^{j+1} h (mod p^3), 0 <= j <= 5, first N coefficients, 5 <= p <= P.
 (3) U(h w^2) == 64 chi E x^3 h (mod p), same range.
 (4) cor:L8Lucas in coefficient form: a(pn,pm) == a(n,m) (mod p^2), a(n,m) = [x^m] F (x/q)^n, 0 <= m <= n, p in {5,7,11}.
Usage: python3 u_frobenius_law.py [P [N]]  (defaults 31 40) -> data/anomalous/outside/conjB_L8_u_frobenius_law.txt
"""
import sys, os
import flint
from sympy import primerange, euler, divisor_sigma, Rational, Matrix
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
from wronskian2 import series
from t1_uniform import qx_exact
P = int(sys.argv[1]) if len(sys.argv) > 1 else 31
N = int(sys.argv[2]) if len(sys.argv) > 2 else 40
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
# (1)
M = 60; flint.ctx.cap = M + 5; S = flint.fmpq_series
qx, v = qx_exact(M + 10)
xq = S([0] + [qx[i] for i in range(1, M)]).reversion()
Fq = S(v[:M])(xq); txq = S([i * xq[i] for i in range(M)])
h = Fq * S([txq[i + 1] for i in range(M - 1)]) * S([xq[i + 1] for i in range(M - 1)]).inv()
n0 = M - 5
def eta_prod(exps, n):
    f = [0] * n; f[0] = 1
    for d, e in exps.items():
        for k in range(1, n):
            if d * k >= n: break
            for _ in range(abs(e)):
                if e > 0:
                    for i in range(n - 1, d * k - 1, -1): f[i] -= f[i - d * k]
                else:
                    for i in range(d * k, n): f[i] += f[i - d * k]
    s = sum(d * e for d, e in exps.items()) // 24
    return [0] * s + f[:n - s]
T = S(eta_prod({1: 8, 2: -8, 4: -8, 8: 8}, M))
one = S([1] + [0] * (M - 1))
ok_x = all((xq * (one + 4 * T) * (one + 4 * T) - T)[i] == 0 for i in range(n0))
E4 = lambda d: [1] + [240 * divisor_sigma(m // d, 3) if m % d == 0 else 0 for m in range(1, n0)]
hc = [Rational(int(h[i].p), int(h[i].q)) for i in range(n0)]
comb = [Rational(-1, 30), Rational(11, 30), Rational(-22, 15), Rational(32, 15)]
ok_h = all(sum(c * E4(d)[i] for c, d in zip(comb, (1, 2, 4, 8))) == hc[i] for i in range(n0))
B = Matrix([E4(1), E4(2), E4(4), E4(8), eta_prod({2: 4, 4: 4}, n0)]).T
xh = h * xq; xhc = Matrix([Rational(int(xh[i].p), int(xh[i].q)) for i in range(n0)])
sol = B[:20, :].solve_least_squares(xhc[:20, :])
say('(1) x == T/(1+4T)^2:', ok_x, '; h == Eisenstein combination:', ok_h, '; x h in M_4(Gamma_0(8)):', B * sol == xhc)
# (2), (3)
n2 = ok2 = ok3 = 0
for p in primerange(5, P + 1):
    n2 += 1; m = 4; NN = p * (N + 2) + 10
    R, qx_, v_, x, Fq_, g, hh = series(p, NN, m)
    co = lambda f: [int(c) for c in f.coeffs()] + [0] * NN
    chi = 1 if p % 4 == 1 else -1; E = int(euler(p - 3)) % p
    xp = R.pw(x, p); cur = hh; xj = R.P([1]); good = True
    for j in range(6):
        A = co(cur); Bc = co(R.mul(hh, xj)); C = co(R.mul(hh, R.mul(xj, x)))
        good &= all((A[p * k] - Bc[k] - 16 * j * (2 * j + 1) * chi * E * p * p * C[k]) % p**3 == 0 for k in range(N))
        cur = R.mul(cur, xp); xj = R.mul(xj, x)
    ok2 += good
    xpc = co(xp); xc = co(x); w = [xpc[i] - (xc[i // p] if i % p == 0 else 0) for i in range(NN)]
    assert all(c % p == 0 for c in w)
    w = R.P([(c // p) % p**m for c in w])
    A = co(R.mul(hh, R.mul(w, w))); C = co(R.mul(hh, R.pw(x, 3)))
    g3 = all((A[p * k] - 64 * chi * E * C[k]) % p == 0 for k in range(N)); ok3 += g3
    say(f'p={p}: (2) {good}  (3) {g3}')
say(f'(2) law for 0<=j<=5, primes 5<=p<={P}, {N} coefficients: {ok2}/{n2};  (3) U(h w^2) == 64 chi E x^3 h: {ok3}/{n2}')
# (4)
K = 90; flint.ctx.cap = K + 5
qx, v = qx_exact(K + 10)
Qinv = S([qx[i + 1] for i in range(K - 1)]).inv(); Fx = S(v[:K])
ok4 = tot4 = 0
for p in (5, 7, 11):
    for n in range(1, (K - 1) // p + 1):
        A1 = Fx * Qinv ** n; A2 = Fx * Qinv ** (p * n)
        for mm in range(n + 1):
            if p * mm >= K - 1: break
            d = A2[p * mm] - A1[mm]; tot4 += 1
            ok4 += int(d.p) % p**2 == 0
say(f'(4) a(pn,pm) == a(n,m) mod p^2, p in (5,7,11), pn < {K}: {ok4}/{tot4}')
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'conjB_L8_u_frobenius_law.txt'), 'w').write('\n'.join(out) + '\n')
