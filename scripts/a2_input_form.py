"""Integral weight -2 input for the twisted Green function G^eps of (10,3,9).

h = eta(t)^2 eta(2t)^2 eta(3t)^2 eta(6t)^2  (newform 6.4.a.a),
A = -(P2 - P3 + P6)/4,  P_d = E2(t) - d E2(d t),
f = A/h in M^!_{-2}(Gamma_0(6)).
Checks: exact integral q-expansions; Atkin-Lehner action on P_2, P_3, P_6
(numerically, then the eps=(-,+,-) eigenvector); f|W_Q = eps_Q f numerically.
mpmath only.
"""
from fractions import Fraction
from mpmath import mp, mpc, exp, pi, qp, matrix, lu_solve
mp.dps = 40
NN = 120

def sig(n): return sum(d for d in range(1, n + 1) if n % d == 0)
def s(n, d): return sig(n // d) if n % d == 0 else 0

A = [1] + [6 * (sig(n) - 2 * s(n, 2) + 3 * s(n, 3) - 6 * s(n, 6)) for n in range(1, NN)]
H = [0] * NN; H[0] = 1
for n in range(1, NN):
    for d in (n, 2 * n, 3 * n, 6 * n):
        if d >= NN: continue
        for _ in range(2):
            for k in range(NN - 1, d - 1, -1): H[k] -= H[k - d]
I = [0] * NN; I[0] = 1
for k in range(1, NN): I[k] = -sum(H[j] * I[k - j] for j in range(1, k + 1))
f = [sum(A[j] * I[k - j] for j in range(k + 1)) for k in range(NN)]
assert all(isinstance(c, int) for c in f)
print('h/q =', H[:8]); print('A   =', A[:8]); print('q*f =', f[:10])

def E2(t, N=NN):
    q = exp(2j * pi * t)
    return 1 - 24 * sum(sig(n) * q ** n for n in range(1, N))
def P(d, t): return E2(t) - d * E2(d * t)
W = {2: (2, -1, 6, -2), 3: (3, 1, 6, 3), 6: (0, -1, 6, 0)}
def slash(fn, M, t, k):
    a, b, c, d = M; Q = a * d - b * c
    return Q ** (mp.mpf(k) / 2) * (c * t + d) ** (-k) * fn((a * t + b) / (c * t + d))
pts = [mpc('0.11', '0.47'), mpc('-0.2', '0.51'), mpc('0.31', '0.49')]
B = matrix([[P(d, p) for d in (2, 3, 6)] for p in pts])
for Q, M in W.items():
    rows = []
    for d in (2, 3, 6):
        v = matrix([slash(lambda t, d=d: P(d, t), M, p, 2) for p in pts])
        rows.append([int(round(float(x.real))) for x in lu_solve(B, v)])
    print('P_d|W_%d in basis (P2,P3,P6):' % Q, rows)
def eta(t): return exp(2j * pi * t / 24) * qp(exp(2j * pi * t))
def hh(t): return (eta(t) * eta(2 * t) * eta(3 * t) * eta(6 * t)) ** 2
def AA(t): return -(P(2, t) - P(3, t) + P(6, t)) / 4
def ff(t): return AA(t) / hh(t)
for Q, M in W.items():
    for t in (mpc('0.13', '0.45'), mpc('-0.21', '0.38')):
        print('Q=%d  h|W/h=%s  f|W/f=%s' % (Q, mp.nstr(slash(hh, M, t, 4) / hh(t), 15),
                                           mp.nstr(slash(ff, M, t, -2) / ff(t), 15)))
