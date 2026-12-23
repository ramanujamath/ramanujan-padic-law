"""lem:f72input (sec/families.tex): the integral weakly holomorphic input for the (17,6,72) Green function G^eps,
eps = (W2,W3,W6) = (-,-,+), on X_0(6), and its vector-valued lift for the lattice L of X_0(6)^2.

h = eta(t)^2 eta(2t)^2 eta(3t)^2 eta(6t)^2 (6.4.a.a), P_d = E2(t) - d E2(dt),
A' = (P2 + P3 - P6)/2 = 1 - 12 sum sigma(n) q^n + 24 sum sigma(n) q^{2n} + 36 sum sigma(n) q^{3n} - 72 sum sigma(n) q^{6n},
f' = A'/h in M^!_{-2}(Gamma_0(6)).
Checks: integral q-expansions; A'|W_Q = eps_Q A' and f'|W_Q = eps_Q f' numerically; then the lift
F' = sum_{gamma in Gamma_0(6)\\SL_2(Z)} (f'|gamma) rho(gamma)^{-1} e_0 (dual Weil representation, as in scripts/a2_bly_lift.py):
its principal part, and integrality of all coefficients computed.
Usage: python3 scripts/f17672_y0/input_lift.py -> data/anomalous/families/f17672_y0/input_lift.txt
"""
import os, math
import numpy as np
from mpmath import mp, mpc, exp, pi, qp
mp.dps = 30
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', '..')
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
NN = 60
def sig(n): return sum(d for d in range(1, n+1) if n % d == 0)
def s_(n, d): return sig(n//d) if n % d == 0 else 0
A = [1]+[-12*sig(n)+24*s_(n, 2)+36*s_(n, 3)-72*s_(n, 6) for n in range(1, NN)]
H = [0]*NN; H[0] = 1
for n in range(1, NN):
    for d in (n, 2*n, 3*n, 6*n):
        if d >= NN: continue
        for _ in range(2):
            for k in range(NN-1, d-1, -1): H[k] -= H[k-d]
Iv = [0]*NN; Iv[0] = 1
for k in range(1, NN): Iv[k] = -sum(H[j]*Iv[k-j] for j in range(1, k+1))
f = [sum(A[j]*Iv[k-j] for j in range(k+1)) for k in range(NN)]
say("A' =", A[:10]); say("q f' =", f[:14])
def E2(t, N=200):
    q = exp(2j*pi*t); return 1-24*sum(sig(n)*q**n for n in range(1, N))
def P(d, t): return E2(t)-d*E2(d*t)
def eta(t): return exp(2j*pi*t/24)*qp(exp(2j*pi*t))
def hh(t): return (eta(t)*eta(2*t)*eta(3*t)*eta(6*t))**2
def AA(t): return (P(2, t)+P(3, t)-P(6, t))/2
def ff(t): return AA(t)/hh(t)
W = {2: (2, -1, 6, -2), 3: (3, 1, 6, 3), 6: (0, -1, 6, 0)}
def slash(fn, M, t, k):
    a, b, c, d = M; Q = a*d-b*c
    return Q**(mp.mpf(k)/2)*(c*t+d)**(-k)*fn((a*t+b)/(c*t+d))
for Q, M in W.items():
    for t in (mpc('0.13', '0.45'), mpc('-0.21', '0.38')):
        say("Q=%d  A'|W/A' = %s   f'|W/f' = %s" % (Q, mp.nstr(slash(AA, M, t, 2)/AA(t), 12), mp.nstr(slash(ff, M, t, -2)/ff(t), 12)))
# ---- vector-valued lift (copied from scripts/a2_bly_lift.py with the new signs and coefficients)
N = 6
mus = [(b, g) for b in range(N) for g in range(N)]; idx = {m: i for i, m in enumerate(mus)}
def Qf(m): b, g = m; return (b*g/N) % 1
def bil(m, n): return ((m[0]*n[1]+n[0]*m[1])/N) % 1
e = lambda x: np.exp(2j*np.pi*x)
T = np.diag([e(Qf(m)) for m in mus])
S = np.array([[e(-bil(m, n)) for m in mus] for n in mus])/N
I = np.eye(36); Z = S@S
def rho(M):
    a, b, c, d = M; R = I.astype(complex); word = []; Am = np.array([[a, b], [c, d]])
    while Am[1, 0] != 0:
        k = Am[0, 0]//Am[1, 0]; word.append(('T', k)); Am = np.array([[1, -k], [0, 1]])@Am
        word.append(('S', 1)); Am = np.array([[0, 1], [-1, 0]])@Am
    sgn = Am[0, 0]; m = Am[0, 1]*sgn
    for w, k in word:
        R = R@(np.linalg.matrix_power(T, k) if k >= 0 else np.linalg.matrix_power(np.linalg.inv(T), -k)) if w == 'T' else R@S
    R = R@(np.linalg.matrix_power(T, m) if m >= 0 else np.linalg.matrix_power(np.linalg.inv(T), -m))
    if sgn < 0: R = R@Z
    return R
e0 = np.zeros(36); e0[idx[(0, 0)]] = 1
eps = {1: 1, 2: -1, 3: -1, 6: 1}
reps = [((1, 0, 0, 1), 1)]+[((0, -1, 1, j), 6) for j in range(6)]+[((1, j, 2, 2*j+1), 3) for j in range(3)]+[((1, j, 3, 3*j+1), 2) for j in range(2)]
coef = {}
for g, Q in reps:
    a, b, c, d = g
    if Q == 1: Mm = np.eye(2)
    else:
        w = np.array(W[Q], float).reshape(2, 2)/math.sqrt(Q); Mm = np.linalg.inv(w)@np.array([[a, b], [c, d]], float)
    assert abs(Mm[1, 0]) < 1e-12
    A_, B_, D_ = Mm[0, 0], Mm[0, 1], Mm[1, 1]
    v = np.linalg.inv(rho(g))@e0
    for k, cn in enumerate(f[:30]):
        n = k-1; ex = n*A_/D_; amp = eps[Q]*D_**2*e(n*B_/D_)*cn
        for i, x in enumerate(v):
            if abs(x) > 1e-12:
                key = (mus[i], round(ex, 6)); coef[key] = coef.get(key, 0)+amp*x
bad = 0; nz = 0
for (m, ex), val in sorted(coef.items(), key=lambda kv: (kv[0][1], kv[0][0])):
    if abs(val) > 1e-8: nz += 1
    if ex < 0 and abs(val) > 1e-8: say('principal part: q^%s e_%s : %s' % (ex, m, np.round(val, 8)))
    tol = 1e-4+1e-11*abs(val)
    if ex <= 4.5 and (abs(val.imag) > tol or abs(val.real-round(val.real)) > tol):
        bad += 1
        if bad < 12: say('  non-integral:', m, ex, np.round(val, 6))
maxex = max(ex for (m, ex) in coef)
nc = sum(1 for (m, ex) in coef if ex <= 4.5)
say('coefficients with exponent <= 4.5 (complete with q^28 of f\'), all 36 components: %d, nonzero: %d, non-integral: %d' % (nc, nz, bad))
open(os.path.join(ROOT, 'data', 'anomalous', 'families', 'f17672_y0', 'input_lift.txt'), 'w').write('\n'.join(out)+'\n')
