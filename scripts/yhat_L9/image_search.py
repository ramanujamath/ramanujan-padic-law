"""Which weights N(M) x^M/((2M+1)binom(2M,M)), N in a given finite basis, telescope over Zagier solutions?
Unknowns: coefficients of R = P/Q (Q universal) and of N; homogeneous system, nullspace dimension."""
from fractions import Fraction as Fr
import sys, math
sys.path.insert(0, __file__.rsplit('/', 1)[0])

def nullspace(rows):
    rows = [r[:] for r in rows]; n = len(rows[0]); piv = []; ri = 0
    for col in range(n):
        pr = next((i for i in range(ri, len(rows)) if rows[i][col] != 0), None)
        if pr is None: continue
        rows[ri], rows[pr] = rows[pr], rows[ri]
        pv = rows[ri][col]; rows[ri] = [v/pv for v in rows[ri]]
        for i in range(len(rows)):
            if i != ri and rows[i][col] != 0:
                f = rows[i][col]; rows[i] = [a - f*b for a, b in zip(rows[i], rows[ri])]
        piv.append(col); ri += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [Fr(0)]*n; v[f] = Fr(1)
        for i, col in enumerate(piv): v[col] = -rows[i][f]
        basis.append(v)
    return basis

def run(a, b, c, x, Nbasis, K=3, e=4, dextra=0):
    Q = lambda M: math.prod([Fr(M+k)**e for k in range(-K, K+1)])
    d = (2*K+1)*e + dextra
    nb = len(Nbasis)
    rows = []
    for M in range(K+2, K+2 + d + nb + 40):
        q0, q1, q2 = Q(M), Q(M+1), Q(M+2)
        co = []
        for i in range(d+1):
            r0, r1, r2 = Fr(M)**i/q0, Fr(M+1)**i/q1, Fr(M+2)**i/q2
            co.append(2*x*(2*M+3)*(M+2)*(a*M*(M+1)+b)*r1 - c*x*x*(M+1)**4*r2 - 4*(2*M+1)*(2*M+3)*(M+1)*(M+2)*r0)
        co += [-4*(2*M+3)*(M+1)*(M+2)*Nf(M) for Nf in Nbasis]
        rows.append(co)
    ns = nullspace(rows)
    return [v[d+1:] for v in ns]

if __name__ == '__main__':
    Nb = [lambda M: Fr(1), lambda M: Fr(M), lambda M: Fr(M*M), lambda M: Fr(1, M+1), lambda M: Fr(1, 2*M+3), lambda M: Fr(1, (M+1)**2)]
    names = ['1', 'M', 'M^2', '1/(M+1)', '1/(2M+3)', '1/(M+1)^2']
    for name, abc, x in [('L9 -1/54', (9, 3, 27), Fr(-2)), ('L9 -1/243', (9, 3, 27), Fr(-9)), ('1039 1/324', (10, 3, 9), Fr(36)), ('1039 1/54', (10, 3, 9), Fr(6))]:
        res = run(*abc, x, Nb)
        print(name, 'telescoping weights:', [{n: v for n, v in zip(names, r) if v} for r in res], flush=True)
