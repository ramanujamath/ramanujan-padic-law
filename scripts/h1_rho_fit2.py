"""Fit rho_p (mod p, power series in x) in the span of  theta^i P_p * theta^j Q_phi  (i,j <= 2),
Q_phi = Frobenius quotients of phi(t(x)) (h1_rho_closed_form.candidates), plus theta^i P_p * x^p-free terms."""
import sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h1_frobenius as H
from h1_rho_closed_form import candidates, mul

def solve_modp(cols, target, p):
    keys = list(cols); M = len(target); m = len(keys)
    R = [[cols[k][n] % p for k in keys] + [target[n] % p] for n in range(M)]
    piv = []; ri = 0
    for col in range(m):
        pr = next((i for i in range(ri, M) if R[i][col]), None)
        if pr is None: continue
        R[ri], R[pr] = R[pr], R[ri]; iv = pow(R[ri][col], -1, p)
        R[ri] = [x * iv % p for x in R[ri]]
        for i in range(M):
            if i != ri and R[i][col]:
                f = R[i][col]; R[i] = [(x - f * y) % p for x, y in zip(R[i], R[ri])]
        piv.append(col); ri += 1
    consistent = all(any(R[i][:m]) or not R[i][m] for i in range(M))
    if not consistent: return None, len(piv)
    return {keys[c]: R[i][m] for i, c in enumerate(piv) if R[i][m]}, len(piv)

def run(abc, p, M):
    Phi, G, F = H.frob(*abc, p, M)
    red = lambda x, k=0: (Fr(x) / p ** k).numerator * pow((Fr(x) / p ** k).denominator, -1, p) % p
    rho = [red(Phi[0][0][n] - G[0][n], 2) for n in range(M)]
    P = [red(G[0][n]) for n in range(M)]
    th = lambda S, k: [(pow(n, k, p) * S[n]) % p for n in range(M)]
    cand = candidates(*abc, p, M)
    cols = {}
    for nm, Q in cand.items():
        for i in range(3):
            for j in range(3):
                cols[f'th{i}P*th{j}Q[{nm}]'] = mul(th(P, i), th(Q, j), M, p)
    return solve_modp(cols, rho, p), len(cols)

if __name__ == '__main__':
    for name, abc in [('6A', (7, 2, -8)), ('L8', (12, 4, 32))]:
        for p in (17, 19):
            (sol, rank), nc = run(abc, p, 5 * p)
            print(name, p, 'cols', nc, 'rank', rank, 'solution:', None if sol is None else {k: (v if v <= p // 2 else v - p) for k, v in sol.items()})
