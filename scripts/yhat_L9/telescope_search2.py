"""Broader rational ansatz R = P/Q for the telescoping of sum F(M) y_M over Zagier solutions."""
from fractions import Fraction as Fr
import itertools, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from telescope_search import solve

lin = [(1, 0), (1, 1), (1, -1), (2, 1), (2, -1), (2, 3), (1, 2), (2, -3), (3, 1), (3, 2), (3, -1), (3, -2)]
def run(a, b, c, z, A, B, dmax=5):
    x = 1/(c*z)
    Qlist = [()]
    for r in (1, 2):
        Qlist += list(itertools.combinations_with_replacement(range(len(lin)), r))
    for Qi in Qlist:
        def Q(M):
            v = Fr(1)
            for i in Qi: v *= lin[i][0]*M + lin[i][1]
            return v
        for d in range(dmax+1):
            rows = []
            for M in range(3, 3*d + 20):
                q0, q1, q2 = Q(M), Q(M+1), Q(M+2)
                if 0 in (q0, q1, q2): continue
                co = []
                for i in range(d+1):
                    r0, r1, r2 = Fr(M**i)/q0, Fr((M+1)**i)/q1, Fr((M+2)**i)/q2
                    co.append(2*x*(2*M+3)*(M+2)*(a*M*(M+1)+b)*r1 - c*x*x*(M+1)**4*r2 - 4*(2*M+1)*(2*M+3)*(M+1)*(M+2)*r0)
                rows.append((co, Fr(4*(2*M+3)*(M+1)*(M+2)*(B*M+B-A))))
            s = solve(rows)
            if s is not None:
                return [lin[i] for i in Qi], s
    return None

for name, abc, z, A, B in [('L9 -1/54', (9, 3, 27), Fr(-1, 54), 2, 7), ('L9 -1/243', (9, 3, 27), Fr(-1, 243), 26, 133),
                           ('1039 1/324', (10, 3, 9), Fr(1, 324), 13, 80), ('1039 1/54', (10, 3, 9), Fr(1, 54), 1, 5)]:
    print(name, run(*abc, z, A, B), flush=True)
