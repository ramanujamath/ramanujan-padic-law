"""Search G(M) = x^M R(M)/binom(2M,M) with
G(M+1)(aM(M+1)+b)/(M+1)^2 - c(M+1)^2 G(M+2)/(M+2)^2 - G(M) = F(M),
F(M) = (BM+B-A) x^M/((2M+1)binom(2M,M)), R = P/Q."""
from fractions import Fraction as Fr
import itertools, sys

def solve(rows):  # gaussian elimination over Q, rows: list of (coeffs, rhs)
    rows = [list(r[0]) + [r[1]] for r in rows]
    n = len(rows[0]) - 1
    piv = []; ri = 0
    for col in range(n):
        pr = next((i for i in range(ri, len(rows)) if rows[i][col] != 0), None)
        if pr is None: continue
        rows[ri], rows[pr] = rows[pr], rows[ri]
        pv = rows[ri][col]; rows[ri] = [v/pv for v in rows[ri]]
        for i in range(len(rows)):
            if i != ri and rows[i][col] != 0:
                f = rows[i][col]; rows[i] = [a - f*b for a, b in zip(rows[i], rows[ri])]
        piv.append(col); ri += 1
    for r in rows[ri:]:
        if r[-1] != 0: return None
    sol = [Fr(0)]*n
    for i, col in enumerate(piv): sol[col] = rows[i][-1]
    return sol

def search(a, b, c, z, A, B, dmax=6):
    x = 1/(c*z)
    Qs = {'1': lambda M: Fr(1), 'M': lambda M: Fr(M) if M else None,
          '2M-1': lambda M: Fr(2*M-1), '(2M-1)M': lambda M: Fr((2*M-1)*M) if M else None,
          'M^2': lambda M: Fr(M*M) if M else None}
    for qn, Q in Qs.items():
        for d in range(dmax+1):
            rows = []
            for M in range(1, 3*d + 12):
                q0, q1, q2 = Q(M), Q(M+1), Q(M+2)
                if None in (q0, q1, q2) or 0 in (q0, q1, q2): continue
                co = []
                for i in range(d+1):
                    r0, r1, r2 = Fr(M**i)/q0, Fr((M+1)**i)/q1, Fr((M+2)**i)/q2
                    co.append(x*r1*(a*M*(M+1)+b)/(2*(2*M+1)*(M+1)) - c*x*x*(M+1)**3*r2/(4*(2*M+1)*(2*M+3)*(M+2)) - r0)
                rows.append((co, Fr(B*M + B - A, 2*M+1)))
            s = solve(rows)
            if s is not None:
                return qn, s
    return None

if __name__ == '__main__':
 for name, abc, z, A, B in [('L9 -1/54', (9, 3, 27), Fr(-1, 54), 2, 7), ('L9 -1/243', (9, 3, 27), Fr(-1, 243), 26, 133),
                           ('1039 1/324', (10, 3, 9), Fr(1, 324), 13, 80), ('1039 1/54', (10, 3, 9), Fr(1, 54), 1, 5)]:
    print(name, search(*abc, z, A, B))
