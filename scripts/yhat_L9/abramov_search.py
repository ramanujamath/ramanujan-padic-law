"""Complete search (Abramov universal denominator) for a rational R with G(M) = F(M) R(M),
F(M) = x^M/((2M+1) binom(2M,M)) times the linear factor, such that
  sum_{M<n} F_lin(M) y_M = G(n) y_n + H(n) y_{n-1} + const   for every solution y of Zagier's recurrence.
In terms of R (G(M) = x^M R(M)/binom(2M,M)):
  2x(2M+3)(M+2)(aM(M+1)+b) R(M+1) - c x^2 (M+1)^4 R(M+2) - 4(2M+1)(2M+3)(M+1)(M+2) R(M)
      = 4(2M+3)(M+1)(M+2) (BM+B-A).
Trailing coefficient -4(2M+1)(2M+3)(M+1)(M+2), leading (shifted) -c x^2 (M-1)^4: integer dispersion
only between the roots -1,-2 and 1, so every rational solution has denominator dividing
prod_{k=-3}^{3} (M+k)^4.  If 4ax - c x^2 - 16 != 0, deg P = deg Q."""
from fractions import Fraction as Fr
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from telescope_search import solve

def search(a, b, c, z, A, B, K=3, e=4, extra=2):
    x = 1/(c*z)
    lead = 4*a*x - c*x*x - 16
    def Q(M):
        v = Fr(1)
        for k in range(-K, K+1): v *= Fr(M + k)**e
        return v
    dQ = (2*K+1)*e
    d = dQ + (0 if lead != 0 else extra)
    rows = []
    for M in range(K+2, K+2 + d + 40):
        q0, q1, q2 = Q(M), Q(M+1), Q(M+2)
        co = []
        for i in range(d+1):
            r0, r1, r2 = Fr(M)**i/q0, Fr(M+1)**i/q1, Fr(M+2)**i/q2
            co.append(2*x*(2*M+3)*(M+2)*(a*M*(M+1)+b)*r1 - c*x*x*(M+1)**4*r2 - 4*(2*M+1)*(2*M+3)*(M+1)*(M+2)*r0)
        rows.append((co, Fr(4*(2*M+3)*(M+1)*(M+2)*(B*M+B-A))))
    return lead, solve(rows)

if __name__ == '__main__':
    for name, abc, z, A, B in [('L9 -1/54', (9, 3, 27), Fr(-1, 54), 2, 7), ('L9 -1/243', (9, 3, 27), Fr(-1, 243), 26, 133),
                               ('1039 1/324', (10, 3, 9), Fr(1, 324), 13, 80), ('1039 1/54', (10, 3, 9), Fr(1, 54), 1, 5),
                               ('1039 -1/108', (10, 3, 9), Fr(-1, 108), 13, 56), ('1039 -1/12', (10, 3, 9), Fr(-1, 12), 3, 8)]:
        lead, s = search(*abc, z, A, B)
        print(name, 'lead', lead, 'solution' if s else 'none', flush=True)
