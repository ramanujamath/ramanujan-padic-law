"""Transfer matrix for (u_{mp}, u_{mp-1}) -> (u_{(m+1)p}, u_{(m+1)p-1}) of a Zagier sequence u.
With v = mp: N(v) = (p+v)^2 rho_p(v), T(v) = (p+v)^2 tau_p(v), and rho_{p-1}(v), tau_{p-1}(v) (solutions of the
shifted recurrence with (w_{-1}, w_0) = (0,1) resp. (1,0)), expanded in v to order 5.
Prints the p-adic structure of the Taylor coefficients (times p^i), reduced against the guessed main terms."""
import os, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anomaly_second_solution import zag, FAMS
def smul(A, B, K): return [sum(A[i]*B[j-i] for i in range(j+1)) for j in range(K)]
def sinv(A, K):
    R = [Fr(0)]*K; R[0] = 1/A[0]
    for n in range(1, K): R[n] = -sum(A[i]*R[n-i] for i in range(1, n+1))/A[0]
    return R
def shifted(a, b, c, p, init, K=6):
    w = {-1: [Fr(init[0])] + [Fr(0)]*(K-1), 0: [Fr(init[1])] + [Fr(0)]*(K-1)}
    for n in range(1, p+1):
        m0 = n - 1
        Am = [Fr(a*m0*m0 + a*m0 + b), Fr(2*a*m0 + a), Fr(a)] + [Fr(0)]*(K-3)
        Cm = [Fr(c*m0*m0), Fr(2*c*m0), Fr(c)] + [Fr(0)]*(K-3)
        num = [x - y for x, y in zip(smul(Am, w[n-1], K), smul(Cm, w[n-2], K))]
        w[n] = num if n == p else smul(num, sinv([Fr(n*n), Fr(2*n), Fr(1)] + [Fr(0)]*(K-3), K), K)
    return w
def md(x, M): x = Fr(x); return x.numerator*pow(x.denominator, -1, M) % M
def sym(x, M): return x if x <= M//2 else x - M
if __name__ == '__main__':
    for nm, (a, b, c) in FAMS.items():
        for p in (13, 17):
            u = zag(a, b, c, p + 2); beta = md(Fr(u[p] - b, p*p), p)
            wr = shifted(a, b, c, p, (0, 1)); wt = shifted(a, b, c, p, (1, 0))
            N, T = wr[p], wt[p]; Rm, Tm = wr[p-1], wt[p-1]
            P5 = p**5
            print(nm, p, 'beta', sym(beta, p))
            print('   N_i p^i mod p^5 /p^2 :', [sym(md(N[i]*Fr(p)**i, P5)//1, P5) for i in range(5)])
            print('   T_i p^i mod p^5      :', [sym(md(T[i]*Fr(p)**i, P5), P5) for i in range(5)])
            print('   rho_{p-1} coeffs p^i mod p^3:', [sym(md(Rm[i]*Fr(p)**i, p**3), p**3) for i in range(4)])
            print('   tau_{p-1} coeffs p^i mod p^3:', [sym(md(Tm[i]*Fr(p)**i, p**3), p**3) for i in range(4)])
