# (N) at 1/576: the inner sum over M in closed form, the law D_{1,0} == -3 q_p(3), and the reduction of A''.
#
# Lemma (exact, all 0 <= j <= N):
#   J_j(N) := sum_{M=j+1}^{N} 4^M (M-1)!^2/(2M-1-j)!
#           = j! u_j [ W_N (4 + sum_{i<j} delta_i(N)) - 4 + sum_{i<j} e_i ],
#   W_N = 4^N N!^2/(2N)!, u_j = (-2)^j/((2j+1) C(2j,j)), e_i = 12 (-2)^i (2i+1) C(2i,i)/(i+1),
#   delta_i(N) = -8N (-2)^i (3/2)_i (2N-1)!/((2N-1-i)! (i+1)!^2).
# Proof: induction on N (certificate 1: W_{N+1} delta_i(N+1) - W_N delta_i(N) = T(i+1) - T(i), T(i) = t(N+1,i)/(i! u_i))
# with base case N = j by induction on j (certificate 2). Both certificates are rational-function identities.
import sys, math
from math import comb
from fractions import Fraction as Fr
sys.path.insert(0, '.')
import sympy as sp
from leg576_tau_fit import primerange, Li2
from leg576_A2_single import A2

def q(a, p): return ((pow(a, p-1, p*p)-1)//p) % p
def leg2(p): return 1 if p % 8 in (1, 7) else p-1

def lemma_exact(Nmax=36):
    W = lambda n: Fr(4**n*math.factorial(n)**2, math.factorial(2*n))
    u = lambda j: Fr((-2)**j, (2*j+1)*comb(2*j, j))
    def dl(i, n):
        v = Fr(-8*n)
        for l in range(i): v *= Fr(-(2*l+3)*(2*n-1-l), (l+2)**2)
        return v
    e = lambda i: Fr(12*(-2)**i*(2*i+1)*comb(2*i, i), i+1)
    lhs = lambda N, j: sum(Fr(4**M*math.factorial(M-1)**2, math.factorial(2*M-1-j)) for M in range(j+1, N+1))
    rhs = lambda N, j: math.factorial(j)*u(j)*(W(N)*(4+sum(dl(i, N) for i in range(j)))-4+sum(e(i) for i in range(j)))
    return sum(lhs(N, j) != rhs(N, j) for N in range(Nmax) for j in range(N+1))

def certificates():
    i, n, j = sp.symbols('i n j', integer=True, nonnegative=True)
    W = lambda x: 4**x*sp.factorial(x)**2/sp.factorial(2*x)
    dl = lambda ii, x: -8*x*(-2)**ii*sp.rf(sp.Rational(3, 2), ii)*sp.factorial(2*x-1)/(sp.factorial(2*x-1-ii)*sp.factorial(ii+1)**2)
    u = lambda x: (-2)**x/((2*x+1)*sp.binomial(2*x, x))
    t = lambda M, x: 4**M*sp.factorial(M-1)**2/sp.factorial(2*M-1-x)
    T = lambda ii: t(n+1, ii)/(sp.factorial(ii)*u(ii))
    e = lambda x: 12*(-2)**x*(2*x+1)*sp.binomial(2*x, x)/(x+1)
    c1 = sp.gammasimp(sp.combsimp((W(n+1)*dl(i, n+1)-W(n)*dl(i, n)-(T(i+1)-T(i)))/(W(n)*dl(i, n))))
    c2 = sp.gammasimp(sp.combsimp((t(j+1, j)/(sp.factorial(j)*u(j))+W(j+1)*dl(j, j+1)+e(j))/e(j)))
    return sp.simplify(sp.expand_func(c1)), sp.simplify(sp.expand_func(c2))

def modp(p):
    h = (p-1)//2; inv = lambda x: pow(x % p, -1, p)
    H = [0]*p
    for k in range(1, p): H[k] = (H[k-1]+inv(k)) % p
    O = [0]*(h+1)
    for k in range(1, h+1): O[k] = (O[k-1]+inv(2*k-1)) % p
    G = [0]*(h+1)
    for k in range(1, h+1): G[k] = (G[k-1]+O[k]*inv(k)) % p
    Ch = [comb(h, k) % p for k in range(h+1)]
    X = lambda x: sum(pow(x, k, p)*Ch[k]*G[k] for k in range(h)) % p
    # D_{1,0} directly, and its law
    c = [0]+[2*(-1)**M*inv(M*Ch[M]) % p for M in range(1, h+1)]
    D10 = sum(c[M]*sum(comb(2*M-1, j)*pow(2, j, p)*Ch[j] for j in range(M)) for M in range(1, h+1)) % p
    S = lambda y: sum(pow(y, k, p)*inv(k) for k in range(1, h+1)) % p
    K = sum(Ch[k]**2*H[k]*inv(k) for k in range(1, h+1)) % p
    q2, q3 = q(2, p), q(3, p); i3 = inv(3)
    Ared = (4*(1-(-1)**h)*G[h]+6*q2*q3+leg2(p)*(3*X(inv(8))-4*X(p-inv(2)))) % p
    return {'D10 == 2S(2)-(3/2)S(8/9)': D10 == (2*S(2)-3*inv(2)*S(8*inv(9))) % p,
            'D10 == -3q3': D10 == (-3*q3) % p,
            "A'' == 4(1-(-1)^h)G_h+6q2q3+(2/p)(3X(1/8)-4X(-1/2))": Ared == A2(p),
            'G_h == 0': G[h] == 0,
            '(2/p)X(-1/2) == -K/4': (4*leg2(p)*X(p-inv(2))+K) % p == 0,
            '(2/p)X(1/8) == -Li(1/3)-Li(-1/3)': (leg2(p)*X(inv(8))+Li2(i3, p)+Li2(p-i3, p)) % p == 0}

if __name__ == '__main__':
    print('lemma, exact check N<36, 0<=j<=N, mismatches:', lemma_exact())
    print('certificates (must be 0):', certificates())
    P = list(primerange(13, 700)); R = [modp(p) for p in P]
    for k in R[0]: print(f'{k}: {sum(r[k] for r in R)}/{len(P)} primes 13<=p<700')
