# Route 1 for (N), second family: put y^M on the M-sum.  A''(y) = sum_{j<M<=h} c_M y^M C(2M-1,j) C(h,j) 2^j H_j  (mod p);
# A''(1) = A''_p.  Test, as functions on F_p, a combination (constant coefficients, optionally times y) of
# Li2(a y), Li2(1 - a y), Q(a y)Q(b y), and K(a y) = sum_k C(h,k)^2 H_k (a y)^k / k, Kb(a y) = sum C(h,k)^2 (a y)^k/k^2.
import sys, itertools, os
from sympy import binomial as C
MULT = bool(os.environ.get('MULT'))
def solve_mod(rows, rhs, p):
    n = len(rows[0]); R = [list(r)+[b] for r, b in zip(rows, rhs)]; piv = []; r = 0
    for c in range(n):
        pr = next((i for i in range(r, len(R)) if R[i][c] % p), None)
        if pr is None: continue
        R[r], R[pr] = R[pr], R[r]; iv = pow(R[r][c], -1, p); R[r] = [v*iv % p for v in R[r]]
        for i in range(len(R)):
            if i != r and R[i][c]:
                f = R[i][c]; R[i] = [(a-f*b) % p for a, b in zip(R[i], R[r])]
        piv.append(c); r += 1
    ok = all(R[i][n] % p == 0 for i in range(r, len(R)))
    return ok, {c: R[i][n] for i, c in enumerate(piv)}, n-len(piv)
def run(p):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    Hn = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p)
    Ck = [int(C(h, k) % p) for k in range(h+1)]
    coefM = [0]*(h+1)
    for M in range(1, h+1):
        cM = 2*(-1)**M*inv(M*Ck[M])
        coefM[M] = cM*sum(pow(2, j, p)*int(C(2*M-1, j) % p)*Ck[j]*Hn[j] for j in range(M)) % p
    A = lambda y: sum(coefM[M]*pow(y, M, p) for M in range(1, h+1)) % p
    L2 = lambda y: sum(pow(y % p, k, p)*inv(k*k) for k in range(1, p)) % p
    def Q(y):
        y %= p; P2 = p*p
        return ((1-pow(y, p, P2)-pow(1-y, p, P2)) % P2)//p % p
    Kf = lambda y: sum(Ck[k]**2*Hn[k]*pow(y % p, k, p)*inv(k) for k in range(1, h+1)) % p
    Kb = lambda y: sum(Ck[k]**2*pow(y % p, k, p)*inv(k*k) for k in range(1, h+1)) % p
    As = [1, -1, 2, -2, 3, -3, inv(2), -inv(2), inv(3), -inv(3), inv(9), 4, -4, inv(4), 9, -8, 8, -inv(8)]
    fun = {}
    for a in As:
        fun['Li2(%d y)' % a] = (lambda a: lambda y: L2(a*y))(a)
        fun['Li2(1-%d y)' % a] = (lambda a: lambda y: L2(1-a*y))(a)
    for a, b in itertools.combinations_with_replacement([1, -1, 2, -2, 3, inv(3), -inv(2)], 2):
        fun['Q(%d y)Q(%d y)' % (a, b)] = (lambda a, b: lambda y: Q(a*y)*Q(b*y) % p)(a, b)
    for a in [1, -1, 4, -4]:
        fun['K(%d y)' % a] = (lambda a: lambda y: Kf(a*y))(a); fun['Kb(%d y)' % a] = (lambda a: lambda y: Kb(a*y))(a)
    fun['1'] = lambda y: 1
    if MULT:
        for nm in list(fun): fun['y*'+nm] = (lambda f: lambda y: y*f(y) % p)(fun[nm])
    names = list(fun)
    bad = set([0]+[inv(a) for a in As if a % p]+[inv(a) for a in [1, -1, 2, -2, 3, inv(3), -inv(2)] if a % p])
    ys = [y for y in range(1, p) if y not in bad]
    rows = [[fun[n](y) for n in names] for y in ys]
    ok, sol, free = solve_mod(rows, [A(y) for y in ys], p)
    return ok, {names[c]: v for c, v in sol.items()}, free, len(names), len(ys)
if __name__ == '__main__':
    for p in [int(a) for a in sys.argv[1:]] or [401]:
        ok, sol, free, nn, ny = run(p)
        print(p, 'unknowns', nn, 'points', ny, 'consistent:', ok, 'free:', free)
        if ok: print('  ', {k: (v if v < p//2 else v-p) for k, v in sol.items() if v})
