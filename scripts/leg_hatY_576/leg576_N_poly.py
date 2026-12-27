# Route 1 for (N): a polynomial version.  A''(x) = sum_{j<M<=h} c_M C(2M-1,j) C(h,j) x^j H_j  (mod p), A''(2) = A''_p.
# Test, as functions on F_p, whether A''(x) is a combination with constant coefficients of
# finite dilogarithms Li2(g(x)), products of finite logarithms Q(u)Q(v) (Q(y) = (1-y^p-(1-y)^p)/p == Li1(y)),
# and central-binomial polynomials K(y) = sum_k C(h,k)^2 H_k y^k/k, Kb(y) = sum C(h,k)^2 y^k/k^2, at y = x/2.
import sys, itertools, os
MULT = bool(os.environ.get('MULT'))
from sympy import binomial as C, primerange, Matrix
def run(p):
    h = (p-1)//2; inv = lambda a: pow(a % p, -1, p)
    Hn = [0]
    for t in range(1, p): Hn.append((Hn[-1]+inv(t)) % p)
    Ck = [int(C(h, k) % p) for k in range(h+1)]
    c = [0]+[2*(-1)**M*inv(M*Ck[M]) for M in range(1, h+1)]
    coef = [0]*h
    for j in range(h):
        s = sum(c[M]*int(C(2*M-1, j) % p) for M in range(j+1, h+1)) % p
        coef[j] = s*Ck[j]*Hn[j] % p
    A = lambda x: sum(coef[j]*pow(x, j, p) for j in range(h)) % p
    L2 = lambda y: sum(pow(y % p, k, p)*inv(k*k) for k in range(1, p)) % p
    def Q(y):
        y %= p; P2 = p*p
        return ((1-pow(y, p, P2)-pow(1-y, p, P2)) % P2)//p % p
    K = lambda y: sum(Ck[k]**2*Hn[k]*pow(y % p, k, p)*inv(k) for k in range(1, h+1)) % p
    Kb = lambda y: sum(Ck[k]**2*pow(y % p, k, p)*inv(k*k) for k in range(1, h+1)) % p
    i2 = inv(2)
    xs = [x for x in range(2, p-2) if x not in (p-1, 0)]
    fun = {}
    for nm, g in [('x', lambda x: x), ('-x', lambda x: -x), ('x+1', lambda x: x+1), ('1/(x+1)', lambda x: inv(x+1)), ('x/(x+1)', lambda x: x*inv(x+1)),
                  ('1/(x+1)^2', lambda x: inv((x+1)**2)), ('x/2', lambda x: x*i2), ('-x/2', lambda x: -x*i2), ('1-x/2', lambda x: 1-x*i2), ('x^2/4', lambda x: x*x*i2*i2),
                  ('1/x', lambda x: inv(x)), ('-1/x', lambda x: -inv(x)), ('(x+1)/x', lambda x: (x+1)*inv(x)), ('x^2/(x+1)^2', lambda x: x*x*inv((x+1)**2))]:
        fun['Li2('+nm+')'] = (lambda g: (lambda x: L2(g(x))))(g)
    Qs = {'Q(x)': lambda x: Q(x), 'Q(-x)': lambda x: Q(-x), 'Q(x/2)': lambda x: Q(x*i2), 'Q(-x/2)': lambda x: Q(-x*i2)}
    for (a, fa), (b, fb) in itertools.combinations_with_replacement(Qs.items(), 2):
        fun[a+'*'+b] = (lambda fa, fb: (lambda x: fa(x)*fb(x) % p))(fa, fb)
    fun['K(x/2)'] = lambda x: K(x*i2); fun['Kb(x/2)'] = lambda x: Kb(x*i2); fun['K(-x/2)'] = lambda x: K(-x*i2); fun['Kb(-x/2)'] = lambda x: Kb(-x*i2)
    fun['1'] = lambda x: 1
    if MULT:
        for nm in list(fun): fun['x*'+nm] = (lambda f: (lambda x: x*f(x) % p))(fun[nm])
    xs = [x for x in range(2, p-2) if (x+1) % p and x % p and (2-x) % p][:len(fun)+15]
    assert len(xs) >= len(fun)+5, 'too few points'
    names = list(fun)
    M = Matrix([[fun[n](x) for n in names] for x in xs]); b = Matrix([A(x) for x in xs])
    # solve mod p by row reduction on augmented matrix
    aug = M.row_join(b).applyfunc(lambda v: v % p)
    R = aug.copy(); rows, cols = R.shape; piv = []; r = 0
    for ccol in range(cols-1):
        pr = next((i for i in range(r, rows) if R[i, ccol] % p), None)
        if pr is None: continue
        R.row_swap(r, pr); ivv = pow(int(R[r, ccol]), -1, p); R[r, :] = (R[r, :]*ivv).applyfunc(lambda v: v % p)
        for i in range(rows):
            if i != r and R[i, ccol] % p: R[i, :] = (R[i, :]-R[i, ccol]*R[r, :]).applyfunc(lambda v: v % p)
        piv.append(ccol); r += 1
    consistent = all(R[i, cols-1] % p == 0 for i in range(r, rows))
    sol = {names[ccol]: int(R[i, cols-1]) for i, ccol in enumerate(piv)}
    return consistent, sol, len(names)-len(piv)
if __name__ == '__main__':
    for p in [int(a) for a in sys.argv[1:]] or [101, 103]:
        ok, sol, free = run(p)
        print(p, 'consistent:', ok, ' free:', free)
        if ok: print('  ', {k: (v if v < p//2 else v-p) for k, v in sol.items() if v})
