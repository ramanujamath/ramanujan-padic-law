"""L5: a two-parameter Gamma interpolation of the deformed sequence modulo v^4 (obs:L5interp4 in sec/digits.tex).

T^{(l,mu)}_n(v) = sum_k Gamma_1(n) Gamma_mu(n+k) / (Gamma_l(k)^3 Gamma_{1-l}(n-k)^2), Gamma_c(n;v) = prod_{i<=n}(i+cv);
mu = 1+l is the family of lem:interpL5. Checks, exactly modulo v^4:
 (a) the moment problem: sum_j w_j T^{(l_j,mu_j)}_n == rho_n for all n <= 10 forces the moments
     E[l^i mu^j] (i+j<=3) of the weights to the values below (unique solution);
 (b) with the ten nodes below and the weights they force, sum_j w_j T^{(l_j,mu_j)}_n == rho_n for 0 <= n <= NMAX;
 (c) for (17,6,72) no functional on the double-sum families of the binomial transform (two and three parameters)
     interpolates rho modulo v^4 (rank test, n <= 8).
Usage: python3 scripts/conjB_E_interp/l5_two_param.py [NMAX]"""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from numinterp import mul, inv, lin, Gam, add, sc, Fr, O
import sympy as sp
def rho(N, a, b, c):
    r = [[Fr(1)]+[Fr(0)]*(O-1)]
    for n in range(1, N+1):
        Nn = lin(n, 1); Nm = lin(n-1, 1)
        t = mul(add(sc(mul(Nn, Nn), a), add(sc(Nn, -a), lin(b, 0))), r[n-1])
        if n >= 2: t = add(t, sc(mul(mul(Nm, Nm), r[n-2]), -c))
        r.append(mul(t, inv(mul(Nn, Nn))))
    return r
def T5(n, l, mu):
    s = [Fr(0)]*O
    for k in range(n+1):
        g = Gam(k, l); h = Gam(n-k, 1-l)
        s = add(s, mul(mul(Gam(n, 1), Gam(n+k, mu)), inv(mul(mul(mul(g, g), g), mul(h, h)))))
    return s
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 16
mons = [(i, j) for i in range(4) for j in range(4-i)]
R5 = rho(max(NMAX, 10), 11, 3, -1)
# (a) moments
pts = [(Fr(2*i+1, 5), Fr(3*j-2, 7)) for (i, j) in mons]
Minv = sp.Matrix([[x**i*y**j for (i, j) in mons] for (x, y) in pts]).inv()
mom = sp.symbols('M0:10'); eqs = [mom[0]-1]
for n in range(1, 11):
    vals = [add(T5(n, x, y), sc(R5[n], -1)) for (x, y) in pts]
    for d in (1, 2, 3):
        cf = Minv*sp.Matrix([vv[d] for vv in vals]); eqs.append(sum(a*b for a, b in zip(cf, mom)))
sol = sp.solve(eqs, mom, dict=True)
print('(a) moments E[l^i mu^j], (i,j) =', mons, ':', [sol[0][m] for m in mom] if sol and len(sol[0]) == 10 else sol)
Mv = [Fr(int(sp.fraction(sol[0][m])[0]), int(sp.fraction(sol[0][m])[1])) for m in mom]
# (b) nodes and weights
nodes = [(Fr(i, 3), Fr(j, 2)+Fr(i, 3)) for (i, j) in mons]
w = sp.Matrix([[x**i*y**j for (x, y) in nodes] for (i, j) in mons]).solve(sp.Matrix(Mv))
w = [Fr(int(sp.fraction(x)[0]), int(sp.fraction(x)[1])) for x in w]
print('(b) nodes (l,mu):', [(str(x), str(y)) for x, y in nodes]); print('    weights:', [str(x) for x in w])
ok = True
for n in range(NMAX+1):
    S = [Fr(0)]*O
    for (x, y), ww in zip(nodes, w): S = add(S, sc(T5(n, x, y), ww))
    ok &= (S == R5[n])
print('    sum w T == rho mod v^4 for 0<=n<=%d:' % NMAX, ok)
# (c) (17,6,72)
def T17(n, l, l2, m):
    s = [Fr(0)]*O
    for k in range(n+1):
        outer = sc(mul(Gam(n, 1), inv(mul(Gam(k, l), Gam(n-k, 1-l)))), 8**(n-k)*(-1)**k)
        inner = [Fr(0)]*O
        for j in range(k+1):
            x = mul(Gam(k, l2), inv(mul(Gam(j, m), Gam(k-j, l2-m)))); inner = add(inner, mul(mul(x, x), x))
        s = add(s, mul(outer, inner))
    return s
R17 = rho(8, 17, 6, 72); random.seed(1)
for name, gen in (('two-parameter (l2=l)', lambda: (lambda a, b: (a, a, b))(Fr(random.randint(-6, 6), random.randint(1, 4)), Fr(random.randint(-6, 6), random.randint(1, 4)))),
                  ('three-parameter', lambda: tuple(Fr(random.randint(-6, 6), random.randint(1, 4)) for _ in range(3)))):
    nd = [gen() for _ in range(40)]; rows = []
    for n in range(1, 9):
        Ds = [add(T17(n, *P), sc(R17[n], -1)) for P in nd]
        for i in (1, 2, 3): rows.append([D[i] for D in Ds]+[0])
    rows.append([1]*len(nd)+[1]); M = sp.Matrix(rows)
    print('(c) (17,6,72) %s: rank A = %d, rank [A|b] = %d (inconsistent if they differ)' % (name, M[:, :-1].rank(), M.rank()))
