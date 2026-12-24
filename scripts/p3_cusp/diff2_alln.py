r"""The terms with Diff above 2 for -1/12 and 1/100, every n prime to 6 (sec/cycles.tex, thm:P3twoall).

By Lemma lem:P3loc23 the part S_z^(2)(n) of S_z(n) from the lambda with Diff(W_alpha, lambda) the place above 2 is
    -1/12 :  S^(2)(n) =  (log 2/18) * sum_{y>0 odd, 3 \nmid y, y^2 < 3n^2}  chi_{-3}(y) y Pi(y + n sqrt3)
    1/100 :  S^(2)(n) = -(log 2/18) * sum_{w>0, 3 \nmid w, 2w^2 < 3n^2}  chi_{-3}(w) w Pi(2w + n sqrt6)
where Pi(nu) is the product of the standard factors W_v(1) at the places v of F above primes q >= 5 (ord_v nu + 1 at
places split in E/F, 1 at places inert in E/F with ord_v nu even, and 0 if some inert place has ord_v nu odd, since
then Diff has a second element).  (Pair y with -y: chi_{-3}(-y)(-y) = chi_{-3}(y) y, the factor at 3 is
(1 +- chi_{-3}(y))/3, the weight is 1/2, the factor at 2 is -W_2'(1) = 1, and b = y/6, resp. y/12 with y = 2w.)
Theorem thm:P3twoall says T_z(n) := sum chi y Pi = a_n(6.4.a.a).  This script checks
  mode closed N        T_z(n) = a_n(6.4.a.a) for every n <= N prime to 6, both z
  mode lattice n1 ..   the closed sum against the lattice-count sum of scripts/p3_gz_eisenstein_allf.py (mode two)
  mode shimura N       b(3 f^2) = 6 sum_{d | f} mu(d) chi_F(d) d a_{f/d} for all f <= N prime to 6, for the theta
                       products G (-1/12) and G' (1/100) of prop:P3two (Shimura's formula, composite f included)
Output: data/anomalous/p3_cusp/diff2_alln.json (mode all N runs closed and shimura).
"""
import sys, os, json, runpy
from fractions import Fraction as Fr
from sympy import factorint, sqrt_mod, divisors, jacobi_symbol
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_cusp')

def a6(nmax):
    c = [0]*(nmax+1); c[1] = 1
    for k in (1, 2, 3, 6):
        for n in range(1, nmax//k + 1):
            for _ in range(2):
                for i in range(nmax, k*n - 1, -1): c[i] -= c[i - k*n]
    return c

def chi3(n): return 0 if n % 3 == 0 else (1 if n % 3 == 1 else -1)
def leg(a, q): return int(jacobi_symbol(a % q, q))

def ordq(n, q):
    k = 0
    while n % q == 0: n //= q; k += 1
    return k

def Pi(y, n, d):
    """standard factors at q >= 5 of nu = y + n sqrt(d)"""
    N = y*y - d*n*n
    out = 1
    for q, e in factorint(abs(N)).items():
        if q in (2, 3): continue
        if leg(d, q) == 1:                      # q split in F: two places
            K = e + 2; r = int(sqrt_mod(d, q**K))
            ks = [ordq((y + s*r*n) % q**K or q**K, q) for s in (1, -1)]
            ks = [min(k, K) for k in ks]
            if leg(-3, q) == 1:                 # both places split in E
                for k in ks: out *= k + 1
            else:                               # both inert in E
                if any(k % 2 for k in ks): return 0
        else:                                   # q inert in F: place split in E (chi_{-3}(q) = -chi_F... see lemma)
            out *= ordq(abs(N), q)//2 + 1
    return out

def T(z, n):
    if z == '-1/12':
        return sum(chi3(y)*y*Pi(y, n, 3) for y in range(1, int((3*n*n)**0.5) + 2, 2) if y*y < 3*n*n and y % 3)
    return sum(chi3(w)*w*Pi(2*w, n, 6) for w in range(1, 2*n + 1) if 2*w*w < 3*n*n and w % 3)

def closed(N):
    a = a6(N); bad = []; cnt = 0
    for z in ('-1/12', '1/100'):
        for n in range(1, N+1):
            if n % 2 == 0 or n % 3 == 0: continue
            cnt += 1
            if T(z, n) != a[n]: bad.append((z, n, T(z, n), a[n]))
    return {'N': N, 'cases': cnt, 'mismatches': bad}

def lattice(ns):
    A = runpy.run_path(os.path.join(HERE, '..', 'p3_gz_eisenstein_allf.py'), run_name='lib')
    rows = []
    for z, sgn in (('-1/12', 1), ('1/100', -1)):
        for r in A['two'](z, ns):
            n = r['n']; rows.append({'z': z, 'n': n, 'lattice_diff2_coeff': r['diff2_part'],
                                     'closed': str(Fr(sgn*T(z, n), 18)), 'agree': Fr(r['diff2_part']) == Fr(sgn*T(z, n), 18)})
    return rows

def mu(g): f = factorint(g); return 0 if any(e > 1 for e in f.values()) else (-1)**len(f)
def chiF(dF, g): return leg(4*dF, g) if g > 1 else 1

def shimura(N):
    M = 3*N*N + 1; a = a6(N)
    rA = [1] + [6*sum(chi3(d) for d in divisors(k)) for k in range(1, M)]
    res = {}
    for z, dF in (('-1/12', 3), ('1/100', 6)):
        bad = []; cnt = 0
        for f in range(1, N+1):
            if f % 2 == 0 or f % 3 == 0: continue
            t = 3*f*f; b = 0
            if z == '-1/12':
                for y in range(1, int(t**0.5) + 1, 2):
                    if y*y <= t and (t - y*y) % 2 == 0: b += chi3(y)*y*rA[(t - y*y)//2] if y*y < t else 0
            else:
                w = 1
                while 2*w*w <= t:
                    b += chi3(w)*w*rA[t - 2*w*w] if 2*w*w < t else 0
                    w += 1
            rhs = 6*sum(mu(d)*chiF(dF, d)*d*a[f//d] for d in divisors(f))
            cnt += 1
            if b != rhs: bad.append((f, b, rhs))
        res[z] = {'cases': cnt, 'mismatches': bad}
    return res

if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'closed': print(json.dumps(closed(int(sys.argv[2]))))
    elif m == 'lattice': print(json.dumps(lattice([int(x) for x in sys.argv[2:]])))
    elif m == 'shimura': print(json.dumps(shimura(int(sys.argv[2]))))
    elif m == 'all':
        N = int(sys.argv[2]); out = {'closed': closed(N), 'shimura': shimura(min(N, 400))}
        print(json.dumps(out)); os.makedirs(OUT, exist_ok=True)
        json.dump(out, open(os.path.join(OUT, 'diff2_alln.json'), 'w'), indent=1)
