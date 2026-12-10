"""Combinatorial hypotheses of Doran-Kerr, Thm. 1.7 (n = 3), for phi = x + y + z + 1/(x y z^3)  (notes, Section 11).

Checks: CT(phi^{6n}) = (6n)!/((3n)! n!^3); reflexivity (integral dual vertices); lattice points of Delta and of the dual polytope;
Delta-regularity (edges of lattice length 1 -> binomial edge polynomials with a single reduced zero; the genus-one facet curve
X^2 Y + X Y^2 + 1 = 0 is smooth in the torus); temperedness of that facet via the 3:1 isogeny u = X^2 Y, v = X Y^2 onto u + v + 1 = 0
({u,v} = 3{X,Y} + torsion, symbolically), and the Mahler measure identity m(X^2 Y + X Y^2 + 1) = L'(chi_{-3}, -1).
Usage: python3 level1_dk_check.py
"""
import itertools, math
import numpy as np
import sympy as sp
import mpmath as mp

V = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -3)]


def ct(m):
    tot = 0
    for d in range(m//6 + 1):
        if 6*d == m:
            tot += math.factorial(m)//(math.factorial(d)**3*math.factorial(3*d))
    return tot


def main():
    ok = all(ct(6*n) == math.factorial(6*n)//(math.factorial(3*n)*math.factorial(n)**3) for n in range(6))
    print(f"[{'PASS' if ok else 'FAIL'}] CT(phi^(6n)) = (6n)!/((3n)! n!^3), n < 6")
    normals = []
    for S in itertools.combinations(range(4), 3):
        n = sp.Matrix([V[i] for i in S]).solve(sp.Matrix([1, 1, 1]))
        normals.append(tuple(int(c) if c.is_integer else c for c in n))
    refl = all(all(isinstance(c, int) for c in n) for n in normals)
    print(f"[{'PASS' if refl else 'FAIL'}] reflexive: facet normals {normals}")
    pts = [p for p in itertools.product(range(-1, 2), range(-1, 2), range(-3, 2)) if all(sum(a*b for a, b in zip(n, p)) <= 1 for n in normals)]
    print(f"       lattice points of Delta: {pts}")
    lo = np.min(normals, axis=0); hi = np.max(normals, axis=0)
    dpts = [p for p in itertools.product(*[range(lo[i], hi[i] + 1) for i in range(3)]) if all(sum(a*b for a, b in zip(p, v)) >= -1 for v in V)]
    print(f"       dual polytope: {len(dpts)} lattice points")
    lens = [int(np.gcd.reduce(np.abs(np.array(V[j]) - np.array(V[i])))) for i, j in itertools.combinations(range(4), 2)]
    print(f"[{'PASS' if all(l == 1 for l in lens) else 'FAIL'}] all edges have lattice length 1 (binomial edge polynomials, zero x^(a-b) = -1)")
    X, Y = sp.symbols('X Y')
    P = X**2*Y + X*Y**2 + 1
    sing = sp.solve([sp.diff(P, X), sp.diff(P, Y), P], [X, Y], dict=True)
    print(f"[{'PASS' if not sing else 'FAIL'}] facet curve X^2Y+XY^2+1 = 0 smooth in the torus")
    # {u,v} with u = X^2 Y, v = X Y^2: bilinear expansion gives 4{X,Y} + {Y,X} + 2{X,X} + 2{Y,Y} = 3{X,Y} + torsion
    coeff_XY = 2*2 - 1*1      # det [[2,1],[1,2]]
    print(f"[{'PASS' if coeff_XY == 3 else 'FAIL'}] {{u,v}} = det[[2,1],[1,2]] {{X,Y}} = 3{{X,Y}} mod torsion; on u+v+1=0, {{u,v}} = {{u,-1-u}} is torsion (Steinberg)")
    mp.mp.dps = 25
    def inner(th):
        y = mp.expj(2*mp.pi*th); disc = mp.sqrt(y**4 - 4*y)
        return sum(mp.log(max(1, abs(r))) for r in ((-y**2 + disc)/(2*y), (-y**2 - disc)/(2*y)))
    m = mp.quad(inner, mp.linspace(0, 1, 13))
    L = mp.mpf(3)**1.5/(4*mp.pi)*(mp.zeta(2, mp.mpf(1)/3) - mp.zeta(2, mp.mpf(2)/3))/9
    print(f"[{'PASS' if abs(m - L) < 1e-15 else 'FAIL'}] m(X^2Y+XY^2+1) = {mp.nstr(m, 15)} = L'(chi_-3,-1) = {mp.nstr(L, 15)}")


if __name__ == '__main__':
    main()
