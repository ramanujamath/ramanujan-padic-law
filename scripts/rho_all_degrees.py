"""(rho) in all degrees via the Kedlaya--Tuitman pole bound (Theorem thm:rhoall).

(a) Shape: modulo p^m (m = 3, 4) every entry of the first row of Phi = U(x) Delta U(x^p)^{-1}
    times a(x)^{(m-1)p+1}, a(x) = 1 - 4ax + 16cx^2, is a polynomial of degree <= 2((m-1)p+1) + (3p-1)/2.
    Checked by computing Phi exactly to degree 11p and testing that the product vanishes above the bound.
(b) p = 5 for 6A, (10,3,9), L8, (17,6,72) and L9: Phi_0j - G_j == 0 mod p^3 in degrees 0 <= n <= 6p+1 outside p..2p-1,
    and (Phi_01 - G_1, Phi_02 - G_2) == (3, 2)(Phi_00 - G_0) in degrees p..2p-1 (Phi_00 - G_0 there is Proposition prop:defect),
Usage: python3 scripts/rho_all_degrees.py
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from h1_frobenius import frob

def md(x, M): return x.numerator * pow(x.denominator, -1, M) % M
def polmul(A, B, M, P):
    R = [0] * M
    for i, x in enumerate(A[:M]):
        if x:
            for j, y in enumerate(B[:M - i]): R[i + j] = (R[i + j] + x * y) % P
    return R

FAMS = {'6A': (7, 2, -8), '(10,3,9)': (10, 3, 9), 'L5': (11, 3, -1), 'L8': (12, 4, 32),
        '(17,6,72)': (17, 6, 72), 'L9': (9, 3, 27)}

def shape(a, b, c, p, Phi, M):
    res = []
    for m in (3, 4):
        P = p**m; K = (m - 1) * p + 1; bound = 2 * K + (3 * p - 1) // 2
        La = [1]
        for _ in range(K): La = polmul(La, [1, -4 * a, 16 * c], M, P)
        for j in range(3):
            q = polmul([md(x, P) for x in Phi[0][j]], La, M, P)
            top = max([n for n in range(M) if q[n]] or [-1])
            res.append((m, j, top, bound, top <= bound))
    return res

def main():
    tot = bad = 0
    for name, (a, b, c) in FAMS.items():
        for p in (5, 7, 11, 13):
            if c % p == 0 or (a * a - 4 * c) % p == 0: continue
            M = 11 * p
            Phi, G, F = frob(a, b, c, p, M)
            try: sh = shape(a, b, c, p, Phi, M)
            except ValueError:
                print(name, p, 'skipped: Phi not p-integral', flush=True); continue
            for r in sh:
                tot += 1; bad += not r[4]
            print(name, p, 'shape ok' if all(r[4] for r in sh) else 'SHAPE FAIL',
                  [(r[0], r[2], r[3]) for r in sh if r[1] == 0], flush=True)
            if p == 5 and name != 'L5':
                P = p**3
                dd = [[Phi[0][j][n] - G[j][n] for n in range(6 * p + 2)] for j in range(3)]
                z = all(md(dd[j][n], P) == 0 for j in range(3) for n in range(6 * p + 2) if not p <= n < 2 * p)
                z = z and all(md(dd[1][n] - 3 * dd[0][n], P) == 0 and md(dd[2][n] - 2 * dd[0][n], P) == 0 for n in range(p, 2 * p))
                tot += 1; bad += not z
                print('  p=5 first row == G_j + p^2 x^p R c_j in degrees 0..6p+1 mod p^3:', z)
    print('checks', tot, 'failures', bad)

if __name__ == '__main__':
    main()
