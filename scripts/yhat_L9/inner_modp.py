"""I_j = sum_{M=j}^{p-1} (BM+B-A) x^M binom(M,j) 3^(M-j) p M!^2/(2M+1)!  (mod p^2):
is j -> I_j hypergeometric mod p (low-degree rational ratio)?"""
import sys
from math import comb, factorial
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit('/', 2)[0] + '/d2_four')
from common import md

def I(p, x, A, B, Mod):
    out = []
    for j in range(p):
        s = 0
        for M in range(j, p):
            num = (B*M + B - A) * comb(M, j) * 3**(M-j) * p * factorial(M)**2
            den = factorial(2*M+1)
            g = 1
            # reduce p-power
            while den % p == 0 and num % p == 0: den //= p; num //= p
            s += num * pow(den, -1, Mod) * pow(md(x, Mod), M, Mod)
        out.append(s % Mod)
    return out

def nullspace_modp(rows, p):
    rows = [r[:] for r in rows]; n = len(rows[0]); piv = []; ri = 0
    for col in range(n):
        pr = next((i for i in range(ri, len(rows)) if rows[i][col] % p), None)
        if pr is None: continue
        rows[ri], rows[pr] = rows[pr], rows[ri]
        iv = pow(rows[ri][col], -1, p); rows[ri] = [v*iv % p for v in rows[ri]]
        for i in range(len(rows)):
            if i != ri and rows[i][col] % p:
                f = rows[i][col]; rows[i] = [(a - f*b) % p for a, b in zip(rows[i], rows[ri])]
        piv.append(col); ri += 1
    return n - len(piv)

if __name__ == '__main__':
    for name, x, A, B in [('L9 -1/54', Fr(-2), 2, 7), ('L9 -1/243', Fr(-9), 26, 133)]:
        p = 101
        Ij = I(p, x, A, B, p)
        for d in range(1, 7):
            rows = [[Ij[j+1]*pow(j, i, p) % p for i in range(d+1)] + [(-Ij[j]*pow(j, i, p)) % p for i in range(d+1)] for j in range(p-1)]
            print(name, 'deg', d, 'nullity', nullspace_modp(rows, p))
        print(name, 'I_j mod p, j<12:', Ij[:12])
