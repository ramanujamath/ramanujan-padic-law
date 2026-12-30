"""Class pieces of D(s~) for L9: s~^{(r)}_M = 1/2 sum_{j==r (3)} C(M,j) 3^{M-j} kappa_j."""
import sys
from core import *
from lll import find_law, md_
import time

def class_pieces(z, A, B, p, Mod):
    a, b, c = L9
    w = weights(p, 3)
    k = kappa(p, Mod)
    half = pow(2, -1, Mod)
    pieces = []
    for r in range(3):
        y = []
        for M in range(p):
            s = 0
            for j in range(r, M+1, 3):
                s += comb(M, j)*pow(3, M-j, Mod)*k[j]
            y.append(s*half % Mod)
        pieces.append(Dsum(y, z, A, B, c, p, w, Mod))
    return pieces

if __name__ == '__main__':
    z, A, B = Fr(-1, 54), 2, 7
    ps = [p for p in primes(17, int(sys.argv[1]) if len(sys.argv) > 1 else 200)]
    data = {}
    for p in ps:
        Mod = p**3
        P = class_pieces(z, A, B, p, Mod)
        L, chi = Lm3(p)
        data[p] = (P, L, chi)
    # check the sum against the target
    for p in ps:
        P, L, chi = data[p]; Mod = p*p
        tot = sum(P) % Mod
        tgt = (-chi*md_(Fr(1, 2), Mod)*qt(2, p, Mod) + p*L*md_(Fr(9, 16), p)) % Mod
        assert tot == tgt, p
    print('sum of classes == target at', len(ps), 'primes')
    # first digit of each class piece, by class of p mod 3 relative
    for r in range(3):
        for p in ps[:8]:
            P, L, chi = data[p]
            v = P[r] % p
            print(r, p, p % 3, v, (v*pow(fq(2, p, p), -1, p)) % p if fq(2,p,p) else None, (v*pow(L, -1, p)) % p if L else None)
