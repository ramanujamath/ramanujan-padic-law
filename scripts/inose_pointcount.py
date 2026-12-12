"""Point counts mod p: X_lambda (x + y + z + 1/(xyz^3) = lambda, torus points) against the Inose
normal form Z + 1/Z + Y^2 + X^3 + aX + b = 0 with a = -lambda^4/48, b = -(lambda^6-1728)/864
(Borisov, arXiv 1702.03919, Thm 5.2 with j1 = j2 = lambda^6).  For K3 surfaces the count mod p
determines the transcendental Frobenius trace mod p; a constant difference N1 - N2 for all lambda
means the two families have the same transcendental part.  Usage: python3 inose_pointcount.py [p ...]"""
import sys
import numpy as np


def counts(p):
    inv = np.array([pow(v, p - 2, p) if v else 0 for v in range(p)])
    chi = np.zeros(p, dtype=np.int64)
    for v in range(1, p): chi[(v * v) % p] = 1
    chi = 2 * chi - 1; chi[0] = 0
    X, Z = np.meshgrid(np.arange(p), np.arange(1, p), indexing='ij')
    x = np.arange(1, p); xy = np.outer(x, x) % p; ixy = inv[xy]; s = (x[:, None] + x[None, :]) % p
    out = []
    for lam in range(1, p):
        c = (s - lam) % p
        N1 = sum(int(np.count_nonzero((pow(z, 4, p) + c * pow(z, 3, p) + ixy) % p == 0)) for z in range(1, p))
        a = (-pow(lam, 4, p) * pow(48, p - 2, p)) % p; b = (-(pow(lam, 6, p) - 1728) * pow(864, p - 2, p)) % p
        N2 = int(np.sum(1 + chi[(-(Z + inv[Z] + X ** 3 + a * X + b)) % p]))
        out.append((lam, N1 % p, N2 % p))
    return out


if __name__ == '__main__':
    for p in [int(a) for a in sys.argv[1:]] or [31, 37]:
        diffs = {(n1 - n2) % p for _, n1, n2 in counts(p)}
        print(f'p={p}: N1 - N2 mod p takes {len(diffs)} value(s): {sorted(diffs)}')
