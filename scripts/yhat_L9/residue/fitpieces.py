"""Lattice fits of the pieces of D(s~) (pieces.py) modulo p against Fermat quotients,
chi L, Lucas quotients U_{p-(D/p)}(P,1)/p and finite dilogarithms."""
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0]); sys.path.insert(0, __file__.rsplit('/', 2)[0])
sys.path.insert(0, __file__.rsplit('/', 3)[0] + '/d2_four')
from common import primes, md, fq, Lm3, Li2
from fit_lll import fit
from pieces import split, SER
from fractions import Fraction as Fr

def lucasq(P, p):
    D = P*P - 4
    e = pow(D % p, (p-1)//2, p) if D % p else 0
    e = 1 if e == 1 else (-1 if e == p-1 else 0)
    N = p - e; Mod = p*p
    a, b = 0, 1   # U_0, U_1
    # fast doubling for U_n(P,1)
    def mul(m1, m2):
        return [[(m1[0][0]*m2[0][0]+m1[0][1]*m2[1][0]) % Mod, (m1[0][0]*m2[0][1]+m1[0][1]*m2[1][1]) % Mod],
                [(m1[1][0]*m2[0][0]+m1[1][1]*m2[1][0]) % Mod, (m1[1][0]*m2[0][1]+m1[1][1]*m2[1][1]) % Mod]]
    R = [[1, 0], [0, 1]]; Mx = [[P % Mod, (-1) % Mod], [1, 0]]
    k = N
    while k:
        if k & 1: R = mul(R, Mx)
        Mx = mul(Mx, Mx); k >>= 1
    U = R[1][0]  # U_N
    assert U % p == 0
    return (U//p) % p

def basis(p, x):
    L, chi = Lm3(p)
    q = {l: fq(l, p, p) for l in (2, 3, 5, 11, 13, 17)}
    B = {'1': 1, 'chiL': chi*L % p, 'q2': q[2], 'q3': q[3], 'q2^2': q[2]**2 % p, 'q3^2': q[3]**2 % p,
         'q2q3': q[2]*q[3] % p, 'Li2(-2)': Li2(-2, p), 'LQ(x)': lucasq(x-2, p), 'LQ(3x)': lucasq(3*x-2, p),
         'q11': q[11], 'q13': q[13], 'q5': q[5], 'q17': q[17]}
    return B

if __name__ == '__main__':
    for (z, A, B, W) in SER:
        x = int(1/(27*z))
        data = {'lo/p': [], 'mid': [], 'up': [], 'lo/p+mid': []}
        names = None
        for p in primes(23, 400):
            if p in (13, 17, 19, 31, 37): continue
            lo, mid, up, u, t = split(z, A, B, p, K=2)
            bs = basis(p, x)
            names = list(bs)
            vals = [bs[k] for k in names]
            data['lo/p'].append((p, (lo//p) % p, vals))
            data['mid'].append((p, mid % p, vals))
            data['up'].append((p, up % p, vals))
            data['lo/p+mid'].append((p, ((lo//p) + mid) % p, vals))
        for k, d in data.items():
            print(z, k, fit(d, names))
