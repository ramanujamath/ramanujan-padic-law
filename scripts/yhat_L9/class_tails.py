"""D(st) = (1/2) sum_i (-3)^(i-1)/(i^2 h_i) T_i, T_i = sum_{j>=i, j==i (3)} h_j I_j  (L9),
h_j = -27 (j-1)(j-2)/j^2 h_{j-3}, h_0=h_1=h_2=1;  T_0 = D(u)."""
import sys
from math import comb, factorial
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit('/', 1)[0]); sys.path.insert(0, __file__.rsplit('/', 2)[0] + '/d2_four')
from common import md, primes
from dual import duals

def Ij(p, x, A, B, Mod):
    out = []
    for j in range(p):
        s = 0
        for M in range(j, p):
            num = (B*M + B - A) * comb(M, j) * 3**(M-j) * p * factorial(M)**2
            den = factorial(2*M+1)
            while den % p == 0 and num % p == 0: den //= p; num //= p
            s += num * pow(den, -1, Mod) * pow(md(x, Mod), M, Mod)
        out.append(s % Mod)
    return out

def data(p, z, A, B):
    Mod = p**3
    x = 1/(27*z)
    I = Ij(p, x, A, B, Mod)
    h = [Fr(1), Fr(1), Fr(1)]
    for j in range(3, p): h.append(-27*Fr((j-1)*(j-2), j*j)*h[j-3])
    hm = [md(v, Mod) for v in h]
    T = [0]*p
    for i in range(p-1, -1, -1):
        T[i] = (hm[i]*I[i] + (T[i+3] if i+3 < p else 0)) % Mod
    Ds = sum(pow(-3, i-1, Mod) * pow(i*i, -1, Mod) * pow(hm[i], -1, Mod) * T[i] for i in range(1, p)) * pow(2, -1, Mod) % Mod
    Du, Ds2, *_ = duals((9, 3, 27), z, A, B, p, K=3)
    return I, T, Ds, Ds2 % Mod, Du % Mod

if __name__ == '__main__':
    for (z, A, B) in [(Fr(-1, 54), 2, 7)]:
        for p in [31, 37, 43]:
            I, T, Ds, Ds2, Du = data(p, z, A, B)
            print(p, 'D_s check', Ds == Ds2, 'T0==Du', T[0] == Du)
            print('  T_i mod p  :', [t % p for t in T[:15]])
            print('  T_i/p (when 0 mod p):', [(t//p) % p if t % p == 0 else None for t in T[:15]])
