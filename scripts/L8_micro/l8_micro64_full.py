# (G64) at 1/64: full-range sums of the mirror level-4 series in the one-index form (2026-12-29).
# W_0=W_1=1, W_{t+2}/W_t = 9(2t+1)^3/(4(t+1)(t+2)(2t+3)); S_A = sum_{s<=h, s==h (2)} (4s+1) W_s, S_B the other parity (s<=h-1).
# Observed: S_A == S_B == 0 (mod p);  S_A == -p Gamma_p(1/4)^{-4} (p==1 mod 4),  S_A == (p/24) Gamma_p(1/4)^4 (p==3 mod 4) (mod p^2);
# S_B/p has no such law. Splitting g(eps) = full-range part + tail part, neither part has a law in q2, q3, E_{p-3} and twists.
import sys
from fractions import Fraction as Fr
from sympy import primerange
def W_exact(h):
    W = {0: Fr(1), 1: Fr(1)}
    for s in range(2, h+1): W[s] = W[s-2]*Fr(9*(2*s-3)**3, 4*(s-1)*s*(2*s-1))
    return W
def gam(num, den, p):
    n = num*pow(den, -1, p) % p or p; f = 1
    for i in range(1, n): f = f*i % p
    return (-1)**n*f % p
def red(x, m): return x.numerator*pow(x.denominator, -1, m) % m
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    okA = okB0 = n = 0
    for p in primerange(11, PMAX):
        h = (p-1)//2; W = W_exact(h); P2 = p*p; n += 1
        SA = red(sum((4*s+1)*W[s] for s in range(h % 2, h+1, 2)), P2)
        SB = red(sum((4*s+1)*W[s] for s in range((h-1) % 2, h, 2)), P2)
        G4 = pow(gam(1, 4, p), 4, p)
        law = (-pow(G4, -1, p)) % p if p % 4 == 1 else G4*pow(24, -1, p) % p
        okA += SA % p == 0 and (SA//p) % p == law; okB0 += SB % p == 0
    print(f'S_A law: {okA}/{n};  S_B == 0 mod p: {okB0}/{n}  (11<=p<{PMAX})')
