"""Round 15 for (17,6,72) (E): cor:iiiproved. Theta_p == -q^3/6 + 81B/16 (and the symmetric version == -q^3/6+15B/4), 11<=p<200."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
from math import comb
ok = True
for p in primes(11, 200):
    I = lambda z: pow(z % p, -1, p); B = bmod(p) % p; q = 3 * ((pow(2, p - 1, p * p) - 1) // p) % p
    H = [0] * p; H2 = [0] * p
    for k in range(1, p): H[k] = (H[k - 1] + I(k)) % p; H2[k] = (H2[k - 1] + I(k * k)) % p
    Th = 0; Ts = 0
    for k in range(p - 1):
        a = I(k + 1)
        for j in range(k + 1):
            c = comb(k, j) ** 3 % p
            D1 = (H[k] - H[k - j]) % p; D2 = (H2[k] - H2[k - j]) % p
            Th += (-1) ** k * c * ((9 * I(2) * D1 * D1 - 3 * I(2) * D2) * a - 3 * D1 * a * a + a ** 3)
            E1 = (H[k] - (H[j] + H[k - j]) * I(2)) % p; E2 = (H2[k] - (H2[j] + H2[k - j]) * I(4)) % p
            Ts += (-1) ** k * c * ((9 * I(2) * E1 * E1 - 3 * I(2) * E2) * a - 3 * E1 * a * a + a ** 3)
    ok &= (Th - (-q ** 3 * I(6) + 81 * B * I(16))) % p == 0 and (Ts - (-q ** 3 * I(6) + 15 * B * I(4))) % p == 0
print('Theta_p closed forms at all primes 11<=p<200:', ok)
