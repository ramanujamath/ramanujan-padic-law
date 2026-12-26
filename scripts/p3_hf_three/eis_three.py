r"""conj:P3, five (10,3,9) series of class number four: the exponent of 3 (sec/cycles.tex, lem:P3hfeis3, thm:P3hfthree).

Checks, for every admissible p < PMAX (default 300):
 (1) term by term: the y-term of S_z(p) of obs:P3bigE that contributes to log 3 is (1/d) y w_E(y) rho(k'') (4/3)^[p | y],
     k = d p^2 - y^2, k'' its part prime to 3, with w_E = a+1 (y = 2 mod 3), 1 (y = 1 or 0 mod 3), a = ord_3 k,
     and it occurs exactly when rho(k'') != 0 (the selection made by the local factors at 2, 3, q_F, l >= 5);
 (2) gamma_z S_z(p)[3] = K_z (Phi*_3(z,p) + p Phi*_3(z,1)),  Phi*_3(z,n) = sum_{y>0, 3 nmid y} chi_{-3}(y) y (a/2) rho(k''),
     and K_z Phi*_3(z,1) = ord_3 W_z, so the exponent of 3 in p log Y_{z,p} (cor:P3threeD) is K_z Phi*_3(z,p) - p ord_3 W_z;
 (3) the conductor-one weights of prop:Bl23 at 3: the class y = 1 mod 3 with rho != 0 has a single y0 and a/2 = the
     tabulated weight i_3(tau,u);
 (4) the orbit count of thm:P3hfthree: sum over all y of 2 rho_opt(y) = 2 |T| = 8(p-1), and the colliding class
     (y = 1 mod 3, a >= 1) has |T|/2 = 2(p-1) orbits.
Writes data/anomalous/p3_hf_three/eis_three.json and prints 'all ok: True'.
"""
import os, sys, json, math, runpy
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
CB = runpy.run_path(os.path.join(HERE, '..', 'p3_threeD', 'closed_big.py'), run_name='lib')
EX = runpy.run_path(os.path.join(HERE, '..', 'p3_threeD_padic', 'eis_exponents.py'), run_name='lib')
D = {'-1/108': 7, '1/324': 10, '-1/2700': 19, '-1/24300': 31, '1/39204': 34}
GAM = {'-1/108': Fr(7), '1/324': Fr(-5), '-1/2700': Fr(19), '-1/24300': Fr(31), '1/39204': Fr(-17, 2)}
W3 = {'-1/108': Fr(2), '1/324': Fr(1), '-1/2700': Fr(-4), '-1/24300': Fr(6), '1/39204': Fr(-5, 2)}
I3TAB = {'-1/108': Fr(1, 2), '1/324': Fr(1), '-1/2700': Fr(1, 2), '-1/24300': Fr(3, 2), '1/39204': Fr(1)}  # prop:Bl23

def chi3(n): return 0 if n % 3 == 0 else (1 if n % 3 == 1 else -1)
def split3(k):
    a = 0
    while k % 3 == 0: k //= 3; a += 1
    return a, k
_rc = {}
def rho(n):
    if n not in _rc:
        s, m, q = 1, n, 2
        while q * q <= m:
            if m % q == 0:
                e = 0
                while m % q == 0: m //= q; e += 1
                s *= (e + 1) if q % 3 == 1 else ((1 + (-1) ** e) // 2 if q % 3 == 2 else 1)
            q += 1
        if m > 1: s *= 2 if m % 3 == 1 else (0 if m % 3 == 2 else 1)
        _rc[n] = s
    return _rc[n]

def phi3(d, n):
    s = Fr(0)
    for y in range(1, math.isqrt(d * n * n) + 1):
        if y % 3 == 0 or y * y >= d * n * n: continue
        a, kk = split3(d * n * n - y * y)
        s += chi3(y) * y * Fr(a, 2) * rho(kk)
    return s

def rho_opt(d, p, y):
    a, kk = split3(d * p * p - y * y); r = rho(kk)
    if p > 1 and y % p == 0: r -= rho(split3(d - (y // p) ** 2)[1])
    return r

if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    out = {}; ok = True
    for z in D:
        d = D[z]; K = -2 * GAM[z] / d; C = CB['Closed'](z)
        rec = {'K': str(K), 'K_Phi3_1': str(K * phi3(d, 1)), 'ord3W': str(W3[z])}
        good = (K * phi3(d, 1) == W3[z])
        # (3) conductor one
        cls = [y for y in range(-math.isqrt(d), math.isqrt(d) + 1) if y * y < d and y % 3 == 1 and split3(d - y * y)[0] > 0
               and rho(split3(d - y * y)[1])]
        good &= len(cls) == 1 and Fr(split3(d - cls[0] ** 2)[0], 2) == I3TAB[z]
        rec['conductor_one_y0'] = cls
        rows = []
        for p in EX['admissible'](z, PMAX):
            S3 = Fr(0); termok = True
            for y in range(-math.isqrt(d * p * p), math.isqrt(d * p * p) + 1):
                if y * y >= d * p * p: continue
                l, v = C.term(p, y)
                a, kk = split3(d * p * p - y * y)
                wE = a + 1 if y % 3 == 2 else 1
                pred = Fr(y, d) * wE * rho(kk) * (Fr(4, 3) if y % p == 0 and y != 0 else 1) if rho(kk) and y else Fr(0)
                got = v if l == 3 else Fr(0)
                termok &= (got == pred) or (y == 0 and got == 0)
                S3 += got
            lhs = GAM[z] * S3; rhs = K * (phi3(d, p) + p * phi3(d, 1))
            orb = sum(2 * rho_opt(d, p, y) for y in range(-math.isqrt(d * p * p), math.isqrt(d * p * p) + 1) if y * y < d * p * p)
            col = sum(2 * rho_opt(d, p, y) for y in range(-math.isqrt(d * p * p), math.isqrt(d * p * p) + 1)
                      if y * y < d * p * p and y % 3 == 1 and split3(d * p * p - y * y)[0] > 0)
            r = {'p': p, 'termwise': termok, 'gamma_S3': str(lhs), 'K(Phi(p)+pPhi(1))': str(rhs),
                 'exponent_of_3': str(K * phi3(d, p) - p * W3[z]), 'orbits': orb, 'colliding_orbits': col}
            good &= termok and lhs == rhs and orb == 8 * (p - 1) and col == 2 * (p - 1)
            rows.append(r); print(z, r, flush=True)
        rec['rows'] = rows; rec['ok'] = good; out[z] = rec; ok &= good
        print(z, 'ok' if good else 'FAIL', flush=True)
    json.dump(out, open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_hf_three', 'eis_three.json'), 'w'), indent=1)
    print('all ok:', ok)
