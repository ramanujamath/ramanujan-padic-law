"""Good-side p^4 law at the Apery point shared by 6A at -1/2704 and (10,3,9) at -1/2700.

w0 = -(2+sqrt3)^6 is a root of w^2+2702w+1 = 0.  By thm:pullbacks,
  F_6A(w/(1-w)^2) = (1-w) F_Ap(w),   F_(10,3,9)(w/(1+w)^2) = (1+w) F_Ap(w).
The series (A+B theta_x)F_C at z becomes (alpha + beta theta_w)F_Ap at w0, with alpha, beta in Q(sqrt3).
At primes p with (3/p) = 1 we compute the truncation T_p = sum_{n<p} (alpha+beta n) g_n w0^n mod p^4 (g_n Apery)
and check  T_p == alpha chi(p) p + p^3 gamma (56 L(3-p,chi_-4) - 57 sqrt3 L(3-p,chi_-3))  (mod p^4)
for both embeddings of sqrt3, with gamma_8 = 913276+527280 sqrt3, gamma_20 = -2106000-1215900 sqrt3
(gamma/alpha = -(872+506 sqrt3)/1931 for both).  Second pair: 6A at -1/1123600 and (10,3,9) at -1/1123596 share w0 = -561799+73140 sqrt59 (root of w^2+1123598w+1);
there  T_p == alpha( chi(p) p + p^3 kappa (312 L(3-p,chi_-4) + 59 sqrt59 L(3-p,chi_-59)) ),
kappa = (-12399296+1614288 sqrt59)/(163595*312), checked at p with (59/p) = 1.
Output: data/anomalous/outside/apery_point_p4.json."""
import os, sys, json
from sympy import primerange, sqrt_mod
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from anomalous_catalogue import SERIES

def apery(N):
    g = [1, 5]
    for n in range(1, N): g.append(((2*n+1)*(17*n*n+17*n+5)*g[n] - n**3*g[n-1]) // (n+1)**3)
    return g

def table(path):
    t = {}
    for l in open(path):
        a = l.split()
        if a[1] != 'ERR': t[int(a[0])] = (int(a[1]), int(a[2])) if len(a) > 2 else int(a[1])
    return t

PAIRS = [  # (series, sign, m, w0 = u + v sqrt m, (d1, c1), (d2, c2), kappa = (k0 + k1 sqrt m)/kd)
    (8, -1, 3, (-1351, -780), (-4, 56), (-3, -57), (-872, -506, 1931)),
    (20, 1, 3, (-1351, -780), (-4, 56), (-3, -57), (-872, -506, 1931)),
    (10, -1, 59, (-561799, 73140), (-4, 312), (-59, 59), (-12399296, 1614288, 163595 * 312)),
    (22, 1, 59, (-561799, 73140), (-4, 312), (-59, 59), (-12399296, 1614288, 163595 * 312)),
]

def main(PMAX=int(os.environ.get('PMAX', 2000))):
    G = apery(PMAX + 5)
    Lt = lambda d: table(os.path.join(ROOT, 'data', 'lvals', f'odd_{d}.txt'))
    out = {}
    for i, sg, m, (u, v), (d1, c1), (d2, c2), (k0, k1, kd) in PAIRS:
        fam, z, A, B, D = SERIES[i]; dat = table(os.path.join(ROOT, 'data', 'anomalous', f'{i:02d}.txt'))
        La, Lb = Lt(d1), Lt(d2)
        ok = bad = 0; ps = []
        for p in primerange(17, PMAX):
            if p not in dat or m % p == 0 or kd % p == 0 or pow(m, (p-1)//2, p) != 1 or p not in La or p not in Lb: continue
            M = p**4; ch = dat[p][0]; r = sqrt_mod(m, M); used = False
            for s3 in (r, -r):
                w0 = (u + v*s3) % M
                if (1 - w0) % p == 0 or (1 + w0) % p == 0: continue
                Q = (1 - w0) % M if sg == -1 else (1 + w0) % M
                ratio = (w0*(1-w0)*pow(1+w0, -1, M) if sg == -1 else w0*(1+w0)*pow(1-w0, -1, M)) % M
                al = (A*Q + B*ratio*sg) % M; be = B*ratio*Q*pow(w0, -1, M) % M
                T = 0; wn = 1
                for n in range(p): T = (T + (al + be*n)*G[n]*wn) % M; wn = wn*w0 % M
                s = s3 % p; kap = (k0 + k1*s) * pow(kd, -1, p) % p
                good = (T - al*ch*p - p**3*(al*kap*(c1*La[p] + c2*s*Lb[p]) % p)) % M == 0
                ok += good; bad += not good; used = True
            if used: ps.append(p)
        key = f'{i}: {fam} at {z}'
        out[key] = dict(m=m, split_primes=f'{ps[0]}..{ps[-1]}', n_primes=len(ps), checks=f'{ok}/{ok+bad}')
        print(key, out[key], flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'apery_point_p4.json'), 'w'), indent=1)

if __name__ == '__main__': main()
