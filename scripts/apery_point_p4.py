"""Good-side p^4 law at the Apery point shared by 6A at -1/2704 and (10,3,9) at -1/2700.

w0 = -(2+sqrt3)^6 is a root of w^2+2702w+1 = 0.  By thm:pullbacks,
  F_6A(w/(1-w)^2) = (1-w) F_Ap(w),   F_(10,3,9)(w/(1+w)^2) = (1+w) F_Ap(w).
The series (A+B theta_x)F_C at z becomes (alpha + beta theta_w)F_Ap at w0, with alpha, beta in Q(sqrt3).
At primes p with (3/p) = 1 we compute the truncation T_p = sum_{n<p} (alpha+beta n) g_n w0^n mod p^4 (g_n Apery)
and check  T_p == alpha chi(p) p + p^3 gamma (56 L(3-p,chi_-4) - 57 sqrt3 L(3-p,chi_-3))  (mod p^4)
for both embeddings of sqrt3, with gamma_8 = 913276+527280 sqrt3, gamma_20 = -2106000-1215900 sqrt3
(gamma/alpha = -(872+506 sqrt3)/1931 for both).  Output: data/anomalous/outside/apery_point_p4.json."""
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

def main(PMAX=int(os.environ.get('PMAX', 2000))):
    G = apery(PMAX + 5)
    L3 = table(os.path.join(ROOT, 'data', 'lvals', 'odd_-3.txt')); L4 = table(os.path.join(ROOT, 'data', 'lvals', 'odd_-4.txt'))
    out = {}
    for i, sg, gam in ((8, -1, (913276, 527280)), (20, 1, (-2106000, -1215900))):
        fam, z, A, B, D = SERIES[i]; dat = table(os.path.join(ROOT, 'data', 'anomalous', f'{i:02d}.txt'))
        ok = bad = 0; ps = []
        for p in primerange(17, PMAX):
            if p not in dat or pow(3, (p-1)//2, p) != 1 or p not in L3 or p not in L4: continue
            M = p**4; ch = dat[p][0]; r = sqrt_mod(3, M)
            for s3 in (r, -r):
                w0 = (-pow(2 + s3, 6, M)) % M
                Q = (1 - w0) % M if sg == -1 else (1 + w0) % M
                ratio = (w0*(1-w0)*pow(1+w0, -1, M) if sg == -1 else w0*(1+w0)*pow(1-w0, -1, M)) % M
                al = (A*Q + B*ratio*sg) % M; be = B*ratio*Q*pow(w0, -1, M) % M
                T = 0; wn = 1
                for n in range(p): T = (T + (al + be*n)*G[n]*wn) % M; wn = wn*w0 % M
                s = s3 % p; g_ = (gam[0] + gam[1]*s) % p
                good = (T - al*ch*p - p**3*(g_*(56*L4[p] - 57*s*L3[p]) % p)) % M == 0
                ok += good; bad += not good
            ps.append(p)
        out[f'{i}: {fam} at {z}'] = dict(split_primes=f'{ps[0]}..{ps[-1]}', n_primes=len(ps), checks=f'{ok}/{ok+bad}')
        print(i, out[f'{i}: {fam} at {z}'], flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'apery_point_p4.json'), 'w'), indent=1)

if __name__ == '__main__': main()
