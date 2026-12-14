"""Good-side p^4 law for all 25 series of 6A and (10,3,9).

By thm:pullbacks, F_6A(w/(1-w)^2) = (1-w)F_Ap(w) and F_(10,3,9)(w/(1+w)^2) = (1+w)F_Ap(w); the series
(A+B theta_x)F_C at z becomes (alpha+beta theta_w)F_Ap at the root w0 of z w^2 -/+ (2z +/- 1)w + z = 0
(6A: z w^2-(2z+1)w+z; (10,3,9): z w^2+(2z-1)w+z), w0 in Q(sqrt m), m the squarefree part of 1+4z (6A), 1-4z ((10,3,9)).
At primes p with (m/p) = 1, for both embeddings of sqrt m, put T_p = sum_{n<p}(alpha+beta n) g_n w0^n (g_n Apery).
We check  v_p(T_p - alpha chi_D(p) p) >= 3  and fit
   (T_p - alpha chi_D(p) p)/(alpha p^3) == (a1 + b1 sqrt m) L(3-p,chi_D) + (a2 + b2 sqrt m) L(3-p,chi_{D'})  (mod p),
D' = fundamental discriminant of D m, by LLL on the first NFIT primes, then validate on all other primes < PMAX.
Output: data/anomalous/outside/good_side_p4_all.json."""
import os, sys, json, math
from fractions import Fraction as Fr
from sympy import primerange, sqrt_mod, jacobi_symbol, factorint
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from anomalous_catalogue import SERIES
from fit_p2 import lll_fit
import cypari2
pari = cypari2.Pari()

def apery(N):
    g = [1, 5]
    for n in range(1, N): g.append(((2*n+1)*(17*n*n+17*n+5)*g[n] - n**3*g[n-1]) // (n+1)**3)
    return g

def table(path, two=False):
    t = {}
    for l in open(path):
        a = l.split()
        if a[1] != 'ERR': t[int(a[0])] = (int(a[1]), int(a[2])) if two else int(a[1])
    return t

def sqf(n):
    r = 1
    for q, e in factorint(abs(n)).items():
        if e % 2: r *= q
    return r if n > 0 else -r

def run(i, G, PMAX, NFIT):
    fam, z, A, B, D = SERIES[i]; sg = -1 if fam.startswith('6A') else 1
    disc = 1 + 4*z if sg == -1 else 1 - 4*z
    nd = disc.numerator * disc.denominator; m = sqf(nd); s = Fr(math.isqrt(nd // m), disc.denominator)   # sqrt(disc) = s sqrt m
    b = (2*z + 1) if sg == -1 else (1 - 2*z)
    D2 = int(pari.coredisc(D * m))
    L1 = table(os.path.join(ROOT, 'data', 'lvals', f'odd_{D}.txt')); L2 = table(os.path.join(ROOT, 'data', 'lvals', f'odd_{D2}.txt'))
    dat = table(os.path.join(ROOT, 'data', 'anomalous', f'{i:02d}.txt'), True)
    R = []; v3 = True
    for p in primerange(17, PMAX):
        if p not in dat or p not in L1 or p not in L2: continue
        if any(q % p == 0 for q in (z.numerator, z.denominator, s.numerator, s.denominator, A, m)) or jacobi_symbol(m % p, p) != 1: continue
        M = p**4; r = sqrt_mod(m, M); tv = []
        for rr in (r, -r):
            sd = s.numerator * pow(s.denominator, -1, M) * rr % M
            w0 = (b.numerator * pow(b.denominator, -1, M) - sd) * pow(2 * z.numerator * pow(z.denominator, -1, M), -1, M) % M
            if any(t_ % p == 0 for t_ in (w0, 1 - w0, 1 + w0)): tv = None; break
            Q = (1 - w0) % M if sg == -1 else (1 + w0) % M
            ratio = (w0*(1-w0)*pow(1+w0, -1, M) if sg == -1 else w0*(1+w0)*pow(1-w0, -1, M)) % M
            al = (A*Q + B*ratio*sg) % M; be = B*ratio*Q*pow(w0, -1, M) % M
            if al % p == 0: tv = None; break
            T = 0; wn = 1
            for n in range(p): T = (T + (al + be*n)*G[n]*wn) % M; wn = wn*w0 % M
            d = (T - al*dat[p][0]*p) % M
            if d % p**3: v3 = False; tv = None; break
            tv.append(d // p**3 * pow(al, -1, p) % p)
        if not tv: continue
        rp = r % p; R.append((p, (tv[0] + tv[1]) * pow(2, -1, p) % p, (tv[0] - tv[1]) * pow(2*rp, -1, p) % p, L1[p], L2[p]))
    res = dict(series=f'{i}: {fam} at {z}', D=D, m=m, chars=[D, D2], primes=len(R), v3_all=v3)
    for comp, name in ((1, 'a'), (2, 'b')):
        rows = [(x[0], x[comp]) for x in R]; feats = [[x[3] for x in R], [x[4] for x in R]]
        sol = lll_fit(rows[:NFIT], [f[:NFIT] for f in feats])
        bb = min(sol, key=lambda v: max(map(abs, v)))
        ok = sum(1 for j in range(NFIT, len(R)) if bb[-1] % R[j][0] and sum(bb[k]*feats[k][j] for k in range(2)) * pow(bb[-1], -1, R[j][0]) % R[j][0] == rows[j][1])
        res[name] = [str(Fr(c, bb[-1])) for c in bb[:-1]]; res[name + '_heldout'] = f'{ok}/{len(R) - NFIT}'
    return res

if __name__ == '__main__':
    PMAX = int(os.environ.get('PMAX', 2000)); NFIT = int(os.environ.get('NFIT', 25)); G = apery(PMAX + 5)
    out = []
    for i in range(25):
        r = run(i, G, PMAX, NFIT); out.append(r); print(json.dumps(r), flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'good_side_p4_all.json'), 'w'), indent=1)
