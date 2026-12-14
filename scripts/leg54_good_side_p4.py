"""Good-side p^4 law for Leg54 at 1/27000108 (series 64, 87659+1500000n), through prop:legpull (1).

F_Leg54(-w/(1-108w)) = sqrt(1-108w) G_3(w),  G_3(w) = sum binom(2n,n)(3n)!/n!^3 w^n,  and x = 1/27000108 <-> w = -1/300^3.
With theta_x = (1-108w) theta_w one gets (A+B theta_x)F_Leg54 = sqrt(Q) [(A-54Bw) G_3 + B Q theta_w G_3], Q = 1-108w,
so the good-side series is the rational series sum (87662 + 1500006 n) c_n (-1/300^3)^n  (A-54Bw = 87662, BQ = 1500006),
and sqrt(Q) = 53 sqrt89/500.  Check at all primes p < PMAX not dividing 2*3*5*53*89*827*43831*250001:
  T_p := sum_{n<p} (87662 + 1500006 n) c_n w^n  ==  87662 ( chi_-3(p) p + (39/41350) p^3 L(3-p, chi_-3) )   (mod p^4),
41350 = 2*5^2*827.  Output: data/anomalous/outside/leg54_good_side_p4.json."""
import os, json
from sympy import primerange, jacobi_symbol
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def table(path):
    t = {}
    for l in open(path):
        a = l.split()
        if a[1] != 'ERR': t[int(a[0])] = int(a[1])
    return t

def main(PMAX=int(os.environ.get('PMAX', 2000))):
    L3 = table(os.path.join(ROOT, 'data', 'lvals', 'odd_-3.txt'))
    c = [1]
    for n in range(PMAX + 2): c.append(c[-1]*(2*n+2)*(2*n+1)*(3*n+3)*(3*n+2)*(3*n+1)//(n+1)**5)
    ok = bad = 0; ps = []
    for p in primerange(7, PMAX):
        if (2*3*5*53*89*827*43831*250001) % p == 0 or p not in L3: continue
        M = p**4; w = (-pow(27000000, -1, M)) % M; T = 0; wn = 1
        for n in range(p): T = (T + (87662 + 1500006*n)*c[n]*wn) % M; wn = wn*w % M
        pred = 87662*(jacobi_symbol(-3, p)*p + p**3*(39*pow(41350, -1, p)*L3[p] % p)) % M
        good = (T - pred) % M == 0; ok += good; bad += not good; ps.append(p)
    out = dict(series='64: Leg54 at 1/27000108', law='T_p == 87662(chi_-3(p)p + (39/41350)p^3 L(3-p,chi_-3)) mod p^4',
               primes=f'{ps[0]}..{ps[-1]}', n_primes=len(ps), checks=f'{ok}/{ok+bad}')
    print(out)
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'outside', 'leg54_good_side_p4.json'), 'w'), indent=1)

if __name__ == '__main__':
    main()
