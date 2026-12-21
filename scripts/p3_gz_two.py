"""Round 5 of the conj:P3 thread: the identity Phi_2(D p^2) = 2 (a_p(f) - eps_p p) (sec/cycles.tex, obs:P3two),
f = 6.4.a.a = (eta(q) eta(q^2) eta(q^3) eta(q^6))^2, for z = -1/12 (D = -4) and z = 1/100 (D = -8) and every admissible
p < PMAX; also eps_p = chi_{-3}(p) on admissible p.  With thm:P3two (e_2 = ord_2 W_z (a_p - 2 eps_p p)/p) this identity is
Conjecture conj:P3GZ at l = 2.   Usage: python3 p3_gz_two.py [PMAX]   (default 2000)."""
import sys, json, os
import cypari2
from sympy import isprime
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import p3_gz_closed as G
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
P = cypari2.Pari(); P.allocatemem(10**9)
f = P(f'Vec((eta(q+O(q^{PMAX+2}))*eta(q^2+O(q^{PMAX+2}))*eta(q^3+O(q^{PMAX+2}))*eta(q^6+O(q^{PMAX+2})))^2)')
out = {}
for z in G.SER:
    s = G.SER[z]; rows = []
    for p in range(7, PMAX):
        if not isprime(p) or G.kron(s['D'], p) != 1: continue
        zf = G.F(z); Pz = 1 - 40 * zf + 144 * zf * zf
        if any(n % p == 0 for n in [zf.numerator, zf.denominator, Pz.numerator, Pz.denominator, s['B']]): continue
        e = G.eps_p(z, p); ap = int(f[p - 1]); ph = G.Phi(z, s['D'] * p * p)
        rows.append({'p': p, 'eps_p': e, 'chi3_p': G.chi3(p), 'a_p': ap, 'Phi_2': str(ph.get(2, 0)), 'Phi_3': str(ph.get(3, 0)),
                     'ok': ph.get(2, 0) == 2 * (ap - e * p) and e == G.chi3(p) and ph.get(3, 0) == 0})
    out[z] = rows
    print(z, len(rows), 'primes, all ok:', all(r['ok'] for r in rows), flush=True)
json.dump(out, open(os.path.join(HERE, '..', 'data', 'anomalous', 'p3_gz_two.json'), 'w'), indent=1)
