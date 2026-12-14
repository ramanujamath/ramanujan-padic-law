"""Sharp ASD congruence for g = 2 F theta_q x, family (10,3,9) (Proposition prop:ALSeps / prop:asd):

    g(m p^s) == chi_{-3}(p) p g(m p^{s-1})   (mod p^{3s}),   p >= 5, p not | m, s >= 1,

and that p^{3s} is the exact minimum valuation over m.  Coefficients are computed modulo p^K directly
(eta quotients over Z/p^K), so long expansions are cheap.

Ranges: p <= 60: q^200000 (s <= 5 at p = 5, s <= 3 up to p = 58);  60 < p <= 300: q^max(3p^2, 20000), s <= 2;  300 < p <= 1000: q^20000, s = 1.  Output: data/anomalous/als_eps/sharp.json,
{p: {s: [min valuation, number of (m,s) pairs]}}.
Usage: python3 scripts/als_eps_check.py   (cypari2; about an hour)
"""
import cypari2, json, os
pari = cypari2.Pari(); pari.allocatemem(8 * 10**9)

def run(p, L, K):
    M = p**K
    pari(f'M={M}; LL={L}')
    pari('Etaq(d)=my(e=eta(q+O(q^(ceil(LL/d)+1)))*Mod(1,M)); subst(e,q,q^d)+O(q^LL)')
    pari('E1=Etaq(1);E2=Etaq(2);E3=Etaq(3);E6=Etaq(6)')
    pari('tq=q*E1^4*E6^8/(E2^8*E3^4); f0q=E2^6*E3/(E1^3*E6^2); '
         'xq=tq*(1-10*tq+9*tq^2)/(1-9*tq^2)^2; Fq=(1-9*tq^2)*f0q^2; gq=2*Fq*q*deriv(xq)')
    g = [int(pari.lift(c)) for c in pari('Vec(gq)')]
    chi = int(pari(f'kronecker(-3,{p})'))
    out = {}
    for n in range(1, (L - 1) // p + 1):
        N = n * p; s = 1; m = n
        while m % p == 0: m //= p; s += 1
        if 3 * s + 1 > K: continue
        d = (g[N - 1] - chi * p * g[n - 1]) % M
        v = 0
        while d and d % p == 0: d //= p; v += 1
        if d == 0: v = K
        w, c = out.get(s, (99, 0)); out[s] = (min(w, v), c + 1)
    return out

if __name__ == '__main__':
    path = os.path.join(os.path.dirname(__file__), '..', 'data', 'anomalous', 'als_eps', 'sharp.json')
    res = {}
    for p in [int(x) for x in pari('primes([5,1000])')]:
        if p <= 60: L, K = 200000, 13
        elif p <= 300: L, K = max(3 * p * p, 20000), 7
        else: L, K = 20000, 7
        r = run(p, L, K)
        res[str(p)] = {str(s): list(v) for s, v in sorted(r.items())}
        flag = 'ok' if all(w >= 3 * s for s, (w, c) in r.items()) else 'FAIL'
        sharp = all(w == 3 * s for s, (w, c) in r.items())
        print(p, L, r, flag, 'sharp' if sharp else 'not sharp', flush=True)
    json.dump(res, open(path, 'w'), indent=0)
