"""Round 6 (four large series): the four good-side pieces of T1 mod p^2 (prop:legtransport2) at Leg54 z = 1/8748.
  P1 = U G1 (mod p^2),  P2 = -(p/2) (B y/(1-y)) U G0,  P3 = (p/2) sum_{k<=h} (-1)^k Y_k sum_m r_{k,m} (A+B(k+m)) lam^m z^{k+m},
  P4 = sum_{h<k<p} (-1)^k Y_k E_p(k);   T1 == P1+P2+P3+P4 (checked).
Writes /tmp/r6/pieces_PMAX.json with G1 mod p^2, U mod p^2, G0 mod p, P3/p mod p, P4/p mod p, T1 mod p^2.
Usage: python3 scripts/round6_leg8748_pieces.py PMAX;  then  python3 scripts/round6_leg8748_pieces.py --fit /tmp/r6/pieces_PMAX.json
(the --fit mode fits each first-order piece against q_2, q_3, q_5, L, 1 with twists 1, chi_-3, (5/p), chi_-3 (5/p))."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from anomalous_catalogue import SERIES
from conjB_companion_sums import parts
fam, z, A, B, D = SERIES[61]; a, b, c, lam = 54, 21, 729, 108
def md(x, M): x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M
def pieces(p):
    M = p * p; h = (p - 1) // 2
    inv = lambda x: pow(x % M, -1, M)
    zz = md(z, M); y = lam * zz % M; w0 = md(-z / (1 - lam * z), M)
    alpha = md(A - Fr(lam, 2) * B * (-z / (1 - lam * z)), M); beta = md(B * (1 - lam * (-z / (1 - lam * z))), M)
    # Y_k mod p^2
    Y = [0] * p; P32 = 1
    for k in range(1, p):
        f = -pow(lam, k - 1, M) * P32 % M
        rat = 6 * (2*k-1) * (3*k-1) * (3*k-2) * inv(k**3) % M
        Y[k] = (rat * Y[k-1] + f * inv(k**3)) % M
        P32 = P32 * (2*k+1) * inv(2*k) % M
    U = pow((1 - y) % M, h, M)
    G1 = sum((alpha + beta * k) * Y[k] * pow(w0, k, M) for k in range(h + 1)) % M
    G0 = sum(Y[k] * pow(w0, k, M) for k in range(h + 1)) % M
    P1 = U * G1 % M
    P2 = (-p * inv(2) * B * y * inv(1 - y) * U * G0) % M
    # P4: E_p(k) mod p for k > h (Y_k == 0 mod p there)
    P4 = 0
    for k in range(h + 1, p):
        E = 0; C = 1
        for n in range(k, p):
            E = (E + (A + B * n) * pow(lam, n - k, p) * C * pow(zz, n, p)) % p
            C = C * (2*n + 1) * pow(2 * (n - k + 1), -1, p) % p
        P4 = (P4 + (-1)**k * Y[k] * E) % M
    # P3 mod p^2 = (p/2) * (sum mod p)
    Hc = [0] + [pow(i, -1, p) for i in range(1, p)]
    Q = Hc[:]           # (1-t)^{h-k} H(t) truncated at degree p-1, start k = h
    s3 = 0
    for k in range(h, -1, -1):
        if k < h: Q = [(Q[m] - (Q[m-1] if m else 0)) % p for m in range(p)]
        inner = sum(Q[m] * (A + B * (k + m)) * pow(lam, m, p) * pow(zz, k + m, p) for m in range(p - k)) % p
        s3 = (s3 + (-1)**k * Y[k] * inner) % p
    P3 = p * pow(2, -1, p) * s3 % M
    T1 = parts(a, b, c, z, A, B, p)[0]
    assert (P1 + P2 + P3 + P4 - T1) % M == 0, p
    assert P4 % p == 0
    return dict(p=p, U=U, G1=G1, G0=G0 % p, P3p=P3 // p % p, P4p=P4 // p % p, T1=T1)
if __name__ == '__main__' and sys.argv[1] != '--fit':
    pmax = int(sys.argv[1]); out = []
    for p in sp.primerange(11, pmax):
        if p in (17,): continue
        out.append(pieces(p))
    json.dump(out, open(f'/tmp/r6/pieces_{pmax}.json', 'w')); print(len(out), 'primes, identity ok')

if __name__ == '__main__' and sys.argv[1] == '--fit':
    import sys, json, os

    from fractions import Fraction as Fr
    import sympy as sp
    from conjB_companion_sums import fq, lam
    from fit_p3dilog import sunits, li2
    from large4_companion import lll_mod
    from fit_p2 import load
    R = json.load(open(sys.argv[2])); Lt = {p: L for p, ch, Sp, L in load(61)}
    R = [r for r in R if r['p'] in Lt]
    for r in R:
        p = r['p']; r['c'] = int(sp.kronecker_symbol(-3, p)); r['t'] = int(sp.kronecker_symbol(5, p)); r['L'] = Lt[p]
        r['q'] = {l: fq(l, p) % p for l in (2, 3, 5)}
    XS = sunits([2, 3, 5], 400) if os.environ.get('DIL') else []
    def base(r, quad, lin=True, L=True):
        p = r['p']; q = r['q']; f = {}
        if lin:
            for l in (2, 3, 5): f[f'q{l}'] = q[l]
        if quad:
            for l in (2, 3, 5):
                for m in (2, 3, 5):
                    if l <= m: f[f'q{l}q{m}'] = q[l] * q[m] % p
            for x in XS: f[f'Li2({x})'] = li2(x, p)
        if L: f['L'] = r['L']
        f['1'] = 1
        return f
    def fit(target, tw, quad, nfit, lin=True):
        def feats(r):
            T = {'': 1, 'c': r['c'], 't': r['t'], 'ct': r['c'] * r['t']}
            return {tn + k: T[tn] * v % r['p'] for tn in tw for k, v in base(r, quad, lin).items()}
        RR = [r for r in R if r['p'] > 100] + [r for r in R if r['p'] <= 100]
        names = list(feats(RR[0])); F = [feats(r) for r in RR]
        sol = lll_mod([(r['p'], target(r)) for r in RR[:nfit]], [[F[j][n] for j in range(nfit)] for n in names])
        if not sol: return None
        bb = min(sol, key=lambda v: max(abs(x) for x in v)); co = {n: Fr(x, bb[-1]) for n, x in zip(names, bb[:-1]) if x}
        ok = tot = 0
        for j in range(nfit, len(RR)):
            p = RR[j]['p']
            if any(v.denominator % p == 0 for v in co.values()): continue
            tot += 1; ok += sum(v.numerator * pow(v.denominator, -1, p) * F[j][n] for n, v in co.items()) % p == target(RR[j]) % p
        return {k: str(v) for k, v in co.items()}, f'{ok}/{tot}'
    TW = ['', 'c', 't', 'ct']
    print('primes', len(R))
    print('G1 mod p :', fit(lambda r: r['G1'] % r['p'], TW, False, 50))
    print('G0 mod p :', fit(lambda r: r['G0'], TW, False, 50))
    print('P3/p     :', fit(lambda r: r['P3p'], TW, False, 50))
    print('P4/p     :', fit(lambda r: r['P4p'], TW, False, 50))
    print('U  2nd   :', fit(lambda r: (r['U'] - (r['U'] % r['p'])) // r['p'] % r['p'], TW, False, 50))
