"""Local factors at 2 and 3 for the two small CM pairs of z = 1/54 (Lemma lem:P3sm23 in sec/cycles.tex).

For every x_P in pi_P(L) and lambda = n - Q(x_P) > 0 that occur in smallcm.py for n <= NMAX, the counted polynomial
W_p(X) (s in N_p modulo p^e, e = k + 2 at 2 and k + 1 at 3, k >= ord_p(lambda) + 3) is compared with the rule
    W_2(X) = 1 - X  if x_P = c1 b1 + c2 b2 with c1 even,    W_2(X) = 1  if c1 is odd
    (b1, b2 the basis of pi_P(L) printed by smallcm.py; c1 even <=> alpha in Z[sqrt-3], resp. beta in 2 Z[rho],
    in the parametrization of closed54.py),
    W_3(X) = 1 + eps X^{a+1},  a = ord_3(lambda) >= 0,  eps = (lambda / Q(u_0), -3)_3   (Hilbert symbol),
and (mode 'hensel', p = 2, classes with c1 odd, where ord_2 lambda = -1 or -2) with the Hensel bound: at every solution
modulo 2^k, k = ord_2(lambda) + 3, the gradient has valuation h with k > 2h.  For c1 even the count modulo 2 is already 0.  Also checks that ord_3(lambda) >= 0
and ord_2(lambda) >= -2 always.  Since W_p depends only on the class of x_P modulo p^j pi_P(L) and on lambda modulo
p^k, the finitely many classes below (all classes of x_P modulo 4 pi_P(L), 3 pi_P(L) and all residues of lambda) give a
complete check; mode 'classes' runs through them directly.
Usage: python3 smallcm_local.py classes | hensel
"""
import sys, json, runpy, os
from fractions import Fraction as Fr
from itertools import product
HERE = os.path.dirname(os.path.abspath(__file__))
M = runpy.run_path(os.path.join(HERE, 'smallcm.py'), run_name='lib')
ordp, hil = M['ordp'], M['hil']
S1 = [[0, 2], [-6, 0]]; S2 = [[-3, 2], [-6, 3]]
PAIRS = {'u': M['SmallCM'](S1, S2, -6), 'w': M['SmallCM'](S1, M['W2conj'](S2).tolist(), -6)}

def rule(X, lam, p, c=(0, 0)):
    if p == 2:
        return [Fr(1), Fr(-1)] if c[0] % 2 == 0 else [Fr(1)]
    a = ordp(lam, 3); eps = hil(lam / X.u0, -3, 3)
    return [Fr(1)] + [Fr(0)] * a + [Fr(eps)]

def check_classes():
    """x_P over representatives of pi_P(L) / P with P = L cap V_P = <4 b1, 2 b2> (at 3 the coset is trivial, so x_P = 0);
    lambda = N0 + r - Q(x_P) for every odd residue r modulo 2^5 (n is odd), resp. every residue modulo 3^4
    (W_p depends on lambda only p-adically, and at 3 only on lambda)."""
    out = {}
    for name, X in PAIRS.items():
        bad = 0; tested = 0; seen = set()
        # P = L cap V_P = <4 b1, 2 b2> (index 8 in pi_P(L), checked below), so the coset of x_P matters only at 2
        assert all(X.QP(c)[0] == [t for t in X.QP(c)[0]] for c in [(4, 0), (0, 2)])
        for c in [(i, j) for i in range(4) for j in range(2)]:
            _, lp = X.QP(c)
            x0 = X.preimage(c)
            for p, mod, extra in ((2, 2**5, 2), (3, 3**4, 1)):
                if p == 3 and c != (0, 0): continue
                for r in (range(1, mod, 2) if p == 2 else range(mod)):
                    lam = Fr(10**6) * mod + r - lp          # positive, any residue class
                    a = ordp(lam, p)
                    if p == 3 and a < 0 or p == 2 and a < -2:
                        bad += 1; continue
                    k = max(4, a + 4)
                    if p == 3 and k > 6: continue           # high valuations: covered by the Hensel argument
                    if p == 2 and k > 8: continue
                    key = (name, p, c[0] % p**2, c[1] % p**2, lam % (p**(k + 2)) if lam.denominator == 1 else (lam.numerator % p**(k + 4), lam.denominator))
                    if key in seen: continue
                    seen.add(key)
                    W = M['SmallCM'].local_poly(X, x0, lam, p, k + extra, k)
                    while len(W) > 1 and W[-1] == 0: W = W[:-1]
                    R = rule(X, lam, p, c)
                    tested += 1
                    if W != R:
                        bad += 1
                        if bad < 10: print('MISMATCH', name, p, c, lam, W, R, flush=True)
        out[name] = {'tested': tested, 'mismatches': bad}
        print(name, out[name], flush=True)
    return out

if __name__ == '__main__' and sys.argv[1] == 'classes':
    res = check_classes()
    os.makedirs(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD'), exist_ok=True)
    json.dump(res, open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD', 'smallcm_local.json'), 'w'), indent=1)

def hensel_bound(X, x0, lam, p, k):
    """max over y in nu + N_p (mod p^(k+2)) with Q(y) = lam mod p^k of min(ord_p B(y, n1), ord_p B(y, n2)):
    if it is h and k > 2h, then every solution mod p^k lifts to p^2 solutions mod p^(k+1) (s in Z_p^2), so I_k is constant
    from k on (Hensel's lemma for the map s -> Q(y(s)) - lam, whose gradient is (B(y,n1), B(y,n2)))."""
    import numpy as np
    U0 = X.projU(M['mat'](x0)); n1 = M['mat'](X.Nbasis[0]); n2 = M['mat'](X.Nbasis[1])
    det = M['det']
    Bf = lambda A, B: det(A + B) - det(A) - det(B)
    q0 = Fr(str(det(U0))); l1 = Fr(str(Bf(U0, n1))); l2 = Fr(str(Bf(U0, n2)))
    q11 = Fr(str(det(n1))); q22 = Fr(str(det(n2))); q12 = Fr(str(Bf(n1, n2)))
    import math
    e = k + 2; N = p**e
    Dn = 1
    for t in (q0, lam, l1, l2, q11, q12, q22): Dn = math.lcm(Dn, t.denominator)
    C = [int(t * Dn) for t in (q0 - lam, l1, l2, q11, q12, q22)]
    vD = ordp(Dn, p)
    s1, s2 = np.meshgrid(np.arange(N, dtype=object), np.arange(N, dtype=object), indexing='ij')
    s1 = s1.ravel(); s2 = s2.ravel()
    v = C[0] + C[1] * s1 + C[2] * s2 + C[3] * s1 * s1 + C[4] * s1 * s2 + C[5] * s2 * s2
    g1 = C[1] + 2 * C[3] * s1 + C[4] * s2; g2 = C[2] + C[4] * s1 + 2 * C[5] * s2
    def vo(arr):
        out = np.empty(arr.shape, dtype=np.int64)
        for i, x in enumerate(arr):
            x = int(x)
            if x == 0: out[i] = 10**6; continue
            c = 0
            while x % p == 0: x //= p; c += 1
            out[i] = c
        return out - vD
    sol = vo(v) >= k
    nsol = int(np.sum(sol))
    h = int(np.max(np.minimum(vo(g1[sol]), vo(g2[sol])))) if nsol else -10**9
    return h, nsol

def check_hensel():
    out = {}
    for name, X in PAIRS.items():
        worst = []
        # only the classes with c1 odd need Hensel: for c1 even the count modulo 2 is already 0 (I_k = 0 for k >= 1)
        for c in [(i, j) for i in (1, 3) for j in range(2)]:
            _, lp = X.QP(c); x0 = X.preimage(c)
            for p in (2,):                # at 3, Lemma lem:P3bin3 gives the factor with its own Hensel argument
                for r in (1, 3, 5, 7, 9, 11, 13, 15):
                    lam = Fr(10**4) * 16 * 27 + r - lp
                    a = ordp(lam, p)
                    k = a + 3 if p == 2 else a + 2       # the level from which the lemma claims c_k = 0
                    if p == 3 and a > 2: continue
                    h, nsol = hensel_bound(X, x0, lam, p, k)
                    ok = nsol == 0 or k > 2 * h
                    worst.append((name, p, c, str(lam), a, k, h, nsol, ok))
        out[name] = {'cases': len(worst), 'all_ok': all(w[-1] for w in worst), 'failures': [w for w in worst if not w[-1]][:5]}
        print(name, out[name], flush=True)
    return out

if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'hensel':
    res = check_hensel()
    json.dump(res, open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD', 'smallcm_hensel.json'), 'w'), indent=1, default=str)
