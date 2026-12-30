# Integer relation finder over many primes: find small c with c0*y(p)+sum c_i b_i(p) == 0 mod p for all p.
import cypari2
from math import prod
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
def fit(rows, primes, names, train=None, scale=None):
    """rows[p] = [y, b1, ..., bm] (ints mod p). Returns (coeffs, ok_on_all) using CRT + LLL on train primes."""
    train = train or primes[:len(primes)*2//3]
    M = prod(train); m = len(names)
    V = []
    for i in range(m):
        V.append(int(pari.chinese([pari.Mod(rows[p][i], p) for p in train]).lift()))
    W = scale or M.bit_length()//2 and 2**(M.bit_length()//(m+1)+20)
    W = 10**8 * 1
    # lattice rows: e_i | W*V_i  ; plus 0 | W*M
    L = []
    for i in range(m):
        L.append([1 if r == i else 0 for r in range(m)]+[W*V[i]])
    L.append([0]*m+[W*M])
    mat = pari.matrix(m+1, m+1, [x for row in L for x in row]).mattranspose()
    R = pari.qflll(mat); B = mat*R
    best = None
    for c in range(m+1):
        col = [int(B[r, c]) for r in range(m+1)]
        if col[m] != 0: continue
        v = col[:m]
        if v[0] == 0: continue
        ok = all(sum(v[i]*rows[p][i] for i in range(m)) % p == 0 for p in primes)
        if best is None or (ok and not best[1]) or (ok == best[1] and max(map(abs, v)) < max(map(abs, best[0]))):
            best = (v, ok)
    return best
def show(best, names):
    if best is None: return 'no relation'
    v, ok = best
    return ('OK ' if ok else 'FAIL ')+' '.join(f'{c:+d}*{n}' for c, n in zip(v, names) if c)
