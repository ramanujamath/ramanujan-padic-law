"""Integer relations sum c_i b_i(p) == 0 mod p for all p in a set, via CRT + LLL (python-flint)."""
import flint
from math import prod

def crt(vals, ps):
    M = prod(ps); r = 0
    for v, p in zip(vals, ps):
        m = M // p; r += v * m * pow(m, -1, p)
    return r % M, M

def relations(cols, ps, weight=None, nshow=6):
    """cols: list of lists (values mod p for each p in ps). Returns short vectors of relation lattice."""
    n = len(cols)
    big = [crt([c[i] for c in [col]], [ps[i]])[0] if False else None for i in range(0)]
    vals = [crt(col, ps)[0] for col in cols]
    M = prod(ps)
    K = M  # scale
    rows = []
    for i in range(n):
        r = [0]*(n+1); r[i] = 1 if weight is None else weight[i]; r[n] = vals[i]*1
        rows.append(r)
    rows.append([0]*n + [M])
    mat = flint.fmpz_mat(rows)
    red = mat.lll()
    out = []
    for i in range(red.nrows()):
        v = [int(red[i, j]) for j in range(n+1)]
        if v[n] == 0 and any(v[:n]):
            out.append(v[:n])
    out.sort(key=lambda v: sum(x*x for x in v))
    return out[:nshow]
