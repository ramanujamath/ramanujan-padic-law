"""S-unit dilog basis: pick t with t,1-t S-units whose symbols t^(1-t) span Lambda^2(<-1,S>)."""
from fractions import Fraction as Fr
from itertools import product
import sympy

def fac(n, S):
    v = [0]*(len(S)+1)
    if n < 0: v[0] = 1; n = -n
    for i, l in enumerate(S):
        while n % l == 0: n //= l; v[i+1] += 1
    return v if n == 1 else None

def vec(t, S):
    a = fac(t.numerator, S); b = fac(t.denominator, S)
    if a is None or b is None: return None
    return [x - y for x, y in zip(a, b)]

def sunits(S, B=10**4):
    nums = set()
    for es in product(*[range(0, 15) for _ in S]):
        n = 1
        for l, e in zip(S, es): n *= l**e
        if n <= B: nums.add(n)
    nums = sorted(nums); out = []
    for a in nums:
        for b in nums:
            if sympy.gcd(a, b) != 1: continue
            for s in (1, -1):
                t = Fr(s*a, b)
                if t in (0, 1): continue
                if vec(1 - t, S) is not None: out.append(t)
    return out

def wedge(u, v):
    n = len(u); return [u[i]*v[j]-u[j]*v[i] for i in range(n) for j in range(i+1, n)]

def basis(S, B=10**4):
    ts = sunits(S, B)
    ts.sort(key=lambda t: max(abs(t.numerator), t.denominator))
    chosen = []; M = sympy.Matrix(0, 0, [])
    rows = []
    for t in ts:
        w = wedge(vec(t, S), vec(1-t, S))
        if not any(w): continue
        cand = rows + [w]
        if sympy.Matrix(cand).rank() > len(rows):
            rows = cand; chosen.append(t)
    return chosen, len(wedge([0]*(len(S)+1), [0]*(len(S)+1)))

if __name__ == '__main__':
    import sys
    S = [int(x) for x in sys.argv[1].split(',')]
    ch, d = basis(S, 2000)
    print(d, len(ch), ch)
