"""Second pass for series not fitted by fit_p2.py: allow a twist  r_p == psi(p) * (sum a_l q_p(l) + sum b_k beta_k(p) + c)
with psi a quadratic character of small conductor."""
import sys, os, json, math
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
TW = [1, -3, -4, 5, -7, 8, -8, 12, -15, -20, -24, 24, 13, -11, 21, -19, 28, 40, -40, 17, 29, -23, 33, 41, -43, 44, 56, 57, 60, -51, -52]
PL = [2, 3, 5, 7, 11, 13]
KS2 = [2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19, 21, 22, 23, 26, 29, 30, 31, 33, 35, 37, 39, 41, 43, 46, 47, 51, 53, 55, 57, 58, 59, 61, 62, 65, 69, 77, 85, 89, 93, 105, 115, 123, 141, 177, 235, 267]
def fit_tw(i, NFIT=150):
    rows = p2_rows(i)
    if rows is None: return None
    rows = [(p, r) for p, r in rows if p > 89]
    best = None
    for d in TW:
        fit = rows[:NFIT]
        tw = [sp.kronecker_symbol(d, p) for p, _ in fit]
        rr = [(p, r * t % p) for (p, r), t in zip(fit, tw)]
        if any(t == 0 for t in tw): continue
        names = ['one'] + [f'q{l}' for l in PL] + [f'b{k}' for k in KS2]
        feats = [[1] * len(fit)] + [[fq(l, p) for p, _ in fit] for l in PL] + [[beta(k, p) for p, _ in fit] for k in KS2]
        sol = lll_fit(rr, feats)
        if not sol: continue
        b = min(sol, key=lambda v: max(abs(x) for x in v)); h = max(abs(x) for x in b)
        if best is None or h < best[0]: best = (h, d, dict((n, str(Fr(c, b[-1]))) for n, c in zip(names, b[:-1]) if c))
    return best
if __name__ == '__main__':
    idx = [int(a) for a in sys.argv[1:]]
    for i in idx:
        print(i, SERIES[i][0], SERIES[i][1], fit_tw(i), flush=True)
