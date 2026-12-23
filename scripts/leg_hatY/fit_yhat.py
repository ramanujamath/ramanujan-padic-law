"""Fit the hat Y law (obs:legYhat format) by CRT + LLL: hat Y == Q_z + kappa chi L (mod p).
Usage: python3 fit_yhat.py SERIES_INDEX S(comma) NPRIMES [PMIN]"""
import sys
from fractions import Fraction as Fr
from lattice import relations
from sunit import basis
from yhat_explicit import explicit
from yhat_modp import SER, md
def q(l, p): return (pow(l, p-1, p*p)-1)//p % p
def Li2(t, p):
    tt = md(t, p); s = 0; tk = 1
    for k in range(1, p):
        tk = tk*tt % p; s += tk*pow(k*k, -1, p)
    return s % p
def Lval(p, Du):
    if Du == -3:
        chi = 1 if p % 3 == 1 else -1
        return md(sum(Fr(1, i*i) for i in range(1, p//3+1))*2*chi/9, p), chi
    chi = 1 if p % 4 == 1 else -1
    return md(sum(Fr(1, i*i) for i in range(1, p//4+1))*chi/8, p), chi
if __name__ == '__main__':
    idx = int(sys.argv[1]); S = [int(x) for x in sys.argv[2].split(',')]; npr = int(sys.argv[3])
    pmin = int(sys.argv[4]) if len(sys.argv) > 4 else 30
    ser = SER[idx]; Du = -4 if ser[0] == 'Leg32' else -3
    pts, _ = basis(S, 3000); pts = [t for t in pts if t != -1]
    z = ser[4]
    bad = [z.numerator, z.denominator, (1-4*ser[2]*z).numerator, ser[5], ser[6]]
    ps = []; p = pmin
    while len(ps) < npr:
        p += 1
        if any(p % d == 0 for d in range(2, int(p**.5)+1)): continue
        if any(x % p == 0 for x in bad + [t.numerator for t in pts] + [t.denominator for t in pts] + [(1-t).numerator for t in pts]): continue
        ps.append(p)
    labels = ['Yhat', 'chiL'] + [f'q{l}q{m}' for i, l in enumerate(S) for m in S[i:]] + [f'Li2({t})' for t in pts] + [f'q{l}' for l in S] + ['1']
    cols = [[] for _ in labels]
    for p in ps:
        T1, Y = explicit(ser, p); L, chi = Lval(p, Du); qs = [q(l, p) for l in S]
        row = [Y, chi*L % p] + [qs[i]*qs[j] % p for i in range(len(S)) for j in range(i, len(S))] + [Li2(t, p) for t in pts] + qs + [1]
        for c, x in zip(cols, row): c.append(x)
    print(len(labels), 'basis,', len(ps), 'primes, up to', ps[-1])
    for v in relations(cols, ps, nshow=100):
        if v[0]: print('YHAT-REL', {labels[i]: v[i] for i in range(len(v)) if v[i]})
