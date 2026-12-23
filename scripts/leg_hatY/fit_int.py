import sys
from fractions import Fraction as Fr
from lattice import relations
from fit_yhat import q, Li2, Lval
from yhat_explicit import explicit
from yhat_modp import SER
idx = int(sys.argv[1]); S = [int(x) for x in sys.argv[2].split(',')]; npr = int(sys.argv[3])
pts = [Fr(x) for x in sys.argv[4].split(',')]
ser = SER[idx]; Du = -4 if ser[0] == 'Leg32' else -3
z = ser[4]; bad = [z.numerator, z.denominator, (1-4*ser[2]*z).numerator, ser[5], ser[6]]
ps = []; p = 30
while len(ps) < npr:
    p += 1
    if any(p % d == 0 for d in range(2, int(p**.5)+1)): continue
    if any(x % p == 0 for x in bad + [t.numerator*t.denominator*(1-t).numerator for t in pts]): continue
    ps.append(p)
labels = ['Yhat', 'chiL'] + [f'q{l}q{m}' for i, l in enumerate(S) for m in S[i:]] + [f'Li2({t})' for t in pts]
cols = [[] for _ in labels]
for p in ps:
    T1, Y = explicit(ser, p); L, chi = Lval(p, Du); qs = [q(l, p) for l in S]
    row = [Y, chi*L % p] + [qs[i]*qs[j] % p for i in range(len(S)) for j in range(i, len(S))] + [Li2(t, p) for t in pts]
    for c, x in zip(cols, row): c.append(x)
print(len(labels), 'basis,', len(ps), 'primes, up to', ps[-1])
for v in relations(cols, ps, nshow=100):
    if v[0]: print('YHAT-REL', {labels[i]: v[i] for i in range(len(v)) if v[i]})
