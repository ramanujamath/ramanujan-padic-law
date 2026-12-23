import sys
from fractions import Fraction as Fr
from lattice import relations
from pieces import pieces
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
idx = int(sys.argv[1]); key = sys.argv[2]; npr = int(sys.argv[3])
S = [int(x) for x in sys.argv[4].split(',')]; dl = [Fr(x) for x in sys.argv[5].split(',')]
tw = sys.argv[6].split(',') if len(sys.argv) > 6 else []
ser = SER[idx]; Du = -4 if ser[0] == 'Leg32' else -3
ps = []; p = 29
while len(ps) < npr:
    p += 1
    if any(p % d == 0 for d in range(2, int(p**.5)+1)): continue
    z = ser[4]
    if any(x % p == 0 for x in [z.numerator, z.denominator, (1-4*ser[2]*z).numerator, ser[5], ser[6]]+[t.numerator for t in dl]+[t.denominator for t in dl]+[(1-t).numerator for t in dl]): continue
    ps.append(p)
labels = []; cols = []
first = True
for p in ps:
    pc = pieces(ser, p)
    L, chi = Lval(p, Du)
    qs = {l: q(l, p) for l in S}
    base = [('piece', sum(pc[k] for k in key.split('+')) % p)]
    base += [(f'q{l}q{m}', qs[l]*qs[m] % p) for i, l in enumerate(S) for m in S[i:]]
    base += [(f'Li2({t})', Li2(t, p)) for t in dl]
    base += [('chiL', chi*L % p)] + [(f'q{l}', qs[l]) for l in S] + [('1', 1)]
    tws = {'chi': chi, 'l2': pow(2, (p-1)//2, p), 'l3': pow(3, (p-1)//2, p), 'l5': pow(5, (p-1)//2, p)}
    ext = []
    for tn in tw:
        e = tws[tn] if tws[tn] < 2 else -1
        ext += [(f'{tn}*{nm}', e*v % p) for nm, v in base[1:] if nm != 'chiL']
        ext += [(f'{tn}*L', e*L % p)]
    base += ext
    if first: labels = [b[0] for b in base]; cols = [[] for _ in base]; first = False
    for c, b in zip(cols, base): c.append(b[1])
print(len(labels), 'basis', len(ps), 'primes')
for v in relations(cols, ps, nshow=30):
    if v[0]: print('REL', {labels[i]: v[i] for i in range(len(v)) if v[i]})
