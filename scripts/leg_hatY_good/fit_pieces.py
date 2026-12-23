"""Lattice fits of the good-side pieces of hat Y at 1/576 (obs:leggoodpieces). Reads
data/anomalous/outside/leg_hatY_good_576_pieces.json (pieces for 13<=p<260, made by cache.py).
Usage: python3 fit_pieces.py KEYS DILOGS tw|no   e.g.  python3 fit_pieces.py P3,P4 -2,4,3,-3 tw"""
import sys, os, json
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, '..', 'leg_hatY'))
from fractions import Fraction as Fr
from lattice import relations
from yhat_modp import md
C = {int(k): v for k, v in json.load(open(os.path.join(H, '..', '..', 'data', 'anomalous', 'outside', 'leg_hatY_good_576_pieces.json'))).items()}
def q(l, p): return (pow(l, p-1, p*p)-1)//p % p
def Li2(t, p):
    tt = md(t, p); s = 0; tk = 1
    for k in range(1, p): tk = tk*tt % p; s += tk*pow(k*k, -1, p)
    return s % p
def Lv(p):
    chi = 1 if p % 4 == 1 else -1
    return md(sum(Fr(1, i*i) for i in range(1, p//4+1))*chi/8, p), chi
keys = sys.argv[1].split(','); dl = [Fr(x) for x in sys.argv[2].split(',')]; tw = sys.argv[3] == 'tw'
ps = [p for p in sorted(C) if p > 17]; cols = None
for p in ps:
    L, chi = Lv(p); q2, q3 = q(2, p), q(3, p); l2 = 1 if pow(2, (p-1)//2, p) == 1 else -1
    val = sum((C[p][k] if k[0] != '-' else -C[p][k[1:]]) for k in keys) % p
    base = [('piece', val), ('q2q2', q2*q2), ('q2q3', q2*q3), ('q3q3', q3*q3)]+[(f'Li2({t})', Li2(t, p)) for t in dl]+[('chiL', chi*L), ('L', L), ('q2', q2), ('q3', q3), ('1', 1)]
    if tw: base += [('l2*'+n, l2*v) for n, v in base[1:]]
    base = [(n, v % p) for n, v in base]
    if cols is None: labels = [b[0] for b in base]; cols = [[] for _ in base]
    for c, b in zip(cols, base): c.append(b[1])
print(len(labels), 'basis', len(ps), 'primes', keys)
rels = [v for v in relations(cols, ps, nshow=4) if v[0]]
for v in rels: print('REL', {labels[i]: v[i] for i in range(len(v)) if v[i]})
if not rels: print('no relation')
