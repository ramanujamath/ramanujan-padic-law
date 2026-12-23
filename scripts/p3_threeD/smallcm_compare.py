"""Lattice sums S_+(n), S_-(n) of smallcm.py for z = 1/54 against the archimedean values A(n) (arch_1_54.jsonl), and
against the closed form of closed54.py (odd parts).  Prints, per n, both sums (with their parts with Diff above 2, the
coefficient of log 2) and A(n) - (-(S_+ - S_-^odd)).  Output: data/anomalous/p3_threeD/smallcm_lattice_sums.txt.
Usage: python3 smallcm_compare.py n1 n2 ..."""
import runpy, json, sys, os
from fractions import Fraction as Fr
from mpmath import mp, mpf, log
mp.dps = 50
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD')
M = runpy.run_path(os.path.join(HERE, 'smallcm.py'), run_name='lib')
C = runpy.run_path(os.path.join(HERE, 'closed54.py'), run_name='lib')
S1 = [[0, 2], [-6, 0]]; S2 = [[-3, 2], [-6, 3]]
A = M['SmallCM'](S1, S2, -6); B = M['SmallCM'](S1, M['W2conj'](S2).tolist(), -6)
arch = {}
for l in open(os.path.join(D, 'arch_1_54.jsonl')):
    if l.startswith('{'): d = json.loads(l); arch[d['n']] = mpf(d['A'])
L = lambda d: sum(mpf(v.numerator) / v.denominator * log(l) for l, v in d.items())
an = C['an_644'](200)
for n in [int(a) for a in sys.argv[1:]]:
    a = A.S(Fr(n)); b = B.S(Fr(n))
    bo = {l: v for l, v in b.items() if l != 2}
    pred = -(L(a) - L(bo))
    ca, cb = C['S'](n)
    same = ({k: v for k, v in ca.items() if v} == {l: v for l, v in a.items() if l != 2}) and ({k: v for k, v in cb.items() if v} == bo)
    r = sum(C['chi3'](d) for d in range(1, n + 1) if n % d == 0)
    print(json.dumps({'n': n, 'S_plus': {str(k): str(v) for k, v in a.items()}, 'S_minus': {str(k): str(v) for k, v in b.items()},
                      'a_n': an[n], 'n_r_n': n * r, 'A_minus_pred': mp.nstr(arch[n] - pred, 5) if n in arch else None,
                      'closed_form_equal': same}), flush=True)
