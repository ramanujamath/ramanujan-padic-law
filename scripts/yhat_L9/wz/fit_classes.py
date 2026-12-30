import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from classes import *
z, A, B = Fr(-1, 54), 2, 7
ps = primes(17, 400)
data = {p: class_pieces(z, A, B, p, p**3) for p in ps}
def basis1(p):
    L, chi = Lm3(p); q2 = fq(2, p, p); q3 = fq(3, p, p)
    return {'q2': q2, 'chi q2': chi*q2 % p, 'q3': q3, 'chi q3': chi*q3 % p, 'L': L, 'chiL': chi*L % p, '1': 1, 'chi': chi % p}
for sel_name, sel in [('all', lambda p: True), ('p=1(3)', lambda p: p % 3 == 1), ('p=2(3)', lambda p: p % 3 == 2)]:
    P = [p for p in ps if sel(p)]
    fitP, chkP = P[:22], P
    for lab, rof in [('r=0', lambda p: 0), ('r=p', lambda p: p % 3), ('r=-p', lambda p: (-p) % 3)]:
        tgt = {p: data[p][rof(p)] % p for p in P}
        bs = {p: basis1(p) for p in P}
        names = list(bs[P[0]].keys())
        law = find_law(tgt, [{p: bs[p][n] for p in P} for n in names], names, fitP)
        ok = None
        if law:
            ok = sum(1 for p in chkP if (sum(md_(v, p)*bs[p][n] for n, v in law.items()) - tgt[p]) % p == 0)
        print(sel_name, lab, law, ok, '/', len(chkP), flush=True)
