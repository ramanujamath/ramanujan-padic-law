import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from fractions import Fraction as Fr
from class_tails import data
from inner_modp import nullspace_modp

def rec_test(seq, p, order, deg):
    # sum_{o=0}^{order} P_o(m) seq[m+o] == 0, P_o deg <= deg
    n = len(seq)
    rows = []
    for m in range(n - order):
        rows.append([seq[m+o]*pow(m, i, p) % p for o in range(order+1) for i in range(deg+1)])
    unknowns = (order+1)*(deg+1)
    if len(rows) <= unknowns + 3: return None
    return nullspace_modp(rows, p)

for (z, A, B) in [(Fr(-1, 54), 2, 7)]:
    p = 151
    I, T, Ds, Ds2, Du = data(p, z, A, B)
    for r in range(3):
        seq = [T[j] % p for j in range(r, p, 3)]
        out = []
        for order in (1, 2):
            for deg in range(1, 7):
                ns = rec_test(seq, p, order, deg)
                if ns: out.append((order, deg, ns)); break
        print('class', r, 'len', len(seq), 'recurrences found:', out)
    seqI = [I[j] % p for j in range(p)]
    for order in (1, 2, 3):
        for deg in range(1, 8):
            ns = rec_test(seqI, p, order, deg)
            if ns: print('I_j: order', order, 'deg', deg, 'nullity', ns); break
