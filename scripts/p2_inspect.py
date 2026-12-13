import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
for i in map(int, sys.argv[1:]):
    rows = p2_rows(i)
    fam, z, A, B, D = SERIES[i]
    zeros = [p for p, r in rows if r % p == 0]
    print(i, fam, z, D, 'num zero r_p:', len(zeros), 'of', len(rows), zeros[:25])
    # correlation of zeros with characters
    for d in [-3,-4,-7,-8,-11,-15,-19,-20,-24,5,8,12,13,-23,-31,-39,-40,-47,-51,-52,-56,-84,-120,-132,-168]:
        ks = [sp.kronecker_symbol(d, p) for p in zeros]
        if zeros and all(k == -1 for k in ks): print('   zeros all inert in', d)
