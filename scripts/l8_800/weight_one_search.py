#!/usr/bin/env python3
"""Search of weight-one newforms of level N < 400 with quadratic nebentypus (PARI mf), recording for each eigenform the
discriminants d for which a_q = 0 at all primes q < 200, q not dividing N, inert in Q(sqrt d) (rem:L8m800route).
The first form with d = -8, -3 and 24 (CM by Q(sqrt-2), Q(sqrt-3), RM by Q(sqrt6)) is at level 192, character chi_{-24}.
Usage: python3 weight_one_search.py -> data/anomalous/families/motz/l8_800_weight_one.txt"""
import cypari2, os
p = cypari2.Pari(); p.allocatemem(2 * 10 ** 9)
out = []
for N in range(1, 400):
    for D in [-3, -4, -7, -8, -11, -15, -19, -20, -24, -35, -40, -56, -84, -120, -132, -168, -264, -312]:
        if N % abs(int(p(f'quaddisc({D})'))) != 0: continue
        try:
            mf = p(f'mfinit([{N},1,{D}],0)')
            if p(f'mfdim({mf})') == 0: continue
        except Exception:
            continue
        B = p(f'mfeigenbasis({mf})')
        for i in range(len(B)):
            c = p(f'mfcoefs({B}[{i + 1}],200)')
            tags = [d for d in [-8, -3, -4, -24, 8, 12, 24]
                    if all(c[int(q)] == 0 for q in p('primes([5,200])') if int(p(f'kronecker({d},{q})')) == -1 and N % int(q) != 0)]
            out.append(f'{N} {D} {i} {tags}')
mf = p('mfinit([192,1,-24],0)'); B = p(f'mfeigenbasis({mf})'); c = p(f'mfcoefs({B}[1],120)')
out.append('S_1^new(192, chi_-24): dim ' + str(p(f'mfdim({mf})')) + '; nonzero a_n, n <= 120: ' + str([(n, str(c[n])) for n in range(1, 121) if c[n] != 0]))
txt = '\n'.join(out); print(txt)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_800_weight_one.txt'), 'w').write(txt + '\n')
