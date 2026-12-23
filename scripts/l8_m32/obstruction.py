#!/usr/bin/env python3
"""lem:L8Weven and rem:L8beyobs (sec/families.tex), round 4.
(1) W_8 fixes the disc -32 points a and b of X_0(8): W_8 a = a exactly; gamma = (-3 -1; -8 -3) in Gamma_0(8) maps
    W_8 b = -1/3 + sqrt(-2)/12 (form [24,16,3]) to b (form [24,-16,3]); h_8-values as a check (eta with the q^(1/24) factor).
(2) 8.4.a.a = eta(2t)^4 eta(4t)^4: Atkin-Lehner sign, and L(f x chi_D, 2), L'(f x chi_D, 2) for small fundamental D.
    Conductor and root number are found by testing the functional equation (lfuncheckfeq < -15) over candidate levels."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from exact_equiv import act, search
from cypari2 import Pari
pari = Pari(); pari.allocatemem(2*10**9)
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
say('(1) W_8 b: form', act((0, -1, 8, 0), (24, -16, 3)), '(= 3*[24,16,3]); gamma in Gamma_0(8) with gamma(W_8 b) = b:', search((24, 16, 3), (24, -16, 3), N=8, R=60))
pari('default(realprecision, 40)')
pari('h8(t) = eta(4*t,1)^12/(eta(2*t,1)^4*eta(8*t,1)^8)')
for k, v in {'a': 'I*sqrt(2)/4', 'W8 a': '-1/(8*(I*sqrt(2)/4))', 'b': '1/3+I*sqrt(2)/12', 'W8 b': '-1/(8*(1/3+I*sqrt(2)/12))'}.items():
    say('    h_8(%s) =' % k, pari('real(h8(%s))' % v))
pari('mf = mfinit([8,4],0); f = mfeigenbasis(mf)[1]; A = mfcoefs(f, 8000)')
say('(2) 8.4.a.a: a_1..a_12 =', pari('mfcoefs(f,12)'), '  W_8 eigenvalue:', pari('mfatkineigenvalues(mf, 8)'))
levels = [8, 16, 32, 64, 72, 128, 144, 200, 256, 288, 400, 512, 576, 968, 1152, 1352, 2304, 2312]
for D in (1, -3, -4, 8, -8, 12, -24, 24, 5, -20):
    ok = None
    for N in levels:
        for eps in (1, -1):
            L = pari('lfuncreate([n->vector(n,k,A[k+1]*kronecker(%d,k)), 0, [0,1], 4, %d, %d])' % (D, N, eps))
            try:
                c = pari.lfuncheckfeq(L)
            except Exception:
                continue
            if c < -15:
                ok = (N, eps, L, c); break
        if ok: break
    if not ok:
        say('    D = %3d: no fit' % D); continue
    N, eps, L, c = ok
    say('    D = %3d: conductor %4d, root number %+d, L(2) = %s, L\'(2) = %s' % (D, N, eps, pari.lfun(L, 2), pari.lfun(L, 2, 1)))
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_obstruction.txt'), 'w').write('\n'.join(out) + '\n')
