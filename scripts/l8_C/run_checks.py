"""Numerical checks (mod p, in F_p[i]) of every relation family used in rem:p3L8 (11)-(12), and the dimension count.
Run from this directory:  python3 run_checks.py"""
import sys; sys.path.insert(0,'.')
from two import *
from orbitcheck import relcheck
from final2 import mt10_rels
from fcmzv import lin_shuffle_rels, all_zeta, reversal_rel, relval
PR={1:[13,17,29,37],3:[11,19,23,31]}
for pm in (1,3):
    bad=0; n=0
    for p in PR[pm]:
        for w in (2,3):
            for r in lin_shuffle_rels(w):
                n+=1; bad+= relval(r,p)!=(0,0)
            for z in all_zeta(w):
                n+=1; bad+= relval(reversal_rel(z,p%4),p)!=(0,0)
    print(f'p={pm} mod 4: linear shuffle + reversal: {n} checks, {bad} failures')
    fams={'orbit':orbit_rels(pm),'MT(9)':landen_rels(pm),'G-U':[toPrel(d) for d in gu_rels(pm)],
          'MT(10),d=3':mt10_rels(pm),'Phi(x,y) integrated':[toPrel(d) for d in R_rels(pm)],'MT(8) integrated':[toPrel(d) for d in M8_rels(pm)]}
    for name,rels in fams.items():
        bad=sum(relcheck(r,p)!=(0,0) for p in PR[pm][:2] for r in rels)
        print(f'p={pm} mod 4: {name}: {len(rels)} relations x 2 primes, {bad} failures')
from final4 import build_full
for pm in (1,3):
    S,allidx=build_full(pm)
    inv={v:k for k,v in allidx.items()}
    free=[inv[j] for j in range(len(allidx)) if j not in S.rows]
    t=target({k:allidx[k] for k in allidx if not (isinstance(k,tuple) and isinstance(k[0],str))})
    print(f'p={pm} mod 4: all families: {len(allidx)} symbols, quotient dimension {len(free)} (all free symbols are level-4 values); (C) implied: {not S.reduce(t)}')
