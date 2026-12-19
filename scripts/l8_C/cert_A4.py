"""Exact certificate for the formula for A4 = sum_{r<=h} (-1)^r H_{2r}/r^2 (rem:p3L8 (11)).
For p = 1 and p = 3 mod 4 separately: A4 - (29/24 B - chi E q + q^3/6 - 8 Lambda) is written as a Q(i)-linear
combination of proved relations (stuffle, reversal, Singer-Zhao linear shuffle, Fermat quotient, half-range,
orbit relations, Mattarei-Tauraso (9)); the combination is found modulo a large prime and verified exactly.
Run from this directory:  python3 cert_A4.py [outfile]"""
import sys; sys.path.insert(0,'.')
from exact import *
out=sys.argv[1] if len(sys.argv)>1 else None
lines=[]
def fmt(g): return f"({g[0]})+({g[1]})i"
for pm in (1,3):
    R=relations(pm)
    names=[f"wt3 #{k}" for k in range(len(R[3]))]
    hr=halfrange_exact(); ob=orbit_exact(pm); la=landen_exact(pm)
    rels=R[3]+hr+ob+la
    names+= [f"half-range #{k}" for k in range(len(hr))]+[f"orbit #{k}" for k in range(len(ob))]+[f"MT(9) #{k}" for k in range(len(la))]
    tgt=A4_target()
    lam,P,I=find_certificate(rels,tgt)
    lam_ex={k:gauss_rr(c,P,I) for k,c in lam.items()}
    ok=all(v is not None for v in lam_ex.values()) and verify(rels,tgt,lam_ex)
    print(f'p = {pm} mod 4: {len(lam_ex)} relations, exact verification over Q(i): {ok}')
    lines.append(f'# p = {pm} mod 4: target = sum of lambda * relation, verified exactly: {ok}')
    for k in sorted(lam_ex):
        rel=' + '.join(f"{fmt(v)}*{kk}" for kk,v in rels[k].items())
        lines.append(f'{names[k]}\tlambda={fmt(lam_ex[k])}\trelation: {rel} = 0')
if out: open(out,'w').write('\n'.join(lines)+'\n')
