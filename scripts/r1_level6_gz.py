"""Route R1 (task in notes/COORDINATION.md): level-6 Gross-Zagier numbers for family (10,3,9), z = 1/54.

Weight 2.  On X_0(6) let t = eta1^4 eta6^8/(eta2^8 eta3^4) (Zagier's Hauptmodul), x = t(1-10t+9t^2)/(1-9t^2)^2.
tau_z = i/sqrt3 (disc -12).  Hecke translates: (tau_z + k)/p (k = 0..p-1) and p*tau_z; the one with p | 3k^2+1 has
conductor 1, all others conductor p (disc -12p^2).  We compute, over the conductor-p translates zeta,
   prod x(zeta), a rational number (the separate products of t, 1-t, 1-9t, 1 -+ 3t are NOT rational: the
conductor-p translates are Galois-stable only up to Atkin-Lehner, and x is the AL-invariant function), from the q-series of t
(t is holomorphic on H, so no reduction is needed; |q| < 1 at every translate).
Usage: python3 r1_level6_gz.py p1 p2 ...      (writes data/r1/weight2_p.json)"""
import json, os, sys
import cypari2
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9)

def weight2(p, prec=None):
    prec = prec or 120 + 12 * p
    pari.set_real_precision(prec)
    im = float(pari(f'1/sqrt(3)/{p}'))
    NT = int(prec * 2.31 / (2 * 3.14159 * im)) + 50
    pari(f'NT={NT}')
    pari('Etaq(d,L)=subst(eta(q+O(q^(ceil(L/d)+1))),q,q^d)+O(q^L)')
    pari('tser=q*Etaq(1,NT)^4*Etaq(6,NT)^8/(Etaq(2,NT)^8*Etaq(3,NT)^4); tpol=truncate(tser)')
    pari('tz=I/sqrt(3); tval(w)=subst(tpol,q,exp(2*Pi*I*w))')
    pts = [f'{p}*tz'] + [f'(tz+{k})/{p}' for k in range(p) if (3*k*k + 1) % p]
    pari(f'Z=[{",".join(pts)}]; T=vector(#Z,i,tval(Z[i]))')
    out = {'p': p, 'n_translates': len(pts)}
    px = pari('prod(i=1,#T, T[i]*(1-T[i])*(1-9*T[i])/(1-9*T[i]^2)^2)')
    r = pari(f'bestappr(real({px}))')
    out['prod_x_relerr'] = float(pari(f'abs({px}-{r})/abs({r})'))
    out['prod_x'] = {int(a): int(b) for a, b in zip(*pari(f'factor({r})'))}
    return out

if __name__ == '__main__':
    for p in map(int, sys.argv[1:]):
        o = weight2(p); print(json.dumps(o), flush=True)
        json.dump(o, open(os.path.join(ROOT, 'data', 'r1', f'weight2_{p}.json'), 'w'), indent=1)
