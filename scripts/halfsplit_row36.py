"""Row 36 (Chudnovsky's series) of Table tab:series: longer search for the p^3 digit of the upper half S_hi.

S_p = sum_{k<p} (545140134 k + 13591409) a_k z^k, a_k = (1/2)_k(1/6)_k(5/6)_k/k!^3, z = -1728/640320^3, chi = chi_-40020.
The p^2 digit is known (obs:halfsplitL1, fitted): S_hi/p^2 == chi(p) P2, P2 = 19 q2 - 21/2 q3 - 13/2 q5 + 11/2 q23 - 5/2 q29.
Residual y3 = (S_hi - chi p^2 P2~)/p^3 mod p, P2~ with q_p(l) mod p^2.  Fitted against:
  step 1 (BASIS=small): chi*[1, q_l q_m (l, m in S' = {2,3,5,23,29}), Li_2,p(x) (x, 1-x S'-units)] + L(3-p,chi)
          + chi_d(p) L(3-p, chi_Dt) for every negative fundamental Dt supported on S = primes of 6 z (1-z) D_chi
            (S = {2,3,5,7,11,19,23,29,127,163}) with |Dt| <= LMAX (default 1000), and Dt = -163, d = fdisc(D_chi Dt);
  step 2 (BASIS=full): the same on S (q_l q_m for l, m in S, Li_2,p on S-units of height <= SBOUND).
Feature reduction: greedy -- a feature is kept only if no integer relation with the kept ones (coefficients < 10^8)
holds at all primes (lattice reduction on the first 2n+40 primes, checked on all).  Fit on 3n+30 primes, validated on all.
Runs behind the text: BASIS=small 3500; BASIS=full LMAX=200 4500.
Usage: [BASIS=small|full] [LMAX=1000] [SBOUND=64] python3 scripts/halfsplit_row36.py [PMAX]
output: data/anomalous/outside/halfsplit_row36_<basis>.txt"""
import sys, os, time, math, pickle
from fractions import Fraction as Fr
from sympy import primerange, kronecker_symbol as kr
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import halfsplit_levelone as L1
hs = L1.hs
from fit_p3dilog import li2, sunits
ROOT = hs.ROOT
ROW = 36
P2 = {2: Fr(19), 3: Fr(-21, 2), 5: Fr(-13, 2), 23: Fr(11, 2), 29: Fr(-5, 2)}
SFULL = [2, 3, 5, 7, 11, 19, 23, 29, 127, 163]
SSMALL = [2, 3, 5, 23, 29]

def data(PMAX):
    cache = os.path.join('/tmp', f'row36_y_{PMAX}.pkl')
    if os.path.exists(cache): return pickle.load(open(cache, 'rb'))
    PS, _ = L1.setup(ROW, PMAX); D = hs.ROWS[ROW][4]
    out = []
    for p in PS:
        X = hs.pieces(ROW, p)['hi']; P = p ** 4; ch = int(kr(D, p))
        assert X % p ** 2 == 0
        assert (X // p ** 2 - ch * sum(hs.md(c, p) * hs.qq(l, p, 1) for l, c in P2.items())) % p == 0
        lift = sum(hs.md(c, P) * hs.qq(l, p, 2) for l, c in P2.items()) % P
        w = (X - ch * lift * p * p) % P; assert w % p ** 3 == 0
        out.append((p, ch, w // p ** 3 % p))
    pickle.dump(out, open(cache, 'wb')); return out

def negdiscs(S, LMAX):
    out = set()
    for r in range(1, 4):
        import itertools
        for c in itertools.combinations(S, r):
            m = -math.prod(c); d = hs.fdisc(m)
            if d < 0 and abs(d) <= LMAX and set(sp.primefactors(abs(d))) == set(c): out.add(d)
    return sorted(out, key=abs)

def blockgreedy(names, cols, PS, out, B=25):
    """as greedy, but candidates are added in blocks of B; relations found are removed one pivot (a block member) at a time"""
    keep_n, keep_c = [], []
    for i in range(0, len(names), B):
        cn, cc = keep_n + names[i:i + B], keep_c + cols[i:i + B]
        while True:
            nrel = min(len(PS), 2 * len(cn) + 40)
            rels = [r for r in hs.relations([x[:nrel] for x in cc], PS[:nrel])
                    if all(sum(a * x[k] for a, x in zip(r, cc)) % p == 0 for k, p in enumerate(PS))]
            if not rels: break
            M = sp.Matrix(rels).rref()[0]; drop = set()
            for j in range(M.rows):
                nz = [t for t in range(M.cols) if M[j, t] != 0]
                if nz: drop.add(max(nz))
            cn = [n for t, n in enumerate(cn) if t not in drop]; cc = [c for t, c in enumerate(cc) if t not in drop]
        keep_n, keep_c = cn, cc
        out(f'    block {i // B + 1}: {len(keep_n)} kept')
    out(f'  block reduction: {len(names)} -> {len(keep_n)} features')
    return keep_n, keep_c

def greedy(names, cols, PS, out):
    keep_n, keep_c = [], []
    for n, c in zip(names, cols):
        cn, cc = keep_n + [n], keep_c + [c]
        nrel = min(len(PS), 2 * len(cn) + 40)
        rels = [r for r in hs.relations([x[:nrel] for x in cc], PS[:nrel])
                if r[-1] != 0 and all(sum(a * x[i] for a, x in zip(r, cc)) % p == 0 for i, p in enumerate(PS))]
        if not rels: keep_n, keep_c = cn, cc
    out(f'  greedy reduction: {len(names)} -> {len(keep_n)} features')
    return keep_n, keep_c

def main():
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3500
    basis = os.environ.get('BASIS', 'small'); LMAX = int(os.environ.get('LMAX', '1000'))
    SB = int(os.environ.get('SBOUND', '64'))
    fn = os.path.join(ROOT, 'data', 'anomalous', 'outside', f'halfsplit_row36_{basis}.txt'); fh = open(fn, 'w')
    def out(t): print(t, flush=True); fh.write(t + '\n'); fh.flush()
    out(__doc__.split('\n')[0]); t0 = time.time()
    rows = data(PMAX); PS = [r[0] for r in rows]; ch = [r[1] for r in rows]; y3 = [r[2] for r in rows]
    out(f'basis={basis}, PMAX={PMAX}, {len(PS)} admissible primes 19<=p<{PMAX}; p^2 law re-checked at all ({time.time()-t0:.0f}s)')
    S = SSMALL if basis == 'small' else SFULL
    names = ['1'] + [f'q{l}q{m}' for i, l in enumerate(S) for m in S[i:]]
    cols = [[c % p for c, p in zip(ch, PS)]] + [[c * hs.qq(l, p, 1) * hs.qq(m, p, 1) % p for c, p in zip(ch, PS)]
                                               for i, l in enumerate(S) for m in S[i:]]
    xs = sunits(S, bound=SB)
    out(f'  {len(xs)} S-units x with 1-x an S-unit (height <= {SB}); Li_2,p at all primes ...')
    for x in xs:
        names.append(f'Li({x})'); cols.append([c * li2(x, p) % p for c, p in zip(ch, PS)])
    out(f'  ({time.time()-t0:.0f}s)')
    D = hs.ROWS[ROW][4]
    Ln = ['L(chi)']; Lc = [[L1.Lval(D, p) for p in PS]]
    for Dt in sorted(set(negdiscs(SFULL, LMAX)) | {-163}, key=abs):
        if Dt == D: continue
        d = hs.fdisc(D * Dt)
        Ln.append(f'chi{d}(p)L(chi{Dt})'); Lc.append([int(kr(d, p)) * L1.Lval(Dt, p) % p for p in PS])
    out(f'  {len(Ln)} L-value features (L(chi) and chi_d L(3-p,chi_Dt), Dt over {len(Ln)-1} negative fundamental discriminants on S, |Dt|<={LMAX}) ({time.time()-t0:.0f}s)')
    names, cols = (greedy if basis == 'small' else blockgreedy)(Ln + names, Lc + cols, PS, out)
    out(f'  kept: {", ".join(names)}  ({time.time()-t0:.0f}s)')
    r = hs.fit(PS, y3, names, cols, min(len(PS) - 40, 3 * len(names) + 30))
    if r and r[1] == len(PS):
        Lpart = {k: v for k, v in r[0].items() if 'L(' in k}; rest = {k: v for k, v in r[0].items() if k not in Lpart}
        out(f'  p^3 LAW: (S_hi - chi p^2 P2)/p^3 == chi*[{hs.fmt(rest)}] + {hs.fmt(Lpart)}   ({r[1]}/{len(PS)})')
    else:
        out(f'  p^3: NO LAW (best {r[1] if r else 0}/{len(PS)}, fitted on {min(len(PS) - 40, 3 * len(names) + 30)} primes) in {len(names)} features')
    out(f'  total {time.time()-t0:.0f}s')

if __name__ == '__main__':
    main()
