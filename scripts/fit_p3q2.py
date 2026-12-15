"""p^3 term for the series whose p^2 term is (1/N) Im_k log_p(W) in a quadratic field k = Q(sqrt m) (fit_quadsub.json).
Lift:  X^_p := sum_t c_t * Im_k[(p-1)/p * log_p g_t]  +  sum_l a_l lambda_p(l)   (mod p^2).
Residue Y_p := chi(p)(S_p - A chi(p) p - chi(p) p^2 X^_p)/p^3 mod p, fitted against
  chi(p) L(3-p, chi_D), chi(p) L(3-p, chi_{D'}) for the odd genus characters D' (|D'| <= 60 data),
  products of the first-order logs (q_l, Im g_t, and the real parts are combinations of q_l),
  Li2_p of rational S-units and both components of Li2_p of S-units of k,
and every feature also twisted by the Kronecker symbol (m/p) [option TW]."""
import sys, os, json, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
from fit_p3dilog import sunits, li2
from fit_p3quad import quad_sunits, li2_table, LVO
from sympy import jacobi_symbol
import cypari2
pari = cypari2.Pari(); pari.allocatemem(10 ** 9)

def quad_sunits2(m, S, U=40, WMAX=200, cap=30):
    from fit_p3quad import smooth
    Ws = [w for w in range(1, WMAX + 1) if smooth(w, S)]
    out = []
    for w in Ws:
        for v in range(1, U):
            for u in range(-U, U + 1):
                if math.gcd(math.gcd(u, v), w) != 1: continue
                Nn = u * u - m * v * v
                if Nn == 0 or not smooth(Nn, S): continue
                u1 = w - u; N1 = u1 * u1 - m * v * v
                if N1 == 0 or not smooth(N1, S): continue
                out.append((u, v, w))
    out.sort(key=lambda t: (max(abs(t[0]), abs(t[1]), t[2]), t))
    req = [int(x) for x in os.environ.get('QREQ', '').split(',') if x]   # force elements touching these primes
    if req:
        def touches(t):
            u, v, w = t; return any((u * u - m * v * v) % l == 0 or ((w - u) ** 2 - m * v * v) % l == 0 or w % l == 0 for l in req)
        hit = [t for t in out if touches(t)][:int(os.environ.get('QREQCAP', 16))]
        return [t for t in out if not touches(t)][:cap] + hit
    return out[:cap]

def kron(m, p): return int(pari.kronecker(m, p))

def lam(l, p):
    u = ((pow(l, p - 1, p ** 3) - 1) // p) % (p * p)
    return (u - p * (u * u % p) * pow(2, -1, p)) % (p * p)

def imlog_lift(g, m, p):
    """b-part of (p-1)/p * log_p g, mod p^2  (g a pari poly in x, field x^2 - m)"""
    f = pari(f'x^2-({m})')
    h = pari.lift(pari.Mod(pari.Mod(1, p ** 3) * g, pari.Mod(1, p ** 3) * f) ** (p * p - 1))
    c0 = int(pari.lift(pari.polcoef(h, 0))) - 1; c1 = int(pari.lift(pari.polcoef(h, 1)))
    assert c0 % p == 0 and c1 % p == 0
    u0, u1 = (c0 // p) % (p * p), (c1 // p) % (p * p)
    b = (u1 - p * (u0 * u1 % p)) % (p * p)          # Im of U - p U^2/2
    return b * pow(p + 1, -1, p * p) % (p * p), u1 % p

def fund_disc(n):
    n = int(pari.coredisc(n)); return n

def fit(rec, TW=True, PMIN=200, PMAX=int(os.environ.get('PMAX', 4000)), NFIT=None, LALL=bool(os.environ.get('LALL')), GENUS=False):
    i = rec['i']; fam, z, A, B, D = SERIES[i]
    terms = {k: Fr(v) for k, v in rec['terms'].items()}
    m = rec['ms'][0] if False else None
    qt_ = {}; gt = []
    for k, c in terms.items():
        if k.startswith('q'): qt_[int(k[1:])] = c
        else:
            mm = int(k.split('[')[1].split(']')[0]); m = mm
            gt.append((pari(k.split('=')[1]), c))
    S = sorted(l for l in set(sp.primefactors(abs(z.numerator * z.denominator * A * B) * 6)) if l <= int(os.environ.get('SCAP', 50)))
    Sd = [l for l in S if l <= int(os.environ.get('DCAP', 50))]
    if os.environ.get('SDSET'): Sd = [int(x) for x in os.environ['SDSET'].split(',')]   # explicit dilog S-set
    # odd characters for L
    Ls = {D}
    if m is not None and GENUS:
        Dp = fund_disc(D * m)
        if Dp < 0: Ls.add(Dp)
    if LALL: Ls |= set(LVO)
    Ls |= {int(x) for x in os.environ.get('LEXTRA', '').split(',') if x}
    Ls = [d for d in Ls if d in LVO or d == D]
    cm_same = m is not None and fund_disc(m) == fund_disc(D)
    rat = sunits(Sd, int(os.environ.get('RATB', 100)))[:int(os.environ.get('RATN', 12))]
    rt = li2_table(0, [(x.numerator, 0, x.denominator) for x in rat], PMIN, PMAX)
    quads = quad_sunits2(m, Sd, U=int(os.environ.get('QU', 40)), WMAX=int(os.environ.get('QW', 200)), cap=int(os.environ.get('QCAP', 16))) if os.environ.get('QW') else quad_sunits(m, Sd, U=int(os.environ.get('QU', 40)), cap=int(os.environ.get('QCAP', 16))) if m is not None else []
    qtab = li2_table(m, quads, PMIN, PMAX) if quads else {}
    LEAN = bool(os.environ.get('LEAN'))
    extra = []
    ems = [int(x) for x in os.environ.get('EXTRA_M', '').split(',') if x]
    if os.environ.get('EXTRA_ALL'): ems += [int(x) for x in rec.get('ms', [])]
    for m2 in sorted(set(ems)):
        if m2 == m: continue
        q2 = quad_sunits2(m2, Sd, U=int(os.environ.get('QU', 40)), WMAX=int(os.environ.get('QW', 200)), cap=int(os.environ.get('QCAP', 16)))
        extra.append((m2, q2, li2_table(m2, q2, PMIN, PMAX)))
    # explicit extra elements: EXTRA_ELTS="m:u,v,w;m:u,v,w" -> Li2 of (u+v sqrt m)/w (both components);
    # EXTRA_LOGS="m:u,v;..." -> first-order feature Im_{Q(sqrt m)} log_p(u+v sqrt m), used in products
    xel = {}
    for tok in [t for t in os.environ.get('EXTRA_ELTS', '').split(';') if t]:
        mm_, e_ = tok.split(':'); xel.setdefault(int(mm_), []).append(tuple(int(c) for c in e_.split(',')))
    for m2, els in xel.items():
        extra.append((m2, els, li2_table(m2, els, PMIN, PMAX)))
    xlogs = []
    for tok in [t for t in os.environ.get('EXTRA_LOGS', '').split(';') if t]:
        mm_, e_ = tok.split(':'); u_, v_ = (int(c) for c in e_.split(','))
        xlogs.append((int(mm_), pari(f'{u_}+{v_}*x')))
    cubtab = {}
    if os.environ.get('CUBTAB'):          # traced finite dilogs in a cubic field: lines "p v1 v2 ..." ('x' = undefined)
        for l_ in open(os.environ['CUBTAB']):
            a_ = l_.split(); cubtab[int(a_[0])] = [None if t == 'x' else int(t) for t in a_[1:]]
    base_q = [int(x) for x in os.environ['QBASE'].split(',')] if os.environ.get('QBASE') else S   # first-order rational logs
    rows = []; F = {}
    def add(name, val): F.setdefault(name, []).append(val % p)
    for p, ch, Sp, L in load(i):
        if p < PMIN or p > PMAX: continue
        if any(c.denominator % p == 0 for c in terms.values()) or (m and m % p == 0): continue
        if any(d != D and p not in LVO[d] for d in Ls): continue
        X = 0; first = {}
        for l in base_q:
            lv = lam(l, p); first[f'q{l}'] = lv % p
            if l in qt_: X += qt_[l].numerator * pow(qt_[l].denominator, -1, p * p) * lv
        for j, (g, c) in enumerate(gt):
            bl, b1 = imlog_lift(g, m, p); first[f'I{j}'] = bl % p
            X += c.numerator * pow(c.denominator, -1, p * p) * bl
        X %= p * p
        if os.environ.get('NOX'): X = 0          # target already has its p^2 term removed
        w_ = (Sp - A * ch * p - ch * p * p * X) % p ** 4
        if w_ % p ** 3: return dict(i=i, status=f'lift fails at {p}')
        rows.append((p, ch * (w_ // p ** 3) % p))
        tw = kron(m, p) if m else 1
        feats = {}
        for d in Ls: feats[f'L{d}'] = ch * (L if d == D else LVO[d][p])
        for c_ in [int(x) for x in os.environ.get('LTW', '').split(',') if x]:
            kc = kron(c_, p)
            for d in Ls:
                lv_ = L if d == D else LVO[d][p]
                feats[f'[{c_}]chL{d}'] = kc * ch * lv_; feats[f'[{c_}]L{d}'] = kc * lv_
        if os.environ.get('LPLAIN'):
            for d in Ls: feats[f'plainL{d}'] = (L if d == D else LVO[d][p])
        for j2, (m2, g2) in enumerate(xlogs):
            if m2 % p == 0: continue
            first[f'X{m2}_{j2}'] = imlog_lift(g2, m2, p)[0] % p
        names = list(first)
        if LEAN:
            Xp = 0
            for l in base_q:
                if l in qt_: Xp += qt_[l].numerator * pow(qt_[l].denominator, -1, p) * first[f'q{l}']
            for j, (g, c) in enumerate(gt): Xp += c.numerator * pow(c.denominator, -1, p) * first[f'I{j}']
            rows[-1] = (p, (rows[-1][1] - (1 - tw) * Xp) % p)      # Frobenius-twisted lift
        else:
            for n_ in names: feats['lin_' + n_] = first[n_]
        for a in range(len(names)):
            for b in range(a, len(names)): feats[f'{names[a]}*{names[b]}'] = first[names[a]] * first[names[b]]
        for j, x in enumerate(rat):
            v = rt[p][j]; feats[f'Li2({x})'] = v[0] if v else 0
        for j, e in enumerate(quads):
            v = qtab[p][j]; aa, bb = v if v else (0, 0)
            feats[f'Li2a{e}'] = aa; feats[f'Li2b{e}'] = bb
        if cubtab:
            if p not in cubtab: rows.pop(); continue
            for j, v in enumerate(cubtab[p]):
                feats[f'Cub{j}'] = v or 0; feats[f'chCub{j}'] = ch * (v or 0)
        if LEAN:
            for k, v in feats.items():
                if k.startswith('Li2b'): add('tw*' + k, tw * v)
                else: add(k, v)
            for c_ in [int(x) for x in os.environ.get('LIN_CHARS', '').split(',') if x]:
                kc = 1 if c_ == 1 else kron(c_, p)
                for n_ in names: add(f'lin[{c_}]_{n_}', kc * first[n_])
                if os.environ.get('PROD_CHARS') and c_ != 1:
                    for a_ in range(len(names)):
                        for b_ in range(a_, len(names)): add(f'[{c_}]{names[a_]}*{names[b_]}', kc * first[names[a_]] * first[names[b_]])
            for m2, q2, tab2 in extra:
                t2 = kron(m2, p)
                for j, e in enumerate(q2):
                    v = tab2[p][j]; aa, bb = v if v else (0, 0)
                    add(f'[{m2}]Li2a{e}', aa); add(f'[{m2}]tw*Li2b{e}', t2 * bb)
            continue
        for k, v in list(feats.items()):
            add(k, v)
            if TW and m:
                if cm_same: add('ch*' + k, ch * v)          # (m/p) = chi(p): only two twists are distinct
                else: add('tw*' + k, tw * v); add('ch*' + k, ch * v); add('chtw*' + k, ch * tw * v)
    names = list(F)
    nf = len(names)
    fitn = NFIT or min(len(rows) - 60, max(nf + 40, 150))
    if fitn < 40: return dict(i=i, status='too few rows', nf=nf, nrows=len(rows))
    sol = lll_fit(rows[:fitn], [F[n][:fitn] for n in names])
    if not sol: return dict(i=i, status='no sol', nf=nf, nrows=len(rows))
    b = min(sol, key=lambda v: max(abs(x) for x in v))
    ok = bad = 0
    for j in range(fitn, len(rows)):
        p = rows[j][0]
        if b[-1] % p == 0: continue
        val = sum(b[k] * F[names[k]][j] for k in range(nf)) * pow(b[-1], -1, p) % p
        ok += val == rows[j][1]; bad += val != rows[j][1]
    return dict(i=i, fam=fam, z=str(z), A=A, B=B, D=D, m=m, nf=nf, nrows=len(rows), fitn=fitn, heldout=f'{ok}/{ok + bad}',
                height=max(map(abs, b)), fit={n: str(Fr(c, b[-1])) for n, c in zip(names, b[:-1]) if c})

if __name__ == '__main__':
    src = sys.argv[1]; ids = [int(x) for x in sys.argv[2:]]
    recs = {r['i']: r for r in json.load(open(src)) if 'terms' in r}
    out_path = os.environ.get('P3OUT') or os.path.join(ROOT, 'data', 'anomalous', 'fit_p3q2.json')
    try: out = json.load(open(out_path))
    except Exception: out = []
    for i in ids:
        try: r = fit(recs[i])
        except Exception as e: r = dict(i=i, status='error ' + repr(e)[:300])
        out = [o for o in out if o['i'] != i] + [r]
        print(json.dumps({k: r.get(k) for k in ('i', 'fam', 'z', 'm', 'nf', 'nrows', 'fitn', 'heldout', 'height', 'status')}), flush=True)
        json.dump(out, open(out_path, 'w'), indent=1)
