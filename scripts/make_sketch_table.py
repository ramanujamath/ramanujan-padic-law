"""Write notes/proof_sketch/anomalous_table.tex: the 70 series with a validated mod p^4 law."""
import sys, os, json
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anomalous_catalogue import SERIES
import cypari2
pari = cypari2.Pari()
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DA = os.path.join(ROOT, 'data', 'anomalous')
def ok(h):
    if not h or '/' not in h: return False
    a, b = h.split('/'); return int(b) > 0 and a == b
rat = {r['i']: r for r in json.load(open(os.path.join(DA, 'fit_p3dilog.json'))) if ok(r.get('heldout'))}
quad = {}
for f in ['fit_p3q2_lean_all.json', 'fit_p3q2_lean.json', 'fit_p3q2_lean_big.json', 'fit_p3q2_lean_extra.json']:
    try:
        for r in json.load(open(os.path.join(DA, f))):
            if ok(r.get('heldout')) and r['i'] not in quad: quad[r['i']] = r
    except FileNotFoundError: pass
qs = {r['i']: r for r in json.load(open(os.path.join(DA, 'fit_quadsub_all.json')))}
FAMTEX = {'6A (7,2,-8)': '6A', '(10,3,9)': '$(10,3,9)$', 'L5 (11,3,-1)': 'L5', 'L8 (12,4,32)': 'L8', '(17,6,72)': '$(17,6,72)$',
          'L9 (9,3,27)': 'L9', 'Leg (32,12,256)': 'Leg$_{32}$', 'Leg (54,21,729)': 'Leg$_{54}$', 'franel4': 'Fr$^4$',
          'cooper7': 'C7', 'AZ(14,6,192,-12)': 'AZ$_{14}$'}
def frtex(x):
    x = Fr(x)
    if x.denominator == 1: return str(x.numerator)
    s = '-' if x < 0 else ''
    return f'{s}\\tfrac{{{abs(x.numerator)}}}{{{x.denominator}}}'
def lin(terms):
    out = ''
    for k, (name, c) in enumerate(terms):
        c = Fr(c)
        coef = '' if abs(c) == 1 else frtex(abs(c))
        sign = ('-' if c < 0 else ('+' if k else ''))
        out += f'{sign}{coef}{name}'
    return out
def elt(g, m):
    s = str(g).replace(' ', '')
    rt = f'\\sqrt{{{m}}}'
    return s.replace('*x', rt).replace('x', rt)
def p2_text(i):
    if i in rat:
        W = rat[i]['W']
        return '$\\Q$', '$' + lin([(f'q({k[1:]})', v) for k, v in W.items()]) + '$'
    r = qs[i]; terms = r['terms']
    m = None
    for k in terms:
        if '[' in k: m = int(k.split('[')[1].split(']')[0])
    qpart = [(f'q({k[1:]})', v) for k, v in terms.items() if k.startswith('q')]
    gl = [(pari(k.split('=')[1]), Fr(v)) for k, v in terms.items() if '[' in k]
    N = 1
    for _, c in gl: N = N * c.denominator // __import__('math').gcd(N, c.denominator)
    W = pari.Mod(1, pari(f'x^2-({m})'))
    for g, c in gl: W *= pari.Mod(g, pari(f'x^2-({m})')) ** int(c * N)
    W = pari.lift(W); W = W / pari.content(W)
    # make W primitive integral up to rationals (rational factors do not change Im log)
    ws = elt(W, m)
    if len(ws) <= 28: txt = ('' if N == 1 else f'\\tfrac1{{{N}}}') + f'\\operatorname{{Im}}\\log({ws})'
    else: txt = f'\\tfrac1{{{N}}}\\operatorname{{Im}}\\log W,\\ N(W)=' + str(pari.factor(pari.norm(pari.Mod(W, pari(f"x^2-({m})"))))).replace('[', '').replace(']', '').replace(';', '\\cdot').replace(', ', '^{').replace('\\cdot', '}\\cdot') + '}'
    if qpart: txt += lin(qpart) if lin(qpart).startswith('-') else '+' + lin(qpart)
    return f'$\\Q(\\sqrt{{{m}}})$', '$' + txt + '$'
def c_of(i):
    if i in rat: return rat[i]['fit'].get('L', '0') if 'fit' in rat[i] else '?'
    D = SERIES[i][4]
    return quad[i]['fit'].get(f'L{D}', '0')
rows = []
ids = sorted(set(rat) | set(quad))
for i in ids:
    fam, z, A, B, D = SERIES[i]
    k, X = p2_text(i)
    h = (rat.get(i) or quad.get(i))['heldout'].split('/')[1]
    zt = f'{"-" if z < 0 else ""}1/{z.denominator}' if abs(z.numerator) == 1 else str(z)
    rows.append(f'{i} & {FAMTEX[fam]} & ${zt}$ & ${A}+{B}n$ & ${D}$ & {k} & {X} & ${frtex(c_of(i))}$ & {h}\\\\')
hdr = r'''{\footnotesize
\setlength{\tabcolsep}{3pt}
\begin{longtable}{rlllrllrr}
\caption{The seventy series with a validated conjectural mod $p^4$ law. Fr$^4$ = Franel$^4$, C7 = Cooper level 7, Leg$_{32}$, Leg$_{54}$ = Leg$(32,12,256)$, Leg$(54,21,729)$, AZ$_{14}$ = AZ$(14,6,192,-12)$; $q=q_p$, $\operatorname{Im}=\operatorname{Im}_k\log_p$.}\label{tab:main}\\
\toprule
\# & family & $z$ & $A+Bn$ & $D$ & $k$ & $X_p$ & $c$ & checked\\
\midrule\endfirsthead
\toprule
\# & family & $z$ & $A+Bn$ & $D$ & $k$ & $X_p$ & $c$ & checked\\
\midrule\endhead
'''
out = hdr + '\n'.join(rows) + '\n\\bottomrule\n\\end{longtable}}\n'
open(os.path.join(ROOT, 'notes', 'proof_sketch', 'anomalous_table.tex'), 'w').write(out)
print(len(rows), 'rows')
