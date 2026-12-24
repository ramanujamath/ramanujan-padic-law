"""p-adic local terms e_l of prop:P3local for the class-number-four series, by scripts/p3_local_gz.py (same method as
thm:P3four), compared with the Eisenstein-side exponent gamma_z S_z(p)[l] of cor:P3threeD and with the closed form
K_z Phi*_l of gz_formula.py.
Usage: python3 run_local.py z p PREC lprec l1 l2 ...   (exact data cached in data/anomalous/p3_threeD/padic_exact_<z>_<p>.json)"""
import os, sys, json, runpy, time
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..')
sys.path.insert(0, ROOT)

sys.path.insert(0, HERE)
import local_gz_h4 as LG

DD = os.path.join(ROOT, '..', 'data', 'anomalous', 'p3_threeD')
G = runpy.run_path(os.path.join(HERE, 'gz_formula.py'), run_name='lib')
K = {'-1/108': -2, '1/324': 1, '-1/2700': -2, '-1/24300': -2, '1/39204': Fr(1, 2)}
def save(r):
    with open(os.path.join(DD, 'padic_local_terms.jsonl'), 'a') as f: f.write(json.dumps(r) + '\n')
def main(z, p, prec, lprec, ls):
    tag = z.replace('/', '_').replace('-', 'm') + f'_{p}'
    fn = os.path.join(DD, f'padic_exact_{tag}.json')
    if os.path.exists(fn): ex = json.load(open(fn)); LG.setup(100)
    else:
        t0 = time.time(); ex = LG.exact_data(z, p, prec); json.dump(ex, open(fn, 'w'))
        print('exact data', round(time.time() - t0, 1), 's', flush=True)
    eis = G['E']['pred'](z, p); phi = G['Phi'](z, p)
    out = []
    for l in ls:
        lp = lprec
        for attempt in range(3):          # small l (q_F, 5, 11) may need more l-adic precision: retry doubled
            try:
                if l in (2, 3): det, tot = LG.local_terms_23(ex, l, prec=lp)
                else: det, _, tot = LG.local_terms(ex, l, prec=lp, N=400 * (lp // lprec))
                pe = Fr(str(tot)) * p
                if len(str(pe)) > 40: raise ValueError('reconstruction of large height: precision lost')
                break
            except (ValueError, AssertionError) as err:
                print('retry', l, lp, repr(err)[:80], flush=True); lp *= 2
        else:
            continue
        if l in (2, 3):     # the comparison at 2, 3 is with the full prediction, done in collect.py
            row = {'z': z, 'p': p, 'l': l, 'p_e_l': str(pe), 'orbits': det}
            print(json.dumps(row), flush=True); out.append(row); save(row); continue
        row = {'z': z, 'p': p, 'l': l, 'p_e_l': str(pe), 'eisenstein': str(eis.get(l, 0)),
               'K_Phi': str(K[z] * phi.get(l, 0)), 'match': pe == Fr(eis.get(l, 0)) == K[z] * phi.get(l, 0),
               'orbits': ([(dd.get('pole'), dd.get('deg'), dd.get('m'), dd.get('tr^2'), dd.get('sum_c')) for dd in det]
                          if l > 3 else det)}
        print(json.dumps(row), flush=True); out.append(row); save(row)
if __name__ == '__main__':
    z, p, prec, lprec = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    main(z, p, prec, lprec, [int(a) for a in sys.argv[5:]])
