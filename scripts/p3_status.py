"""Collect all p^3 fits (rational-W: fit_p3dilog.json; quadratic-W: fit_p3q2*.json) and write
data/anomalous/p3_status.json + a markdown table on stdout.  A fit counts only if it was checked on held-out primes
with no exception."""
import json, glob, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, 'data', 'anomalous')
best = {}
def ok(h):
    if not h or '/' not in h: return False
    a, b = h.split('/'); return int(b) > 0 and a == b
for r in json.load(open(os.path.join(D, 'fit_p3dilog.json'))):
    if ok(r.get('heldout')): best[r['i']] = dict(i=r['i'], kind='rational', heldout=r['heldout'], height=r.get('height'), src='fit_p3dilog.json')
for f in sorted(glob.glob(os.path.join(D, 'fit_p3q2*.json'))):
    for r in json.load(open(f)):
        if ok(r.get('heldout')):
            old = best.get(r['i'])
            if old is None or (old['kind'] != 'rational' and r['height'] < old['height']):
                best[r['i']] = dict(i=r['i'], kind=f"quadratic m={r['m']}", heldout=r['heldout'], height=r['height'],
                                    fam=r.get('fam'), z=r.get('z'), src=os.path.basename(f))
json.dump([best[k] for k in sorted(best)], open(os.path.join(D, 'p3_status.json'), 'w'), indent=1)
print(f'{len(best)} of 74 series have a validated mod p^4 law')
print('missing:', sorted(set(range(74)) - set(best)))
