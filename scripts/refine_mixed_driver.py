"""Refine the candidate dumps of the mixed-splitting screen (files /root/dmix_e{e}_{g1}_{g2}_{g3}_m{msign}.txt)
at high precision, one splitting at a time, with refine163_worker.py (GS, E set per file, ONESHOT).
Keeps a record of processed line counts in /root/refmix_state.json.  Usage: python3 refine_mixed_driver.py [seconds]"""
import glob, json, os, re, subprocess, sys, time

here = os.path.dirname(os.path.abspath(__file__))
state_f = '/root/refmix_state.json'
state = json.load(open(state_f)) if os.path.exists(state_f) else {}
t_end = time.time() + (float(sys.argv[1]) if len(sys.argv) > 1 else 6800)
log = open('/root/refmix.log', 'a')
while time.time() < t_end:
    did = False
    for fn in sorted(glob.glob(os.environ.get('GLOB', '/root/dmix_*.txt')), key=os.path.getmtime):
        m = re.match(r'.*dmix_e(\d)_(\d+)_(\d+)_(\d+)_m(-?1)\.txt', fn)
        if not m: continue
        e, g1, g2, g3, ms = m.groups()
        n = sum(1 for _ in open(fn)); done = state.get(fn, 0)
        if n <= done: continue
        # screening: only the MAXC candidates with the lowest quad residual among the new lines
        lines = open(fn).read().splitlines()[done:n]
        lines.sort(key=lambda L: float(L.split()[1]))
        sub = fn.replace('.txt', f'_top{done}.txt')
        open(sub, 'w').write('\n'.join(lines[:int(os.environ.get('MAXC', '25'))]) + '\n')
        env = dict(os.environ, GS=f'{g1},{g2},{g3}', E=e, DPS='50', GENEXP='35', SKIP='0', ONESHOT='1')
        env.pop('FIXCK', None)
        log.write(f'== {fn}: lines {done}..{n}\n'); log.flush()
        subprocess.run([sys.executable, '-u', os.path.join(here, 'refine163_worker.py'), sub, '163', ms], stdout=log, stderr=subprocess.STDOUT, env=env,
                       timeout=max(60, t_end - time.time()))
        state[fn] = n; json.dump(state, open(state_f, 'w')); did = True
        if time.time() > t_end: break
    if not did: time.sleep(60)
