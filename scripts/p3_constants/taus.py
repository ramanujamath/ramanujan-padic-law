"""Quadratic forms of tau_z for the eight (10,3,9) series with rational W_z (uses p3_kummer_support.tau_of)."""
import runpy, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = ['x']
K = runpy.run_path(os.path.join(HERE, '..', 'p3_kummer_support.py'), run_name='lib')
K['setup'](80, 900)
pari = K['pari']
for z in ['-1/12', '1/100', '1/54', '-1/108', '1/324', '-1/2700', '-1/24300', '1/39204']:
    K['tau_of'](z)
    pol = pari('algdep(T,2)'); d = pari(f'poldisc({pol})')
    print(z, pol, 'disc', d, 'h', pari(f'qfbclassno({d})'), flush=True)
