"""conj:P3, the six (10,3,9) series with 3 | D_z (sec/cycles.tex, end): archimedean values.

For z in {1/54, -1/108, 1/324, -1/2700, -1/24300, 1/39204} and n >= 1 prime to 6 den(z), compute at the real place
    A_z(n) = n * kappa * V(T_n(tau_z)),     T_n(tau) = sum over (a tau + b)/d, ad = n, 0 <= b < d,
with V the signed regularized Green value of obs:arch and kappa = 2 c B z / sqrt(P(z)) (c = 9), exactly as in
scripts/p3_gz_arch.py (mode f); tau_z is the point of scripts/p3_kummer_support.py.  A_z(1) = log W_z (obs:arch).
Usage: python3 arch.py z n1 n2 ... [--prec P] [--nt NT]     (one json line per n)
"""
import sys, os, json, runpy
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.path.dirname(HERE)
sys.path.insert(0, SCR)
GA = runpy.run_path(os.path.join(SCR, 'p3_gz_arch.py'))
KS = GA['KS']; pari = GA['pari']
from fractions import Fraction
import anomalous_catalogue as AC

def setup(z, prec, NT):
    zf = Fraction(z); KS['setup'](prec, NT); GA['setup_low']()
    B = [s for s in AC.SERIES if s[0] == '(10,3,9)' and s[1] == zf][0][3]
    KS['tau_of'](zf); Pz = 1 - 40 * zf + 144 * zf * zf
    pari(f'nrm=2*9*{B}*({zf})/sqrt({Pz})')
    return complex(pari('T'))

def A(n):
    return pari(f'{n}*' + '(' + GA['Vhecke'](n) + ')')

if __name__ == '__main__':
    args = sys.argv[1:]; prec, NT = 60, 2000
    if '--prec' in args: i = args.index('--prec'); prec = int(args[i + 1]); del args[i:i + 2]
    if '--nt' in args: i = args.index('--nt'); NT = int(args[i + 1]); del args[i:i + 2]
    z = args[0]; t = setup(z, prec, NT)
    for n in [int(a) for a in args[1:]]:
        v = A(n)
        print(json.dumps({'z': z, 'n': n, 'tau': [t.real, t.imag], 'prec': prec, 'A': str(v)}), flush=True)
