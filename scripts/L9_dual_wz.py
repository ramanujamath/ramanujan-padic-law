"""Wave 5, task 3: the dual congruence (D_z) for L9 and (10,3,9) (thm:conjBdual, cor:L9dual).

Parts (helpers in scripts/yhat_L9/wz/):
  1. (D_z) and D(u) == (B-A)p recomputed mod p^2: six series at all admissible 13 <= p < 400,
     the two L9 series up to 1000 (check_Dz.py).
  2. Class pieces of D(s~) for L9 at -1/54 (j mod 3 in Lemma fourcomp(3)): mod-p laws? (classes.py, fit_classes.py)
  3. Shape of D(s~) mod p^2: exact Fermat quotients + p L only, or quadratic/dilog terms too (shape.py).
  4. Archimedean twins I_u, I_s of D(u), D(s~) for the six series with z < 0 (arch_ode.py, ODE at dps digits;
     arch.py, the two L9 series through the tau-expansion of Lemma fourcomp(3) at 40 digits; ram.py).
  5. Lemma L9T1transport and rem:L9T1first (t1first.py, t1classes.py).
Usage: python3 scripts/L9_dual_wz.py [dps]   (writes nothing; redirect to data/anomalous/outside/L9_dual_wz.txt)
"""
import os, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
WZ = os.path.join(HERE, 'yhat_L9', 'wz')
dps = sys.argv[1] if len(sys.argv) > 1 else '36'
def run(args):
    print('$', ' '.join(args), flush=True)
    r = subprocess.run([sys.executable] + args, cwd=WZ, capture_output=True, text=True)
    print(r.stdout, r.stderr, flush=True)
print('== 1. (D_z) mod p^2 ==')
run(['check_Dz.py', '400'])
run(['-c', "import sys; sys.path.insert(0, '.'); from check_Dz import run; run(1000, ['L9 -1/54', 'L9 -1/243'])"])
print('== 2. class pieces of D(s~), L9 at -1/54, mod p (basis q2, q3, L, 1, each with and without chi) ==')
run(['fit_classes.py'])
print('== 3. shape of D(s~) mod p^2 (first-order basis vs full basis), 29 <= p < 400 ==')
run(['shape.py', '400'])
print('== 4. archimedean twins, dps', dps, '==')
run(['arch_ode.py', dps])
run(['arch.py'])
run(['ram.py'])
print('== 5. first digit of the T_1 law at -1/54: level-one transport, W(h), class pieces ==')
run(['t1first.py'])
run(['t1classes.py'])
