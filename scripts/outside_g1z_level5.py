"""(G1_z) local term for Franel^4 z=-1/20 at the level prime 5.

Runs outside_g1z_elliptic.py on that one series.  The script measures the
weight as ord_5(t_tau - t_u).  This is the right weight for the point on the
t-component (factor 4t^2+2t-1, D_tau=-100): the output 3/4 matches the fitted
value.  For the point on the v-component, v=(t+1)/(4t-1) (factor 4t^2-22t-1,
D_tau=-4), the weight must be ord_5(v_tau - v_u) = 1/2 instead of the printed
ord_t = 3/2, so the printed c_sqrt_m 9/4 is to be multiplied by 1/3, giving 3/4.
Run with ELL_PREC=400 ELL_N=400.  Output: data/anomalous/outside/chain/level5_minus1_20.json.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import outside_g1z_elliptic as M

M.SER = [('franel4', Fr(-1, 20), 3, 5, -1, (2, 1, 1), 1, Fr(3, 2))]
if __name__ == '__main__':
    import shutil, tempfile
    repo = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
    M.ROOT = tempfile.mkdtemp()
    M.main()
    shutil.copy(os.path.join(M.ROOT, 'data', 'anomalous', 'outside', 'chain', 'elliptic_local.json'),
                os.path.join(repo, 'data', 'anomalous', 'outside', 'chain', 'level5_minus1_20.json'))
