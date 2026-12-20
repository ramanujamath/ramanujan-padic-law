"""The four large series (6A at -1/1123600 and -1/2704, (10,3,9) at -1/1123596, Leg54 at 1/27000108):
run the Eisenstein-residue identity of rem:eiscmethod(5) / thm:eisL(2), with c_z from lem:genusW.
Reuses scripts/conjB_eisenstein_residue_xi.py unchanged; only the series list is new.
Usage: python3 scripts/large4_residue_check.py 6A|1039|Leg54 p1 p2 ..."""
import sys, os, runpy
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import conjB_eis_series as E
E.cfg['6A'] = ((7, 2, -8), -8, [('-1/2704', 109, 855, 28, -4), ('-1/1123600', 14903, 207621, 52, -4)])
E.cfg['1039'] = ((10, 3, 9), -3, [('-1/1123596', 2587, 36040, Fr(118, 9), -59)])
E.cfg['Leg54'] = ((54, 21, 729), -3, [('1/27000108', 87659, 1500000, Fr(-623, 2), -267)])
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'conjB_eisenstein_residue_xi.py'), run_name='__main__')
