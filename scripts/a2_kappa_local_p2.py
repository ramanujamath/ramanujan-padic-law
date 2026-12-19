"""Local matching sections at p=2 for the five quadratic series (prop:kappa2).
Run: for S in -15 -168 -312 -132 -708; do SER=$S python3 scripts/a2_kappa_local_p2.py; done
Uses the modules in scripts/kappa_p2. Rests on a paraphrased reading of Bruinier-Li-Yang."""
import os, sys, runpy
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'kappa_p2'))
os.environ.setdefault('ELEV', '2')
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'kappa_p2', 'p2chk.py'), run_name='__main__')
