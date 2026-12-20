"""(E) for L9 = (9,3,27): checks behind prop:DLL9red and prop:L9R0 in manuscript/journal/sec/digits.tex (2026-12-20).
Run from this folder:  python3 run_all.py  > ../../data/anomalous/outside/conjB_L9_DL.txt
 l9red.py, l9red2.py : symbolic reduction of (dagger) for L9 (lam=3). With (W),(C1),(C2),(C3) and kappa=-26/81 B every
                       rho_m condition vanishes, h=(2/9)B (so h_p=-(4/9)p^3B), P_3==0 mod p^4, alpha cubic in p^2 Z_p[w]
                       once A0==3Q mod p; [w^3]alpha in p^3.
 l9const.py          : (W),(C1),(C2),(C3),(R0) mod p for primes 11<=p<200.
 l9T.py              : digit expansion of T_{mp}(pv) (valuation 4) and of rho_{mp}(pv) (v^0..v^2 to p^4) at p=11,13.
 l9e2.py             : v^3 term per class mod 3 = transform of (26/81)p^3B(g~_k-(-1)^k), p=11,13,17.
 l9pt.py             : pointwise (Y_p): p^3 y~_{kp}(1+pQ)^k == y~_k J_g(k/3) + (26/81)p^3B(g~_k-(-1)^k) mod p^4, 1<=k<p.
ps.py: power series mod v^4 helpers."""
import subprocess, sys
def run(*a):
    print('$ python3',' '.join(a),flush=True)
    subprocess.run([sys.executable,*a],check=True)
run('l9red.py'); run('l9red2.py')
run('l9const.py','11','200')
run('l9pt.py','11','13','17','19','23','29','31','37','41')
run('l9e2.py','11','13','17')
run('l9T.py')
