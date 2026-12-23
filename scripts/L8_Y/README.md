# L8 Y law (round 1, 2026-12-23)
- y_modp.py: Y and T1 mod p for the five rational-W L8 series (dual numbers mod p).
- search1.py, search2.py, search3.py: lattice reduction (lattice.py, CRT + LLL in python-flint); search2 uses S-unit dilogs (sunit.py).
- verify_laws.py: checks obs:L8Yfive and R'(0) == chi*B; output data/anomalous/outside/L8_Y_laws.txt.
- arch_dual.py, arch_pslq3.py: archimedean deformed companion law, exact w-derivative, PSLQ (obs:L8Yarch). arch_series.py: higher Taylor coefficients. arch_deform.py, arch_pslq*.py: earlier finite-difference versions.
- dict_check.py: the dictionary log -> q_p, Li_2(t) -> Lambda_p(t), pi^2 -> 0.
Usage: python3 verify_laws.py 11 4000 ; python3 arch_pslq3.py -1/768 2,3 -2 150
