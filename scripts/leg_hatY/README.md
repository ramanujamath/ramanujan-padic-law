# hat Y for the five rational-W Leg32/Leg54 series

Scripts for sec/digits.tex, lem:legpfaffw, prop:legYhatmodp, cor:legYhatexplicit, obs:legYhatfifth.
Output: data/anomalous/outside/leg_hatY.txt.

* `deformed_pfaff_check.py`: exact check of the deformed Pfaff form of the companion (lem:legpfaffw).
* `yhat_modp.py`: hat Y mod p from the deformed Pfaff form in F_p[eps]/(eps^2); `yhat_direct` computes
  T_1 and hat Y from their definitions (companion and deformed recurrence, lem:d2exact).
* `yhat_explicit.py`: the explicit F_p formulas of prop:legYhatmodp, checked against the definitions;
  also the operator identity of the proof of lem:legpfaffw (sympy).
* `yhat_laws.py`: the hat Y laws of obs:legYhat and obs:legYhatfifth(1) with the explicit formula.
* `fit_yhat.py`: CRT + LLL fit of Q_z (needs python-flint); `check326700.py`: held-out check of the fit.
* `pieces.py`, `fit.py`: the pieces of hat Y and their (failed) individual fits, obs:legYhatfifth(3).
* `lattice.py`, `sunit.py`: copies of scripts/L8_Y/lattice.py and scripts/L8_Y/sunit.py.
