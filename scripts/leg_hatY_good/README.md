# hat Y on the good side (Leg32/Leg54), and the deformed WZ pair at 1/576

Scripts for sec/digits.tex: lem:leggoodw, prop:leggoodwmodp, prop:leg576wz, obs:leggoodpieces, rem:leggoodleft.
Output: data/anomalous/outside/leg_hatY_good.txt.

* `leg_hatY_good.py`: all checks (exact good-side form of the deformed companion; E_k(w) mod (p,w^2);
  hat Y = 2T_1 + Pi_A + Pi_3 + Pi_4 against the definition of hat Y; deformed WZ identity, partial sums,
  e_j G(j,k); Pi_A == (3/2)(2/p)(Q1-Q2-Q3); Q1 == 3(2/p) chi L).
* `gpieces.py`: T_1, hat Y, Pi_A, Pi_3, Pi_4 mod p from the good-side form (dual numbers).
* `wz576.py`, `wz576modp.py`: the deformed WZ pair at 1/576, exactly and mod (p, w^2).
* `cache.py`: writes the pieces at 1/576 for 13 <= p < 260 to data/anomalous/outside/leg_hatY_good_576_pieces.json;
  `fit_pieces.py`: lattice fits of the pieces from that file (needs python-flint).
Uses scripts/leg_hatY (yhat_modp.py, deformed_pfaff_check.py, lattice.py).
