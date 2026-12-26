# hat Y from the deformation parameter w = -p/2 (Leg32 at 1/576, and the Leg54 series)

Scripts for sec/digits.tex: prop:legmicro, thm:leg576micro, obs:leg576micro, rem:leg576microleft
(right after rem:leggoodleft). Output: data/anomalous/outside/leg_hatY_576.txt.

* `leg576_micro.py [PMAX] [OUTFILE]`: all checks.
  (0) for the five rational Leg32/Leg54 series, the exact good-side form of g(-p/2) and g(-p/2) == T_1 - (p/2) hat Y mod p^2;
  (1) for 1/576, g(-p/2) (from the definition of the deformed companion) = (3/2)(1-p)(8/9)^h sum a_k E_k
      = -(3/2)(1-p)(8/9)^h Omega_h = (3/16)(1-p)3^(1-p) U_p, exactly;
  (2) g(-p/2) == T_1 - (p/2) hat Y mod p^2 for p < 300;
  (3) U^nat_p = 3(3^(p-1)-1)/(2p(p-1)) exactly;
  (4) the congruence (D_p) for delta_p = (U_p - U^nat_p)/p at all primes 5 <= p < PMAX;
  (5) the dual form of u_m (exact, m < 150); (6) the inhomogeneous recurrence of Omega_h; (7) the explicit formula for delta_p mod p.
Uses scripts/leg_hatY/yhat_modp.py (hat Y from its definition).
* `leg576_divwz.py [PMAX] [OUTFILE]`: the terminating WZ pair for sum (3k+1)C(2k,k)^3(-8)^(-k) (lem:leg576divwz), the
  half-binomial form of its partial sums, Z_h == chi p mod p^2, the double-sum form of (W_p) (prop:leg576Wdouble) and
  the negative checks of rem:leg576divwzleft. Output: data/anomalous/outside/leg_hatY_576_divwz.txt.
