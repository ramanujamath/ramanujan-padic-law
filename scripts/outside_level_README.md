# Local terms of (G1_z) at the level primes, outside families

Run each gp script from its own directory (`gp -q file.gp`).

- `outside_level_az2/` — AZ (14,6,192,-12) at 2 on X_0(18), coordinate w = eta3 eta18^3/(eta6 eta9^3).
  `chk.gp` checks the twisted operator (ops.gp) on q-expansions; `sym2*.gp` build Sym^2 and find its
  3-dimensional space of Laurent sections convergent on the supersingular annulus -1 < ord_2 w < 0;
  `lam.py` computes lambda at the poles and CM points (output lam.json); `az2loc.gp` evaluates the local
  terms. Log: data/anomalous/outside/chain/az_level2_annulus.log.
- `outside_level_franel2/` — Franel^4 at 2 on the double cover X_1(10) of X_0(10), coordinate
  v = 2t + sqrt(1+4t^2) = 1 + 2q - 4q^3 - ..., eps = v - 1. `op.gp` pulls the t-line operator back and twists
  by sqrt(1+v^2) (output vops.gp), `chk.gp` checks it on q-expansions, `sym2v.gp` builds Sym^2 (sym2e.gp),
  `dimv2.gp` finds the 3 Laurent sections convergent on 0 < ord_2 eps < 1, `rad.gp` is the radius test,
  `lamfr.py` gives lambda (lam.json), `fr36.gp`, `fr196.gp`, `fr5776.gp` evaluate the local terms.
  Logs: data/anomalous/outside/chain/franel4_level2_*.log. (`sym2.gp`, `dim2.gp`, `ind.gp`: the t-line
  attempt, which fails because the elliptic poles are singular there.)
- `outside_level_az3/` — AZ at 3 on X_0(18). `positions.gp`: all points, poles and four cusps on
  ord_3(w+1) = 1/2; `radius.gp`: the period and Sym^2 series at a pole converge on ord_3(w - w_u) > 1/2;
  `az3loc.gp`: local terms from the collision term in the pole discs. `jw.gp` finds j as a function of w
  (jw_out.gp), `wild.gp` its Taylor orders at a pole. Log: data/anomalous/outside/chain/az_level3_disc.log.
