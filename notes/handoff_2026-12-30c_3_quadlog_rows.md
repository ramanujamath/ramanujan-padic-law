# Wave 3, task 3: the nine positive-z rows (quadratic logarithms) and Row 12

## Setting

obs:halfsplit(2) and tab:halfsplit (lower part), in `sec/digits.tex`:
- In Rows 6, 7, 8, 14, 15, 16, 18, 19, 20 of the main table, the p^2 digit of the upper half S_hi needs one quadratic-field constant lambda_m(l). This is the sqrt(m)-coefficient of a p-adic logarithm of the smallest element of norm +-l^e in Q(sqrt m).
- In Rows 6, 7, 14, 15 it is lambda_{-2}(3), with alpha = 1 + sqrt(-2), whatever the CM field of the row.
- No p^3 law was found even with lambda, lambda q, lambda^2 added.
- Row 12 (z = 1/9) is an exception of another kind: S_hi == -(17/8) p^3 L and S_lo == chi p + (1/4) p^3 L.

Code and data: `scripts/halfsplit_survey.py` (it records each alpha), `data/anomalous/outside/halfsplit_survey.{txt,json}`.

## Task

1. **Explain lambda_{-2}(3).** Where does Q(sqrt(-2)) come from in rows whose CM field is something else?
   - Look at the half point: for z > 0 the terms near k = h involve (1-z)^{1/2}-type factors and the split at h = (p-1)/2 meets square roots. Check whether 1-z, or z(1-z), or the parameters 1/3, 1/4 produce sqrt(-2) or sqrt 2 (for example 1 - 8z, or a quadratic transformation of the 3F2).
   - Express lambda_{-2}(3) through Fermat quotients over Q(sqrt(-2)) (Gauss / Jacobi sums, Gross–Koblitz) if possible. Note that it is not a combination of character-twisted rational q's (shown in the paper).
2. **Find the p^3 laws.** Use a basis enlarged with finite dilogarithms at arguments in Q(sqrt m) (computed in Z_p[sqrt m] at split primes, or in F_{p^2} at inert primes), products lambda q, lambda^2, and the L-values L(3-p, chi chi_m). Decide whether the series' L-value sits in the upper half for these rows. Report negative results with the exact basis.
3. **Row 12.** Find why the L-value splits -17/8 : 1/4. For example, test whether a quadratic or cubic transformation relates Row 12 to another row whose halves are clean.

## Deliverables

- `scripts/halfsplit_quadlog.py` plus its output.
- Updated rows in tab:halfsplit and a short remark after obs:halfsplit. Proved statements go in a lemma; fitted ones stay in the observation.

## Ground rules (same for all agents)

- Repo `ramanujamath/ramanujan-padic-law`. Push directly to `main`. Up to five agents push in parallel, so:
  - `git pull -q` before you edit and again before you commit. If the push is rejected, run `git pull --rebase` and resolve; never force-push.
  - Keep your edits to `sec/digits.tex` local to the paragraph or remark named in your task. Don't reformat or move other text.
  - Add one `DONE` (or `NOTE`) line to `COORDINATION.md` with each push.
- Paper: `manuscript/journal/anomalous_series.tex`, with sections in `manuscript/journal/sec/`. Rebuild with `latexmk -pdf -interaction=nonstopmode anomalous_series.tex` and make sure there are 0 errors before pushing.
- Every congruence you rely on must be checked by a script in exact arithmetic (mod p^4 or the stated precision) on at least all admissible primes 19 <= p < 400. Commit the script under `scripts/` and its output under `data/anomalous/outside/`, and cite them with `\repofile{...}`.
- Keep "proved" and "fitted/observed" strictly apart in the text. Only results with complete proofs go in theorem, proposition or lemma environments; update `sec/open.tex` and `sec/intro.tex` only if an open item becomes a theorem.
- Helpers: `scripts/fit_p2.py` has `lll_fit` (CRT + LLL with python-flint) and `load(i)` (precomputed S_p mod p^4 for series index i). `scripts/fit_p3dilog.py` has `li2` (the finite dilogarithm mod p). `data/lvals/odd_<D>.txt` holds L(3-p, chi_D) mod p. `scripts/leg54_8748_halves.py` has `md`, `tab` and a mod-p^4 driver.
- Literature: cite only papers you have opened, with checked DOIs. Earlier scouts are in `notes/literature/`.
- Read the 2026-12-30 entries in `COORDINATION.md` first: five agents worked today on 1/8748 (lem:leg8748refl, prop:leg8748Thi with (C_hi), lem:leg8748LO, lem:leg8748LOv, prop:leg8748LO2 with (delta), prop:leg8748Shi2, lem:leg8748s1, obs:leg8748Shi2 with D2, rem:leg8748Thi, rem:leg8748Shiloc) and on the twin at 1/326700 (obs:legarchtwins, now five of five). Since then a second wave ran (notes/handoff_2026-12-30b_*.md; results: rem:leg8748Chi, prop:L8gammasplit, prop:L8SigmaA, cor:Efrome, lem:halftop, obs:halfsplit, tab:halfsplit, audit roadmap). The (G_64) agent may still be running: leave the (G_64) block alone. Four agents of the third wave (notes/handoff_2026-12-30c_*.md) start in parallel with you; stay inside your own task.
