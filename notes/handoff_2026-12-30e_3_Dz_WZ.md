# Wave 5, task 3: the dual congruence (D_z) for L9 and (10,3,9) with the new WZ toolkit

## Setting

thm:conjBdual in `sec/digits.tex`: for the eleven rational series of (10,3,9) and L9, Conjecture B is equivalent to the dual congruence

    (D_z)  D(s~) == chi (cz)^{1-p} ( X^lambda_p/(4cz) - p Q_z ) + p ( (B-A)/4 - c_z/(2b) ) L   (mod p^2),

and the first-solution part is proved. Read also:
- cor:L9dual (the two L9 series at -1/54 and -1/243);
- obs:Yhatdual (checks and what was tried);
- rem:Yhatresidue (the reciprocal-binomial / residue split fails);
- the attack notes in COORDINATION.md (2026-12-30, attack C).

## Why now

Today, congruences of exactly this "second digit" kind fell to three tools:
- terminating or reflected WZ pairs cut at p/6, p/4 or (p-1)/2: lem:L8XWZ, prop:L8Xproved, prop:L8SBproved, prop:halfsplitWZ;
- contiguity in a free parameter: lem:leg8748s1;
- half-splitting with the upper-half reflection: lem:halftop, lem:leg8748refl.

## Task

1. Write D(s~) for the two L9 series as explicit finite sums (from the definitions in the paper). Recompute (D_z) numerically at 13 <= p < 400 to fix normalizations.
2. Try each tool:
   - split at h and reflect the upper half;
   - look for WZ pairs (Guillera-type, or found by `scripts/wz_scan/`) for the series behind D(s~) and test whether they terminate when cut;
   - test parameter contiguity in the half-shifted sums.
3. **Prove (D_z) for at least one series,** or reduce it to one explicitly stated congruence with its own law and a clear statement of what blocks it.

## Deliverables

- `scripts/L9_dual_wz.py` plus its output.
- New material placed after rem:Yhatresidue: proved parts as lemmas and propositions, the rest as an observation or remark.
- Update `sec/open.tex`'s (D_z) bullet only for proved results.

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
- Read all 2026-12-30 entries in `COORDINATION.md` first. Four waves of agents worked today: on 1/8748 (lem:leg8748refl, prop:leg8748Thi with (C_hi), lem:leg8748LO, lem:leg8748LOv, prop:leg8748LO2, prop:leg8748Shi2, lem:leg8748s1, obs:leg8748Shi2, rem:leg8748Thi, rem:leg8748Chi, rem:leg8748Chinegz); on (G_64) (prop:L8SAred, obs:L8SAX, rem:L8SAXround, prop:L8gammasplit, prop:L8SigmaA, obs:L8gammasplit); on (E) for (17,6,72) (cor:Efrome, bound 2*10^6); and on the half-split survey (lem:halftop, lem:halfmid, obs:halfsplit, tab:halfsplit, lem:s2refl, prop:halfsplitS2, rem:halfsplitS2, obs:halfquad, obs:halfsplitL1, tab:halfsplitL1). Wave 4 then added prop:halfsplitGZ (Row 12), prop:halfsplitWZ (Row 11), prop:L8Ypequiv, rem:L8Xalg, lem:L8XWZ, prop:L8Xproved and prop:L8SBproved (X_p == 0 and S_B == 0 proved), plus a second audit. Four wave-5 agents (notes/handoff_2026-12-30e_*.md) start in parallel with you; stay inside your own task.
