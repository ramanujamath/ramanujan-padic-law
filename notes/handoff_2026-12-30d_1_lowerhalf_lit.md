# Wave 4, task 1: turn published lower-half supercongruences into proved half laws (Rows 5–36)

## Setting

The half-split survey (obs:halfsplit, tab:halfsplit, obs:halfquad, obs:halfsplitL1, tab:halfsplitL1 in `sec/digits.tex`) has fitted laws for both halves S_lo (k <= h = (p-1)/2) and S_hi (k > h) of most of the 36 rational Ramanujan series of the main paper (`manuscript/main.tex`, tab:series). By the main paper's theorem, the two half laws are equivalent: S_lo + S_hi = S_p is known mod p^4.

Rows 1–4 are now proved (prop:halfsplitS2). Rows 2 and 3 were done by citing published congruences for the lower half:
- Long, PJM 249 (2011), Thm 3;
- Mao, Acta Math. Sin. 40 (2024).

The literature has many supercongruences stated for the half truncation sum_{k<=(p-1)/2}, or for sum_{k<=(p-1)/s}, which equals the half sum mod p^3 when p^? divides the remaining terms (check this with lem:halftop's valuation pattern). Sources include Guo–Zudilin's q-analogue method, Guo's "creative microscoping", Long–Ramakrishna, Liu, Wang, Mao, Sun and Swisher, many of them mod p^3, some mod p^4.

## Task

1. **Literature sweep, row by row.** For every row 5–36, find any published proof of a congruence for S_lo (or for a truncation that lem:halftop/lem:halfmid relate to S_lo) mod p^3 or p^4.
   - Use the sci-core-lit-review skill: open each paper, record its exact statement, hypotheses and prime range, and check DOIs.
   - Keep a table in `notes/literature/halfsplit_lowerhalf_lit.md`.
2. **Convert each hit into a proved statement.** For each row with a mod-p^4 lower-half result, conclude the upper-half law as a theorem, as prop:halfsplitS2 does for Row 2.
   - A mod-p^3 result proves the p^2 digit of S_hi only. Record it as such; that is still new for rows with s >= 3.
   - Verify numerically, at 19 <= p < 400, that the published statement agrees with the fitted half law (it is easy to mis-transcribe a constant).
3. **Optionally, try Guo's microscoping yourself** for one row with s = 3 (for example Row 9, z = -1/16, or Row 13, z = -1/48) to get the half sum mod p^3. That would be the first s >= 3 upper-half p^2 law proved in the paper.

## Deliverables

- `scripts/halfsplit_lit_check.py` plus its output (published statements versus fits).
- A proposition (or one per family) right after prop:halfsplitS2 / rem:halfsplitS2, listing the rows whose half laws (or p^2 digits) become theorems.
- The "proved" marks in tab:halfsplit and tab:halfsplitL1 updated accordingly.
- New bibliography entries, all opened and with DOIs.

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
- Read all 2026-12-30 entries in `COORDINATION.md` first. Four waves of agents worked today: on 1/8748 (lem:leg8748refl, prop:leg8748Thi with (C_hi), lem:leg8748LO, lem:leg8748LOv, prop:leg8748LO2, prop:leg8748Shi2, lem:leg8748s1, obs:leg8748Shi2, rem:leg8748Thi, rem:leg8748Chi, rem:leg8748Chinegz); on (G_64) (prop:L8SAred, obs:L8SAX, rem:L8SAXround, prop:L8gammasplit, prop:L8SigmaA, obs:L8gammasplit); on (E) for (17,6,72) (cor:Efrome, bound 2*10^6); and on the half-split survey (lem:halftop, lem:halfmid, obs:halfsplit, tab:halfsplit, lem:s2refl, prop:halfsplitS2, rem:halfsplitS2, obs:halfquad, obs:halfsplitL1, tab:halfsplitL1). Three wave-4 agents (notes/handoff_2026-12-30d_*.md) start in parallel with you; stay inside your own task.
