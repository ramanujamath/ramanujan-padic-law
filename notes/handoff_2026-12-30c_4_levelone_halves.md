# Wave 3, task 4: half-split survey for the level-one series (Rows 26–36, Chudnovsky included)

## Setting

obs:halfsplit and tab:halfsplit (`sec/digits.tex`) cover Rows 1–25 of the main table (`manuscript/main.tex`, Table tab:series). The level-one series s = 6, Rows 26–36, have the (1/2)(1/6)(5/6) coefficients, a_k = (6k)!/((3k)! k!^3) up to powers. They were not surveyed. Note:
- Their L-value constant c is a CM value of a non-modular Eichler integral (main paper, thm:l1:intro).
- Exceptional primes: p = 13 for Row 35, p = 17 for Row 36 (Chudnovsky).

## Task

1. **Valuation pattern.** Extend lem:halftop to s = 6: the p-adic valuation pattern of a_k for h < k < p (ranges cut at p/6, p/3, p/2, 2p/3, 5p/6), and the top-range reflection a_{p-j} == -mu_6 p^3/(j^3 a_j). Prove whatever extends directly. lem:leg8748refl and lem:halftop have the method.
2. **Survey** Rows 26–36 exactly as `scripts/halfsplit_survey.py` does Rows 1–25: S_hi's p^2 and p^3 digits mod p^4 at admissible primes 19 <= p < 1200 (or fewer if large z-denominators make it slow; state the range). Use the same basis type, with the S-units of each row; the level-one z have large prime factors (for example 640320^3).
3. **Tabulate**, as tab:halfsplit does:
   - which rows have half laws;
   - whether the L-value sits in the upper half;
   - what moves between the halves;
   - whether quadratic logarithms are needed (compare z > 0 versus z < 0).

## Deliverables

- `scripts/halfsplit_levelone.py` plus its output.
- A short continuation of obs:halfsplit (or a new observation right after tab:halfsplit) with a table for Rows 26–36. Replace "The level-one series (Rows 26–36) were not surveyed" accordingly.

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
