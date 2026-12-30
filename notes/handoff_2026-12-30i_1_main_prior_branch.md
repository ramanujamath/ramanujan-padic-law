# Wave 8, task 1: revise the main paper's "Relation to earlier work" — on a branch, for the author to merge

## Why

Wave 6 found (`notes/literature/prior_results_36.md`, `notes/main_intro_prior_results_draft.md`, `scripts/prior_results_check.py`) that `manuscript/main.tex` overclaims novelty:
- Cohen–Guillera (arXiv:2101.12592, 2021, Sections 6.1 and 8) list the mod-p^4 congruence for all 36 series as an observation, with C_3 = our c in every row.
- Sun conjectured the mod-p^4 law, with our constant, for 16 rows.
- Mod p^3: Guo–Zudilin (Row 12) and Beukers's Thm 1.22 (split primes) are missing.
- Half sums mod p^4: Rows 1 and 11 (Sun 2012), Row 2 (Long), Row 3 (Mao), Row 4 (Osburn–Zudilin).

The formula for c remains new. The paper is about to go to the Israel Journal of Mathematics, so this must be right.

## Task (on a branch — never on main)

1. `git checkout -b main-prior-results` from an up-to-date main. Work only on that branch.
2. **Apply the draft** of `notes/main_intro_prior_results_draft.md` to `manuscript/main.tex`, with judgment:
   - the "Relation to earlier work" subsection;
   - the two sentences of the level-one paragraph;
   - the new bibliography entries.
   Then check the abstract (line ~51–63) and the introduction for any other sentence that claims the *shape* of the law as new, and reword it so the novelty claim is precisely: the proof for all 36 series, mod p^4 for 31 of them, the inert primes mod p^3, and the formulas for c.
3. **Verify before citing,** with the sci-core-lit-review skill:
   - open Hu–Mao (Ramanujan J. 42, 2017; never opened so far) and confirm that it proves the full (42k+5) law;
   - confirm the journal title of MaoWen;
   - check Beukers's theorem numbers against the published ANT version (Thm 1.22 / 1.26 / 1.27 across arXiv versions);
   - check the Cohen–Guillera section numbers.
4. **Build** `manuscript/main.tex` (latexmk, 0 errors, no undefined references).
5. **Push the branch only:** `git push -u origin main-prior-results`. Do not merge, and do not open a PR unless the coordinator says so.
6. Write `notes/main_prior_results_branch.md`: a one-page summary of every changed sentence (old to new), for the author to review.

## Deliverables

- The branch, the summary note, and a COORDINATION.md DONE line naming the branch.
- main stays untouched for `manuscript/main.tex`.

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
- Read all 2026-12-30 entries in `COORDINATION.md` first. Four waves of agents worked today: on 1/8748 (lem:leg8748refl, prop:leg8748Thi with (C_hi), lem:leg8748LO, lem:leg8748LOv, prop:leg8748LO2, prop:leg8748Shi2, lem:leg8748s1, obs:leg8748Shi2, rem:leg8748Thi, rem:leg8748Chi, rem:leg8748Chinegz); on (G_64) (prop:L8SAred, obs:L8SAX, rem:L8SAXround, prop:L8gammasplit, prop:L8SigmaA, obs:L8gammasplit); on (E) for (17,6,72) (cor:Efrome, bound 2*10^6); and on the half-split survey (lem:halftop, lem:halfmid, obs:halfsplit, tab:halfsplit, lem:s2refl, prop:halfsplitS2, rem:halfsplitS2, obs:halfquad, obs:halfsplitL1, tab:halfsplitL1). Wave 4 then added prop:halfsplitGZ (Row 12), prop:halfsplitWZ (Row 11), prop:L8Ypequiv, rem:L8Xalg, lem:L8XWZ, prop:L8Xproved and prop:L8SBproved (X_p == 0 and S_B == 0 proved), plus a second audit. Running in parallel with you: the four wave-7 agents (notes/handoff_2026-12-30h_*.md: audit4 + Row 3 novelty in the AG-free block; AG-free s=3,4 after tab:halfsplitL1; Y_p after rem:L8Ypderiv; the draft paper_halflaws/) and the three wave-8 agents (notes/handoff_2026-12-30i_*.md). Wave 6 found: Row 12 half laws mod p^4 proved (lem:row12FE, prop:row12p3); the -1/80 obstruction survey (rem:leg8748m80); and, in notes/literature/prior_results_36.md, that Cohen-Guillera (arXiv:2101.12592) state the mod-p^4 law for all 36 series as an observation with our constants, Sun conjectured it for 16 rows, and Row 11's half sum mod p^4 is Sun (Illinois J. Math. 2012) Thm 1.2.
