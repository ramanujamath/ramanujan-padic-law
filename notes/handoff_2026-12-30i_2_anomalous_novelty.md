# Wave 8, task 2: novelty check for the anomalous paper against Cohen–Guillera, Sun's lists and recent work

## Why

Wave 6 found that Cohen–Guillera (arXiv:2101.12592, "Rational hypergeometric Ramanujan identities for 1/pi^c: survey and generalizations") already state, as observations, the mod-p^4 laws of the main paper. The anomalous paper (`manuscript/journal/anomalous_series.tex`, about 650 pages) studies Apéry-like / Legendre-type / sporadic series for 1/pi whose p^4 law "fails" in the naive form.

Its main claims include:
- Conjectures A and B and their proved cases (thm:L8conjB, thm:legconjB, thm:conjBdual, thm:leg576N, ...);
- the anomalous table (sec/anomalous_table.tex);
- the T_1 / companion laws;
- the second-digit laws.

Cohen–Guillera's "generalizations", Sun's open-conjecture lists (arXiv:0911.5665 and his later lists), Chan–Cooper, Almkvist–van Straten–Zudilin, Osburn–Straub–Zudilin and recent arXiv work may already state some of these, as conjectures or observations.

## Task

1. **Read Cohen–Guillera in full** (sci-core-lit-review skill), especially the sections on non-hypergeometric (Apéry-like, sporadic) series and on p-adic congruences. For every series and congruence there that overlaps the anomalous paper, record its statement and how it compares (same, weaker, stronger, different constant). Check numerically at 19 <= p < 400 with a script.
2. **Scan Sun's conjecture lists** for congruences involving the sequences of the anomalous paper (Apéry-like and sporadic sequences, Domb, Almkvist–Zudilin, Zagier's sporadic sequences, Legendre-type sums), mod p^3 and p^4, and for their companion or second-digit forms. Record matches.
3. **Check** the other sources named above, and 2024–2026 arXiv, for the anomalous series and their p-adic laws.
4. **Write `notes/literature/anomalous_prior_results.md`:** a table (paper | statement | our label | relation), and a short list of the anomalous paper's claims that need a citation or a reworded novelty sentence.
5. **Apply the needed citations and minimal rewordings** in `sec/intro.tex`, `sec/open.tex`, the abstract and the bibliography of the anomalous paper. Leave the statements themselves unchanged, and don't edit regions claimed by other agents (see COORDINATION.md).

## Deliverables

- The note, `scripts/anomalous_prior_check.py` plus its output, and edits limited to intro, abstract, open problems and bibliography.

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
