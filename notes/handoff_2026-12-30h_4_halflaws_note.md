# Wave 7, task 4: draft a standalone short paper on half laws (for the author to decide)

## Why

The half-split material in `sec/digits.tex` has become a self-contained story with theorems. In the 650-page anomalous manuscript it is buried. The author may want a short separate paper. This task produces a **draft only**, in its own folder; the author decides whether to use it.

The material:
- **Proved:**
  - lem:halftop (valuation pattern; top range = p^3 times a truncated upside-down series, s = 2, 3, 4, 6);
  - lem:halfmid (middle range = truncated Clausen square);
  - lem:s2refl (reflection and duality z <-> 1/z);
  - Rows 1–4 full and half laws mod p^4 from elementary inputs: prop:halfsplitS2, prop:halfsplitS2direct, prop:halfsplitRow4. This includes the Row 3 law sum_{k<p}(6k+1)C(2k,k)^3/(-512)^k == (-2/p)p + p^3 L(3-p,chi_{-8}) mod p^4, apparently new; wave-7 task 1 is checking the literature.
  - Row 11 half laws mod p^4 (prop:halfsplitWZ), Row 12 P_2 = 0 (prop:halfsplitGZ, lem:halfsplitWZ12, prop:halfsplitWZ12p2).
- **Fitted (conjectures):** tab:halfsplit and tab:halfsplitL1, i.e. the half laws for the other rows, and the pattern that the L-value lives in the upper half; obs:halfquad (quadratic logarithms).
- **Context:** the Guillera–Rogers upside-down correspondence; the archimedean x^3 coefficient of Guillera's extended series (rem:rhoall(3)); the failure of the "usual shape" half congruence outside Rows 1–4 and 12 (rem:halfsplitGZ(2)).

## Task

1. **Write `paper_halflaws/halflaws.tex`** (new folder at the repo root), a self-contained 15–25 page draft:
   - abstract and introduction (the problem, the main theorems, the conjectures);
   - the valuation lemmas;
   - the s = 2 theorems with full proofs;
   - Row 11;
   - a section of conjectures with the tables;
   - the archimedean / Guillera–Rogers discussion;
   - references (only papers opened and checked by the agents; copy the bib entries).
   
   Author: Sumit Kumar Jha, with the affiliation and e-mail used in `manuscript/main.tex`. Add an AI statement at the end, in the form the author uses ("Claude (Anthropic) assisted with mathematical exploration and checking of proofs. The author is responsible for the manuscript."); check main.tex for his current wording and copy it.
2. **Proofs must be complete** and copied or adapted from `sec/digits.tex`, not shortened into claims. Keep "proved" and "conjectured" strictly apart. Cite the scripts in the repo for numerical evidence, as a data-availability statement, not inside proofs.
3. **Wait for wave-7 task 1's novelty verdict** on the Row 3 law before calling it new. Until then write "we could not find this in the literature" in a `% TODO` comment.
4. **Build to PDF** (latexmk) with 0 errors.

## Deliverables

- `paper_halflaws/halflaws.tex` and its PDF, plus a short `paper_halflaws/README.md` (status, what is proved, open TODOs).
- No edits to `manuscript/`.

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
- Read all 2026-12-30 entries in `COORDINATION.md` first. Four waves of agents worked today: on 1/8748 (lem:leg8748refl, prop:leg8748Thi with (C_hi), lem:leg8748LO, lem:leg8748LOv, prop:leg8748LO2, prop:leg8748Shi2, lem:leg8748s1, obs:leg8748Shi2, rem:leg8748Thi, rem:leg8748Chi, rem:leg8748Chinegz); on (G_64) (prop:L8SAred, obs:L8SAX, rem:L8SAXround, prop:L8gammasplit, prop:L8SigmaA, obs:L8gammasplit); on (E) for (17,6,72) (cor:Efrome, bound 2*10^6); and on the half-split survey (lem:halftop, lem:halfmid, obs:halfsplit, tab:halfsplit, lem:s2refl, prop:halfsplitS2, rem:halfsplitS2, obs:halfquad, obs:halfsplitL1, tab:halfsplitL1). Wave 4 then added prop:halfsplitGZ (Row 12), prop:halfsplitWZ (Row 11), prop:L8Ypequiv, rem:L8Xalg, lem:L8XWZ, prop:L8Xproved and prop:L8SBproved (X_p == 0 and S_B == 0 proved), plus a second audit. Running in parallel with you: the three wave-6 agents (notes/handoff_2026-12-30g_*.md: prior results for the 36 series, Row 12 p^3 digit in the block prop:halfsplitWZ12p2, the -1/80 obstruction after rem:leg8748Chinegz) and the four wave-7 agents (notes/handoff_2026-12-30h_*.md). New since wave 5: prop:halfsplitRow4 (Row 4 lower half exactly; (K.2) of Osburn-Zudilin re-proved), prop:halfsplitS2direct (partner points z=4, -8; (U2), (U4) without [Jha]); so Rows 1-4 have full and half laws from elementary inputs, and Row 3's full mod-p^4 law sum_{k<p}(6k+1)C(2k,k)^3/(-512)^k == (-2/p)p + p^3 L(3-p,chi_-8) appears to be new.
