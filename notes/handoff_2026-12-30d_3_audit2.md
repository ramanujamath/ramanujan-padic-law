# Wave 4, task 3: second audit — waves 2 and 3 (half-split material, (G_64), (E), (C_hi) remarks)

## Setting

Since the first audit (commit 2803721), waves 2 and 3 added:
- lem:halftop (now s = 2, 3, 4, 6), lem:halfmid, obs:halfsplit, tab:halfsplit, lem:s2refl, prop:halfsplitS2, rem:halfsplitS2, obs:halfquad, obs:halfsplitL1, tab:halfsplitL1;
- prop:L8SAred, obs:L8SAX, rem:L8SAXround, prop:L8gammasplit, prop:L8SigmaA, rem:L8invbinom, obs:L8gammasplit;
- cor:Efrome, with the (E) bound raised to 2*10^6 throughout;
- rem:leg8748Chi, rem:leg8748Chinegz;
- bibliography entries SunVHM, LongPJM, MaoActa, and the corrected author of Tau10.

The paper is 636 pages and builds with 0 errors.

## Task (no new mathematics; correctness and coherence)

1. **Citations behind proofs.** prop:halfsplitS2 proves (U2)–(U4) by citing Long (PJM 249, 2011, Thm 3), Sun (Internat. J. Math. 26, 2015, Thm 1.4 (1.14)) and Mao (Acta Math. Sin. 40, 2024). prop:L8SigmaA cites Sun (1.2).
   - Open each paper (sci-core-lit-review skill) and confirm that the cited statement is exactly what is used: same sum, range, prime conditions and modulus. Check the DOIs and the bibliography entries.
   - Report any mismatch in COORDINATION.md and in a `% AUDIT:` comment. Fix it only if the fix is certain.
2. **Re-run the scripts.** Re-run every script cited by the labels above at its default range, and confirm the stated counts against `data/anomalous/outside/`. The C/OpenMP R_p run up to 2*10^6 is the exception: re-run only up to 10^5 and check that it agrees with the stored output there.
3. **Read the proofs line by line.** Cover lem:halftop (s = 6 extension), lem:halfmid, lem:s2refl, prop:halfsplitS2, prop:L8SAred, prop:L8gammasplit, prop:L8SigmaA and cor:Efrome. Flag gaps; don't rewrite silently.
4. **Coherence.**
   - Check that "proved" and "fitted" are used consistently in obs:halfsplit, tab:halfsplit, obs:halfquad, tab:halfsplitL1 and the 1/8748 roadmap.
   - Update the roadmap at the start of the 1/8748 block and the half-split material so a reader sees what is a theorem: Rows 1–4 half laws, lem:halftop, lem:halfmid, LO == -chi p mod p^2, and the (G_64) reduction.
   - Bring `sec/open.tex` ("What is open, in brief") and `sec/intro.tex` up to date: (G_64) reduced to (X) and (Y), (E) to 2*10^6, the half-split results.
5. Check that there are no duplicated or contradictory statements between obs:halfquad item (3) and obs:halfsplit item (1) about where the L-value sits (Row 12 convention).

## Deliverables

- Commits with a precise DONE line, and a clean build (0 errors, no undefined references).
- Do your edits in short windows. The other two wave-4 agents edit the (G_64) block (task 2) and the area after prop:halfsplitS2 plus the two tables (task 1); leave those to them, and coordinate in COORDINATION.md.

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
