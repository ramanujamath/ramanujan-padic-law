# Wave 6, task 1: which of the 36 mod-p^4 laws are already proved elementarily? (literature table for the main paper)

## Why

The main paper (`manuscript/main.tex`, Thm 1.1, tab:series) proves S_p == B chi(p) p + c p^3 L(3-p,chi) mod p^4 for 36 rational Ramanujan series through the syntomic Eisenstein class. Some rows were proved earlier by elementary means: WZ, hypergeometric transformations, q-analogues. Today's agents found:
- Row 1: Sun, Illinois J. Math. 56 (2012), both truncations of van Hamme (4k+1) mod p^4.
- Row 4: Sun's Conjecture 5.1(ii), the full (42k+5) law mod p^4. Mao–Zhang (Ramanujan J. 50 (2019), arXiv:1511.05553) say it was solved by D.-W. Hu and G.-S. Mao (Ramanujan J. 42 (2017) 713–723). Not yet opened; see the NOTE in COORDINATION.md.
- Long (PJM 2011) and Mao (Acta Math. Sin. 2024) for half sums of Rows 2 and 3.

The main paper was rejected by The Ramanujan Journal as "not broad enough" and is going to the Israel Journal of Mathematics. An accurate, complete account of prior results per row strengthens its introduction and avoids overclaiming novelty.

## Task

1. **For each of the 36 rows,** search the literature for a published proof of the full congruence mod p^4 (with the p^3 L-value or E_{p-3}/B_{p-2,chi} term), mod p^3, or mod p^2. Record per row:
   - the best published modulus;
   - the method;
   - the exact statement;
   - whether its constant agrees with c in tab:series (convert E_{p-3}, B_{p-2}(1/3) etc. to L(3-p,chi) and check numerically at 19 <= p < 400 with a script).
   
   Use the sci-core-lit-review skill: open every paper, check DOIs, and cite nothing unopened. Likely sources:
   - Z.-W. Sun's conjecture papers and their solutions (Guo, Mao, Wang, Pan, Hu, Tauraso, Liu, Chen);
   - Guo–Zudilin creative microscoping and its sequels;
   - Long–Ramakrishna;
   - Swisher;
   - He Bing;
   - Chan–Long–Zudilin;
   - Osburn–Zudilin;
   - the 2024–2026 arXiv literature.
2. **Write `notes/literature/prior_results_36.md`:** a table with columns Row | series | best prior modulus | reference | method | constant matches? Add a short paragraph listing rows where the main paper's mod-p^4 result is (as far as the search finds) new, and rows where it re-proves a known result.
3. **Propose (don't apply) a revised "prior results" paragraph** for the introduction of `manuscript/main.tex`, and a revised table column if useful, in `notes/main_intro_prior_results_draft.md`. The author decides; do not edit main.tex.

## Deliverables

- The two notes files.
- `scripts/prior_results_check.py` plus its output, checking each published statement numerically.
- No edits to the manuscripts.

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
- Read all 2026-12-30 entries in `COORDINATION.md` first. Four waves of agents worked today: on 1/8748 (lem:leg8748refl, prop:leg8748Thi with (C_hi), lem:leg8748LO, lem:leg8748LOv, prop:leg8748LO2, prop:leg8748Shi2, lem:leg8748s1, obs:leg8748Shi2, rem:leg8748Thi, rem:leg8748Chi, rem:leg8748Chinegz); on (G_64) (prop:L8SAred, obs:L8SAX, rem:L8SAXround, prop:L8gammasplit, prop:L8SigmaA, obs:L8gammasplit); on (E) for (17,6,72) (cor:Efrome, bound 2*10^6); and on the half-split survey (lem:halftop, lem:halfmid, obs:halfsplit, tab:halfsplit, lem:s2refl, prop:halfsplitS2, rem:halfsplitS2, obs:halfquad, obs:halfsplitL1, tab:halfsplitL1). Wave 4 then added prop:halfsplitGZ (Row 12), prop:halfsplitWZ (Row 11), prop:L8Ypequiv, rem:L8Xalg, lem:L8XWZ, prop:L8Xproved and prop:L8SBproved (X_p == 0 and S_B == 0 proved), plus a second audit. Running in parallel with you: the two AG-free agents (notes/handoff_2026-12-30f_*.md: Row 4 after rem:halfsplitWZrows; Rows 2, 3 after rem:halfsplitS2), possibly the (G_64) Y_p agent (the (G_64) block after rem:L8Ypround), and the three wave-6 agents (notes/handoff_2026-12-30g_*.md). prop:halfsplitWZ now proves Row 11's half laws mod p^4 and is the template for cutting a WZ pair at (p-1)/2; stay inside your own task.
