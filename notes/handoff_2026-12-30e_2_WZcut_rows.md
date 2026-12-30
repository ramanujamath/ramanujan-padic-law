# Wave 5, task 2: WZ pairs cut at (p-1)/2 — more rows with proved half laws

## Setting

Half-split material: the roadmap paragraph "The two halves of the series of [Jha]" before lem:halftop, then lem:halftop, lem:halfmid, obs:halfsplit, tab:halfsplit, prop:halfsplitS2, prop:halfsplitGZ, prop:halfsplitWZ, rem:halfsplitWZ, obs:halfsplitL1 and tab:halfsplitL1.

Proved so far:
- Rows 1–4: full half laws mod p^4.
- Row 12: P_2 = 0 (Guo–Zudilin).
- Row 11: P_2 = -q_2, from Zudilin's *terminating* WZ pair, by S_hi = sum_{h<n<p} F(n,h) + sum_k (G(p,k) - G(h+1,k)) and G(h+1,k)/p^2 == (-1)^{h+1}/(2(h+1-k)).

Row 13's Guillera pair does not terminate and gives nothing (rem:halfsplitWZ). The literature sweep (`notes/literature/halfsplit_lowerhalf_lit.md`) found no further published half results.

## Task

1. **Inventory of WZ pairs.** For every row 5–36, list the known WZ pairs (Guillera, Zudilin, Ekhad–Zeilberger, Chu, Au's seeds) and whether each terminates in the sense used for Row 11. Search with `scripts/wz_scan/wzg2.c` where no pair is published. Cite only papers you have opened.
2. **Cut each terminating pair at (p-1)/2** as for Row 11. That proves the p^2 digit P_2 of the upper half; compare with tab:halfsplit and tab:halfsplitL1.
3. **Attempt the p^3 digit for Row 11 and Row 12** (and any new row): track the boundary terms to p^3 and see whether they produce the fitted P_3 and L-value. This would be the first s >= 3 row with a full half law.
4. **For non-terminating pairs,** check whether a contiguous or reflected pair terminates. The (G_64) rounds 6–7 found such terminating pairs for 1/9 series (lem:L8XWZ, lem:L8mirrorWZ); use them as a model.

## Deliverables

- `scripts/halfsplit_wz_rows.py` plus its output.
- New propositions after prop:halfsplitWZ.
- Updated tab:halfsplit / tab:halfsplitL1 captions and marks, and one clause in the roadmap paragraph.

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
