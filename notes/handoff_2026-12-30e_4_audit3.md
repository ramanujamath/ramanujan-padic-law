# Wave 5, task 4: third audit — the wave-4 proofs, and (G_64) end to end

## Setting

Wave 4 proved new results:
- prop:halfsplitGZ (Row 12, citing Guo–Zudilin, Adv. Math. 346, 2019);
- prop:halfsplitWZ (Row 11, citing Zudilin's terminating WZ pair);
- prop:L8Ypequiv;
- lem:L8XWZ and prop:L8Xproved (X_p == 0 mod p^2, so the S_A congruence is a theorem);
- prop:L8SBproved (S_B == 0 mod p), with rem:L8Xalg, rem:L8Xproved, rem:L8SBproved.

Task 1 of this wave may also prove (Y), and with it (G_64).

## Task (no new mathematics; correctness and coherence)

1. **Read every proof above line by line,** including the WZ certificates (re-derive them symbolically, for example with sympy), the termination claims ("vanish unless 3 | p"), and the boundary-term valuations.
   - Open the cited Guo–Zudilin and Zudilin papers (sci-core-lit-review skill) and confirm the cited equations and theorems match the use.
   - Flag gaps with `% AUDIT:` and in COORDINATION.md; fix only if certain.
2. Re-run `scripts/L8_micro/g64_round5.py`, `g64_Xproof.py`, `g64_SBproof.py`, `scripts/halfsplit_wz_row11.py`, `scripts/halfsplit_lit_check.py` and `scripts/halfsplit_row36.py` (the last at a reduced range). Confirm the counts.
3. **(G_64) dependency chain.** Write out the complete chain from the definitions to (G_64) and to Conjecture B at 1/64: which results it uses, with labels, and which, if any, are still fitted.
   - If task 1 proves (Y) during this wave, check the final chain end to end before the abstract, intro and open problems call it a theorem.
   - Put the chain as a short roadmap paragraph at the start of the (G_64) block.
4. Check `sec/open.tex` ("What is open, in brief"), `sec/intro.tex` and the abstract for statements made stale by waves 4 and 5.

## Deliverables

- Commits with a precise DONE line, and a clean build (0 errors, no undefined references).
- Edit in short windows. Coordinate in COORDINATION.md with task 1 (the (G_64) block), task 2 (the half-split block after prop:halfsplitWZ) and task 3 (after rem:Yhatresidue).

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
