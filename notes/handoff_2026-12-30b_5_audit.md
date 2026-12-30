# Handoff 5: consistency audit of the 2026-12-30 additions (1/8748 block, twins, intro and open problems)

## Setting

Today about ten agent rounds edited `sec/digits.tex` in parallel around rem:rhoall(3) and obs:legarchtwins. The paper is now 619 pages. New labels:
- lem:leg8748refl, prop:leg8748Thi, rem:leg8748Thi
- lem:leg8748LO, obs:leg8748LO, lem:leg8748LOv, lem:leg8748K, lem:leg8748Sigma, prop:leg8748LO2, obs:leg8748delta
- prop:leg8748Shi2, lem:leg8748s1, obs:leg8748Shi2, rem:leg8748Shiloc

Also: rem:L8T1genfun, rem:leg8748Eroute, rem:Yhatresidue, and the updated obs:legarchtwins (five of five).

## Task (no new mathematics; correctness and coherence)

1. **Re-run every script** cited by these labels, at its default range. Confirm the stated counts ("118/118", "71/71", "75/75", "127/127", "161/161", "88/88", ...) against the outputs in `data/anomalous/outside/`. Fix any count or file name that disagrees. Do not change any law.
2. **Read the whole 1/8748 block in order.** Then:
   - Remove duplicated statements, or merge them with cross-references, keeping every result and its proof.
   - Make sure each displayed law is labeled proved or fitted correctly, and that "equivalent to" claims cite the proofs that make them equivalent (for example: (C_hi), D2, (delta), the p^2 term of LO).
   - Check that the closing sentence of the "Two facts organize it" paragraph matches what is now proved.
   - Add a short roadmap paragraph at the start of the block: what is proved, what is fitted, and how (C_hi), D2 and (delta) relate.
3. **Check the internal proofs line by line,** above all lem:leg8748refl(2), prop:leg8748Thi(2), lem:leg8748s1 and lem:leg8748LO(b)–(c), and the Lehmer-type harmonic values used. Report any gap in COORDINATION.md and in a `% AUDIT:` comment next to it rather than silently rewriting a proof. Fix a gap yourself only if the fix is short and certain.
4. **Update `sec/open.tex` ("What is open, in brief") and `sec/intro.tex`** for today's results:
   - the Row 10 good-side law at 1/8748 is a theorem (cited from [Jha]);
   - the reflection lemma and the reduction of T_hi to (C_hi);
   - LO == -chi p mod p^2;
   - the archimedean twins, five of five.
   Keep it short and factual. Mention which items other agents are working on now (briefs notes/handoff_2026-12-30b_*.md), but don't claim their results.
5. Check that the bibliography entries added today (GuilleraRogers and any others) are complete and that their DOIs resolve.

## Deliverables

- One or two commits with a precise COORDINATION.md DONE line listing what changed.
- A clean build with no undefined references (`grep -i undefined anomalous_series.log` is empty).
- Coordinate with the other five agents: edit the 1/8748 block early, in one short window, pull first, and push quickly. Leave the paragraphs that the other briefs name to those agents if they have already started there (check `git log`).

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
- Read the 2026-12-30 entries in `COORDINATION.md` first: five agents worked today on 1/8748 (lem:leg8748refl, prop:leg8748Thi with (C_hi), lem:leg8748LO, lem:leg8748LOv, prop:leg8748LO2 with (delta), prop:leg8748Shi2, lem:leg8748s1, obs:leg8748Shi2 with D2, rem:leg8748Thi, rem:leg8748Shiloc) and on the twin at 1/326700 (obs:legarchtwins, now five of five). Five new agents start in parallel with you (briefs notes/handoff_2026-12-30b_*.md); stay inside your own task.
