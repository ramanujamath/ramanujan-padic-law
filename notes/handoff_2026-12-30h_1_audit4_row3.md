# Wave 7, task 1: audit of the AG-free results, and the novelty of the Row 3 law

## Setting

Two agents just proved, from elementary inputs (no syntomic/AG input from [Jha]):
- prop:halfsplitRow4, rem:halfsplitRow4: an exact formula for Row 4's lower half, (K.2) mod p^4 and mod p^6, and with (U3) the full Row 4 law.
- prop:halfsplitS2direct, rem:halfsplitS2direct: (U2) and (U4) via the "partner points" z = 4 (a Guillera–Zudilin pair cut at (p-1)/2) and z = -8 (a CXH pair, Mao's lower half).

Together these give full and half laws mod p^4 for Rows 1–4 from elementary inputs. The agent states that the Row 3 law

    sum_{k<p} (6k+1) C(2k,k)^3 / (-512)^k == (-2/p) p + p^3 L(3-p, chi_{-8})   (mod p^4)

was *not found in the literature*. If true, it is a genuinely new elementary theorem.

New bibliography entries: MaoZhang, MaoWZ, GZdiv. Hu–Mao was cited without being opened.

## Task

1. **Read every proof** in prop:halfsplitRow4, prop:halfsplitS2direct and lem:s2refl line by line:
   - re-derive both WZ certificates symbolically (sympy);
   - check the termwise steps (Staver, Morley, Wolstenholme, the H^(3), H^(4) congruences);
   - check the conversion E_{p-3}(1/4) = 4^{3-p} L(3-p, chi_{-8}).
   
   Flag gaps with `% AUDIT:` and in COORDINATION.md.
2. **Citations.** Open (sci-core-lit-review skill) and match each use:
   - Mao–Zhang Thm 1.2, Mao arXiv:1911.01790 Thm 1.1, the Guillera–Zudilin "divergent" paper (proof of (10)), Sun Sci. China 2011 (1.2)–(1.4), Long PJM, Osburn–Zudilin;
   - Hu–Mao (Ramanujan J. 42, 2017), which no agent has opened yet: confirm it proves the full (42k+5) law.
   
   Fix the bibliography entries and DOIs.
3. **Novelty of the Row 3 full law.** Search specifically for sum_{k<p}(6k+1)C(2k,k)^3/(-512)^k mod p^4: Sun's conjectures (Sci. China 2011 Conj 5.1, "Open conjectures on congruences" arXiv:0911.5665), Mao and coauthors, Guo, Wang–Pan, Liu, Tauraso, Chen–Xia, and 2024–2026 arXiv. Report clearly:
   - published (and where);
   - conjectured but unproved;
   - or not found.
   
   Also check whether the main paper (`manuscript/main.tex`, subsec:literature) should list Row 3 (Mao's half sum mod p^4) and Row 12 (Guo–Zudilin mod p^3). Write a suggestion in `notes/main_intro_prior_results_draft.md` (shared with wave-6 task 1: append a clearly marked section, don't overwrite). Don't edit main.tex.
4. **Re-run** `scripts/halfsplit_s2_direct.py` and `scripts/halfsplit_wz_row4.py` and confirm the stored outputs.

## Deliverables

- Commits with a precise DONE line, and a clean build.
- Edits limited to the AG-free block (prop:halfsplitS2 .. rem:halfsplitRow4), the bibliography and AUDIT comments.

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
