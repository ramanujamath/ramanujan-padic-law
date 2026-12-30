# Wave 7, task 3: (G_64) — a fresh attack on the Y_p law with the partner-point and duality tools

## Before you start

Check COORDINATION.md. If the wave-5 Y_p agent (brief handoff_2026-12-30e_1_G64_Yp) has posted a TAKING line after its round 9 (10:44 UTC) without a later DONE or STOP, post a NOTE asking whether it is still active, and wait for an answer or 30 minutes before editing the (G_64) block.

## Setting

(G_64), equivalently Conjecture B for L8 at 1/64, is equivalent to one fitted congruence (prop:L8Ypequiv, obs:L8gammasplit), with chi = chi_{-4}(p) and q~2 = (2^{p-1}-1)/p:

    (Y)  Y_p == -q~2/2 + p ( (3/8) q_p(2)^2 - ((1-chi)/2)(1/32) Gamma_p(1/4)^4 )   (mod p^2).

Everything else is proved: X_p == 0, S_B == 0, the Sigma_A and Sigma_B values, Y_p == -q~2/2 mod p.

Rounds 8 and 9 found:
- rem:L8Ypdual: mod p, Y_p is a pairing of partial sums of Ramanujan's level-4 series at 1/9 (2 sqrt3/pi) and of the pi sqrt3 series with squared binomials.
- rem:L8Ypderiv: Y_p = (p-1) 2^{1-p} 3^h D_p(p) exactly, and the law is equivalent to a statement about D(0) + p D'(0); neither piece has a law alone.

## New tools since then

- The *partner-point* method of prop:halfsplitS2direct: evaluate a hard truncated sum through the reflected series at 1/z, then a WZ cut or full-minus-published-half.
- The exact binomial identity of prop:halfsplitRow4: a lower half written as a single sum of squared Pochhammer differences E_s = C(p/2,s) - C(p/2,p-s).
- Terminating WZ pairs cut at (p-1)/2 (prop:halfsplitWZ, lem:halfsplitWZ12).

## Task

1. **Apply the reflection** j -> h+1-j (or the quarter-range analogue) to the two pairings of rem:L8Ypdual. Does Y_p become a sum over the partner series at 9 (the "divergent" partners of the 1/9 level-4 series)? Test whether the partner sums have mod-p^2 laws.
2. **Look for an exact binomial identity for Y_p** of the prop:halfsplitRow4 type, or a contiguous identity relating D_p(x) at x and x+1.
3. **Prove (Y),** or reduce it to one congruence with its own law and state precisely what blocks it.

## Deliverables

- `scripts/L8_micro/g64_Ypartner.py` plus its output.
- Material after rem:L8Ypderiv.
- If (Y) is proved, follow the end-to-end protocol of brief handoff_2026-12-30e_1_G64_Yp (state (G_64) as a theorem, propagate it to open.tex, intro.tex and the abstract, and post a NOTE for an audit).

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
