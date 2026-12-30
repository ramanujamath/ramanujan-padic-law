# Wave 7, task 2: AG-free full laws beyond s = 2 — reflection and partner points for s = 3, 4

## Setting

The s = 2 programme is complete: Rows 1–4 have full and half laws mod p^4 from elementary inputs. The mechanism (`sec/digits.tex`):
- the upper half is p^3 times a truncated upside-down series (lem:halftop);
- the reflection j -> h+1-j pairs a series at z with a "partner" series at 1/z (lem:s2refl), so the upper half at z equals the upper half of the partner;
- the partner's upper half is evaluated by a WZ pair cut at (p-1)/2, or by full sum minus a published lower half (prop:halfsplitS2direct);
- the lower half comes from a WZ cut or an exact binomial identity (prop:halfsplitWZ for Row 11, prop:halfsplitRow4).

For s = 3, 4 the upper half also has a middle range p/s < k <= h (lem:halfmid: its p^2 digit is a truncated Clausen square). Row 11 (s = 4) has an AG-free *lower* half (prop:halfsplitWZ), but its upper half still uses [Jha]. Its full law is Mao–Wen (elementary), so Row 11's upper half is in fact elementary by subtraction. Use this as the calibration case.

## Task

1. **Generalize lem:s2refl to s = 3, 4.** Find the analogue of the reflection j -> h+1-j (or j -> J+1-j, J = floor(p/s)) on the top range p - J <= k < p and on the middle range. Which z <-> z' does it pair? Expect the Clausen / quadratic-transformation partners of obs:halfquad, and the duality of rem:halfsplitS2(2).
2. **Calibrate on Rows 11 and 12.** Re-derive Row 11's upper half from the partner side, and see whether Row 12's upper half (P_2 = 0 proved; p^3 digit fitted; wave-6 task 2 is on its lower half) becomes elementary.
3. **Try one new row** with a known WZ pair (Guillera's pairs for Rows 5, 6, 9, 13 [Gui09]; inventory in rem:halfsplitWZrows). Goal: the first full mod-p^4 law for an s = 3 row from elementary inputs. Check the novelty of any such law against the literature (sci-core-lit-review skill).

## Deliverables

- `scripts/halfsplit_s34_refl.py` plus its output.
- A new block after obs:halfsplitL1/tab:halfsplitL1 (announce in COORDINATION.md first), with a lemma for the reflection and propositions for what is proved.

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
