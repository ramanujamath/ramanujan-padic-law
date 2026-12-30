# AG-free task 1: Row 4 (42k+5) — the lower half mod p^4 by a WZ cut, giving a full law without algebraic geometry

## Goal

Row 4 of the main paper (`manuscript/main.tex`, tab:series):

    S_p = sum_{k<p} (42k+5) a_k 64^{-k},   a_k = C(2k,k)^3/64^k,
    S_p == 5 (-1/p) p - 2 p^3 L(3-p, chi_{-4}) = 5(-1/p)p - p^3 E_{p-3}   (mod p^4)   [Jha, Thm 1.1; c = -2].

In prop:halfsplitS2 (`sec/digits.tex`):
- The **upper half** S_hi == -2 p^3 L(3-p,chi_{-4}) mod p^4 is proved **without** [Jha]: (U3) by the reflection lem:s2refl plus Sun's congruence (Internat. J. Math. 26 (2015), Thm 1.4 (1.14)), and lem:halftop(c).
- The **lower half** S_lo = sum_{k<=(p-1)/2} (42k+5) a_k 64^{-k} == 5(-1/p) p mod p^4 is so far obtained only as S_p - S_hi, using [Jha].

If the lower half is proved directly, then S_p = S_lo + S_hi gives the full Row 4 law mod p^4 from elementary inputs alone (Sun, WZ, Morley/Lehmer/Jacobsthal-type congruences).

## Task

1. **Scout first** (sci-core-lit-review skill). Is the full congruence sum_{k<p} (42k+5) C(2k,k)^3/4096^k == 5(-1/p)p + c' p^3 E_{p-3} mod p^4, or its half sum, already proved in the literature?
   - Check Guillera, Zudilin ("Ramanujan-type supercongruences", J. Number Theory 2009, which does 42k+5 mod p^3), Sun, Guo (creative microscoping and its sequels), Mao, Long–Ramakrishna, and Wang and Pan.
   - Record what you find in `notes/literature/row4_42k5.md`, opening each paper and checking the DOI.
   - If a mod-p^4 proof exists, the goal becomes a short new proof plus a citation; say so plainly.
2. **Prove S_lo mod p^4 by cutting a WZ pair at h = (p-1)/2,** following prop:halfsplitWZ (Row 11) step by step:
   - Take Guillera's WZ pair for (42k+5)/4096 (the one Zudilin uses for the mod-p^3 proof). Verify the WZ relation symbolically; note that Zudilin's printed G had a factor-2 misprint for Row 11.
   - Sum over 0 <= n <= h and 1 <= k <= K to get an exact identity S_lo = (corner term) + (boundary sum).
   - Evaluate both mod p^4 with Lehmer's H_h mod p^2, Morley's congruence, Jacobsthal (C(ap,bp) mod p^3), and odd-harmonic reflections.
   - If the pair does not terminate in a usable way, try the reflected or contiguous pairs, as in lem:L8XWZ and lem:L8mirrorWZ.
3. **Conclude.** If it works, state a theorem: the full Row 4 law mod p^4 from elementary inputs. Add a remark that Rows 1 (Sun) and 4 then have AG-free proofs mod p^4.
4. **Check** every step numerically, in exact arithmetic, at all primes 5 <= p < 400.

## Deliverables

- `scripts/halfsplit_wz_row4.py` plus its output.
- A proposition right after prop:halfsplitWZ / rem:halfsplitWZ in `sec/digits.tex`.
- One clause in the half-split roadmap paragraph, `sec/intro.tex` and `sec/open.tex`, only if proved.
- Wave-5 task 2 also works after prop:halfsplitWZ: coordinate in COORDINATION.md and put your block after theirs, or announce first.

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
- Read all 2026-12-30 entries in `COORDINATION.md` first. Four waves of agents worked today: on 1/8748 (lem:leg8748refl, prop:leg8748Thi with (C_hi), lem:leg8748LO, lem:leg8748LOv, prop:leg8748LO2, prop:leg8748Shi2, lem:leg8748s1, obs:leg8748Shi2, rem:leg8748Thi, rem:leg8748Chi, rem:leg8748Chinegz); on (G_64) (prop:L8SAred, obs:L8SAX, rem:L8SAXround, prop:L8gammasplit, prop:L8SigmaA, obs:L8gammasplit); on (E) for (17,6,72) (cor:Efrome, bound 2*10^6); and on the half-split survey (lem:halftop, lem:halfmid, obs:halfsplit, tab:halfsplit, lem:s2refl, prop:halfsplitS2, rem:halfsplitS2, obs:halfquad, obs:halfsplitL1, tab:halfsplitL1). Wave 4 then added prop:halfsplitGZ (Row 12), prop:halfsplitWZ (Row 11), prop:L8Ypequiv, rem:L8Xalg, lem:L8XWZ, prop:L8Xproved and prop:L8SBproved (X_p == 0 and S_B == 0 proved), plus a second audit. Wave-5 agents (notes/handoff_2026-12-30e_*.md) and two AG-free agents (notes/handoff_2026-12-30f_*.md) run in parallel with you. prop:halfsplitWZ now proves Row 11's half laws mod p^4 and is the template for cutting a WZ pair at (p-1)/2; stay inside your own task.
