# Wave 3, task 2: (C_hi) through its negative-z siblings

## Setting

(C_hi) mod p at 1/8748 is the congruence
    Sigma = sum_{n<h} (11+18n) b_n (-1/80)^n == -48 q2 + 216 q3 - 120 q5 (mod p),
    b_n = (5/6)_n (7/6)_n n!/(3/2)_n^3.
It gives the p^2 digit of T_hi (rem:leg8748Chi, obs:leg8748Shi2, prop:leg8748Thi in `sec/digits.tex`).

What wave 2 found:
- It is proved that Sigma is a short sum over n < p/6, and that it is an invariant of an inhomogeneous solution class.
- Contiguity in a parameter fails: the recurrence has order 3 with no hypergeometric solution.

Wave 2 also reported this pattern (in COORDINATION.md, not yet in the paper):
- The p^2 digit of T_hi/(a chi p^2) has a pure Fermat-quotient law at every negative-z point tried:
  - s=1/3: -1/80, -1/16, -9/16, -1/3024;
  - s=1/4: -1/4, -1/48.
- In each case the basis is {q(1/|z|), q2, q3}, with no q of the primes of 1-z alone.
- No such law holds at any positive z tried: s=1/3: 1/2, 2/27, 4/125; s=1/4: 1/81.

tab:halfsplit agrees: the 9 rows that need quadratic logs are the positive-z rows.

## Task

1. **Tabulate** that pattern exactly, in the T_hi normalization, for all rows of the main table with z < 0 and s = 3, 4. Give each law with its coefficients. Look for a closed formula for the p^2 digit in terms of z and s; a guess of the shape c_s(z) q_p(1/|z|) plus fixed q2, q3 terms would be a good start.
2. **Prove the law at a sibling with a WZ pair.** At -1/16 and -9/16 (s = 1/3), Guillera's WZ pairs exist (recovered by `scripts/wz_scan/wzg2.c`). Do it through the reflected sum (as in prop:leg8748Thi), with the WZ boundary terms evaluated mod p. Identify which step needs the pair and which steps are uniform in z.
3. **Try to transfer the uniform part to -1/80.** Ideally, write Sigma(z) for general negative z as the uniform part plus a term that vanishes, or is computable, without a WZ pair. If it can't be done, say precisely which step is z-specific.

## Deliverables

- `scripts/leg54_8748_Chi_negz.py` plus its output.
- A remark or proposition after rem:leg8748Chi with the table and whatever is proved.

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
- Read the 2026-12-30 entries in `COORDINATION.md` first: five agents worked today on 1/8748 (lem:leg8748refl, prop:leg8748Thi with (C_hi), lem:leg8748LO, lem:leg8748LOv, prop:leg8748LO2 with (delta), prop:leg8748Shi2, lem:leg8748s1, obs:leg8748Shi2 with D2, rem:leg8748Thi, rem:leg8748Shiloc) and on the twin at 1/326700 (obs:legarchtwins, now five of five). Since then a second wave ran (notes/handoff_2026-12-30b_*.md; results: rem:leg8748Chi, prop:L8gammasplit, prop:L8SigmaA, cor:Efrome, lem:halftop, obs:halfsplit, tab:halfsplit, audit roadmap). The (G_64) agent may still be running: leave the (G_64) block alone. Four agents of the third wave (notes/handoff_2026-12-30c_*.md) start in parallel with you; stay inside your own task.
