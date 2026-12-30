# Wave 6, task 3: escape the -1/80 obstruction — transformations of the Row 10 series

## Setting

Many items at 1/8748 are blocked by one obstruction: an elementary (WZ) proof would need a WZ pair for Ramanujan's series

    sum (9n+1) (1/2)_n (1/3)_n (2/3)_n / n!^3 (-1/80)^n = 4 sqrt3 / (sqrt5 pi)      (Row 10, CM discriminant -15).

These items are (C_hi) mod p^2, D2, (delta), the p^2 digits of the four halves, and the T_hi law: rem:rhoall(3), prop:leg8748Thi, rem:leg8748Thi(3)–(4), rem:leg8748Chi, rem:leg8748Chinegz.

By Au's observation (rem:rhoall(3)), no seed-generated WZ pair has a k = 0 ratio of 5-adic valuation -1. The scan in Guillera's ansatz (`scripts/wz_scan/wzg2.c`) found none. The deformation by x does not change the ratio (rem:leg8748Thi(4)). The paper says a proof "would need a different input, such as a transformation to a series with ratio in G·2^Z 3^Z, or a non-WZ argument".

## Task

1. **Transformations.** Collect hypergeometric and modular transformations that relate the Row 10 series, or its truncations, to series with other ratios:
   - Clausen, quadratic, cubic and Whipple 3F2 transformations;
   - Bailey / Goursat transformations of the underlying 2F1;
   - Ramanujan–Sato series of other levels at the same CM point (D = -15: level 15 or level 5 Ramanujan–Sato series of Chan–Cooper, Cooper's book ch. 14);
   - "splitting" a series as a combination of two with WZ-reachable ratios.
   
   For each candidate ratio z', compute its 5-adic valuation and check Au's condition (v_5 in 5Z, up to powers of 2 and 3).
2. **For any candidate whose ratio passes,** search for a WZ pair (`scripts/wz_scan/wzg2.c`, `wz5.c`). If one is found, test whether the transformation can be truncated compatibly mod p^2 or p^3; that is what (C_hi) needs.
3. **Non-WZ inputs.** List and test other elementary mechanisms:
   - q-analogues (creative microscoping needs a q-WZ or q-hypergeometric identity, so check whether a q-analogue of the -1/80 series exists in the literature);
   - Chan–Long–Zudilin / Long–Ramakrishna Gauss-sum methods (these need hypergeometric motives over F_p; check whether the -1/80 evaluation has such an interpretation);
   - "Ramanujan-type series via modular equations" proofs (Chan–Liaw–Tan) and whether they have p-adic truncation analogues.
4. **Report** which routes are definitively blocked and why, and which remain plausible.

## Deliverables

- `notes/literature/m80_routes.md` (papers opened, DOIs checked).
- `scripts/m80_transform_scan.py` (and C if needed) plus its output.
- A remark placed right after rem:leg8748Chinegz in `sec/digits.tex` summarizing what was tried, or a proposition if anything is proved.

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
