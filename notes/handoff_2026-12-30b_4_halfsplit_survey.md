# Handoff 4: half-split survey — where does the L-value of a Ramanujan series live?

## Setting

rem:rhoall(3) in `sec/digits.tex`:
- For Row 10 of the main paper (Leg54 good side, -1/80), split T_p = sum_{k<p} at h = (p-1)/2.
  - The lower half has a pure {Fermat quotient, finite dilogarithm} law mod p^4.
  - The upper half carries the whole L(3-p, chi_{-15}).
  - The two halves are otherwise opposite.
- For Row 3 ((6k+1) C(2k,k)^3 (-1/512)^k):
  - the upper half carries L(3-p, chi_{-8});
  - an auxiliary (1/2)(2/p) L(3-p, chi_{-4}) moves between the halves.
- Code: `scripts/leg54_8748_halves.py` (option `--row3`).

The main paper (`manuscript/main.tex`, Table tab:series) lists 36 rational Ramanujan series with S_p == B chi(p) p + c p^3 L(3-p, chi) mod p^4.

## Task

1. **Run the survey.** For every row with level 2, 3 or 4 (rows 1–25), compute the two halves mod p^4 on primes 19 <= p < 400. Fit each half's p^1, p^2 and p^3 digits in a basis of:
   - characters times Fermat quotients of the primes in z, 1-z and the conductor, and their products;
   - finite dilogarithms at small S-units (first find an independent set, as was done for 1/8748);
   - L(3-p, chi) for chi the series' character and its twists by the characters of Q(sqrt(1-z)) and Q(sqrt l).
   Use `lll_fit`.
2. **Tabulate** per row:
   - whether each half has a law;
   - whether the series' L-value sits entirely in the upper half;
   - which auxiliary L-values or 5-type terms move between the halves.
3. If the pattern is uniform, look for the reason. The reflection g_j g_{p-j} (lem:leg8748refl) and the Guillera–Rogers upside-down series suggest that the upper half is "p^3 times the truncated upside-down series" plus a middle range. Check whether the auxiliary L-values come from that middle range p/s < j < p/2.
4. **Optionally, level one** (rows 26–36): do the same at a few primes, noting that at level one the upper half starts at k > p/2 but the terms have p-adic valuation pattern from (1/6, 5/6).

## Deliverables

- `scripts/halfsplit_survey.py` plus its output (a table).
- One observation in `sec/digits.tex` placed right after the "Two facts organize it" paragraph of rem:rhoall(3), or a short new remark there, with the table. Keep it in the anomalous paper; don't edit `manuscript/main.tex`.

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
