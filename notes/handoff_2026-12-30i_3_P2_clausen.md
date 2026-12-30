# Wave 8, task 3: prove the p^2 digits of the upper halves uniformly via truncated Clausen squares

## Setting

`sec/digits.tex`:
- lem:halfmid (proved; s = 3, 4, 6): the p^2 digit of the upper half S_hi of a Ramanujan series equals S_mid/p^2. This is the truncation at the pole of (a+1/2)_n of the Clausen square (B - Aa - A theta) 2F1(a/2, a/2; a+1/2; 1/z)^2, with a in {1/s, 1-1/s}, a == J+1 mod p, and J = floor(p/s).
- tab:halfsplit and tab:halfsplitL1 list the fitted p^2 digits P_2: Fermat quotients of the primes of 6z for z < 0, and quadratic logarithms lambda_m(l) for z > 0 (obs:halfquad(1), where lambda is a Lucas quotient).

Proved P_2 so far:
- Rows 1–4 (s = 2, no middle range);
- Row 11 (WZ cut), Row 12 (P_2 = 0; Guo–Zudilin and the WZ pair);
- Row 10 is equivalent to (C_hi) mod p and is blocked (rem:leg8748m80).

## Task

1. **Turn lem:halfmid into an explicit statement per row:** the truncated sum T_row = sum_{n<=N} (...) (1/z)^n mod p, whose value is the fitted P_2.
2. **Prove P_2 for a class of rows at once.** Truncated 2F1 sums at a pole, and their squares (Clausen), have first-digit (Fermat-quotient) laws provable by:
   - Dwork-type congruences and the Hasse-invariant method (truncated 2F1(a, 1-a; 1; x) mod p is a Hasse-type polynomial);
   - Z.-H. Sun's congruences for sum_{k<p} C(2k,k)^2 x^k/16^k and sum C(2k,k)C(3k,k) x^k/27^k etc. mod p (Fermat quotients and quadratic residues);
   - Mortenson;
   - the derivative-in-the-parameter trick: d/da of a truncated 2F1 gives harmonic sums, hence Fermat quotients.
   
   Aim first for the negative-z rows with s = 3, 4 (where P_2 is a pure Fermat-quotient combination), then the positive-z rows (Lucas quotients; the theory of the truncated 2F1 at a quadratic irrationality of the modulus should give them).
3. **Calibrate** on Rows 11 and 12 (already proved) and on Row 10 (whose P_2 equals (C_hi) mod p). If Row 10 falls to this method, report it at once in COORDINATION.md, since it would break the -1/80 blockage of rem:leg8748m80.

## Deliverables

- `scripts/halfsplit_P2_clausen.py` plus its output (every claimed congruence checked at all admissible 19 <= p < 1000).
- A proposition (or a family of them) after lem:halfmid / obs:halfquad, announced in COORDINATION.md first, and the "proved" marks of tab:halfsplit / tab:halfsplitL1 updated.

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
- Read all 2026-12-30 entries in `COORDINATION.md` first. Four waves of agents worked today: on 1/8748 (lem:leg8748refl, prop:leg8748Thi with (C_hi), lem:leg8748LO, lem:leg8748LOv, prop:leg8748LO2, prop:leg8748Shi2, lem:leg8748s1, obs:leg8748Shi2, rem:leg8748Thi, rem:leg8748Chi, rem:leg8748Chinegz); on (G_64) (prop:L8SAred, obs:L8SAX, rem:L8SAXround, prop:L8gammasplit, prop:L8SigmaA, obs:L8gammasplit); on (E) for (17,6,72) (cor:Efrome, bound 2*10^6); and on the half-split survey (lem:halftop, lem:halfmid, obs:halfsplit, tab:halfsplit, lem:s2refl, prop:halfsplitS2, rem:halfsplitS2, obs:halfquad, obs:halfsplitL1, tab:halfsplitL1). Wave 4 then added prop:halfsplitGZ (Row 12), prop:halfsplitWZ (Row 11), prop:L8Ypequiv, rem:L8Xalg, lem:L8XWZ, prop:L8Xproved and prop:L8SBproved (X_p == 0 and S_B == 0 proved), plus a second audit. Running in parallel with you: the four wave-7 agents (notes/handoff_2026-12-30h_*.md: audit4 + Row 3 novelty in the AG-free block; AG-free s=3,4 after tab:halfsplitL1; Y_p after rem:L8Ypderiv; the draft paper_halflaws/) and the three wave-8 agents (notes/handoff_2026-12-30i_*.md). Wave 6 found: Row 12 half laws mod p^4 proved (lem:row12FE, prop:row12p3); the -1/80 obstruction survey (rem:leg8748m80); and, in notes/literature/prior_results_36.md, that Cohen-Guillera (arXiv:2101.12592) state the mod-p^4 law for all 36 series as an observation with our constants, Sun conjectured it for 16 rows, and Row 11's half sum mod p^4 is Sun (Illinois J. Math. 2012) Thm 1.2.
