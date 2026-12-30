# Handoff 1: the p^2 digit of T_hi at 1/8748 — (C_hi) modulo p

## Setting

Leg54 good side at w0 = -1/8640 (Row 10 of the main paper). Notation:
- g_k = C(2k,k)^2 C(3k,k) = 108^k A(k), with A(k) = (1/2)_k (1/3)_k (2/3)_k / k!^3.
- h = (p-1)/2, and T_hi = sum_{h<k<p} (18+162k) g_k w0^k.

Proved (prop:leg8748Thi, obs:leg8748Shi2 in `sec/digits.tex`):

    T_hi / p^2 == 216 w0 chi_{-15}(p) * Sigma (mod p),   Sigma := sum_{n<h} (11+18n) b_n (-1/80)^n,
    b_n = (5/6)_n (7/6)_n n! / (3/2)_n^3.

Fitted (rem:rhoall(3)): T_hi/p^2 == chi_{-15}(p) P2, with P2 = (6/5)q2 - (27/5)q3 + 3q5. So the target is

    (C_hi mod p)   Sigma == P2/(216 w0) = -40 P2 = -48 q_p(2) + 216 q_p(3) - 120 q_p(5)   (mod p)

Check this sign and normalization numerically first.

Observation to use: b_n = A(n+1/2)/A(1/2). So Sigma is the truncation, at n < h, of Guillera's extended series
G(x) = sum_n (1+9(n+x)) A(n+x)(-1)^n 80^{-n-x} at x = 1/2, up to normalization. This is the same G whose x-expansion at 0 is in rem:rhoall(3).

Why this target: this congruence alone gives the p^2 term of T_hi, hence of T_lo (via [Jha] mod p^3), and, with D2, the p^2 term of S_hi (obs:leg8748Shi2, prop:leg8748LO2).

## Task

Prove (C_hi mod p): a first-digit (Fermat-quotient-level) congruence for a truncated, half-shifted Ramanujan sum. Possible routes, roughly in order:

- **(a) Parameter contiguity.** Agent B proved lem:leg8748s1 (S(5/6) == -3q_p(2) for a truncated 3F2 at 1) by a Gosper relation in a free parameter a plus the vanishing (a)_h(1-a)_h == 0 mod p. Look for a parameter family Sigma(a) (for example, shift one of 5/6, 7/6 by a and the matching lower parameter) whose contiguous relation is Gosper-summable mod p and ends at a known value.
  - Note rem:leg8748Thi(4): an exact WZ pair at -1/80 is not expected. But a relation that holds only mod p, using (a)_h(1-a)_h == 0, is not excluded by that argument.
- **(b) Dwork / first-digit expansion.** Write terms with k = n + 1/2 as p-adic deformations of the good-side terms at k - p/2, and expand A(k - p/2) to first order in p. The q_p(l) should come from 80^{p/2}, from (1/2)_p-type Pochhammers, and from Gauss-sum-free harmonic sums (Lehmer: H_[p/2], H_[p/3], H_[p/6] mod p).
- **(c) Finite polylog route.** Mod p, b_n is a rational function of n times a power of 4; expand Sigma as a combination of sums sum_{n<h} x^n/(2n+1) etc. (Mattarei–Tauraso, Granville). Get the q's from sum_{k<p/2} x^k/k-type identities.

A quick check of the archimedean side found no relation between G(1/2) and {1, log 2, log 3, log 5, 1/pi, ...} at 60 digits. Don't spend long on archimedean twins here.

## Deliverables

- `scripts/leg54_8748_Chi_p2.py` plus its output, checking every step at 19 <= p < 400.
- A lemma or proposition placed after obs:leg8748Shi2 (or after rem:leg8748Thi).
- Update the sentences that call the p^2 term of T_hi fitted. Partial progress, such as an exact reduction to one simpler sum, goes in a remark.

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
