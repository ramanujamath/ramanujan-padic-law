# Handoff B: the upper-half law S_hi for Leg54 at 1/8748

## Setting

Leg54 at z = 1/8748 is series index 61 (`SERIES[61]` in `scripts/anomalous_catalogue.py`).
- S_p = sum_{n<p} (17+160n) u_n z^n, with u_n = sum_k (-1)^k 108^{n-k} C(n-1/2, n-k) g_k and g_k = C(2k,k)^2 C(3k,k).
- So S_p = sum_{k<p} (-1)^k g_k E_p(k), with E_p(k) = sum_{n=k}^{p-1} (17+160n) 108^{n-k} C(n-1/2,n-k) z^n.
- h = (p-1)/2. S_hi is the part with h < k < p; S_lo is the part with k <= h.

Fitted (118/118 primes 19 <= p < 700; `scripts/leg54_8748_halves.py`, `data/anomalous/outside/leg54_8748_halves.txt`), with chi = chi_{-3}(p):

    S_hi == chi (B2 p^2 + B3 p^3) + (42/5) p^3 L(3-p, chi_{-3})   (mod p^4)
    B2 = (4/5) q2 - (27/5) q3 + (10/3) q5            (q_l = q_p(l) mod p^2)
    B3 = -(22/9) q2^2 + (27/4) q3^2 - (295/72) q5^2 + (16/3) q2q3 - (2/3) q2q5 + 3 q3q5
         + (74/45) Li(-2) + (55/12) Li(1/5) - (70/9) Li(-1/5)   (mod p)

The upper half is where p^2 | g_k:
- v_p(g_k) = 2 for h < k < 2p/3;
- v_p(g_k) = 3 for 2p/3 <= k < p.

So S_hi/p^2 mod p^2 only needs g_k/p^2 mod p^2 (for k < 2p/3) or mod p (for larger k), times E_p(k) mod p^2.

The paper statement is in `sec/digits.tex`, remark `rem:rhoall`(3), in the paragraph that starts "Two facts organize it".

## Task

1. **Prove the p^2 digit:** S_hi/p^2 == chi B2 (mod p).
   - For k > h, E_p(k) mod p is a binomial sum with N = h - k < 0.
   - Write g_{p-j} through g_j by the reflection that agent A is proving (check `git log` and `notes/`); if it isn't there yet, prove the leading-digit version yourself.
   - That turns S_hi/p^2 mod p into a single sum over p/3 < j < p/2.
2. **Prove the p^3 digit modulo** the L(3-p, chi_{-3}) term, or reduce it to explicitly stated finite-sum lemmas that are each checked numerically.
   - Expected tools: Mattarei-Tauraso / Granville identities for truncated binomial and harmonic sums, and the finite-dilogarithm functional equations.
   - The relations among Li at 1/81, -1/80, 1/9, -1/8, 1/4, -1/4, 1/3, 1/16 and 80/81 all reduce to {q-quadratics, Li(-2), Li(1/5), Li(-1/5)}.
3. **Locate the L-value:** find which sub-sum produces (42/5) L(3-p, chi_{-3}).

## Deliverables

- `scripts/leg54_8748_Shi_proof.py` plus its output, checking each lemma.
- A lemma or proposition (proved parts) and an observation (fitted rest) placed right after the "Two facts organize it" paragraph.
- Change the closing words "both are fitted, neither is proved" only to match what you actually prove.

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
- Agent A (already running) is proving the upper-half law T_hi at 1/8748 (`notes/handoff_2026-12-30_Thi.md`), including the reflection j^3 g_j g_{p-j} == -12p^3 (j < p/3), +6p^3 (p/3 < j < p/2), mod p^4. Don't duplicate that work; pull and reuse its lemma if it lands.
