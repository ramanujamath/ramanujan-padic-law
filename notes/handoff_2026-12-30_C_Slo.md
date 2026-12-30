# Handoff C: the lower half at 1/8748 — the deformation part LO = S_lo - (80/81)^h T_lo

## Setting

Notation as in `scripts/leg54_8748_halves.py`: Leg54 at z = 1/8748, series index 61, h = (p-1)/2, w0 = -1/8640, g_k = C(2k,k)^2 C(3k,k).
- S_lo = sum_{k<=h} (-1)^k g_k E_p(k).
- T_lo = sum_{k<=h} (18+162k) g_k w0^k.

Exact structure (proved, in `rem:rhoall`(3)):
- C(n-1/2, n-k) = (-1)^{n-k} C(h-k-p/2, n-k), so S_p = F(-p/2), where F(eps) is S_p with -p/2 replaced by eps in these binomials.
- For k <= h the inner sum of F(0) is a complete binomial sum, which gives
      F_lo(0) = (80/81)^h sum_{k<=h} (18+162k-p) g_k w0^k = (80/81)^h (T_lo - p U),   U = sum_{k<=h} g_k w0^k.
- Hence LO := S_lo - (80/81)^h T_lo = -p (80/81)^h U + sum_{j=1}^{3} F_lo^{(j)}(0) (-p/2)^j / j!   (mod p^4).
- F_lo^{(j)}(0) comes from the eps-derivatives of C(N+eps, m), N = h-k:
  - for m <= N: C(N,m) times harmonic differences;
  - for m > N: eps times (-1)^{m-N-1} N!(m-N-1)!/m! (1 + O(eps)).

Facts found numerically this session (re-verify first, on 19 <= p < 400):
- (i) U mod p is the unit-root sum (it vanishes mod p^2 when chi_{-3}(p) = -1). The p-part -p(80/81)^h U and the first-derivative part each have no polylog law, but their **sum is == -chi_{-3}(p) p (mod p^2)**: the Gamma-type unit-root parts cancel.
- (ii) LO has a law mod p^4 (lattice fit; basis {q-monomials in 2,3,5; Li(-2), Li(1/5), Li(-1/5); chi L(3-p,chi_{-3})}), with chi = chi_{-3}(p):
      LO == chi(-p + p^2 (-36 q2 + (176/5) q3 - (28/3) q5) + p^3 R3) - (189/5) p^3 L(3-p, chi_{-3})
  - R3 (q's mod p) = -(149/9) q2^2 - (212/5) q3^2 + (295/72) q5^2 + (907/15) q2q3 - (34/3) q2q5 + 9 q3q5
    + (52/45) Li(-2) - (19/12) Li(1/5) + (16/9) Li(-1/5).
  - Here the p^2 term was subtracted with q's mod p^2 before the p^3 digit was read. Recheck this convention, and refit if your lift differs.

## Task

1. Write a script that computes U, F_lo^{(j)}(0) (j = 1, 2, 3) and LO mod p^4, and confirms (i) and (ii).
2. **Prove (i)**, the mod-p^2 statement LO == -chi p.
   - Model: the proof of (N) at Leg32 1/576 (`thm:leg576N`, `lem:leg576inner`, `prop:leg576inner`, scripts in `scripts/leg_hatY_576/`).
   - That proof expresses deformed truncated binomial sums by closed forms J_j(N) and closes with a combination of finite-dilogarithm functional equations.
   - Also check the analogy with `lem:legepw`, where e'(0) == 2chi is proved from the recurrence shape alone.
3. Then attempt the p^2 digit of LO, and if possible the p^3 digit.

## Deliverables

- `scripts/leg54_8748_LO.py` plus its output.
- A lemma for whatever is proved, placed after the "Two facts organize it" paragraph of `rem:rhoall`(3), and an observation recording (ii) with the script.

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
