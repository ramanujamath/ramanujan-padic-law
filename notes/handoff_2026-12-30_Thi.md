# Handoff: prove the upper-half law T_hi for Leg54 at 1/8748 (Row 10 good side)

Repo: `ramanujamath/ramanujan-padic-law`. Push directly to `main`. Another session also pushes:
always `git pull -q` before you commit, and add one `NOTE`/`DONE` line to `COORDINATION.md` with each push.
Paper: `manuscript/journal/anomalous_series.tex`; this item lives in `sec/digits.tex`, remark `rem:rhoall`, part (3).
Build it with `latexmk -pdf -interaction=nonstopmode anomalous_series.tex` in `manuscript/journal`, and make sure there are 0 errors.

## 1. Where things stand (read this first)

Notation: p ≥ 7 is prime, h = (p−1)/2, w₀ = −1/8640, and g_k = C(2k,k)(3k)!/k!³ = C(2k,k)² C(3k,k).
χ₋₁₅(p) = χ₋₃(p)(5/p). q_l = q_p(l) is the Fermat quotient. Li(x) = Σ_{k<p} x^k/k² mod p.
L15 = L(3−p, χ₋₁₅) mod p; its table is `data/lvals/odd_-15.txt`.

T_p = Σ_{k<p} (18+162k) g_k w₀^k. This is 18 times the truncation of Σ(9n+1)(½)ₙ(⅓)ₙ(⅔)ₙ/n!³ (−1/80)ⁿ.
- **Proved** (main paper `manuscript/main.tex`, Thm 1.1, Row 10, c = 1/4):
  T_p ≡ 18χ₋₁₅(p)p + (9/2)p³·L15 (mod p⁴). The proof goes through the syntomic Eisenstein class and is not elementary.
- **Fitted** (118/118 primes 19 ≤ p < 700; `scripts/leg54_8748_halves.py`, output `data/anomalous/outside/leg54_8748_halves.txt`).
  Split the sum at h, with T_lo over k ≤ h and T_hi over h < k < p:
  - T_lo ≡ χ₋₁₅(p)(18p − P₂p² − P₃p³)
  - **T_hi ≡ χ₋₁₅(p)(P₂p² + P₃p³) + (9/2)p³·L15**   (mod p⁴)
  - P₂ = (6/5)q₂ − (27/5)q₃ + 3q₅, with the q's taken mod p²
  - P₃ = −(18/5)q₂² + (27/4)q₃² − (15/4)q₅² + (27/5)q₂q₃ − (3/5)q₂q₅ + (27/10)q₃q₅ + (12/5)Li(−2) + 3Li(1/5) − 6Li(−1/5), with the q's taken mod p.

So the L-value of the series sits entirely in the upper half, and the two halves are exact opposites apart from it.
Row 3 of the main paper behaves the same way (same script, `--row3`).

## 2. The task

Prove the T_hi law by elementary means: finite sums, Fermat quotients, finite polylogarithms, and Bernoulli/L-values.
- If T_hi is proved, T_lo follows from the proved full law (T_lo = T_p − T_hi). That gives an elementary account of where L(3−p,χ₋₁₅) comes from in Row 10.
- If you can't prove all of it, prove what you can: the p² digit, or the p³ digit modulo the L-term. Reduce the rest to a clearly stated, numerically checked lemma.

## 3. A lead that is already checked: the "upside-down" reflection

Put k = p − j with 1 ≤ j ≤ h. Numerically (p = 31, 37, 101, every j ≤ h):

- j³ g_j g_{p−j} ≡ −12 p³ (mod p⁴) for 1 ≤ j < p/3, where v_p(g_{p−j}) = 3 and g_j is a unit.
- j³ g_j g_{p−j} ≡ +6 p³ (mod p⁴) for p/3 < j ≤ h, where v_p(g_{p−j}) = 2 and v_p(g_j) = 1.

(Only the leading digit is checked. The p⁴ digit of this product involves harmonic numbers; derive it.)

Consequences for T_hi = Σ_{j=1}^{h} (18 + 162(p−j)) g_{p−j} w₀^{p−j}:
- **j < p/3** contributes only at p³:
  p³ · Σ_{j<p/3} (−12)(18−162j) w₀^{1−j} / (j³ g_j) mod p.
  This is a truncated *upside-down* series. It is the p-adic counterpart of the Guillera–Rogers L-values Σ (a+bn)/(n³ binomials) z⁻ⁿ (J. Aust. Math. Soc. 97, 2014), and it matches the archimedean twin already in the paper: the x³ coefficient of Guillera's extended series is 15π√15·L(2,χ₋₁₅). Expect L15 to come from here.
- **p/3 < j ≤ h** contributes at p² and p³. You need g_{p−j}/p² mod p², written through g_j/p and harmonic sums (H_j, H_{2j}, H_{3j}, …).

Suggested route:
1. Prove both reflection congruences above to the precision needed. Use Γ_p, or the standard identity k·C(2k,k)·C(2(p−k),p−k) ≡ −2p type, and its C(3k,k) analogue.
2. Turn T_hi/p² mod p² into explicit single sums over j ≤ h: an upside-down sum over j < p/3, and a harmonic-weighted sum over p/3 < j ≤ h.
3. Evaluate these sums:
   - The P₂, P₃ part should come from Mattarei–Tauraso / Granville type identities for truncated binomial and harmonic sums. Note that 1 − 108·(1/8748) = 80/81 and w₀ = −1/(2⁶·3³·5).
   - The L15 part: express Σ_{j<p/3} (18−162j)w₀^{−j}/(j³g_j) mod p through Σ χ₋₁₅(k)/k² type sums, so through B_{p−2,χ₋₁₅}.
   - Do a literature scout first, for congruences of Σ 1/(k^a C(2k,k)^b C(3k,k)) zᵏ mod p (Z.-W. Sun, Tauraso, Mattarei–Tauraso, Kh. Hessami Pilehrood–T. Hessami Pilehrood). Cite only papers you have opened, with checked DOIs. Notes from earlier scouts are in `notes/literature/scout_2026-12-29*.md`.
4. Check every intermediate congruence numerically, mod p⁴ (or the stated precision), on at least all primes 19 ≤ p < 400, before relying on it. Use exact integer arithmetic mod p⁴; `scripts/leg54_8748_halves.py` has helpers (`md`, `halves`, `law`, and `tab` for L-values). `scripts/fit_p3dilog.py` has `li2`, and `scripts/fit_p2.py` has `lll_fit` (CRT + LLL via python-flint) for fitting any new law.

Useful facts:
- The finite dilogarithms at 1/81, −1/80, 1/9, −1/8, 1/4, −1/4, 1/3, 1/16 and 80/81 all reduce to {q-quadratics, Li(−2), Li(1/5), Li(−1/5)}. The relations were found this session; recompute them with `lll_fit` if you need them.
- For contrast, the earlier (N) proof at Leg32 1/576 (`thm:leg576N`, scripts in `scripts/leg_hatY_576/`) is a model of how such sums were closed: a combination of functional-equation instances, each certified symbolically.

## 4. Deliverables

- A script `scripts/leg54_8748_Thi_proof.py` and its output `data/anomalous/outside/leg54_8748_Thi_proof.txt`. They check each lemma of the proof separately, with exact arithmetic, on primes 19 ≤ p < 400 at least.
- In `sec/digits.tex`, near the paragraph that begins "Two facts organize it" in `rem:rhoall(3)`:
  - a lemma for the reflection congruences, with proof;
  - a proposition for T_hi, with proof, or with the exact remaining step stated as an open lemma;
  - updated wording there: "both are fitted, neither is proved".
  - Keep "fitted" and "proved" strictly separate in the text. Update `sec/open.tex` only if something becomes a theorem.
- The paper rebuilds with 0 LaTeX errors. Pull, commit, push to `main`, and add a `DONE` line to `COORDINATION.md`.

## 5. Don'ts

- Don't edit unrelated sections, and don't remove existing observations.
- Don't claim the full mod-p⁴ law of S_p or d_p at 1/8748; that is a separate open item (S_hi, S_lo).
- No script paths inside proofs that don't need them. Scripts are cited with `\repofile{…}` as elsewhere.
