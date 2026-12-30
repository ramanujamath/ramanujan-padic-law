# Wave 3, task 1: prove the four truncated upside-down congruences for s = 2 (Rows 1–4)

## Setting

Read lem:halftop, obs:halfsplit(3) and tab:halfsplit in `sec/digits.tex`.

For s = 2 (the C(2k,k)^3 rows) the middle range is empty, so S_hi = S_top. lem:halftop (proved) turns the upper-half laws into the following congruences mod p, with h = (p-1)/2. Each is checked at 189/189 primes; `scripts/halfsplit_survey.py`.

    (U1) sum_{j<=h} (4j-1)(-64)^j  / (j^3 C(2j,j)^3) == 0                                          (Row 1, z = -1)
    (U2) sum_{j<=h} (6j-1) 256^j   / (j^3 C(2j,j)^3) == -64 L(3-p,chi_{-4})                         (Row 2, z = 1/4)
    (U3) sum_{j<=h} (42j-5) 4096^j / (j^3 C(2j,j)^3) == -1024 L(3-p,chi_{-4})                       (Row 4, z = 1/64)
    (U4) sum_{j<=h} (6j-1)(-512)^j / (j^3 C(2j,j)^3) == -64 ( L(3-p,chi_{-8}) - (1/2)(2/p) L(3-p,chi_{-4}) )   (Row 3, z = -1/8)

These are p-adic analogues of the Guillera–Rogers "Ramanujan series upside-down" evaluations (J. Aust. Math. Soc. 97, 2014; in the bibliography as GuilleraRogers). Proving them proves, for these rows:
- the upper-half law;
- hence, with the main paper's theorem, the lower-half law;
- in particular, that the L-value sits in the upper half (lower half for Row 1).

## Task

1. **Literature first.** Congruences mod p for sums sum_{k<p/2} (ak+b) x^k / (k^3 C(2k,k)^3) (and k C(2k,k), k^2 C(2k,k)^2 variants) are known in part. Look in:
   - Z.-W. Sun's papers on reciprocal binomial sums;
   - Tauraso's "More congruences for central binomial coefficients" and related;
   - Mattarei–Tauraso;
   - Kh. and T. Hessami Pilehrood, "Congruences arising from Apéry-type series";
   - Guo–Zudilin;
   - recent arXiv papers on "p-adic analogues of Guillera–Rogers".
   
   Open each paper you cite; check DOIs (skill sci-core-lit-review).
2. **Prove (U1)–(U4).** Candidate routes:
   - (a) The archimedean proofs use WZ pairs for the Ramanujan series at z, run "upside-down". Rows 1–4 all have WZ pairs (Guillera; Ekhad–Zeilberger for (4k+1)(-1)^k). Try the p-adic version: sum the WZ identity over the reflected range and evaluate the boundary terms mod p (compare rem:leg8748Thi(4), which explains why this fails at -1/80 but not at these z).
   - (b) Reflection j -> p - j as in lem:halftop and lem:leg8748refl, turning (U_i) into statements about the upper half of the original series. Then use the known Lucas / Morley-type congruences for C(2k,k)^3 mod p^3.
   - (c) Express 1/C(2j,j) mod p through C(2(h-j), h-j)-type identities and reduce to sums sum chi(k)/k^2, giving L(3-p,chi) = -B_{p-2,chi}/(p-2) type values.
3. For Row 1, also explain why S_hi == 0 mod p^4 exactly (a symmetry at z = -1?).

## Deliverables

- `scripts/halfsplit_s2_proof.py` plus its output, checking each lemma at 19 <= p < 400.
- A proposition (proved parts) after obs:halfsplit. Update obs:halfsplit and tab:halfsplit wording from "fitted" to "proved" only for what is proved.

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
