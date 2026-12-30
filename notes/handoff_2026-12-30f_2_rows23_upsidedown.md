# AG-free task 2: Rows 2 and 3 — prove the upside-down congruences (U2), (U4) directly mod p

## Goal

In prop:halfsplitS2 / rem:halfsplitS2 (`sec/digits.tex`), the lower halves of Rows 2 and 3 are published and elementary:
- Row 2: Long, PJM 249 (2011), Thm 3: sum_{k<=h} (6k+1) a_k 4^{-k} == (-1/p) p mod p^4, with a_k = C(2k,k)^3/64^k.
- Row 3: Mao, Acta Math. Sin. 40 (2024), Thm 1.1: sum_{k<=h} (6k+1) a_k (-1/8)^k == (-2/p)p + (p^3/4)(2/p) E_{p-3} mod p^4.

The upper halves are p^3 times truncated upside-down sums (lem:halftop(c)), whose values (U2) and (U4) were obtained only through [Jha]:

    (U2)  sum_{j<=h} (6j-1) 256^j  / (j^3 C(2j,j)^3) == -64 L(3-p,chi_{-4}) = -32 E_{p-3}                              (mod p)
    (U4)  sum_{j<=h} (6j-1)(-512)^j / (j^3 C(2j,j)^3) == -64 ( L(3-p,chi_{-8}) - (1/2)(2/p) L(3-p,chi_{-4}) )            (mod p)

By rem:halfsplitS2(2) (duality z <-> 1/z, lem:s2refl), these are equivalent to

    sum_{k<=h} (3k-1) 16^k   / (k^3 C(2k,k)^3) == -4 (-1/p) E_{p-3},
    sum_{k<=h} (3k-1) (-8)^k / (k^3 C(2k,k)^3) == 4 (2/p) L(3-p,chi_{-8}) - E_{p-3}     (mod p).

A direct proof of either gives the full law of that row mod p^4 from elementary inputs: S_p = (published lower half) + p^3 (upside-down sum)/const.

## Task

1. **Scout** (sci-core-lit-review skill) for congruences mod p of sum_{k} (ak+b) x^k / (k^3 C(2k,k)^3) at x = 16, -8, 256, -512. Look in:
   - Z.-W. Sun (the 2011 Sci. China and 2015 Internat. J. Math. papers);
   - Tauraso;
   - Kh. and T. Hessami Pilehrood ("Congruences arising from Apery-type series", and their papers on series for zeta(2) and Catalan's constant);
   - Mattarei–Tauraso;
   - Guillera–Rogers (archimedean, for the shape).
   
   Sun's (1.14), used for (U3), is the model. Find out how Sun proved it (through the lower half (1.13) at z = 64, per rem:halfsplitS2(3)), and whether the same mechanism has been or can be run at z = 4 and z = -8: the "divergent" partners sum (3k+1) C(2k,k)^3/16^k and sum (3k+1) C(2k,k)^3/(-8)^k.
2. **Prove (U2) and (U4) without [Jha].** Candidate routes:
   - (a) Sun's route: prove a mod-p^4 law for the lower half of the divergent partner at z = 4 (resp. -8) by a WZ pair, then transfer it by lem:halftop at that point.
   - (b) Guillera's WZ pairs for Rows 2 and 3 run upside down (the archimedean Guillera–Rogers mechanism), with the boundary terms evaluated mod p.
   - (c) Hessami Pilehrood-type identities expressing 1/C(2k,k)^3 sums through harmonic or Euler-number sums.
3. If one is proved, state the AG-free full law for that row as a theorem. Note in the half-split roadmap which rows (1, plus 2, 3 or 4) now have AG-free mod-p^4 proofs.
4. **Check** each step at all primes 5 <= p < 400, in exact arithmetic.

## Deliverables

- `scripts/halfsplit_s2_direct.py` plus its output.
- A proposition after rem:halfsplitS2 (this block is yours; the other AG-free agent works after prop:halfsplitWZ).
- `notes/literature/rows23_upsidedown.md`.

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
