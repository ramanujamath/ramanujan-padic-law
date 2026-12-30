# Wave 4, task 2: (G_64) round 5 — the X_p sums and the Y_p law

## Setting

Read the (G_64) block of `sec/digits.tex`: eq:G64, prop:L8micro64R, prop:L8SAred, obs:L8SAX, rem:L8SAXround, prop:L8gammasplit, prop:L8SigmaA, obs:L8gammasplit.

(G_64) is now reduced, with proofs, to two fitted congruences:

(X) X_p == 0 (mod p^2) (obs:L8SAX). Since each term of X_p is divisible by p, this is a mod-p statement for two explicit single sums. With p = 4m+1, resp. p = 4m+3:

        sum_{n=1}^{m} C(n-1, m-n) (4n+m)(-36)^n / C(m+n, m+1) == 0,
        sum_{n=2}^{m} (n-1) C(n-2, m-n) (4n+m+1)(-36)^n / C(m+n+1, m+2) == 0   (mod p).

   - They fail for composite 4m+1 (m = 11, 12), so the proof must use primality.
   - rem:L8SAXround: not Gosper-summable; the binomial polynomial has the root -36 at every p; WZ pairs of the same shape exist but in no parametric family.

(Y) The law for Y_p (obs:L8gammasplit), with chi = chi_{-4}(p):

        Y_p == -q~2/2 + p ( (3/8) q_p(2)^2 - ((1-chi)/2)(1/32) Gamma_p(1/4)^4 )   (mod p^2).

   - The Gamma_p term cancels against S_A Sigma_A.
   - Sigma_B's Gamma_p value was proved by a polynomial-sum plus Wilson argument (prop:L8gammasplit(2)); try the same for Y_p.

## Task

1. **(X).** View each sum as the value at x = -36 of a polynomial P_m(x) in F_p[x]. Then:
   - find P_m's closed form or a recurrence in m mod p (a hypergeometric or Jacobi/Gegenbauer polynomial evaluated at a special point?);
   - explain the root -36 (for example 1 - 4x... = 145 = 5·29? or a quadratic transformation to an argument where a Legendre-type polynomial of degree ~ p/4 vanishes mod p, as for Hasse invariants);
   - show it vanishes when 4m+1 or 4m+3 is prime.
   Hasse-invariant / supersingular-polynomial arguments (Deuring, Atkin–Morain, Kaneko–Zagier) are the natural tool if P_m is a truncated 2F1.
2. **(Y).** Write Y_p mod p^2 as Fermat-quotient terms plus a polynomial sum to which the Sigma_B argument applies. Prove the q_p(2)^2 part first, then the Gamma_p part for p == 3 mod 4.
3. If both are proved, (G_64) is a theorem. Then update:
   - eq:G64's status;
   - the consequences named in its block (second digit for L8 at 1/64);
   - `sec/open.tex` and `sec/intro.tex`.

## Deliverables

- `scripts/L8_micro/g64_round5.py` plus its output.
- Lemmas and propositions in the (G_64) block. Partial results go in a remark after rem:L8SAXround.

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
- Read all 2026-12-30 entries in `COORDINATION.md` first. Four waves of agents worked today: on 1/8748 (lem:leg8748refl, prop:leg8748Thi with (C_hi), lem:leg8748LO, lem:leg8748LOv, prop:leg8748LO2, prop:leg8748Shi2, lem:leg8748s1, obs:leg8748Shi2, rem:leg8748Thi, rem:leg8748Chi, rem:leg8748Chinegz); on (G_64) (prop:L8SAred, obs:L8SAX, rem:L8SAXround, prop:L8gammasplit, prop:L8SigmaA, obs:L8gammasplit); on (E) for (17,6,72) (cor:Efrome, bound 2*10^6); and on the half-split survey (lem:halftop, lem:halfmid, obs:halfsplit, tab:halfsplit, lem:s2refl, prop:halfsplitS2, rem:halfsplitS2, obs:halfquad, obs:halfsplitL1, tab:halfsplitL1). Three wave-4 agents (notes/handoff_2026-12-30d_*.md) start in parallel with you; stay inside your own task.
